use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::audit::audit_harness_routing;
use crate::bvh::{Bvh, append_stl_with_matrix, build_bvh_from_collector, create_mesh_collector};
use crate::cosserat::{RouteSpec, SolvedRoute, solve_harness_group};
use crate::math3d::{Mat4, dist, frame_to_matrix, round_pt};
use crate::spec::{ConnectorPlacement, HarnessSpec, ObstacleSpec};
use crate::zip_ties::{audit_zip_ties, build_zip_tie_group_script, solve_zip_ties};

mod cli_exec;
mod emit;
mod mates;

pub use cli_exec::{compute_obstacle_hash, get_cli_version, normalize_path, sha256_hex};
use cli_exec::{run_pool, write_file_atomic};
use emit::{
    build_group_script, build_solved_output, compile_group_sc, ensure_obstacle_stl,
    ensure_zip_tie_sc, rel_posix_path, translate_z_matrix,
};
pub use mates::get_referenced_mate_part_scs;
use mates::{resolve_hit_body_names, resolve_spec_mates};

pub const FLAT_FACES_MODE: &str = "compact";

#[derive(Debug, Clone)]
pub struct RunOptions {
    pub spec_path: PathBuf,
    pub out_dir: Option<PathBuf>,
    pub cache_dir: Option<PathBuf>,
    pub solidcraft_cli: String,
    pub emit_solved: Option<PathBuf>,
    pub json_only: bool,
    pub dry_run: bool,
    pub no_bvh: bool,
    pub no_strict: bool,
    pub force: bool,
    pub force_compile: bool,
    pub groups_filter: Vec<String>,
    pub route_filter: Option<String>,
    pub jobs: usize,
}

#[derive(Debug, Clone)]
pub struct PlanOptions {
    pub spec_path: PathBuf,
    pub out_dir: Option<PathBuf>,
    pub cache_dir: Option<PathBuf>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ObstacleExportDef {
    pub source: String,
    pub sc_rel_path: String,
    pub stl_name: String,
    pub chord: f64,
    pub is_stl_direct: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct HarnessPlan {
    pub version: String,
    pub base_dir: String,
    pub out_dir: String,
    pub cache_dir: String,
    pub flat_faces_mode: String,
    pub groups: Vec<String>,
    pub zip_tie_groups: Vec<String>,
    pub obstacle_exports: Vec<ObstacleExportDef>,
    pub connector_models: Vec<String>,
    pub referenced_mate_parts: Vec<String>,
    pub zip_tie_model: Option<String>,
    pub expected_outputs: Vec<String>,
}

pub fn load_spec(spec_path: &Path) -> Result<(HarnessSpec, PathBuf, PathBuf)> {
    let abs_spec = fs::canonicalize(spec_path)
        .with_context(|| format!("Failed to locate spec file: {}", spec_path.display()))?;
    let spec_dir = abs_spec
        .parent()
        .context("Spec file has no parent directory")?
        .to_path_buf();
    let text = fs::read_to_string(&abs_spec)
        .with_context(|| format!("Failed to read spec file: {}", abs_spec.display()))?;
    let spec: HarnessSpec = serde_json::from_str(&text)
        .with_context(|| format!("Failed to parse spec JSON: {}", abs_spec.display()))?;
    let base_dir = normalize_path(&spec_dir.join(spec.base_dir.as_deref().unwrap_or(".")));
    Ok((spec, spec_dir, base_dir))
}

fn default_stl_name(rel_path: &str) -> String {
    let file_name = Path::new(rel_path)
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or(rel_path);
    if let Some(stem) = file_name.strip_suffix(".sc") {
        format!("{stem}.stl")
    } else if let Some(stem) = file_name.strip_suffix(".SC") {
        format!("{stem}.stl")
    } else {
        file_name.to_string()
    }
}

fn collect_all_obstacle_exports(spec: &HarnessSpec) -> Result<Vec<ObstacleExportDef>> {
    let mut map: BTreeMap<String, ObstacleExportDef> = BTreeMap::new();
    for obs in &spec.obstacles {
        let is_stl_direct = obs.path.to_ascii_lowercase().ends_with(".stl");
        let stl_name = obs
            .stl_name
            .clone()
            .unwrap_or_else(|| default_stl_name(&obs.path));
        let def = ObstacleExportDef {
            source: obs.source.clone(),
            sc_rel_path: obs.path.clone(),
            stl_name: stl_name.clone(),
            chord: obs.chord.unwrap_or(0.6),
            is_stl_direct,
        };
        if let Some(existing) = map.get(&stl_name)
            && existing.sc_rel_path != def.sc_rel_path
        {
            bail!(
                "STL cache filename collision for '{stl_name}': '{}' vs '{}'",
                existing.sc_rel_path,
                def.sc_rel_path
            );
        }
        map.insert(stl_name, def);
    }

    let conn_dir = spec.connectors_dir_rel().trim_end_matches('/');
    for c in &spec.connectors {
        let stl_name = if let Some(stem) = c.model.strip_suffix(".sc") {
            format!("{stem}.stl")
        } else if let Some(stem) = c.model.strip_suffix(".SC") {
            format!("{stem}.stl")
        } else {
            c.model.clone()
        };
        let expected = if conn_dir == "." || conn_dir.is_empty() {
            c.model.clone()
        } else {
            format!("{conn_dir}/{}", c.model)
        };
        if let Some(existing) = map.get(&stl_name) {
            if existing.sc_rel_path != expected {
                bail!(
                    "STL cache filename collision for '{stl_name}': '{}' vs '{expected}'",
                    existing.sc_rel_path
                );
            }
        } else {
            map.insert(
                stl_name.clone(),
                ObstacleExportDef {
                    source: format!("conn:{}", c.name),
                    sc_rel_path: expected,
                    stl_name,
                    chord: 0.4,
                    is_stl_direct: false,
                },
            );
        }
    }
    Ok(map.into_values().collect())
}

fn obstacle_matrix(obs: &ObstacleSpec, default_z: f64) -> Mat4 {
    if let Some(m) = obs.matrix {
        m
    } else {
        translate_z_matrix(obs.z_offset_mm.unwrap_or(default_z))
    }
}

fn resolve_cache_dir(opt: Option<&Path>, base_dir: &Path) -> PathBuf {
    if let Some(dir) = opt {
        return normalize_path(dir);
    }
    if let Ok(env_dir) = std::env::var("HARNESS_CACHE_DIR")
        && !env_dir.trim().is_empty()
    {
        return normalize_path(Path::new(&env_dir));
    }
    normalize_path(&base_dir.join(".cache/loomcraft"))
}

pub fn build_plan(opts: &PlanOptions) -> Result<HarnessPlan> {
    let (spec, spec_dir, base_dir) = load_spec(&opts.spec_path)?;
    let out_dir = opts
        .out_dir
        .as_deref()
        .map(normalize_path)
        .unwrap_or_else(|| normalize_path(&spec_dir));
    let cache_dir = resolve_cache_dir(opts.cache_dir.as_deref(), &base_dir);
    let groups = spec.inferred_groups();
    let mut zip_tie_groups = Vec::new();
    for g in &groups {
        if spec.zip_ties.iter().any(|z| &z.group == g) {
            zip_tie_groups.push(g.clone());
        }
    }

    let obstacle_exports = collect_all_obstacle_exports(&spec)?;
    let conn_dir = spec.connectors_dir_rel().trim_end_matches('/');
    let mut connector_models: Vec<String> = spec
        .connectors
        .iter()
        .map(|c| {
            if conn_dir == "." || conn_dir.is_empty() {
                c.model.clone()
            } else {
                format!("{conn_dir}/{}", c.model)
            }
        })
        .collect();
    connector_models.sort();
    connector_models.dedup();

    let referenced_mate_parts = get_referenced_mate_part_scs(&spec);
    let mut expected_outputs = Vec::new();
    for g in &groups {
        expected_outputs.push(format!("wire_harness_{g}.json"));
        expected_outputs.push(format!("wire_harness_{g}.sc"));
    }
    for g in &zip_tie_groups {
        expected_outputs.push(format!("zip_ties_{g}.json"));
        expected_outputs.push(format!("zip_ties_{g}.sc"));
    }

    Ok(HarnessPlan {
        version: env!("CARGO_PKG_VERSION").to_string(),
        base_dir: base_dir.to_string_lossy().into_owned(),
        out_dir: out_dir.to_string_lossy().into_owned(),
        cache_dir: cache_dir.to_string_lossy().into_owned(),
        flat_faces_mode: FLAT_FACES_MODE.to_string(),
        groups,
        zip_tie_groups,
        obstacle_exports,
        connector_models,
        referenced_mate_parts,
        zip_tie_model: spec.zip_tie_model.clone(),
        expected_outputs,
    })
}

fn spec_needs_solidcraft(spec: &HarnessSpec, opts: &RunOptions) -> bool {
    if !opts.json_only && !opts.dry_run {
        return true;
    }
    let has_sc_obs = !opts.no_bvh
        && (spec
            .obstacles
            .iter()
            .any(|o| !o.path.to_ascii_lowercase().ends_with(".stl"))
            || !spec.connectors.is_empty());
    let has_mate = spec.connectors.iter().any(|c| c.mate.is_some())
        || spec
            .routes
            .iter()
            .any(|r| r.start.mate.is_some() || r.end.mate.is_some());
    has_sc_obs || has_mate
}

struct PendingCompile {
    label: String,
    hash_file: String,
    out_json: PathBuf,
    out_sc: PathBuf,
    json_bytes: Vec<u8>,
    extra_inputs: Vec<PathBuf>,
}

pub fn run_harness(opts: &RunOptions) -> Result<()> {
    let total_t0 = std::time::Instant::now();
    let (mut spec, spec_dir, base_dir) = load_spec(&opts.spec_path)?;
    let out_dir = opts
        .out_dir
        .as_deref()
        .map(normalize_path)
        .unwrap_or_else(|| normalize_path(&spec_dir));
    let cache_dir = resolve_cache_dir(opts.cache_dir.as_deref(), &base_dir);
    let iterations = spec.iterations.unwrap_or(280);
    let all_groups = spec.inferred_groups();

    let active_groups: Vec<String> = if let Some(ref rf) = opts.route_filter {
        let Some(matched) = spec.routes.iter().find(|r| &r.name == rf) else {
            bail!("Unknown route '{rf}' in {}", opts.spec_path.display());
        };
        vec![matched.group.clone()]
    } else if !opts.groups_filter.is_empty() {
        for g in &opts.groups_filter {
            if !all_groups.contains(g) {
                bail!(
                    "Unknown group '{g}' (expected one of: {})",
                    all_groups.join(", ")
                );
            }
        }
        all_groups
            .iter()
            .filter(|g| opts.groups_filter.contains(g))
            .cloned()
            .collect()
    } else {
        all_groups.clone()
    };

    let cli_version = if spec_needs_solidcraft(&spec, opts) {
        Some(get_cli_version(&opts.solidcraft_cli, &base_dir)?)
    } else {
        None
    };

    let resolved_routes: Vec<RouteSpec> = resolve_spec_mates(
        &base_dir,
        &opts.solidcraft_cli,
        &mut spec,
        &cache_dir,
        cli_version.as_deref(),
    )?;

    let mut export_sec = 0.0f64;
    let mut bvh_build_sec = 0.0f64;
    let bvh: Option<Bvh> = if !opts.no_bvh
        && (!spec.obstacles.is_empty() || !spec.connectors.is_empty())
    {
        let export_list = collect_all_obstacle_exports(&spec)?;
        let export_t0 = std::time::Instant::now();
        let exported_res = run_pool(&export_list, opts.jobs, |def| {
            ensure_obstacle_stl(
                def,
                &base_dir,
                &cache_dir,
                &opts.solidcraft_cli,
                cli_version.as_deref().unwrap_or(""),
                opts.force,
            )
        })?;
        let mut stl_paths: BTreeMap<String, PathBuf> = BTreeMap::new();
        let mut exported_count = 0usize;
        let mut cached_count = 0usize;
        for (def, res) in export_list.iter().zip(exported_res) {
            stl_paths.insert(def.stl_name.clone(), res.stl_abs);
            if res.exported {
                exported_count += 1;
                println!(
                    "  exported obstacle STL {} (chord={}, {:.1}s)",
                    def.stl_name, def.chord, res.elapsed_sec
                );
            } else {
                cached_count += 1;
            }
        }
        export_sec = export_t0.elapsed().as_secs_f64();
        println!(
            "Obstacle STLs ready: {cached_count} cached, {exported_count} exported ({export_sec:.2}s, jobs={})",
            opts.jobs
        );

        let bvh_t0 = std::time::Instant::now();
        let mut collector = create_mesh_collector(1_250_000);
        for obs in &spec.obstacles {
            let stl_name = obs
                .stl_name
                .clone()
                .unwrap_or_else(|| default_stl_name(&obs.path));
            let stl_path = stl_paths
                .get(&stl_name)
                .with_context(|| format!("Missing exported STL '{stl_name}'"))?;
            let buf = fs::read(stl_path)
                .with_context(|| format!("Failed to read STL {}", stl_path.display()))?;
            let mat = obstacle_matrix(obs, spec.z_offset_mm);
            append_stl_with_matrix(&mut collector, &buf, &mat, &obs.source)?;
        }

        let mut conn_buf_cache: BTreeMap<String, Vec<u8>> = BTreeMap::new();
        for c in &spec.connectors {
            let buf = if let Some(b) = conn_buf_cache.get(&c.model) {
                b.as_slice()
            } else {
                let stl_name = if let Some(stem) = c.model.strip_suffix(".sc") {
                    format!("{stem}.stl")
                } else if let Some(stem) = c.model.strip_suffix(".SC") {
                    format!("{stem}.stl")
                } else {
                    c.model.clone()
                };
                let stl_path = stl_paths
                    .get(&stl_name)
                    .with_context(|| format!("Missing connector STL '{stl_name}'"))?;
                let loaded = fs::read(stl_path)
                    .with_context(|| format!("Failed to read STL {}", stl_path.display()))?;
                conn_buf_cache.insert(c.model.clone(), loaded);
                conn_buf_cache.get(&c.model).unwrap().as_slice()
            };
            let mat = frame_to_matrix(c.pos.unwrap(), c.exit_dir.unwrap(), c.pin_row_dir.unwrap());
            append_stl_with_matrix(&mut collector, buf, &mat, &format!("conn:{}", c.name))?;
        }

        let built = build_bvh_from_collector(collector);
        bvh_build_sec = bvh_t0.elapsed().as_secs_f64();
        println!(
            "Built flat typed-array BVH: {} triangles ({bvh_build_sec:.2}s)",
            built.tri_count
        );
        Some(built)
    } else {
        None
    };

    let mut routes_with_skips = resolved_routes;
    for (idx, r) in routes_with_skips.iter_mut().enumerate() {
        let mut skip = r.skip_sources.clone();
        let mut add_skip = |s: String| {
            if !skip.contains(&s) {
                skip.push(s);
            }
        };
        if let Some(m) = &spec.routes[idx].start.mate
            && let Some(cn) = &m.connector
        {
            add_skip(format!("conn:{cn}"));
        }
        if let Some(m) = &spec.routes[idx].end.mate
            && let Some(cn) = &m.connector
        {
            add_skip(format!("conn:{cn}"));
        }
        for c in &spec.connectors {
            let cp = c.pos.unwrap();
            if dist(cp, r.start.pos) <= 8.0 || dist(cp, r.end.pos) <= 8.0 {
                add_skip(format!("conn:{}", c.name));
            }
        }
        r.skip_sources = skip;
    }

    let solve_t0 = std::time::Instant::now();
    let group_results: Vec<(String, Vec<ConnectorPlacement>, Vec<SolvedRoute>, f64)> =
        active_groups
            .par_iter()
            .map(|group| {
                let g_conns: Vec<ConnectorPlacement> = spec
                    .connectors
                    .iter()
                    .filter(|c| &c.group == group)
                    .cloned()
                    .collect();
                let g_routes: Vec<RouteSpec> = routes_with_skips
                    .iter()
                    .filter(|r| &r.group == group)
                    .cloned()
                    .collect();
                let gt0 = std::time::Instant::now();
                let solved = solve_harness_group(&g_routes, bvh.as_ref(), iterations);
                let g_sec = gt0.elapsed().as_secs_f64();
                (group.clone(), g_conns, solved, g_sec)
            })
            .collect();
    let solve_sec = solve_t0.elapsed().as_secs_f64();

    let mut all_solved: Vec<SolvedRoute> = Vec::new();
    let mut pending_compiles: Vec<PendingCompile> = Vec::new();
    let conn_dir = spec.connectors_dir_rel().trim_end_matches('/');
    let wire_mat = spec.effective_wire_material();

    for (group, g_conns, solved, g_sec) in &group_results {
        println!(
            "Solved group '{group}': {} connectors, {} routes ({g_sec:.2}s)",
            g_conns.len(),
            solved.len()
        );
        let script = build_group_script(
            group,
            &spec.harness_part_number(group),
            &wire_mat,
            conn_dir,
            &base_dir,
            &out_dir,
            g_conns,
            solved,
        );
        let json_bytes = format!("{}\n", serde_json::to_string_pretty(&script)?).into_bytes();
        let mut extra_inputs: Vec<PathBuf> = g_conns
            .iter()
            .map(|c| {
                let rel = if conn_dir == "." || conn_dir.is_empty() {
                    c.model.clone()
                } else {
                    format!("{conn_dir}/{}", c.model)
                };
                base_dir.join(rel)
            })
            .collect();
        extra_inputs.sort();
        extra_inputs.dedup();
        pending_compiles.push(PendingCompile {
            label: format!("wire_harness_{group}.sc"),
            hash_file: format!("compile_{group}.sha256"),
            out_json: out_dir.join(format!("wire_harness_{group}.json")),
            out_sc: out_dir.join(format!("wire_harness_{group}.sc")),
            json_bytes,
            extra_inputs,
        });
        all_solved.extend(solved.iter().cloned());
    }

    let active_tie_specs: Vec<_> = spec
        .zip_ties
        .iter()
        .filter(|t| active_groups.contains(&t.group))
        .cloned()
        .collect();
    let mut solved_ties = solve_zip_ties(&active_tie_specs, &all_solved);
    let zip_tie_issues = audit_zip_ties(&mut solved_ties, &all_solved, bvh.as_ref());

    let needs_zip_tie_asset = !active_tie_specs.is_empty() && !opts.json_only && !opts.dry_run;
    let zip_tie_sc_abs: Option<PathBuf> = if needs_zip_tie_asset {
        Some(ensure_zip_tie_sc(
            spec.zip_tie_model.as_deref(),
            &base_dir,
            &cache_dir,
            &opts.solidcraft_cli,
            cli_version.as_deref().unwrap_or(""),
            opts.force_compile,
        )?)
    } else {
        spec.zip_tie_model.as_deref().map(|rel| base_dir.join(rel))
    };

    for group in &active_groups {
        let g_ties: Vec<_> = solved_ties
            .iter()
            .filter(|t| &t.spec.group == group)
            .cloned()
            .collect();
        if g_ties.is_empty() {
            continue;
        }
        let zt_abs = zip_tie_sc_abs
            .as_deref()
            .unwrap_or_else(|| Path::new("zip_tie.sc"));
        let zt_rel = if zip_tie_sc_abs.is_some() {
            rel_posix_path(&out_dir, zt_abs)
        } else {
            "zip_tie.sc".to_string()
        };
        let script =
            build_zip_tie_group_script(group, &spec.zip_tie_part_number(group), &zt_rel, &g_ties);
        let json_bytes = format!("{}\n", serde_json::to_string_pretty(&script)?).into_bytes();
        let extra = zip_tie_sc_abs.iter().cloned().collect();
        pending_compiles.push(PendingCompile {
            label: format!("zip_ties_{group}.sc"),
            hash_file: format!("compile_zipties_{group}.sha256"),
            out_json: out_dir.join(format!("zip_ties_{group}.json")),
            out_sc: out_dir.join(format!("zip_ties_{group}.sc")),
            json_bytes,
            extra_inputs: extra,
        });
    }

    println!("\n=== Harness Telemetry ===");
    println!(
        "Group | Route                  | Kind   | N | Pts | Len(mm) | MinR(mm) | Edge(°/mm) | MinClr(mm)"
    );
    println!(
        "------+------------------------+--------+---+-----+---------+----------+------------+-----------"
    );
    for r in &all_solved {
        let m = &r.metrics;
        let pts = r.strands.first().map_or(0, |s| s.points.len());
        let mb = round_pt(m.min_bend_at);
        let mc = round_pt(m.min_clr_at);
        println!(
            "{:<5} | {:<22} | {:<6} | {:>1} | {:>3} | {:>7.1} | {:>8.1} | {:>10.2} | {:>9.2}  bend@#{}/{} ({},{},{}) clr@({},{},{})",
            r.spec.group,
            r.spec.name,
            r.spec.kind.as_str(),
            r.strands.len(),
            pts,
            m.length_mm,
            m.min_bend_radius_mm,
            m.max_edgewise_deg_per_mm,
            m.min_bvh_clearance_mm,
            m.min_bend_idx,
            r.nodes.len().saturating_sub(1),
            mb[0],
            mb[1],
            mb[2],
            mc[0],
            mc[1],
            mc[2],
        );
    }

    if !solved_ties.is_empty() {
        println!("\n=== Zip Ties ===");
        println!(
            "Group | Name                 | Size          | BackW | FrontW |  Off  | LoopH |   R  | Head  | Perim | MinClr(mm)"
        );
        println!(
            "------+----------------------+---------------+-------+--------+-------+-------+------+-------+-------+-----------"
        );
        for zt in &solved_ties {
            let p = &zt.params;
            let clr_str = if zt.min_clr_mm.is_finite() {
                format!("{:.2} ({})", zt.min_clr_mm, zt.min_clr_source)
            } else {
                "n/a".to_string()
            };
            println!(
                "{:<5} | {:<20} | {:<13} | {:>5.2} | {:>6.2} | {:>5.2} | {:>5.2} | {:>4.2} | {:<5} | {:>5.1} | {clr_str}",
                zt.spec.group,
                zt.spec.name,
                zt.spec.size.as_str(),
                p.back_w,
                p.front_w,
                p.front_offset,
                p.loop_h,
                p.corner_r,
                zt.spec.head_side.as_str(),
                p.perimeter_mm,
            );
        }
    }

    let audit_t0 = std::time::Instant::now();
    let audit = audit_harness_routing(&all_solved, bvh.as_ref());
    let audit_sec = audit_t0.elapsed().as_secs_f64();

    println!("\n=== Inter-Route Clearance, Interleaving & Obstacle Audit ===");
    println!(
        "Worst inter-route gap: {:.2} mm ({})",
        audit.min_inter_route_gap_mm, audit.worst_pair
    );
    println!(
        "Obstacle hits: {} | Collisions: {} | Intra-ribbon collisions: {} | Ribbon cohesion violations: {} | Ribbon interleavings: {} | Port crossovers: {} | Orthogonality violations: {} | Sweep curvature violations: {} | Zip-tie issues: {} | Clean overpasses: {}",
        audit.obstacle_hits.len(),
        audit.collisions.len(),
        audit.intra_ribbon_collisions.len(),
        audit.ribbon_cohesion_violations.len(),
        audit.interleavings.len(),
        audit.port_crossovers.len(),
        audit.orthogonality_violations.len(),
        audit.sweep_curvature_violations.len(),
        zip_tie_issues.len(),
        audit.overpasses.len()
    );

    let hit_bodies = if !audit.obstacle_hits.is_empty() && cli_version.is_some() {
        resolve_hit_body_names(
            &base_dir,
            &opts.solidcraft_cli,
            &cache_dir,
            cli_version.as_deref().unwrap_or(""),
            &spec,
            &audit.obstacle_hits,
        )
    } else {
        vec![Vec::new(); audit.obstacle_hits.len()]
    };

    for zi in &zip_tie_issues {
        let loc = zi.at.map_or_else(String::new, |a| {
            format!(" @ ({}, {}, {})", a[0], a[1], a[2])
        });
        println!("  [{}] {}: {}{loc}", zi.kind, zi.tie, zi.detail);
    }
    for rc in &audit.ribbon_cohesion_violations {
        println!(
            "  [{}] {}: {} @ ({}, {}, {})",
            rc.kind, rc.route, rc.detail, rc.at[0], rc.at[1], rc.at[2]
        );
    }
    for ov in &audit.orthogonality_violations {
        println!(
            "  [EXIT_NON_ORTHO] {}:{} ({}) angle={:.2} deg @ ({}, {}, {})",
            ov.route, ov.strand, ov.end_kind, ov.angle_deg, ov.at[0], ov.at[1], ov.at[2]
        );
    }
    for sc in &audit.sweep_curvature_violations {
        println!(
            "  [SWEEP_CURVATURE] {}:{} minR={:.2} mm < {:.2} mm @ ({}, {}, {})",
            sc.route,
            sc.strand,
            sc.min_radius_mm,
            sc.required_radius_mm,
            sc.at[0],
            sc.at[1],
            sc.at[2]
        );
    }
    for (i, oh) in audit.obstacle_hits.iter().enumerate() {
        let body_tag = if hit_bodies[i].is_empty() {
            String::new()
        } else {
            format!(" ({})", hit_bodies[i].join(", "))
        };
        let depth = if oh.kind == "BODY_PENETRATION" {
            format!(" depth={:.2} mm", oh.depth_mm)
        } else {
            String::new()
        };
        println!(
            "  [{}] {}:{} hits {}{body_tag}{depth} @ ({}, {}, {})",
            oh.kind, oh.route, oh.strand, oh.source, oh.at[0], oh.at[1], oh.at[2]
        );
    }
    for c in &audit.collisions {
        println!(
            "  [STRAND_COLLISION] {}:{} x {}:{} gap={:.2} mm @ ({}, {}, {})",
            c.route_a, c.strand_a, c.route_b, c.strand_b, c.gap_mm, c.at[0], c.at[1], c.at[2]
        );
    }
    for c in &audit.intra_ribbon_collisions {
        println!(
            "  [INTRA_RIBBON_COLLISION] {}:{} x {} gap={:.2} mm @ ({}, {}, {})",
            c.route_a, c.strand_a, c.strand_b, c.gap_mm, c.at[0], c.at[1], c.at[2]
        );
    }
    for il in &audit.interleavings {
        println!(
            "  [RIBBON_INTERLEAVE] {}:{} pierces {} @ ({}, {}, {})",
            il.piercing_route, il.strand, il.pierced_ribbon, il.at[0], il.at[1], il.at[2]
        );
    }
    for pc in &audit.port_crossovers {
        println!(
            "  [PORT_CROSSOVER] {} x {} ({}) dZ={:.2} mm @ A({}, {}, {}) B({}, {}, {})",
            pc.route_a,
            pc.route_b,
            pc.end_kind,
            pc.vertical_gap_mm,
            pc.at_a[0],
            pc.at_a[1],
            pc.at_a[2],
            pc.at_b[0],
            pc.at_b[1],
            pc.at_b[2]
        );
    }
    for ov in &audit.overpasses {
        println!(
            "  [CLEAN_OVERPASS] {} over {} minGap={:.2} mm @ ({}, {}, {})",
            ov.route_a, ov.route_b, ov.min_gap_mm, ov.at[0], ov.at[1], ov.at[2]
        );
    }

    if let Some(solved_path) = &opts.emit_solved {
        let solved_out = build_solved_output(
            &active_groups,
            &all_solved,
            &solved_ties,
            &audit,
            &hit_bodies,
            &zip_tie_issues,
        );
        if let Some(parent) = solved_path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }
        let bytes = format!("{}\n", serde_json::to_string_pretty(&solved_out)?).into_bytes();
        write_file_atomic(solved_path, &bytes)?;
        println!("  wrote {}", solved_path.display());
    }

    let has_errors = !audit.obstacle_hits.is_empty()
        || !audit.collisions.is_empty()
        || !audit.intra_ribbon_collisions.is_empty()
        || !audit.ribbon_cohesion_violations.is_empty()
        || !audit.interleavings.is_empty()
        || !audit.port_crossovers.is_empty()
        || !audit.orthogonality_violations.is_empty()
        || !audit.sweep_curvature_violations.is_empty()
        || !zip_tie_issues.is_empty();
    if has_errors && !opts.no_strict {
        bail!("Harness audit failed (pass --no-strict to bypass).");
    }

    if !opts.dry_run {
        fs::create_dir_all(&out_dir)?;
        for item in &pending_compiles {
            write_file_atomic(&item.out_json, &item.json_bytes)?;
            println!("  wrote {}", item.out_json.display());
        }
    }

    let mut compile_sec = 0.0f64;
    if !opts.json_only && !opts.dry_run {
        fs::create_dir_all(&cache_dir)?;
        let compile_t0 = std::time::Instant::now();
        let cli_ver = cli_version.as_deref().unwrap_or("");
        run_pool(&pending_compiles, opts.jobs, |item| {
            compile_group_sc(
                &item.label,
                &item.hash_file,
                &item.out_json,
                &item.out_sc,
                &item.json_bytes,
                &item.extra_inputs,
                &base_dir,
                &cache_dir,
                &opts.solidcraft_cli,
                cli_ver,
                opts.force_compile,
            )
        })?;
        compile_sec = compile_t0.elapsed().as_secs_f64();
    }

    let total_sec = total_t0.elapsed().as_secs_f64();
    println!(
        "\nTimings: stl_export={export_sec:.2}s, bvh_build={bvh_build_sec:.2}s, solve={solve_sec:.2}s, audit={audit_sec:.2}s, compile={compile_sec:.2}s, total={total_sec:.2}s"
    );
    Ok(())
}
