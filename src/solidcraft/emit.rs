use std::collections::BTreeMap;
use std::fs;
use std::path::{Component, Path, PathBuf};

use anyhow::{Context, Result};
use serde_json::{Value, json};
use sha2::Digest as _;

use super::cli_exec::{
    compute_obstacle_hash, exec_cmd, make_temp_sibling, normalize_path, sha256_hex,
    write_file_atomic,
};
use super::{FLAT_FACES_MODE, ObstacleExportDef};
use crate::audit::HarnessAuditReport;
use crate::cosserat::SolvedRoute;
use crate::math3d::{Mat4, frame_to_matrix, round_pt};
use crate::spec::{
    AuditReportOut, ConnectorPlacement, ObstacleHitOut, OrthogonalityViolationOut,
    PortCrossoverOut, RibbonCohesionViolationOut, RibbonInterleavingOut, RouteMetricsOut,
    SolvedHarnessOutput, SolvedRouteOut, SolvedStrandOut, SolvedZipTieOut, StrandCollisionOut,
    SweepCurvatureViolationOut, VerticalOverpassOut, WireMaterialSpec, ZipTieIssueOut,
};
use crate::zip_ties::{SolvedZipTie, ZipTieAuditIssue};

const EMBEDDED_ZIP_TIE_JSON: &str = include_str!("../../assets/zip_tie.json");

pub struct StlExportResult {
    pub stl_abs: PathBuf,
    pub exported: bool,
    pub elapsed_sec: f64,
}

pub fn translate_z_matrix(z_offset_mm: f64) -> Mat4 {
    [
        1.0,
        0.0,
        0.0,
        0.0, //
        0.0,
        1.0,
        0.0,
        0.0, //
        0.0,
        0.0,
        1.0,
        z_offset_mm, //
        0.0,
        0.0,
        0.0,
        1.0, //
    ]
}

fn sanitize_id(raw: &str) -> String {
    raw.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

pub fn rel_posix_path(from_dir: &Path, to_file: &Path) -> String {
    let from = normalize_path(from_dir);
    let to = normalize_path(to_file);
    let f_comps: Vec<Component<'_>> = from.components().collect();
    let t_comps: Vec<Component<'_>> = to.components().collect();
    let mut common = 0usize;
    while common < f_comps.len() && common < t_comps.len() && f_comps[common] == t_comps[common] {
        common += 1;
    }
    let mut parts: Vec<String> = Vec::new();
    for _ in common..f_comps.len() {
        parts.push("..".to_string());
    }
    for c in &t_comps[common..] {
        parts.push(c.as_os_str().to_string_lossy().into_owned());
    }
    if parts.is_empty() {
        ".".to_string()
    } else {
        parts.join("/")
    }
}

pub fn ensure_obstacle_stl(
    def: &ObstacleExportDef,
    base_dir: &Path,
    cache_dir: &Path,
    cli_bin: &str,
    cli_version: &str,
    force: bool,
) -> Result<StlExportResult> {
    let src_abs = base_dir.join(&def.sc_rel_path);
    if def.is_stl_direct {
        return Ok(StlExportResult {
            stl_abs: src_abs,
            exported: false,
            elapsed_sec: 0.0,
        });
    }

    let stl_abs = cache_dir.join(&def.stl_name);
    let hash_abs = cache_dir.join(format!("{}.sha256", def.stl_name));
    fs::create_dir_all(cache_dir)?;

    let sc_bytes = fs::read(&src_abs)
        .with_context(|| format!("Failed to read obstacle .sc file: {}", src_abs.display()))?;
    let hash = compute_obstacle_hash(cli_version, def.chord, &sc_bytes);
    let cached_hash = fs::read_to_string(&hash_abs)
        .map(|s| s.trim().to_string())
        .unwrap_or_default();
    if !force && stl_abs.exists() && cached_hash == hash {
        return Ok(StlExportResult {
            stl_abs,
            exported: false,
            elapsed_sec: 0.0,
        });
    }

    let tmp_stl = make_temp_sibling(&stl_abs, ".stl")?;
    let t0 = std::time::Instant::now();
    let args = vec![
        "run".to_string(),
        "--in".to_string(),
        src_abs.to_string_lossy().into_owned(),
        "--out".to_string(),
        tmp_stl.to_string_lossy().into_owned(),
        "--chord".to_string(),
        format!("{}", def.chord),
        "--flat-faces".to_string(),
        FLAT_FACES_MODE.to_string(),
        "--quiet".to_string(),
    ];
    let res = exec_cmd(cli_bin, &args, base_dir, None);
    match res {
        Ok((_, stderr)) => {
            if !stderr.trim().is_empty() {
                eprint!("{stderr}");
            }
            fs::rename(&tmp_stl, &stl_abs)?;
            write_file_atomic(&hash_abs, format!("{hash}\n").as_bytes())?;
        }
        Err(err) => {
            let _ = fs::remove_file(&tmp_stl);
            return Err(err).with_context(|| {
                format!(
                    "Failed to export obstacle STL {} from {}",
                    def.stl_name, def.sc_rel_path
                )
            });
        }
    }

    Ok(StlExportResult {
        stl_abs,
        exported: true,
        elapsed_sec: t0.elapsed().as_secs_f64(),
    })
}

pub fn ensure_zip_tie_sc(
    zip_tie_model: Option<&str>,
    base_dir: &Path,
    cache_dir: &Path,
    cli_bin: &str,
    cli_version: &str,
    force_compile: bool,
) -> Result<PathBuf> {
    if let Some(rel) = zip_tie_model {
        return Ok(base_dir.join(rel));
    }
    fs::create_dir_all(cache_dir)?;
    let json_abs = cache_dir.join("zip_tie.json");
    let sc_abs = cache_dir.join("zip_tie.sc");
    let hash_abs = cache_dir.join("compile_zip_tie_asset.sha256");
    let json_bytes = EMBEDDED_ZIP_TIE_JSON.as_bytes();
    let hash = sha256_hex(|h| {
        h.update(format!("{cli_version}\0embedded_zip_tie\0").as_bytes());
        h.update(json_bytes);
    });
    let cached = fs::read_to_string(&hash_abs)
        .map(|s| s.trim().to_string())
        .unwrap_or_default();
    if !force_compile && sc_abs.exists() && cached == hash {
        return Ok(sc_abs);
    }
    write_file_atomic(&json_abs, json_bytes)?;
    let tmp_sc = make_temp_sibling(&sc_abs, ".sc")?;
    let args = vec![
        "run".to_string(),
        "--script-relative".to_string(),
        json_abs.to_string_lossy().into_owned(),
        "--save".to_string(),
        tmp_sc.to_string_lossy().into_owned(),
        "--quiet".to_string(),
    ];
    match exec_cmd(cli_bin, &args, cache_dir, None) {
        Ok((_, stderr)) => {
            if !stderr.trim().is_empty() {
                eprint!("{stderr}");
            }
            fs::rename(&tmp_sc, &sc_abs)?;
            write_file_atomic(&hash_abs, format!("{hash}\n").as_bytes())?;
        }
        Err(err) => {
            let _ = fs::remove_file(&tmp_sc);
            return Err(err).context("Failed to compile embedded zip_tie.json");
        }
    }
    Ok(sc_abs)
}

#[allow(clippy::too_many_arguments)]
pub fn build_group_script(
    group: &str,
    part_number: &str,
    wire_material: &WireMaterialSpec,
    connectors_dir_rel: &str,
    base_dir: &Path,
    out_dir: &Path,
    connectors: &[ConnectorPlacement],
    solved_routes: &[SolvedRoute],
) -> Value {
    let mut cmds: Vec<Value> = Vec::new();
    let mut model_info: BTreeMap<String, (String, usize)> = BTreeMap::new();

    for c in connectors {
        let model_rel = if connectors_dir_rel == "." || connectors_dir_rel.is_empty() {
            c.model.clone()
        } else {
            format!("{connectors_dir_rel}/{}", c.model)
        };
        let model_abs = base_dir.join(&model_rel);
        let model_path = rel_posix_path(out_dir, &model_abs);

        let (comp_name, occ_idx, reuse) = if let Some(entry) = model_info.get_mut(&c.model) {
            entry.1 += 1;
            (entry.0.clone(), entry.1, true)
        } else {
            let cn = c
                .model
                .strip_suffix(".sc")
                .or_else(|| c.model.strip_suffix(".SC"))
                .unwrap_or(&c.model)
                .to_string();
            model_info.insert(c.model.clone(), (cn.clone(), 1));
            (cn, 1, false)
        };
        let mat = frame_to_matrix(c.pos.unwrap(), c.exit_dir.unwrap(), c.pin_row_dir.unwrap());
        let mut params = json!({
            "name": comp_name,
            "path": model_path,
            "matrix": mat,
        });
        if reuse {
            params["reuse"] = json!(true);
        }
        cmds.push(json!({
            "command": "component.insert_design",
            "params": params,
        }));
        cmds.push(json!({
            "command": "occurrence.bom_type",
            "params": {
                "occurrence": format!("{comp_name}:{occ_idx}"),
                "bom_type": "reference",
            }
        }));
    }

    cmds.push(json!({
        "command": "material.create",
        "params": {
            "name": wire_material.name,
            "density_g_cm3": wire_material.density_g_cm3,
            "color": wire_material.color,
        }
    }));

    let mut all_wire_bodies: Vec<String> = Vec::new();
    let mut color_order: Vec<String> = Vec::new();
    let mut color_groups: BTreeMap<String, Vec<String>> = BTreeMap::new();

    for route in solved_routes {
        for strand in &route.strands {
            let suffix = if route.strands.len() > 1 {
                format!("_{}", sanitize_id(&strand.label))
            } else {
                String::new()
            };
            let id = sanitize_id(&format!("{}{suffix}", route.spec.name));
            let sk_name = format!("Sk_{id}");
            let body_name = format!("Wire_{id}");
            let pipe_name = format!("Pipe_{id}");
            let pts: Vec<_> = strand.points.iter().map(|&p| round_pt(p)).collect();

            cmds.push(json!({ "command": "sketch.create3d", "params": { "name": sk_name } }));
            cmds.push(json!({
                "command": "sketch.spline3d",
                "params": { "points": pts, "closed": false },
            }));
            cmds.push(json!({ "command": "sketch.finish", "params": {} }));
            cmds.push(json!({
                "command": "solid.pipe",
                "params": {
                    "name": pipe_name,
                    "path_sketch": sk_name,
                    "path": ["w1"],
                    "diameter": format!("{} mm", strand.diameter),
                    "operation": "new",
                    "body_name": body_name,
                }
            }));
            all_wire_bodies.push(body_name.clone());
            if !color_groups.contains_key(&strand.color) {
                color_order.push(strand.color.clone());
            }
            color_groups
                .entry(strand.color.clone())
                .or_default()
                .push(body_name);
        }
    }

    if !all_wire_bodies.is_empty() {
        cmds.push(json!({
            "command": "material.assign",
            "params": { "bodies": all_wire_bodies, "material": wire_material.name },
        }));
        for color in color_order {
            let bodies = &color_groups[&color];
            cmds.push(json!({
                "command": "appearance.assign",
                "params": { "bodies": bodies, "color": color },
            }));
        }
        cmds.push(json!({
            "command": "body.mass",
            "params": { "bodies": all_wire_bodies, "include": false },
        }));
        cmds.push(json!({
            "command": "browser.group",
            "params": {
                "folder": "bodies",
                "name": format!("Strands_{group}"),
                "items": all_wire_bodies,
            }
        }));
    }

    cmds.push(json!({
        "command": "document.metadata.set",
        "params": {
            "values": {
                "part_number": part_number,
                "description": format!("Cosserat Natural Wire & Ribbon Harness ({group}, Visual Reference)"),
            }
        }
    }));

    json!({ "commands": cmds })
}

#[allow(clippy::too_many_arguments)]
pub fn compile_group_sc(
    label: &str,
    hash_file: &str,
    out_json: &Path,
    out_sc: &Path,
    json_bytes: &[u8],
    extra_inputs: &[PathBuf],
    cwd: &Path,
    cache_dir: &Path,
    cli_bin: &str,
    cli_version: &str,
    force_compile: bool,
) -> Result<()> {
    let hash_abs = cache_dir.join(hash_file);
    let mut input_bytes = Vec::with_capacity(extra_inputs.len());
    for abs in extra_inputs {
        let bytes = fs::read(abs)
            .with_context(|| format!("Failed to read compile input {}", abs.display()))?;
        input_bytes.push((rel_posix_path(cwd, abs), bytes));
    }
    let hash = sha256_hex(|h| {
        h.update(format!("{cli_version}\0json\0").as_bytes());
        h.update(json_bytes);
        for (rel, bytes) in &input_bytes {
            h.update(format!("\0{rel}\0").as_bytes());
            h.update(bytes);
        }
    });
    let cached_hash = fs::read_to_string(&hash_abs)
        .map(|s| s.trim().to_string())
        .unwrap_or_default();
    if !force_compile && out_sc.exists() && cached_hash == hash {
        println!("  up-to-date {label} (cached)");
        return Ok(());
    }

    let tmp_sc = make_temp_sibling(out_sc, ".sc")?;
    let t0 = std::time::Instant::now();
    let args = vec![
        "run".to_string(),
        "--script-relative".to_string(),
        out_json.to_string_lossy().into_owned(),
        "--save".to_string(),
        tmp_sc.to_string_lossy().into_owned(),
        "--quiet".to_string(),
    ];
    match exec_cmd(cli_bin, &args, cwd, None) {
        Ok((_, stderr)) => {
            if !stderr.trim().is_empty() {
                eprint!("{stderr}");
            }
            fs::rename(&tmp_sc, out_sc)?;
            write_file_atomic(&hash_abs, format!("{hash}\n").as_bytes())?;
        }
        Err(err) => {
            let _ = fs::remove_file(&tmp_sc);
            return Err(err).with_context(|| format!("Failed to compile {label}"));
        }
    }
    println!("  compiled {label} ({:.1}s)", t0.elapsed().as_secs_f64());
    Ok(())
}

pub fn build_solved_output(
    groups: &[String],
    routes: &[SolvedRoute],
    ties: &[SolvedZipTie],
    audit: &HarnessAuditReport,
    hit_bodies: &[Vec<String>],
    zip_tie_issues: &[ZipTieAuditIssue],
) -> SolvedHarnessOutput {
    SolvedHarnessOutput {
        groups: groups.to_vec(),
        routes: routes
            .iter()
            .map(|r| SolvedRouteOut {
                name: r.spec.name.clone(),
                group: r.spec.group.clone(),
                kind: r.spec.kind,
                strands: r
                    .strands
                    .iter()
                    .map(|s| SolvedStrandOut {
                        label: s.label.clone(),
                        color: s.color.clone(),
                        diameter: s.diameter,
                        points: s.points.iter().map(|&p| round_pt(p)).collect(),
                        start_face: round_pt(s.start_face),
                        end_face: round_pt(s.end_face),
                        start_seat_mm: s.start_seat_mm,
                        end_seat_mm: s.end_seat_mm,
                    })
                    .collect(),
                metrics: RouteMetricsOut {
                    length_mm: r.metrics.length_mm,
                    min_bend_radius_mm: r.metrics.min_bend_radius_mm,
                    min_bend_at: round_pt(r.metrics.min_bend_at),
                    min_bend_idx: r.metrics.min_bend_idx,
                    max_edgewise_deg_per_mm: r.metrics.max_edgewise_deg_per_mm,
                    max_edge_at: round_pt(r.metrics.max_edge_at),
                    min_bvh_clearance_mm: r.metrics.min_bvh_clearance_mm,
                    min_clr_at: round_pt(r.metrics.min_clr_at),
                },
            })
            .collect(),
        zip_ties: ties
            .iter()
            .map(|zt| SolvedZipTieOut {
                name: zt.spec.name.clone(),
                group: zt.spec.group.clone(),
                size: zt.spec.size,
                part_number: zt.preset.part_number.to_string(),
                back_w_mm: zt.params.back_w,
                front_w_mm: zt.params.front_w,
                front_offset_mm: zt.params.front_offset,
                loop_h_mm: zt.params.loop_h,
                corner_r_mm: zt.params.corner_r,
                head_side: zt.spec.head_side,
                head_shift_mm: zt.params.head_shift,
                tail_len_mm: zt.params.tail_len,
                perimeter_mm: zt.params.perimeter_mm,
                matrix: zt.matrix,
                min_clr_mm: zt.min_clr_mm.is_finite().then_some(zt.min_clr_mm),
                min_clr_source: zt.min_clr_source.clone(),
            })
            .collect(),
        audit: AuditReportOut {
            min_inter_route_gap_mm: audit.min_inter_route_gap_mm,
            worst_pair: audit.worst_pair.clone(),
            collisions: audit
                .collisions
                .iter()
                .map(|c| StrandCollisionOut {
                    route_a: c.route_a.clone(),
                    strand_a: c.strand_a.clone(),
                    route_b: c.route_b.clone(),
                    strand_b: c.strand_b.clone(),
                    gap_mm: c.gap_mm,
                    at: c.at,
                })
                .collect(),
            intra_ribbon_collisions: audit
                .intra_ribbon_collisions
                .iter()
                .map(|c| StrandCollisionOut {
                    route_a: c.route_a.clone(),
                    strand_a: c.strand_a.clone(),
                    route_b: c.route_b.clone(),
                    strand_b: c.strand_b.clone(),
                    gap_mm: c.gap_mm,
                    at: c.at,
                })
                .collect(),
            interleavings: audit
                .interleavings
                .iter()
                .map(|il| RibbonInterleavingOut {
                    piercing_route: il.piercing_route.clone(),
                    strand: il.strand.clone(),
                    pierced_ribbon: il.pierced_ribbon.clone(),
                    at: il.at,
                })
                .collect(),
            port_crossovers: audit
                .port_crossovers
                .iter()
                .map(|pc| PortCrossoverOut {
                    route_a: pc.route_a.clone(),
                    route_b: pc.route_b.clone(),
                    end_kind: pc.end_kind.to_string(),
                    at_a: pc.at_a,
                    at_b: pc.at_b,
                    vertical_gap_mm: pc.vertical_gap_mm,
                })
                .collect(),
            overpasses: audit
                .overpasses
                .iter()
                .map(|ov| VerticalOverpassOut {
                    route_a: ov.route_a.clone(),
                    route_b: ov.route_b.clone(),
                    min_gap_mm: ov.min_gap_mm,
                    at: ov.at,
                })
                .collect(),
            obstacle_hits: audit
                .obstacle_hits
                .iter()
                .enumerate()
                .map(|(i, oh)| ObstacleHitOut {
                    kind: oh.kind.to_string(),
                    route: oh.route.clone(),
                    strand: oh.strand.clone(),
                    source: oh.source.clone(),
                    depth_mm: oh.depth_mm,
                    at: oh.at,
                    bodies: hit_bodies.get(i).cloned().unwrap_or_default(),
                })
                .collect(),
            orthogonality_violations: audit
                .orthogonality_violations
                .iter()
                .map(|ov| OrthogonalityViolationOut {
                    route: ov.route.clone(),
                    strand: ov.strand.clone(),
                    end_kind: ov.end_kind.to_string(),
                    angle_deg: ov.angle_deg,
                    at: ov.at,
                })
                .collect(),
            sweep_curvature_violations: audit
                .sweep_curvature_violations
                .iter()
                .map(|sc| SweepCurvatureViolationOut {
                    route: sc.route.clone(),
                    strand: sc.strand.clone(),
                    min_radius_mm: sc.min_radius_mm,
                    required_radius_mm: sc.required_radius_mm,
                    at: sc.at,
                })
                .collect(),
            ribbon_cohesion_violations: audit
                .ribbon_cohesion_violations
                .iter()
                .map(|rc| RibbonCohesionViolationOut {
                    kind: rc.kind.to_string(),
                    route: rc.route.clone(),
                    detail: rc.detail.clone(),
                    at: rc.at,
                })
                .collect(),
            zip_tie_issues: zip_tie_issues
                .iter()
                .map(|zi| ZipTieIssueOut {
                    kind: zi.kind.to_string(),
                    tie: zi.tie.clone(),
                    detail: zi.detail.clone(),
                    depth_mm: zi.depth_mm,
                    source: zi.source.clone(),
                    at: zi.at,
                })
                .collect(),
        },
    }
}
