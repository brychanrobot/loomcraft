use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::Read;
use std::path::Path;

use anyhow::{Context, Result, bail};
use serde::{Deserialize, Serialize};
use serde_json::json;
use sha2::Digest as _;
use zip::ZipArchive;

use super::cli_exec::{exec_cmd, sanitize_filename_segment, sha256_hex, write_file_atomic};
use crate::audit::ObstacleHit;
use crate::cosserat::{CPoint, RouteSpec};
use crate::math3d::{IDENTITY_MAT4, Mat4, Vec3, frame_to_matrix, normalize_default};
use crate::spec::{HarnessSpec, MateRef};

#[derive(Debug, Clone)]
pub struct LocalOrigin {
    pub point: Vec3,
    pub x: Vec3,
    pub z: Vec3,
}

#[derive(Debug, Clone)]
struct ResolvedFrame {
    pos: Vec3,
    exit_dir: Vec3,
    pin_row_dir: Vec3,
}

fn matrix3x4_to_mat4(m: &[Vec<f64>]) -> Mat4 {
    [
        m[0][0], m[0][1], m[0][2], m[0][3], //
        m[1][0], m[1][1], m[1][2], m[1][3], //
        m[2][0], m[2][1], m[2][2], m[2][3], //
        0.0, 0.0, 0.0, 1.0, //
    ]
}

fn col_major_4x4_to_mat4(t: &[Vec<f64>]) -> Mat4 {
    [
        t[0][0], t[1][0], t[2][0], t[3][0], //
        t[0][1], t[1][1], t[2][1], t[3][1], //
        t[0][2], t[1][2], t[2][2], t[3][2], //
        t[0][3], t[1][3], t[2][3], t[3][3], //
    ]
}

fn mul_mat4(a: &Mat4, b: &Mat4) -> Mat4 {
    let mut out = [0.0f64; 16];
    for r in 0..4 {
        for c in 0..4 {
            out[r * 4 + c] = a[r * 4] * b[c]
                + a[r * 4 + 1] * b[4 + c]
                + a[r * 4 + 2] * b[8 + c]
                + a[r * 4 + 3] * b[12 + c];
        }
    }
    out
}

fn transform_point(m: &Mat4, p: Vec3, z_offset: f64) -> Vec3 {
    [
        m[0] * p[0] + m[1] * p[1] + m[2] * p[2] + m[3],
        m[4] * p[0] + m[5] * p[1] + m[6] * p[2] + m[7],
        m[8] * p[0] + m[9] * p[1] + m[10] * p[2] + m[11] + z_offset,
    ]
}

fn transform_dir(m: &Mat4, d: Vec3) -> Vec3 {
    normalize_default([
        m[0] * d[0] + m[1] * d[1] + m[2] * d[2],
        m[4] * d[0] + m[5] * d[1] + m[6] * d[2],
        m[8] * d[0] + m[9] * d[1] + m[10] * d[2],
    ])
}

#[derive(Deserialize)]
struct ScDocument {
    #[serde(default)]
    occurrences: Vec<ScOccurrence>,
    #[serde(default)]
    assembly: Option<ScAssembly>,
}

#[derive(Deserialize)]
struct ScOccurrence {
    id: u64,
    #[serde(default)]
    parent: Option<u64>,
    #[serde(default)]
    transform: Option<Vec<Vec<f64>>>,
}

#[derive(Deserialize)]
struct ScAssembly {
    #[serde(default)]
    origins: Vec<ScOriginEntry>,
}

#[derive(Deserialize)]
struct ScOriginEntry {
    name: String,
    #[serde(default)]
    origin: Option<ScOriginInner>,
}

#[derive(Deserialize)]
struct ScOriginInner {
    #[serde(default)]
    occurrence: Option<u64>,
    #[serde(default)]
    snap: Option<ScOriginSnap>,
}

#[derive(Deserialize)]
struct ScOriginSnap {
    point: Vec3,
    x: Vec3,
    z: Vec3,
}

pub fn read_origins_from_sc(sc_abs: &Path) -> Result<BTreeMap<String, LocalOrigin>> {
    let file = File::open(sc_abs)
        .with_context(|| format!("Failed to open .sc archive: {}", sc_abs.display()))?;
    let mut archive = ZipArchive::new(file)
        .with_context(|| format!("Failed to read zip archive: {}", sc_abs.display()))?;
    let mut doc_entry = archive
        .by_name("document.json")
        .with_context(|| format!("Missing document.json in {}", sc_abs.display()))?;
    let mut text = String::new();
    doc_entry.read_to_string(&mut text)?;
    let doc: ScDocument = serde_json::from_str(&text)
        .with_context(|| format!("Invalid document.json in {}", sc_abs.display()))?;

    let mut occ_by_id: BTreeMap<u64, (u64, Mat4)> = BTreeMap::new();
    for occ in doc.occurrences {
        if let Some(t) = occ.transform
            && t.len() == 4
            && t.iter().all(|row| row.len() == 4)
        {
            occ_by_id.insert(occ.id, (occ.parent.unwrap_or(0), col_major_4x4_to_mat4(&t)));
        }
    }

    let occ_to_root = |occ_id: Option<u64>| -> Result<Mat4> {
        let Some(mut cur) = occ_id else {
            return Ok(IDENTITY_MAT4);
        };
        if cur == 0 {
            return Ok(IDENTITY_MAT4);
        }
        let mut acc = IDENTITY_MAT4;
        let mut seen = BTreeSet::new();
        while cur != 0 && seen.insert(cur) {
            let Some(&(parent, mat)) = occ_by_id.get(&cur) else {
                bail!(
                    "Origin in {} references unknown occurrence id {cur}",
                    sc_abs.display()
                );
            };
            acc = mul_mat4(&mat, &acc);
            cur = parent;
        }
        Ok(acc)
    };

    let mut map = BTreeMap::new();
    if let Some(assy) = doc.assembly {
        for entry in assy.origins {
            let Some(inner) = entry.origin else {
                continue;
            };
            let Some(snap) = inner.snap else {
                continue;
            };
            let to_root = occ_to_root(inner.occurrence)?;
            map.insert(
                entry.name,
                LocalOrigin {
                    point: transform_point(&to_root, snap.point, 0.0),
                    x: transform_dir(&to_root, snap.x),
                    z: transform_dir(&to_root, snap.z),
                },
            );
        }
    }
    Ok(map)
}

#[derive(Serialize, Deserialize)]
struct OccMatsCache {
    key: String,
    matrices: BTreeMap<String, Mat4>,
}

fn query_assembly_matrices(
    cli_bin: &str,
    cwd: &Path,
    assy_name: &str,
    assy_abs: &Path,
    occurrences: &[String],
    cache_dir: &Path,
    cli_version: Option<&str>,
) -> Result<BTreeMap<String, Mat4>> {
    let mut out = BTreeMap::new();
    if occurrences.is_empty() {
        return Ok(out);
    }
    let mut sorted = occurrences.to_vec();
    sorted.sort();

    let (cache_path, cache_key) = if let Some(ver) = cli_version {
        fs::create_dir_all(cache_dir)?;
        let cp = cache_dir.join(format!(
            "occ_mats_{}.json",
            sanitize_filename_segment(assy_name)
        ));
        let assy_bytes = fs::read(assy_abs)?;
        let key = sha256_hex(|h| {
            h.update(format!("{ver}\0").as_bytes());
            h.update(&assy_bytes);
            h.update(format!("\0{}", sorted.join(",")).as_bytes());
        });
        if cp.exists()
            && let Ok(text) = fs::read_to_string(&cp)
            && let Ok(cached) = serde_json::from_str::<OccMatsCache>(&text)
            && cached.key == key
        {
            let mut complete = true;
            for occ in occurrences {
                if let Some(&mat) = cached.matrices.get(occ) {
                    out.insert(occ.clone(), mat);
                } else {
                    complete = false;
                    break;
                }
            }
            if complete {
                return Ok(out);
            }
            out.clear();
        }
        (Some(cp), Some(key))
    } else {
        (None, None)
    };

    let cmds: Vec<_> = occurrences
        .iter()
        .map(|occurrence| {
            json!({
                "command": "occurrence.properties",
                "params": { "occurrence": occurrence },
            })
        })
        .collect();
    let payload = serde_json::to_vec(&json!({ "commands": cmds }))?;
    let args = vec![
        "run".to_string(),
        "-".to_string(),
        "--in".to_string(),
        assy_abs.to_string_lossy().into_owned(),
        "--results".to_string(),
        "--quiet".to_string(),
    ];
    let (stdout, _) = exec_cmd(cli_bin, &args, cwd, Some(&payload))?;

    #[derive(Deserialize)]
    struct OccProp {
        placement: OccPlacement,
    }
    #[derive(Deserialize)]
    struct OccPlacement {
        world: OccWorld,
    }
    #[derive(Deserialize)]
    struct OccWorld {
        matrix: Vec<Vec<f64>>,
    }

    let parsed: Vec<OccProp> = serde_json::from_str(&stdout).with_context(|| {
        format!(
            "Failed to parse occurrence.properties for {}",
            assy_abs.display()
        )
    })?;
    let mut serialized = BTreeMap::new();
    for (occ, prop) in occurrences.iter().zip(parsed) {
        let mat = matrix3x4_to_mat4(&prop.placement.world.matrix);
        out.insert(occ.clone(), mat);
        serialized.insert(occ.clone(), mat);
    }

    if let (Some(cp), Some(key)) = (cache_path, cache_key)
        && let Ok(bytes) = serde_json::to_vec(&OccMatsCache {
            key,
            matrices: serialized,
        })
    {
        let _ = write_file_atomic(&cp, &bytes);
    }
    Ok(out)
}

#[derive(Clone, Serialize, Deserialize)]
struct CachedBodyBbox {
    name: String,
    min: Vec3,
    max: Vec3,
    vol: f64,
}

#[derive(Serialize, Deserialize)]
struct BodyBboxCache {
    key: String,
    bodies: Vec<CachedBodyBbox>,
}

fn load_assembly_body_bboxes(
    cli_bin: &str,
    cwd: &Path,
    cache_dir: &Path,
    cli_version: &str,
    source: &str,
    assy_abs: &Path,
    z_offset_mm: f64,
) -> Result<Vec<CachedBodyBbox>> {
    fs::create_dir_all(cache_dir)?;
    let cp = cache_dir.join(format!(
        "body_bboxes_{}.json",
        sanitize_filename_segment(source)
    ));
    let assy_bytes = fs::read(assy_abs)?;
    let key = sha256_hex(|h| {
        h.update(format!("{cli_version}\0z={z_offset_mm}\0").as_bytes());
        h.update(&assy_bytes);
    });
    if cp.exists()
        && let Ok(text) = fs::read_to_string(&cp)
        && let Ok(cached) = serde_json::from_str::<BodyBboxCache>(&text)
        && cached.key == key
    {
        return Ok(cached.bodies);
    }

    let args = vec![
        "eval".to_string(),
        "--in".to_string(),
        assy_abs.to_string_lossy().into_owned(),
    ];
    let (stdout, _) = exec_cmd(cli_bin, &args, cwd, None)?;

    #[derive(Deserialize)]
    struct EvalOut {
        #[serde(default)]
        bodies: Vec<EvalBody>,
    }
    #[derive(Deserialize)]
    struct EvalBody {
        name: String,
        #[serde(default)]
        bbox: Option<EvalBbox>,
    }
    #[derive(Deserialize)]
    struct EvalBbox {
        min: Vec3,
        max: Vec3,
    }

    let parsed: EvalOut = serde_json::from_str(&stdout)?;
    let bodies: Vec<CachedBodyBbox> = parsed
        .bodies
        .into_iter()
        .filter_map(|b| {
            let bb = b.bbox?;
            let min = [bb.min[0], bb.min[1], bb.min[2] + z_offset_mm];
            let max = [bb.max[0], bb.max[1], bb.max[2] + z_offset_mm];
            let vol = (max[0] - min[0]).max(0.0)
                * (max[1] - min[1]).max(0.0)
                * (max[2] - min[2]).max(0.0);
            Some(CachedBodyBbox {
                name: b.name,
                min,
                max,
                vol,
            })
        })
        .collect();
    if let Ok(bytes) = serde_json::to_vec(&BodyBboxCache {
        key,
        bodies: bodies.clone(),
    }) {
        let _ = write_file_atomic(&cp, &bytes);
    }
    Ok(bodies)
}

pub fn resolve_hit_body_names(
    base_dir: &Path,
    cli_bin: &str,
    cache_dir: &Path,
    cli_version: &str,
    spec: &HarnessSpec,
    hits: &[ObstacleHit],
) -> Vec<Vec<String>> {
    let mut needed: BTreeSet<String> = BTreeSet::new();
    for h in hits {
        if spec.assemblies.contains_key(&h.source) {
            needed.insert(h.source.clone());
        }
    }
    let mut boxes_by_src: BTreeMap<String, Vec<CachedBodyBbox>> = BTreeMap::new();
    for src in needed {
        if let Some(entry) = spec.assemblies.get(&src) {
            let assy_abs = base_dir.join(entry.path());
            let z = entry.z_offset_mm(spec.z_offset_mm);
            if let Ok(boxes) = load_assembly_body_names_helper(
                cli_bin,
                base_dir,
                cache_dir,
                cli_version,
                &src,
                &assy_abs,
                z,
            ) {
                boxes_by_src.insert(src, boxes);
            }
        }
    }
    let pad = 1.5;
    hits.iter()
        .map(|h| {
            let Some(boxes) = boxes_by_src.get(&h.source) else {
                return Vec::new();
            };
            let [x, y, z] = h.at;
            let mut matches: Vec<&CachedBodyBbox> = boxes
                .iter()
                .filter(|b| {
                    x >= b.min[0] - pad
                        && x <= b.max[0] + pad
                        && y >= b.min[1] - pad
                        && y <= b.max[1] + pad
                        && z >= b.min[2] - pad
                        && z <= b.max[2] + pad
                })
                .collect();
            matches.sort_by(|a, b| a.vol.total_cmp(&b.vol));
            matches
                .into_iter()
                .take(2)
                .map(|m| m.name.clone())
                .collect()
        })
        .collect()
}

fn load_assembly_body_names_helper(
    cli_bin: &str,
    cwd: &Path,
    cache_dir: &Path,
    cli_version: &str,
    source: &str,
    assy_abs: &Path,
    z_offset_mm: f64,
) -> Result<Vec<CachedBodyBbox>> {
    load_assembly_body_bboxes(
        cli_bin,
        cwd,
        cache_dir,
        cli_version,
        source,
        assy_abs,
        z_offset_mm,
    )
}

pub fn get_referenced_mate_part_scs(spec: &HarnessSpec) -> Vec<String> {
    let mut set = BTreeSet::new();
    for c in &spec.connectors {
        if let Some(m) = &c.mate {
            set.insert(m.part.clone());
        }
    }
    for r in &spec.routes {
        if let Some(m) = &r.start.mate
            && let Some(p) = &m.part
        {
            set.insert(p.clone());
        }
        if let Some(m) = &r.end.mate
            && let Some(p) = &m.part
        {
            set.insert(p.clone());
        }
    }
    set.into_iter().collect()
}

pub fn resolve_spec_mates(
    base_dir: &Path,
    cli_bin: &str,
    spec: &mut HarnessSpec,
    cache_dir: &Path,
    cli_version: Option<&str>,
) -> Result<Vec<RouteSpec>> {
    let mut occ_by_assy: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut part_paths: BTreeSet<String> = BTreeSet::new();
    let conn_dir = spec.connectors_dir_rel().trim_end_matches('/').to_string();

    let conn_rel = |model: &str| -> String {
        if conn_dir == "." || conn_dir.is_empty() {
            model.to_string()
        } else {
            format!("{conn_dir}/{model}")
        }
    };

    for c in &spec.connectors {
        if let Some(m) = &c.mate {
            if !spec.assemblies.contains_key(&m.assembly) {
                bail!(
                    "Connector '{}' references unknown assembly '{}' in spec.assemblies",
                    c.name,
                    m.assembly
                );
            }
            occ_by_assy
                .entry(m.assembly.clone())
                .or_default()
                .insert(m.occurrence.clone());
            part_paths.insert(m.part.clone());
        }
        part_paths.insert(conn_rel(&c.model));
    }
    for r in &spec.routes {
        for cp in [&r.start, &r.end] {
            if let Some(m) = &cp.mate
                && m.connector.is_none()
            {
                let (Some(assy), Some(occ), Some(part), Some(_orig)) =
                    (&m.assembly, &m.occurrence, &m.part, &m.origin)
                else {
                    bail!("Route '{}' has incomplete mate ref: {m:?}", r.name);
                };
                if !spec.assemblies.contains_key(assy) {
                    bail!(
                        "Route '{}' references unknown assembly '{assy}' in spec.assemblies",
                        r.name
                    );
                }
                occ_by_assy
                    .entry(assy.clone())
                    .or_default()
                    .insert(occ.clone());
                part_paths.insert(part.clone());
            }
        }
    }

    let mut mats_by_assy: BTreeMap<String, BTreeMap<String, Mat4>> = BTreeMap::new();
    for (assy_name, occs) in occ_by_assy {
        let entry = &spec.assemblies[&assy_name];
        let assy_abs = base_dir.join(entry.path());
        let occ_list: Vec<String> = occs.into_iter().collect();
        let mats = query_assembly_matrices(
            cli_bin,
            base_dir,
            &assy_name,
            &assy_abs,
            &occ_list,
            cache_dir,
            cli_version,
        )?;
        mats_by_assy.insert(assy_name, mats);
    }

    let mut origins_by_part: BTreeMap<String, BTreeMap<String, LocalOrigin>> = BTreeMap::new();
    for rel in part_paths {
        let origs = read_origins_from_sc(&base_dir.join(&rel))?;
        origins_by_part.insert(rel, origs);
    }

    let resolve_part_mate = |m: &MateRef, label: &str| -> Result<ResolvedFrame> {
        let occ_mat = mats_by_assy
            .get(&m.assembly)
            .and_then(|map| map.get(&m.occurrence))
            .with_context(|| {
                format!(
                    "Missing occurrence matrix for {}:{} ({label})",
                    m.assembly, m.occurrence
                )
            })?;
        let local = origins_by_part
            .get(&m.part)
            .and_then(|map| map.get(&m.origin))
            .with_context(|| {
                format!(
                    "Missing joint.origin '{}' in {} ({label})",
                    m.origin, m.part
                )
            })?;
        let z_off = spec.assemblies[&m.assembly].z_offset_mm(spec.z_offset_mm);
        Ok(ResolvedFrame {
            pos: transform_point(occ_mat, local.point, z_off),
            exit_dir: transform_dir(occ_mat, local.z),
            pin_row_dir: transform_dir(occ_mat, local.x),
        })
    };

    let mut conn_frames: BTreeMap<String, (String, Vec3, Vec3, Vec3)> = BTreeMap::new();
    for c in &mut spec.connectors {
        if let Some(m) = &c.mate {
            let f = resolve_part_mate(m, &format!("connector:{}", c.name))?;
            c.pos = Some(f.pos);
            c.exit_dir = Some(f.exit_dir);
            c.pin_row_dir = Some(f.pin_row_dir);
        }
        let (Some(pos), Some(exit_dir), Some(pin_row_dir)) = (c.pos, c.exit_dir, c.pin_row_dir)
        else {
            bail!(
                "Connector '{}' missing resolved pos/exitDir/pinRowDir",
                c.name
            );
        };
        conn_frames.insert(
            c.name.clone(),
            (c.model.clone(), pos, exit_dir, pin_row_dir),
        );
    }

    let mut resolved = Vec::with_capacity(spec.routes.len());
    for r in &mut spec.routes {
        let resolve_ep = |end_name: &str,
                          ep: &mut crate::spec::RawRouteEndpoint|
         -> Result<CPoint> {
            if let Some(m) = &ep.mate {
                if let Some(conn_name) = &m.connector {
                    let Some((model, c_pos, c_exit, c_row)) = conn_frames.get(conn_name) else {
                        bail!(
                            "Route '{}' {end_name} references unknown connector '{conn_name}'",
                            r.name
                        );
                    };
                    let origin_name = m.origin.as_deref().unwrap_or("WireExit");
                    let rel = conn_rel(model);
                    let conn_local = origins_by_part
                        .get(&rel)
                        .and_then(|map| map.get(origin_name))
                        .with_context(|| {
                            format!(
                                "Connector '{conn_name}' model {rel} missing joint.origin '{origin_name}' (route '{}' {end_name})",
                                r.name
                            )
                        })?;
                    let conn_mat = frame_to_matrix(*c_pos, *c_exit, *c_row);
                    ep.pos = Some(transform_point(&conn_mat, conn_local.point, 0.0));
                    ep.exit_dir = Some(transform_dir(&conn_mat, conn_local.z));
                    ep.pin_row_dir = Some(transform_dir(&conn_mat, conn_local.x));
                } else {
                    let mr = MateRef {
                        assembly: m.assembly.clone().unwrap(),
                        occurrence: m.occurrence.clone().unwrap(),
                        part: m.part.clone().unwrap(),
                        origin: m.origin.clone().unwrap(),
                    };
                    let f = resolve_part_mate(&mr, &format!("route:{}:{end_name}", r.name))?;
                    ep.pos = Some(f.pos);
                    ep.exit_dir = Some(f.exit_dir);
                    ep.pin_row_dir = Some(f.pin_row_dir);
                }
            }
            let (Some(pos), Some(exit_dir), Some(pin_row_dir)) =
                (ep.pos, ep.exit_dir, ep.pin_row_dir)
            else {
                bail!(
                    "Route '{}' {end_name} missing resolved pos/exitDir/pinRowDir",
                    r.name
                );
            };
            Ok(CPoint {
                pos,
                exit_dir,
                pin_row_dir,
                pin_pitch_mm: ep.pin_pitch_mm,
                strain_relief_mm: ep.strain_relief_mm,
                straight_lead_mm: ep.straight_lead_mm,
                seat_depth_mm: ep.seat_depth_mm,
            })
        };

        let start = resolve_ep("start", &mut r.start)?;
        let end = resolve_ep("end", &mut r.end)?;
        resolved.push(RouteSpec {
            name: r.name.clone(),
            group: r.group.clone(),
            kind: r.kind,
            strands: r.strands.clone(),
            strand_od: r.strand_od,
            strand_pitch: r.strand_pitch,
            start,
            end,
            waypoints: r.waypoints.clone().unwrap_or_default(),
            auto_route: r.auto_route.unwrap_or(false),
            via: r.via.clone().unwrap_or_default(),
            priority: r.priority,
            guides: r.guides.clone().unwrap_or_default(),
            exclude_boxes: r.exclude_boxes.clone().unwrap_or_default(),
            exclude_spheres: r.exclude_spheres.clone().unwrap_or_default(),
            slack: r.slack,
            gravity: r.gravity,
            bend_stiffness: r.bend_stiffness,
            anisotropy: r.anisotropy,
            min_bend_radius: r.min_bend_radius,
            node_spacing: r.node_spacing,
            skip_bvh: r.skip_bvh.unwrap_or(false),
            endpoint_clear_radius: r.endpoint_clear_radius,
            spline_spacing: r.spline_spacing,
            clearance_margin: r.clearance_margin,
            x_clamp: r.x_clamp,
            allow_overpass_with: r.allow_overpass_with.clone().unwrap_or_default(),
            skip_sources: r.skip_sources.clone().unwrap_or_default(),
        });
    }
    Ok(resolved)
}
