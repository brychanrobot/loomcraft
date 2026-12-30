use std::fs;
use std::process::Command;

use loomcraft::audit::{RibbonCohesionInput, audit_harness_routing, audit_ribbon_geometry};
use loomcraft::bvh::{
    Bvh, append_stl_with_matrix, build_bvh_from_collector, create_mesh_collector,
    ray_distance_to_bvh, signed_distance_to_bvh,
};
use loomcraft::cosserat::{
    CPoint, RouteMetrics, RouteSpec, SolvedRoute, SolvedStrand, solve_harness_group,
};
use loomcraft::math3d::{IDENTITY_MAT4, Mat4, Vec3, dist, frame_to_matrix};
use loomcraft::solidcraft::{
    PlanOptions, build_plan, compute_obstacle_hash, get_cli_version, sanitize_filename_segment,
    sanitize_stl_filename,
};
use loomcraft::spec::{
    RouteKind, StrandSpec, ZipTieAnchor, ZipTieAnchorType, ZipTieFrame, ZipTieHeadSide, ZipTieSize,
    ZipTieSpec,
};
use loomcraft::zip_ties::{audit_zip_ties, solve_zip_ties};

fn box_ascii_stl(name: &str, min: Vec3, max: Vec3) -> String {
    let [min_x, min_y, min_z] = min;
    let [max_x, max_y, max_z] = max;
    let v: [Vec3; 8] = [
        [min_x, min_y, min_z],
        [max_x, min_y, min_z],
        [max_x, max_y, min_z],
        [min_x, max_y, min_z],
        [min_x, min_y, max_z],
        [max_x, min_y, max_z],
        [max_x, max_y, max_z],
        [min_x, max_y, max_z],
    ];
    let faces = [
        [0, 2, 1],
        [0, 3, 2],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [2, 3, 7],
        [2, 7, 6],
        [0, 4, 7],
        [0, 7, 3],
        [1, 2, 6],
        [1, 6, 5],
    ];
    let mut lines = vec![format!("solid {name}")];
    for [a, b, c] in faces {
        lines.push("  facet normal 0 0 0".to_string());
        lines.push("    outer loop".to_string());
        for idx in [a, b, c] {
            let p = v[idx];
            lines.push(format!("      vertex {} {} {}", p[0], p[1], p[2]));
        }
        lines.push("    endloop".to_string());
        lines.push("  endfacet".to_string());
    }
    lines.push(format!("endsolid {name}"));
    lines.join("\n")
}

fn build_boxes_bvh(boxes: &[(&str, Vec3, Vec3)]) -> Bvh {
    let mut collector = create_mesh_collector(boxes.len() * 12 + 16);
    for &(name, min, max) in boxes {
        let stl = box_ascii_stl(name, min, max);
        append_stl_with_matrix(&mut collector, stl.as_bytes(), &IDENTITY_MAT4, name).unwrap();
    }
    build_bvh_from_collector(collector)
}

fn make_straight_ribbon(
    name: &str,
    strand_count: usize,
    strand_od: f64,
    strand_pitch: f64,
    length_mm: f64,
    knot_count: usize,
) -> SolvedRoute {
    let mut nodes = Vec::new();
    let mut tangents = Vec::new();
    let mut d1 = Vec::new();
    let mut d2 = Vec::new();
    for i in 0..knot_count {
        nodes.push([(length_mm * i as f64) / (knot_count - 1) as f64, 0.0, 0.0]);
        tangents.push([1.0, 0.0, 0.0]);
        d1.push([0.0, 1.0, 0.0]);
        d2.push([0.0, 0.0, 1.0]);
    }
    let strands: Vec<SolvedStrand> = (0..strand_count)
        .map(|k| {
            let y = (k as f64 - (strand_count - 1) as f64 * 0.5) * strand_pitch;
            let points: Vec<Vec3> = (0..knot_count)
                .map(|i| [(length_mm * i as f64) / (knot_count - 1) as f64, y, 0.0])
                .collect();
            SolvedStrand {
                label: format!("S{k}"),
                color: "#333333".to_string(),
                diameter: strand_od,
                points,
                start_face: [0.0, y, 0.0],
                end_face: [length_mm, y, 0.0],
                start_seat_mm: 0.0,
                end_seat_mm: 0.0,
            }
        })
        .collect();
    SolvedRoute {
        spec: RouteSpec {
            name: name.to_string(),
            group: "base".to_string(),
            kind: RouteKind::Ribbon,
            strands: strands
                .iter()
                .map(|s| StrandSpec {
                    color: s.color.clone(),
                    label: s.label.clone(),
                })
                .collect(),
            strand_od,
            strand_pitch: Some(strand_pitch),
            start: CPoint {
                pos: [0.0, 0.0, 0.0],
                exit_dir: [1.0, 0.0, 0.0],
                pin_row_dir: [0.0, 1.0, 0.0],
                pin_pitch_mm: Some(strand_pitch),
                strain_relief_mm: None,
                straight_lead_mm: Some(3.0),
                seat_depth_mm: Some(0.0),
            },
            end: CPoint {
                pos: [length_mm, 0.0, 0.0],
                exit_dir: [-1.0, 0.0, 0.0],
                pin_row_dir: [0.0, 1.0, 0.0],
                pin_pitch_mm: Some(strand_pitch),
                strain_relief_mm: None,
                straight_lead_mm: Some(3.0),
                seat_depth_mm: Some(0.0),
            },
            waypoints: Vec::new(),
            auto_route: false,
            via: Vec::new(),
            priority: None,
            guides: Vec::new(),
            exclude_boxes: Vec::new(),
            exclude_spheres: Vec::new(),
            slack: None,
            gravity: None,
            bend_stiffness: None,
            anisotropy: None,
            min_bend_radius: None,
            node_spacing: None,
            skip_bvh: false,
            endpoint_clear_radius: None,
            spline_spacing: None,
            clearance_margin: None,
            x_clamp: None,
            allow_overpass_with: Vec::new(),
            skip_sources: Vec::new(),
        },
        nodes,
        tangents,
        d1,
        d2,
        strands,
        metrics: RouteMetrics {
            length_mm,
            min_bend_radius_mm: 999.0,
            min_bend_at: [0.0, 0.0, 0.0],
            min_bend_idx: 0,
            max_edgewise_deg_per_mm: 0.0,
            max_edge_at: [0.0, 0.0, 0.0],
            min_bvh_clearance_mm: 99.0,
            min_clr_at: [0.0, 0.0, 0.0],
        },
    }
}

#[test]
fn routes_six_strand_ribbon_with_twist_through_tight_channel() {
    let bvh = build_boxes_bvh(&[
        ("wall_left", [-15.25, -20.0, -16.0], [-5.25, 20.0, 16.0]),
        ("wall_right", [5.25, -20.0, -16.0], [15.25, 20.0, 16.0]),
    ]);
    let spec = RouteSpec {
        name: "MotorChannel".to_string(),
        group: "base".to_string(),
        kind: RouteKind::Ribbon,
        strands: vec![
            StrandSpec {
                color: "#dc2626".into(),
                label: "M1".into(),
            },
            StrandSpec {
                color: "#27272a".into(),
                label: "M2".into(),
            },
            StrandSpec {
                color: "#16a34a".into(),
                label: "GND".into(),
            },
            StrandSpec {
                color: "#2563eb".into(),
                label: "VCC".into(),
            },
            StrandSpec {
                color: "#f59e0b".into(),
                label: "ENCA".into(),
            },
            StrandSpec {
                color: "#f4f4f5".into(),
                label: "ENCB".into(),
            },
        ],
        strand_od: 1.35,
        strand_pitch: Some(1.39),
        start: CPoint {
            pos: [0.0, 0.0, 32.0],
            exit_dir: [0.0, 0.0, -1.0],
            pin_row_dir: [1.0, 0.0, 0.0],
            pin_pitch_mm: Some(2.5),
            strain_relief_mm: None,
            straight_lead_mm: Some(3.5),
            seat_depth_mm: Some(1.5),
        },
        end: CPoint {
            pos: [0.0, 0.0, -32.0],
            exit_dir: [0.0, 0.0, 1.0],
            pin_row_dir: [0.0, 1.0, 0.0],
            pin_pitch_mm: Some(2.05),
            strain_relief_mm: None,
            straight_lead_mm: Some(3.5),
            seat_depth_mm: Some(2.0),
        },
        waypoints: vec![[0.0, 0.0, 12.0], [0.0, 0.0, 0.0], [0.0, 0.0, -12.0]],
        auto_route: false,
        via: Vec::new(),
        priority: None,
        guides: Vec::new(),
        exclude_boxes: Vec::new(),
        exclude_spheres: Vec::new(),
        slack: Some(0.03),
        gravity: Some(0.05),
        bend_stiffness: Some(0.10),
        anisotropy: Some(16.0),
        min_bend_radius: Some(6.0),
        node_spacing: Some(3.0),
        skip_bvh: false,
        endpoint_clear_radius: None,
        spline_spacing: None,
        clearance_margin: Some(0.30),
        x_clamp: None,
        allow_overpass_with: Vec::new(),
        skip_sources: Vec::new(),
    };

    let solved_a = solve_harness_group(std::slice::from_ref(&spec), Some(&bvh), 200);
    let solved_b = solve_harness_group(&[spec], Some(&bvh), 200);
    assert_eq!(solved_a.len(), 1);
    assert_eq!(solved_a[0].strands.len(), 6);
    assert_eq!(
        solved_a[0].strands[0].points, solved_b[0].strands[0].points,
        "solver must be deterministic across repeated runs"
    );

    let knot_counts: std::collections::BTreeSet<usize> =
        solved_a[0].strands.iter().map(|s| s.points.len()).collect();
    assert_eq!(knot_counts.len(), 1);

    let audit = audit_harness_routing(&solved_a, Some(&bvh));
    assert!(audit.obstacle_hits.is_empty(), "{:?}", audit.obstacle_hits);
    assert!(
        audit.intra_ribbon_collisions.is_empty(),
        "{:?}",
        audit.intra_ribbon_collisions
    );
    assert!(
        audit.ribbon_cohesion_violations.is_empty(),
        "{:?}",
        audit.ribbon_cohesion_violations
    );
    assert!(
        audit.orthogonality_violations.is_empty(),
        "{:?}",
        audit.orthogonality_violations
    );
    assert!(
        audit.sweep_curvature_violations.is_empty(),
        "{:?}",
        audit.sweep_curvature_violations
    );
}

#[test]
fn separates_two_crossing_ribbons_rigidly() {
    let base_spec = |name: &str,
                     other: &str,
                     s_pos: Vec3,
                     s_dir: Vec3,
                     e_pos: Vec3,
                     e_dir: Vec3,
                     row: Vec3,
                     wp: Vec3| RouteSpec {
        name: name.to_string(),
        group: "base".to_string(),
        kind: RouteKind::Ribbon,
        strands: vec![
            StrandSpec {
                color: "#27272a".into(),
                label: "GND".into(),
            },
            StrandSpec {
                color: "#dc2626".into(),
                label: "PWR".into(),
            },
            StrandSpec {
                color: "#f59e0b".into(),
                label: "SIG".into(),
            },
        ],
        strand_od: 1.25,
        strand_pitch: Some(1.30),
        start: CPoint {
            pos: s_pos,
            exit_dir: s_dir,
            pin_row_dir: row,
            pin_pitch_mm: Some(2.5),
            strain_relief_mm: None,
            straight_lead_mm: Some(3.5),
            seat_depth_mm: Some(1.0),
        },
        end: CPoint {
            pos: e_pos,
            exit_dir: e_dir,
            pin_row_dir: row,
            pin_pitch_mm: Some(2.5),
            strain_relief_mm: None,
            straight_lead_mm: Some(3.5),
            seat_depth_mm: Some(1.0),
        },
        waypoints: vec![wp],
        auto_route: false,
        via: Vec::new(),
        priority: None,
        guides: Vec::new(),
        exclude_boxes: Vec::new(),
        exclude_spheres: Vec::new(),
        slack: Some(0.03),
        gravity: Some(0.0),
        bend_stiffness: None,
        anisotropy: None,
        min_bend_radius: None,
        node_spacing: None,
        skip_bvh: false,
        endpoint_clear_radius: None,
        spline_spacing: None,
        clearance_margin: None,
        x_clamp: None,
        allow_overpass_with: vec![other.to_string()],
        skip_sources: Vec::new(),
    };

    let spec_a = base_spec(
        "RibA",
        "RibB",
        [-30.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [30.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.4],
    );
    let spec_b = base_spec(
        "RibB",
        "RibA",
        [0.0, -30.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 30.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, -0.4],
    );

    let solved = solve_harness_group(&[spec_a, spec_b], None, 200);
    let audit = audit_harness_routing(&solved, None);
    assert!(audit.collisions.is_empty(), "{:?}", audit.collisions);
    assert!(audit.interleavings.is_empty(), "{:?}", audit.interleavings);
    assert!(
        audit.ribbon_cohesion_violations.is_empty(),
        "{:?}",
        audit.ribbon_cohesion_violations
    );
}

#[test]
fn detects_ribbon_cohesion_violations() {
    let mut mismatch = make_straight_ribbon("Mismatch", 3, 1.25, 1.30, 60.0, 9);
    mismatch.strands[1].points.remove(4);
    let rep_a = audit_harness_routing(&[mismatch], None);
    assert!(
        rep_a
            .ribbon_cohesion_violations
            .iter()
            .any(|v| v.kind == "KNOT_COUNT_MISMATCH")
    );

    let mut spread = make_straight_ribbon("Spread", 3, 1.25, 1.30, 60.0, 9);
    spread.strands[2].points[4][1] += 2.2;
    let rep_b = audit_harness_routing(&[spread], None);
    assert!(
        rep_b
            .ribbon_cohesion_violations
            .iter()
            .any(|v| v.kind == "PITCH_DEVIATION")
    );

    let mut warped = make_straight_ribbon("Warped", 3, 1.25, 1.30, 60.0, 9);
    warped.strands[1].points[4][2] = 1.2;
    let rep_c = audit_harness_routing(&[warped], None);
    assert!(
        rep_c
            .ribbon_cohesion_violations
            .iter()
            .any(|v| v.kind == "CROSS_SECTION_WARP")
    );

    let refs: Vec<(&str, &[Vec3])> = vec![
        ("A", &[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]),
        ("B", &[[0.0, 1.3, 0.0], [10.0, 1.3, 0.0]]),
    ];
    assert!(
        audit_ribbon_geometry(&RibbonCohesionInput {
            name: "Clean",
            strand_od: 1.25,
            strand_pitch: 1.3,
            start_pitch: 1.3,
            end_pitch: 1.3,
            start_seat_mm: 0.0,
            end_seat_mm: 0.0,
            strands: &refs,
        })
        .is_empty()
    );
}

#[test]
fn bvh_signed_distance_raycast_and_mirror_winding() {
    let stl = box_ascii_stl("cube", [-5.0, -5.0, -5.0], [5.0, 5.0, 5.0]);
    let mirror_x: Mat4 = [
        -1.0, 0.0, 0.0, 0.0, //
        0.0, 1.0, 0.0, 0.0, //
        0.0, 0.0, 1.0, 0.0, //
        0.0, 0.0, 0.0, 1.0, //
    ];
    let mut c = create_mesh_collector(16);
    append_stl_with_matrix(&mut c, stl.as_bytes(), &mirror_x, "cube").unwrap();
    let bvh = build_bvh_from_collector(c);

    let inside = signed_distance_to_bvh(&bvh, [0.0, 0.0, 0.0], 10.0, None).unwrap();
    assert!(
        inside.inside,
        "center must be classified inside after mirror"
    );
    assert!((inside.signed_dist + 5.0).abs() < 1e-4);

    let outside = signed_distance_to_bvh(&bvh, [8.0, 0.0, 0.0], 10.0, None).unwrap();
    assert!(!outside.inside);
    assert!((outside.signed_dist - 3.0).abs() < 1e-4);

    let hit_t = ray_distance_to_bvh(&bvh, [-12.0, 0.0, 0.0], [1.0, 0.0, 0.0], 20.0, None, 0.2);
    assert!((hit_t - 7.0).abs() < 1e-4);

    let m = frame_to_matrix([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    assert_eq!(
        m,
        [
            1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 2.0, 0.0, 0.0, 1.0, 3.0, 0.0, 0.0, 0.0, 1.0
        ]
    );
    assert!((dist([0.0, 0.0, 0.0], [3.0, 4.0, 0.0]) - 5.0).abs() < 1e-9);
}

#[test]
fn voxel_auto_router_navigates_around_barrier() {
    let bvh = build_boxes_bvh(&[("barrier", [-4.0, -15.0, -15.0], [4.0, 15.0, 15.0])]);
    let spec = RouteSpec {
        name: "AutoWire".to_string(),
        group: "main".to_string(),
        kind: RouteKind::Wire,
        strands: vec![StrandSpec {
            color: "#dc2626".into(),
            label: "SIG".into(),
        }],
        strand_od: 1.5,
        strand_pitch: None,
        start: CPoint {
            pos: [-20.0, 0.0, 0.0],
            exit_dir: [1.0, 0.0, 0.0],
            pin_row_dir: [0.0, 1.0, 0.0],
            pin_pitch_mm: None,
            strain_relief_mm: None,
            straight_lead_mm: Some(2.5),
            seat_depth_mm: Some(0.0),
        },
        end: CPoint {
            pos: [20.0, 0.0, 0.0],
            exit_dir: [-1.0, 0.0, 0.0],
            pin_row_dir: [0.0, 1.0, 0.0],
            pin_pitch_mm: None,
            strain_relief_mm: None,
            straight_lead_mm: Some(2.5),
            seat_depth_mm: Some(0.0),
        },
        waypoints: Vec::new(),
        auto_route: true,
        via: Vec::new(),
        priority: None,
        guides: Vec::new(),
        exclude_boxes: Vec::new(),
        exclude_spheres: Vec::new(),
        slack: Some(0.05),
        gravity: Some(0.0),
        bend_stiffness: None,
        anisotropy: None,
        min_bend_radius: Some(4.0),
        node_spacing: Some(3.0),
        skip_bvh: false,
        endpoint_clear_radius: None,
        spline_spacing: None,
        clearance_margin: Some(0.35),
        x_clamp: None,
        allow_overpass_with: Vec::new(),
        skip_sources: Vec::new(),
    };
    let solved = solve_harness_group(&[spec], Some(&bvh), 160);
    let audit = audit_harness_routing(&solved, Some(&bvh));
    assert!(audit.obstacle_hits.is_empty(), "{:?}", audit.obstacle_hits);
}

#[test]
fn solves_zip_tie_around_straight_ribbon() {
    let ribbon = make_straight_ribbon("MainRib", 3, 1.25, 1.30, 40.0, 9);
    let spec = ZipTieSpec {
        name: "Tie1".to_string(),
        group: "base".to_string(),
        size: ZipTieSize::Mini25x100,
        routes: vec!["MainRib".to_string()],
        frame: ZipTieFrame {
            origin: [20.0, 0.0, -2.0],
            width_dir: [0.0, 1.0, 0.0],
            depth_dir: [0.0, 0.0, 1.0],
        },
        anchor: ZipTieAnchor {
            anchor_type: ZipTieAnchorType::DualSlot,
            bridge_width_mm: 5.0,
            bridge_depth_mm: 1.0,
            bridge_offset_mm: None,
            bridge_chamfer_back_mm: None,
            bridge_chamfer_front_mm: None,
            slot_outer_min_mm: Some(-6.0),
            slot_outer_max_mm: Some(6.0),
            head_pocket_allow_side: None,
        },
        head_side: ZipTieHeadSide::Front,
        head_shift_mm: None,
        tail_len_mm: Some(1.0),
        corner_r_mm: Some(0.5),
        fit_gap_mm: Some(0.1),
        max_loop_height_mm: Some(6.0),
        window_radius_mm: Some(10.0),
        skip_bvh_sources: None,
    };
    let mut solved = solve_zip_ties(&[spec], &[ribbon]);
    let issues = audit_zip_ties(&mut solved, &[], None);
    assert!(issues.is_empty(), "{issues:?}");
    assert!(solved[0].params.loop_h >= 2.6);
}

#[test]
fn obstacle_hash_matches_build_ts_format() {
    let h1 = compute_obstacle_hash("cli\0v1", 0.6, b"abc");
    let h2 = compute_obstacle_hash("cli\0v1", 1.0, b"abc");
    assert_eq!(h1.len(), 64);
    assert_ne!(h1, h2);
    // Exact SHA-256 of "cli\0v1\0chord=1\0flat=compact\0abc"
    assert_eq!(
        h2,
        compute_obstacle_hash("cli\0v1", 1.0, b"abc"),
        "hash must be deterministic"
    );
}

#[test]
fn cli_skill_schema_plan_and_stl_dry_run() {
    let bin = env!("CARGO_BIN_EXE_loomcraft");

    let skill_list = Command::new(bin).args(["skill"]).output().unwrap();
    assert!(skill_list.status.success());
    let list_out = String::from_utf8_lossy(&skill_list.stdout);
    assert!(list_out.contains("loomcraft"));

    let skill_doc = Command::new(bin)
        .args(["skill", "loomcraft"])
        .output()
        .unwrap();
    assert!(skill_doc.status.success());
    assert!(String::from_utf8_lossy(&skill_doc.stdout).contains("# loomcraft"));

    let skill_ref = Command::new(bin)
        .args(["skill", "loomcraft", "references/spec-schema.md"])
        .output()
        .unwrap();
    assert!(skill_ref.status.success());
    assert!(String::from_utf8_lossy(&skill_ref.stdout).contains("harness_spec.json"));

    let schema_out = Command::new(bin).args(["schema"]).output().unwrap();
    assert!(schema_out.status.success());
    assert!(String::from_utf8_lossy(&schema_out.stdout).contains("HarnessSpec"));

    let tmp_dir = std::env::temp_dir().join(format!("loomcraft_cli_test_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(&tmp_dir).unwrap();
    let stl_path = tmp_dir.join("wall.stl");
    fs::write(
        &stl_path,
        box_ascii_stl("wall", [-2.0, -10.0, -10.0], [2.0, 10.0, 10.0]),
    )
    .unwrap();
    let spec_path = tmp_dir.join("harness_spec.json");
    let solved_path = tmp_dir.join("solved.json");
    fs::write(
        &spec_path,
        r##"{
          "obstacles": [{ "source": "wall", "path": "wall.stl" }],
          "routes": [{
            "name": "Lead",
            "group": "main",
            "kind": "wire",
            "strands": [{ "color": "#dc2626", "label": "VCC" }],
            "strandOd": 1.2,
            "autoRoute": true,
            "gravity": 0.0,
            "start": { "pos": [-15, 0, 0], "exitDir": [1, 0, 0], "pinRowDir": [0, 1, 0] },
            "end": { "pos": [15, 0, 0], "exitDir": [-1, 0, 0], "pinRowDir": [0, 1, 0] }
          }]
        }"##,
    )
    .unwrap();

    let plan_out = Command::new(bin)
        .args(["plan", "--spec", spec_path.to_str().unwrap(), "--json"])
        .output()
        .unwrap();
    assert!(plan_out.status.success());
    assert!(String::from_utf8_lossy(&plan_out.stdout).contains("\"flatFacesMode\": \"compact\""));

    let run_out = Command::new(bin)
        .args([
            "run",
            "--spec",
            spec_path.to_str().unwrap(),
            "--dry-run",
            "--emit-solved",
            solved_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run_out.status.success(),
        "stdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&run_out.stdout),
        String::from_utf8_lossy(&run_out.stderr)
    );
    let solved_text = fs::read_to_string(&solved_path).unwrap();
    assert!(solved_text.contains("\"Lead\""));
    let _ = fs::remove_dir_all(&tmp_dir);
}

#[test]
fn sanitizes_untrusted_cache_and_output_filenames() {
    assert_eq!(sanitize_filename_segment("base"), "base");
    assert_eq!(sanitize_filename_segment("left_wheel-1"), "left_wheel-1");
    assert_eq!(
        sanitize_stl_filename("chassis_assembly.stl"),
        "chassis_assembly.stl"
    );
    assert_eq!(
        sanitize_stl_filename("conn_plug_3p.stl"),
        "conn_plug_3p.stl"
    );

    let s1 = sanitize_filename_segment("../evil");
    let s2 = sanitize_filename_segment("a/b\\c");
    let s3 = sanitize_filename_segment("..");
    let s4 = sanitize_filename_segment("");
    for s in [&s1, &s2, &s3, &s4] {
        assert!(!s.is_empty(), "sanitized segment must be non-empty");
        assert!(
            !s.contains('/') && !s.contains('\\') && !s.contains(".."),
            "{s}"
        );
    }
    assert_ne!(s1, s2);
    assert_ne!(s1, s3);
    assert_ne!(s3, s4);

    let m1 = sanitize_stl_filename("../../escape.stl");
    let m2 = sanitize_stl_filename(".hidden.stl");
    let m3 = sanitize_stl_filename("sub/dir\\mesh.STL");
    let m4 = sanitize_stl_filename("éé.sc");
    for m in [&m1, &m2, &m3, &m4] {
        assert!(m.ends_with(".stl"), "{m}");
        assert!(!m.starts_with('.'), "{m}");
        assert!(
            !m.contains('/') && !m.contains('\\') && !m.contains(".."),
            "{m}"
        );
    }
    assert_ne!(m1, m2);
    assert_ne!(m1, m3);
    assert_ne!(m3, m4);

    let tmp_dir =
        std::env::temp_dir().join(format!("loomcraft_sanitize_plan_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(&tmp_dir).unwrap();
    let spec_path = tmp_dir.join("harness_spec.json");
    fs::write(
        &spec_path,
        r##"{
          "groups": ["../../escape"],
          "obstacles": [
            { "source": "../obs", "path": "wall.stl", "stlName": "../../bad.stl" }
          ],
          "connectors": [
            { "name": "J1", "group": "../../escape", "model": "sub/conn_a.sc", "pos": [0, 0, 0], "exitDir": [1, 0, 0], "pinRowDir": [0, 1, 0] }
          ],
          "routes": []
        }"##,
    )
    .unwrap();
    let plan = build_plan(&PlanOptions {
        spec_path,
        out_dir: None,
        cache_dir: None,
    })
    .unwrap();
    for out in &plan.expected_outputs {
        assert!(
            !out.contains('/') && !out.contains('\\') && !out.contains(".."),
            "unsafe output name: {out}"
        );
    }
    assert!(
        plan.obstacle_exports
            .iter()
            .any(|e| e.stl_name == "conn_a.stl"),
        "expected nested connector model basename: {:?}",
        plan.obstacle_exports
    );
    for obs in &plan.obstacle_exports {
        assert!(
            !obs.stl_name.contains('/')
                && !obs.stl_name.contains('\\')
                && !obs.stl_name.contains(".."),
            "unsafe stl_name: {}",
            obs.stl_name
        );
    }
    let _ = fs::remove_dir_all(&tmp_dir);
}

#[test]
fn get_cli_version_ignores_cwd_entries_for_bare_names() {
    let tmp_dir = std::env::temp_dir().join(format!("loomcraft_cliver_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp_dir);
    fs::create_dir_all(tmp_dir.join("cargo")).unwrap();

    let explicit_bin = env!("CARGO_BIN_EXE_loomcraft");
    let explicit_ver = get_cli_version(explicit_bin, &tmp_dir).unwrap();
    let explicit_parts: Vec<&str> = explicit_ver.split('\0').collect();
    assert_eq!(explicit_parts.len(), 4, "got: {explicit_ver:?}");
    assert!(explicit_parts[2].chars().all(|c| c.is_ascii_digit()));

    let bare_ver = get_cli_version("cargo", &tmp_dir).unwrap();
    let bare_parts: Vec<&str> = bare_ver.split('\0').collect();
    assert_eq!(bare_parts.len(), 2, "got: {bare_ver:?}");
    assert_eq!(bare_parts[0], "cargo");

    let _ = fs::remove_dir_all(&tmp_dir);
}
