use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;

use crate::bvh::Bvh;
use crate::cosserat::SolvedRoute;
use crate::math3d::{
    Vec3, any_perpendicular, clamp, cross, dist, dot, lerp, normalize_default, round_pt, round2,
    segment_segment_closest, sub,
};
use crate::spline::evaluate_cubic_spline_curvature;

mod geom;
mod obstacles;
mod ribbon;

use geom::{
    Aabb, aabb_overlap, near_any, polyline_aabb, prefix_within_arc, route_box, seg2d_intersect,
    segment_triangle_hit, shared_split_points,
};
pub use obstacles::audit_obstacles;
use ribbon::ribbon_sheet_triangles;
pub use ribbon::{
    RibbonCohesionInput, audit_intra_ribbon, audit_ribbon_cohesion, audit_ribbon_geometry,
};

#[derive(Debug, Clone)]
pub struct StrandCollision {
    pub route_a: String,
    pub strand_a: String,
    pub route_b: String,
    pub strand_b: String,
    pub gap_mm: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone)]
pub struct RibbonInterleaving {
    pub piercing_route: String,
    pub strand: String,
    pub pierced_ribbon: String,
    pub at: Vec3,
}

#[derive(Debug, Clone)]
pub struct PortCrossover {
    pub route_a: String,
    pub route_b: String,
    pub end_kind: &'static str,
    pub at_a: Vec3,
    pub at_b: Vec3,
    pub vertical_gap_mm: f64,
}

#[derive(Debug, Clone)]
pub struct VerticalOverpass {
    pub route_a: String,
    pub route_b: String,
    pub min_gap_mm: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone)]
pub struct ObstacleHit {
    pub kind: &'static str,
    pub route: String,
    pub strand: String,
    pub source: String,
    pub depth_mm: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone)]
pub struct OrthogonalityViolation {
    pub route: String,
    pub strand: String,
    pub end_kind: &'static str,
    pub angle_deg: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone)]
pub struct SweepCurvatureViolation {
    pub route: String,
    pub strand: String,
    pub min_radius_mm: f64,
    pub required_radius_mm: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone)]
pub struct RibbonCohesionViolation {
    pub kind: &'static str,
    pub route: String,
    pub detail: String,
    pub at: Vec3,
}

#[derive(Debug, Clone)]
pub struct HarnessAuditReport {
    pub min_inter_route_gap_mm: f64,
    pub worst_pair: String,
    pub collisions: Vec<StrandCollision>,
    pub intra_ribbon_collisions: Vec<StrandCollision>,
    pub interleavings: Vec<RibbonInterleaving>,
    pub port_crossovers: Vec<PortCrossover>,
    pub overpasses: Vec<VerticalOverpass>,
    pub obstacle_hits: Vec<ObstacleHit>,
    pub orthogonality_violations: Vec<OrthogonalityViolation>,
    pub sweep_curvature_violations: Vec<SweepCurvatureViolation>,
    pub ribbon_cohesion_violations: Vec<RibbonCohesionViolation>,
}
fn angle_deg_between(a: Vec3, b: Vec3) -> f64 {
    let ua = normalize_default(a);
    let ub = normalize_default(b);
    clamp(dot(ua, ub), -1.0, 1.0).acos().to_degrees()
}

fn audit_orthogonality(routes: &[SolvedRoute], max_deg: f64) -> Vec<OrthogonalityViolation> {
    let mut violations = Vec::new();
    for route in routes {
        let start_dir = normalize_default(route.spec.start.exit_dir);
        let end_dir = normalize_default(route.spec.end.exit_dir);
        for s in &route.strands {
            let pts = &s.points;
            if pts.len() < 3 {
                continue;
            }
            let a0 = angle_deg_between(sub(pts[1], pts[0]), start_dir);
            if a0 > max_deg {
                violations.push(OrthogonalityViolation {
                    route: route.spec.name.clone(),
                    strand: s.label.clone(),
                    end_kind: "start",
                    angle_deg: round2(a0),
                    at: round_pt(s.start_face),
                });
            }
            let n = pts.len();
            let b0 = angle_deg_between(sub(pts[n - 2], pts[n - 1]), end_dir);
            if b0 > max_deg {
                violations.push(OrthogonalityViolation {
                    route: route.spec.name.clone(),
                    strand: s.label.clone(),
                    end_kind: "end",
                    angle_deg: round2(b0),
                    at: round_pt(s.end_face),
                });
            }
        }
    }
    violations
}
pub fn audit_harness_routing(routes: &[SolvedRoute], bvh: Option<&Bvh>) -> HarnessAuditReport {
    let mut collisions = Vec::new();
    let mut interleavings = Vec::new();
    let mut port_crossovers = Vec::new();
    let mut overpasses = Vec::new();

    let boxes: Vec<Aabb> = routes.iter().map(route_box).collect();
    let sheets: Vec<Vec<[Vec3; 3]>> = routes.iter().map(ribbon_sheet_triangles).collect();

    let mut min_inter_route_gap_mm = f64::INFINITY;
    let mut worst_pair = "none".to_string();
    let mut bad_pair_keys: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut pair_gap_map: BTreeMap<(usize, usize), (f64, Vec3)> = BTreeMap::new();

    for a in 0..routes.len() {
        let r_a = &routes[a];
        for b in (a + 1)..routes.len() {
            let r_b = &routes[b];
            if !aabb_overlap(&boxes[a], &boxes[b]) {
                continue;
            }
            let splits = shared_split_points(r_a, r_b, 2.0);
            let mut best_pair_gap = f64::INFINITY;
            let mut best_pair_at = [0.0, 0.0, 0.0];
            let mut worst_collision: Option<StrandCollision> = None;

            for s_a in &r_a.strands {
                let box_a = polyline_aabb(&s_a.points, s_a.diameter * 0.5 + 2.0);
                for s_b in &r_b.strands {
                    let box_b = polyline_aabb(&s_b.points, s_b.diameter * 0.5 + 2.0);
                    if !aabb_overlap(&box_a, &box_b) {
                        continue;
                    }
                    let r_sum = 0.5 * (s_a.diameter + s_b.diameter);
                    for i in 0..s_a.points.len().saturating_sub(1) {
                        let p0 = s_a.points[i];
                        let p1 = s_a.points[i + 1];
                        let p_mid = lerp(p0, p1, 0.5);
                        if !splits.is_empty() && near_any(p_mid, &splits, 6.0) {
                            continue;
                        }
                        for j in 0..s_b.points.len().saturating_sub(1) {
                            let q0 = s_b.points[j];
                            let q1 = s_b.points[j + 1];
                            let q_mid = lerp(q0, q1, 0.5);
                            if !splits.is_empty() && near_any(q_mid, &splits, 6.0) {
                                continue;
                            }
                            let hit = segment_segment_closest(p0, p1, q0, q1);
                            let gap = hit.dist_sq.sqrt() - r_sum;
                            let mid = [
                                (hit.cp[0] + hit.cq[0]) * 0.5,
                                (hit.cp[1] + hit.cq[1]) * 0.5,
                                (hit.cp[2] + hit.cq[2]) * 0.5,
                            ];
                            if gap < best_pair_gap {
                                best_pair_gap = gap;
                                best_pair_at = mid;
                            }
                            if gap < min_inter_route_gap_mm {
                                min_inter_route_gap_mm = gap;
                                worst_pair = format!(
                                    "{}:{} vs {}:{}",
                                    r_a.spec.name, s_a.label, r_b.spec.name, s_b.label
                                );
                            }
                            if gap < -0.05
                                && worst_collision.as_ref().is_none_or(|w| gap < w.gap_mm)
                            {
                                worst_collision = Some(StrandCollision {
                                    route_a: r_a.spec.name.clone(),
                                    strand_a: s_a.label.clone(),
                                    route_b: r_b.spec.name.clone(),
                                    strand_b: s_b.label.clone(),
                                    gap_mm: round2(gap),
                                    at: round_pt(mid),
                                });
                            }
                        }
                    }
                }
            }

            if best_pair_gap < f64::INFINITY {
                pair_gap_map.insert((a, b), (best_pair_gap, best_pair_at));
            }
            if let Some(wc) = worst_collision {
                collisions.push(wc);
                bad_pair_keys.insert((a, b));
            }

            let mut check_pierce = |piercer_idx: usize, ribbon_idx: usize| {
                let tris = &sheets[ribbon_idx];
                if tris.is_empty() {
                    return;
                }
                let piercer = &routes[piercer_idx];
                let ribbon = &routes[ribbon_idx];
                for s_a in &piercer.strands {
                    let mut hit_found = false;
                    for i in 0..s_a.points.len().saturating_sub(1) {
                        if hit_found {
                            break;
                        }
                        let p0 = s_a.points[i];
                        let p1 = s_a.points[i + 1];
                        if !splits.is_empty()
                            && (near_any(p0, &splits, 3.0) || near_any(p1, &splits, 3.0))
                        {
                            continue;
                        }
                        for tri in tris {
                            if let Some((_, pt)) =
                                segment_triangle_hit(p0, p1, tri[0], tri[1], tri[2])
                            {
                                if !splits.is_empty() && near_any(pt, &splits, 3.0) {
                                    continue;
                                }
                                interleavings.push(RibbonInterleaving {
                                    piercing_route: piercer.spec.name.clone(),
                                    strand: s_a.label.clone(),
                                    pierced_ribbon: ribbon.spec.name.clone(),
                                    at: round_pt(pt),
                                });
                                bad_pair_keys.insert((a, b));
                                hit_found = true;
                                break;
                            }
                        }
                    }
                }
            };
            check_pierce(a, b);
            check_pierce(b, a);

            let allowed_overpass = r_a.spec.allow_overpass_with.contains(&r_b.spec.name)
                || r_b.spec.allow_overpass_with.contains(&r_a.spec.name);
            if r_a.spec.group == r_b.spec.group {
                let mut crossed_at_port = false;
                for (end_kind, from_end) in [("start", false), ("end", true)] {
                    if allowed_overpass {
                        continue;
                    }
                    let cp_a = if from_end {
                        &r_a.spec.end
                    } else {
                        &r_a.spec.start
                    };
                    let cp_b = if from_end {
                        &r_b.spec.end
                    } else {
                        &r_b.spec.start
                    };
                    let n_a = normalize_default(cp_a.exit_dir);
                    let n_b = normalize_default(cp_b.exit_dir);
                    if dot(n_a, n_b) <= 0.95 {
                        continue;
                    }
                    let diff = sub(cp_b.pos, cp_a.pos);
                    let height_off = dot(diff, n_a).abs();
                    let u = any_perpendicular(n_a);
                    let v = normalize_default(cross(n_a, u));
                    let du = dot(diff, u);
                    let dv = dot(diff, v);
                    let planar_dist = du.hypot(dv);
                    if planar_dist >= 25.0 || height_off >= 6.0 {
                        continue;
                    }

                    let segs_a = prefix_within_arc(&r_a.nodes, from_end, 70.0);
                    let segs_b = prefix_within_arc(&r_b.nodes, from_end, 70.0);
                    let mut found = false;
                    for i in 0..segs_a.len().saturating_sub(1) {
                        if found {
                            break;
                        }
                        let (p0, p1) = (segs_a[i], segs_a[i + 1]);
                        let p_mid = lerp(p0, p1, 0.5);
                        if dist(p_mid, cp_a.pos) <= 2.0 || dist(p_mid, cp_b.pos) <= 2.0 {
                            continue;
                        }
                        let a0u = dot(sub(p0, cp_a.pos), u);
                        let a0v = dot(sub(p0, cp_a.pos), v);
                        let a1u = dot(sub(p1, cp_a.pos), u);
                        let a1v = dot(sub(p1, cp_a.pos), v);
                        for j in 0..segs_b.len().saturating_sub(1) {
                            let (q0, q1) = (segs_b[j], segs_b[j + 1]);
                            let q_mid = lerp(q0, q1, 0.5);
                            if dist(q_mid, cp_a.pos) <= 2.0 || dist(q_mid, cp_b.pos) <= 2.0 {
                                continue;
                            }
                            let b0u = dot(sub(q0, cp_a.pos), u);
                            let b0v = dot(sub(q0, cp_a.pos), v);
                            let b1u = dot(sub(q1, cp_a.pos), u);
                            let b1v = dot(sub(q1, cp_a.pos), v);
                            if let Some((s, t)) =
                                seg2d_intersect(a0u, a0v, a1u, a1v, b0u, b0v, b1u, b1v)
                            {
                                let at_a = lerp(p0, p1, s);
                                let at_b = lerp(q0, q1, t);
                                let v_gap = dot(sub(at_b, at_a), n_a).abs();
                                if v_gap >= 12.0 {
                                    continue;
                                }
                                port_crossovers.push(PortCrossover {
                                    route_a: r_a.spec.name.clone(),
                                    route_b: r_b.spec.name.clone(),
                                    end_kind,
                                    at_a: round_pt(at_a),
                                    at_b: round_pt(at_b),
                                    vertical_gap_mm: round2(v_gap),
                                });
                                bad_pair_keys.insert((a, b));
                                crossed_at_port = true;
                                found = true;
                                break;
                            }
                        }
                    }
                }

                if !crossed_at_port && !bad_pair_keys.contains(&(a, b)) {
                    let mut found_overpass = false;
                    for i in 0..r_a.nodes.len().saturating_sub(1) {
                        if found_overpass {
                            break;
                        }
                        let (p0, p1) = (r_a.nodes[i], r_a.nodes[i + 1]);
                        let p_mid = lerp(p0, p1, 0.5);
                        if !splits.is_empty() && near_any(p_mid, &splits, 6.0) {
                            continue;
                        }
                        for j in 0..r_b.nodes.len().saturating_sub(1) {
                            let (q0, q1) = (r_b.nodes[j], r_b.nodes[j + 1]);
                            let q_mid = lerp(q0, q1, 0.5);
                            if !splits.is_empty() && near_any(q_mid, &splits, 6.0) {
                                continue;
                            }
                            if let Some((s, t)) = seg2d_intersect(
                                p0[0], p0[1], p1[0], p1[1], q0[0], q0[1], q1[0], q1[1],
                            ) {
                                let z_a = p0[2] + (p1[2] - p0[2]) * s;
                                let z_b = q0[2] + (q1[2] - q0[2]) * t;
                                if (z_a - z_b).abs() < 15.0 {
                                    let min_gap_mm = pair_gap_map.get(&(a, b)).map_or_else(
                                        || round2((z_a - z_b).abs()),
                                        |(g, _)| round2(*g),
                                    );
                                    let at = [
                                        p0[0] + (p1[0] - p0[0]) * s,
                                        p0[1] + (p1[1] - p0[1]) * s,
                                        (z_a + z_b) * 0.5,
                                    ];
                                    overpasses.push(VerticalOverpass {
                                        route_a: r_a.spec.name.clone(),
                                        route_b: r_b.spec.name.clone(),
                                        min_gap_mm,
                                        at: round_pt(at),
                                    });
                                    found_overpass = true;
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let obstacle_hits = audit_obstacles(routes, bvh);
    let intra_ribbon_collisions = audit_intra_ribbon(routes);
    let ribbon_cohesion_violations = audit_ribbon_cohesion(routes);
    let orthogonality_violations = audit_orthogonality(routes, 3.0);
    let sweep_curvature_violations: Vec<SweepCurvatureViolation> = routes
        .par_iter()
        .flat_map_iter(|route| {
            route.strands.iter().filter_map(|s| {
                let required_radius_mm = s.diameter * 0.85;
                let curv = evaluate_cubic_spline_curvature(&s.points, 12);
                (curv.min_radius_mm < required_radius_mm).then(|| SweepCurvatureViolation {
                    route: route.spec.name.clone(),
                    strand: s.label.clone(),
                    min_radius_mm: round2(curv.min_radius_mm),
                    required_radius_mm: round2(required_radius_mm),
                    at: round_pt(curv.worst_at),
                })
            })
        })
        .collect();

    HarnessAuditReport {
        min_inter_route_gap_mm: if min_inter_route_gap_mm.is_infinite() {
            99.0
        } else {
            round2(min_inter_route_gap_mm)
        },
        worst_pair,
        collisions,
        intra_ribbon_collisions,
        interleavings,
        port_crossovers,
        overpasses,
        obstacle_hits,
        orthogonality_violations,
        sweep_curvature_violations,
        ribbon_cohesion_violations,
    }
}
