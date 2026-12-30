use rayon::prelude::*;

use super::geom::{Aabb, aabb_overlap};
use super::{RibbonCohesionViolation, StrandCollision};
use crate::cosserat::SolvedRoute;
use crate::math3d::{
    Vec3, dist, lerp, resample_polyline_uniform, round_pt, round2, segment_segment_closest,
};
use crate::spec::RouteKind;
use crate::spline::sample_cubic_spline;

pub(crate) fn ribbon_sheet_triangles(route: &SolvedRoute) -> Vec<[Vec3; 3]> {
    if route.strands.len() < 2 {
        return Vec::new();
    }
    let count = route.nodes.len().max(24);
    let edge_a = resample_polyline_uniform(&route.strands[0].points, 1.0, Some(count));
    let edge_b = resample_polyline_uniform(&route.strands.last().unwrap().points, 1.0, Some(count));
    let mut tris = Vec::with_capacity((count - 1) * 2);
    for i in 0..(count - 1) {
        let (a0, b0, a1, b1) = (edge_a[i], edge_b[i], edge_a[i + 1], edge_b[i + 1]);
        tris.push([a0, b0, a1]);
        tris.push([b0, b1, a1]);
    }
    tris
}
pub struct RibbonCohesionInput<'a> {
    pub name: &'a str,
    pub strand_od: f64,
    pub strand_pitch: f64,
    pub start_pitch: f64,
    pub end_pitch: f64,
    pub start_seat_mm: f64,
    pub end_seat_mm: f64,
    pub strands: &'a [(&'a str, &'a [Vec3])],
}

pub fn audit_ribbon_geometry(input: &RibbonCohesionInput<'_>) -> Vec<RibbonCohesionViolation> {
    let m = input.strands.len();
    if m < 2 {
        return Vec::new();
    }
    let n0 = input.strands[0].1.len();
    for (label, pts) in &input.strands[1..] {
        if pts.len() != n0 {
            let counts: Vec<String> = input
                .strands
                .iter()
                .map(|(l, p)| format!("{l}={}", p.len()))
                .collect();
            let at = pts.first().copied().unwrap_or([0.0, 0.0, 0.0]);
            let _ = label;
            return vec![RibbonCohesionViolation {
                kind: "KNOT_COUNT_MISMATCH",
                route: input.name.to_string(),
                detail: format!(
                    "unequal knot counts across ribbon strands ({})",
                    counts.join(", ")
                ),
                at: round_pt(at),
            }];
        }
    }
    if n0 < 2 {
        return Vec::new();
    }

    let sampled: Vec<Vec<Vec3>> = input
        .strands
        .iter()
        .map(|(_, pts)| sample_cubic_spline(pts, 3, false))
        .collect();
    let l_len = sampled[0].len();
    let mut cum_len = vec![0.0f64; l_len];
    let mut centroids = vec![[0.0, 0.0, 0.0]; l_len];
    for idx in 0..l_len {
        let (mut cx, mut cy, mut cz) = (0.0, 0.0, 0.0);
        for s in &sampled {
            cx += s[idx][0];
            cy += s[idx][1];
            cz += s[idx][2];
        }
        centroids[idx] = [cx / m as f64, cy / m as f64, cz / m as f64];
        if idx > 0 {
            cum_len[idx] = cum_len[idx - 1] + dist(centroids[idx - 1], centroids[idx]);
        }
    }
    let total_len = cum_len[l_len - 1];
    let avg_lead_start: f64 = input
        .strands
        .iter()
        .map(|(_, pts)| dist(pts[0], pts[1]))
        .sum::<f64>()
        / m as f64;
    let avg_lead_end: f64 = input
        .strands
        .iter()
        .map(|(_, pts)| dist(pts[n0 - 2], pts[n0 - 1]))
        .sum::<f64>()
        / m as f64;
    let lead_start = (avg_lead_start - input.start_seat_mm).max(0.0);
    let lead_end = (avg_lead_end - input.end_seat_mm).max(0.0);
    let interior_len = (total_len - avg_lead_start - avg_lead_end).max(0.0);
    let max_fan_delta = (input.start_pitch - input.strand_pitch)
        .abs()
        .max((input.end_pitch - input.strand_pitch).abs());
    let fan_len = (interior_len * 0.45).min((max_fan_delta * (m - 1) as f64 * 2.4).max(8.0));

    let pitch_min = input.strand_od - 0.08;
    let bonded_pitch_max = input.strand_pitch + 0.25;
    let fan_pitch_max = input
        .start_pitch
        .max(input.end_pitch)
        .max(input.strand_pitch)
        + 0.40;
    let bonded_start = input.start_seat_mm + lead_start + fan_len + 4.0;
    let bonded_end = total_len - input.end_seat_mm - lead_end - fan_len - 4.0;
    let check_start = input.start_seat_mm + lead_start;
    let check_end = total_len - input.end_seat_mm - lead_end;

    let mut worst_pitch: Option<(f64, RibbonCohesionViolation)> = None;
    let mut worst_warp: Option<(f64, RibbonCohesionViolation)> = None;

    for (idx, &s_arc) in cum_len.iter().enumerate() {
        if s_arc < check_start || s_arc > check_end {
            continue;
        }
        let in_bonded = bonded_start <= bonded_end && s_arc >= bonded_start && s_arc <= bonded_end;
        let pitch_max = if in_bonded {
            bonded_pitch_max
        } else {
            fan_pitch_max
        };
        let zone = if in_bonded { "bonded" } else { "fan" };

        for k in 0..(m - 1) {
            let d = dist(sampled[k][idx], sampled[k + 1][idx]);
            let excess = if d < pitch_min {
                pitch_min - d
            } else if d > pitch_max {
                d - pitch_max
            } else {
                0.0
            };
            if excess > 0.0 && worst_pitch.as_ref().is_none_or(|(e, _)| excess > *e) {
                let mid = lerp(sampled[k][idx], sampled[k + 1][idx], 0.5);
                worst_pitch = Some((
                    excess,
                    RibbonCohesionViolation {
                        kind: "PITCH_DEVIATION",
                        route: input.name.to_string(),
                        detail: format!(
                            "{zone} adjacent pitch {}-{}={d:.2} mm outside [{pitch_min:.2}, {pitch_max:.2}] mm (s={s_arc:.1}/{total_len:.1})",
                            input.strands[k].0,
                            input.strands[k + 1].0
                        ),
                        at: round_pt(mid),
                    },
                ));
            }
        }

        if m >= 3 {
            let p0 = sampled[0][idx];
            let p_last = sampled[m - 1][idx];
            for (k, s_row) in sampled.iter().enumerate().take(m - 1).skip(1) {
                let expected = lerp(p0, p_last, k as f64 / (m - 1) as f64);
                let err = dist(s_row[idx], expected);
                if err > 0.35 && worst_warp.as_ref().is_none_or(|(e, _)| err > *e) {
                    worst_warp = Some((
                        err,
                        RibbonCohesionViolation {
                            kind: "CROSS_SECTION_WARP",
                            route: input.name.to_string(),
                            detail: format!(
                                "strand {} deviates {err:.2} mm from flat cross-section (max 0.35 mm, s={s_arc:.1}/{total_len:.1})",
                                input.strands[k].0
                            ),
                            at: round_pt(s_row[idx]),
                        },
                    ));
                }
            }
        }
    }

    let mut out = Vec::new();
    if let Some((_, v)) = worst_pitch {
        out.push(v);
    }
    if let Some((_, v)) = worst_warp {
        out.push(v);
    }
    out
}

pub fn audit_ribbon_cohesion(routes: &[SolvedRoute]) -> Vec<RibbonCohesionViolation> {
    let mut violations = Vec::new();
    for route in routes {
        if route.spec.kind != RouteKind::Ribbon || route.strands.len() < 2 {
            continue;
        }
        let strand_pitch = route
            .spec
            .strand_pitch
            .unwrap_or(route.spec.strand_od * 1.03);
        let refs: Vec<(&str, &[Vec3])> = route
            .strands
            .iter()
            .map(|s| (s.label.as_str(), s.points.as_slice()))
            .collect();
        violations.extend(audit_ribbon_geometry(&RibbonCohesionInput {
            name: &route.spec.name,
            strand_od: route.spec.strand_od,
            strand_pitch,
            start_pitch: route.spec.start.pin_pitch_mm.unwrap_or(strand_pitch),
            end_pitch: route.spec.end.pin_pitch_mm.unwrap_or(strand_pitch),
            start_seat_mm: route.strands[0].start_seat_mm,
            end_seat_mm: route.strands[0].end_seat_mm,
            strands: &refs,
        }));
    }
    violations
}

pub fn audit_intra_ribbon(routes: &[SolvedRoute]) -> Vec<StrandCollision> {
    let per_route: Vec<Vec<StrandCollision>> = routes
        .par_iter()
        .map(|route| {
            if route.strands.len() < 2 {
                return Vec::new();
            }
            let sampled: Vec<Vec<Vec3>> = route
                .strands
                .iter()
                .map(|s| sample_cubic_spline(&s.points, 3, false))
                .collect();
            let seg_boxes: Vec<Vec<Aabb>> = sampled
                .iter()
                .enumerate()
                .map(|(si, pts)| {
                    let pad = route.strands[si].diameter * 0.5 + 0.05;
                    (0..pts.len().saturating_sub(1))
                        .map(|i| {
                            let (p0, p1) = (pts[i], pts[i + 1]);
                            Aabb {
                                min_x: p0[0].min(p1[0]) - pad,
                                min_y: p0[1].min(p1[1]) - pad,
                                min_z: p0[2].min(p1[2]) - pad,
                                max_x: p0[0].max(p1[0]) + pad,
                                max_y: p0[1].max(p1[1]) + pad,
                                max_z: p0[2].max(p1[2]) + pad,
                            }
                        })
                        .collect()
                })
                .collect();

            let mut hits = Vec::new();
            for si in 0..route.strands.len() {
                let s_a = &route.strands[si];
                let pts_a = &sampled[si];
                let boxes_a = &seg_boxes[si];
                for sj in (si + 1)..route.strands.len() {
                    let s_b = &route.strands[sj];
                    let pts_b = &sampled[sj];
                    let boxes_b = &seg_boxes[sj];
                    let r_sum = 0.5 * (s_a.diameter + s_b.diameter);
                    let mut worst: Option<StrandCollision> = None;
                    for i in 0..pts_a.len().saturating_sub(1) {
                        for j in 0..pts_b.len().saturating_sub(1) {
                            if !aabb_overlap(&boxes_a[i], &boxes_b[j]) {
                                continue;
                            }
                            let hit = segment_segment_closest(
                                pts_a[i],
                                pts_a[i + 1],
                                pts_b[j],
                                pts_b[j + 1],
                            );
                            let gap = hit.dist_sq.sqrt() - r_sum;
                            if gap < -0.05 && worst.as_ref().is_none_or(|w| gap < w.gap_mm) {
                                let mid = [
                                    (hit.cp[0] + hit.cq[0]) * 0.5,
                                    (hit.cp[1] + hit.cq[1]) * 0.5,
                                    (hit.cp[2] + hit.cq[2]) * 0.5,
                                ];
                                worst = Some(StrandCollision {
                                    route_a: route.spec.name.clone(),
                                    strand_a: s_a.label.clone(),
                                    route_b: route.spec.name.clone(),
                                    strand_b: s_b.label.clone(),
                                    gap_mm: round2(gap),
                                    at: round_pt(mid),
                                });
                            }
                        }
                    }
                    if let Some(w) = worst {
                        hits.push(w);
                    }
                }
            }
            hits
        })
        .collect();
    per_route.into_iter().flatten().collect()
}
