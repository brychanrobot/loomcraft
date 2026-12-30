use std::collections::BTreeMap;

use rayon::prelude::*;

use super::ObstacleHit;
use crate::bvh::{Bvh, build_skip_mask, segment_hits_bvh, signed_distance_to_bvh};
use crate::cosserat::{SolvedRoute, SolvedStrand};
use crate::math3d::{Vec3, dist, lerp, round_pt, round2};

fn is_excluded_for_audit(pt: Vec3, route: &SolvedRoute, strand: &SolvedStrand) -> bool {
    let excl_r = route.spec.endpoint_clear_radius.unwrap_or(3.5);
    if dist(pt, strand.start_face) <= excl_r.max(strand.start_seat_mm + 0.8)
        || dist(pt, strand.end_face) <= excl_r.max(strand.end_seat_mm + 0.8)
    {
        return true;
    }
    for s in &route.spec.exclude_spheres {
        if dist(pt, s.center) <= s.radius {
            return true;
        }
    }
    for b in &route.spec.exclude_boxes {
        if pt[0] >= b.min[0]
            && pt[0] <= b.max[0]
            && pt[1] >= b.min[1]
            && pt[1] <= b.max[1]
            && pt[2] >= b.min[2]
            && pt[2] <= b.max[2]
        {
            return true;
        }
    }
    false
}
pub fn audit_obstacles(routes: &[SolvedRoute], bvh: Option<&Bvh>) -> Vec<ObstacleHit> {
    let Some(bvh) = bvh else {
        return Vec::new();
    };
    let per_route: Vec<Vec<ObstacleHit>> = routes
        .par_iter()
        .map(|route| {
            if route.spec.skip_bvh {
                return Vec::new();
            }
            let skip_mask = build_skip_mask(bvh, Some(&route.spec.skip_sources));
            let mut worst_by_key: BTreeMap<(&'static str, String), ObstacleHit> = BTreeMap::new();
            let mut record = |hit: ObstacleHit| {
                let key = (hit.kind, hit.source.clone());
                let replace = worst_by_key
                    .get(&key)
                    .is_none_or(|prev| hit.depth_mm > prev.depth_mm);
                if replace {
                    worst_by_key.insert(key, hit);
                }
            };
            for strand in &route.strands {
                let half_od = strand.diameter * 0.5;
                for i in 0..strand.points.len().saturating_sub(1) {
                    let p0 = strand.points[i];
                    let p1 = strand.points[i + 1];
                    let seg_len = dist(p0, p1);
                    let mid = lerp(p0, p1, 0.5);
                    if !is_excluded_for_audit(mid, route, strand)
                        && let Some(punch) = segment_hits_bvh(bvh, p0, p1, skip_mask.as_deref())
                        && !is_excluded_for_audit(punch.point, route, strand)
                    {
                        record(ObstacleHit {
                            kind: "WALL_PUNCH",
                            route: route.spec.name.clone(),
                            strand: strand.label.clone(),
                            source: punch.source,
                            depth_mm: 0.0,
                            at: round_pt(punch.point),
                        });
                    }
                    let steps = (seg_len / 0.75).ceil().max(1.0) as usize;
                    for k in 0..=steps {
                        if i > 0 && k == 0 {
                            continue;
                        }
                        let pt = lerp(p0, p1, k as f64 / steps as f64);
                        if is_excluded_for_audit(pt, route, strand) {
                            continue;
                        }
                        let Some(hit) = signed_distance_to_bvh(bvh, pt, 10.0, skip_mask.as_deref())
                        else {
                            continue;
                        };
                        let clr = hit.signed_dist - half_od;
                        if clr < -0.05 {
                            record(ObstacleHit {
                                kind: "BODY_PENETRATION",
                                route: route.spec.name.clone(),
                                strand: strand.label.clone(),
                                source: hit.source,
                                depth_mm: round2(-clr),
                                at: round_pt(pt),
                            });
                        }
                    }
                }
            }
            worst_by_key.into_values().collect()
        })
        .collect();

    let mut out: Vec<ObstacleHit> = per_route.into_iter().flatten().collect();
    out.sort_by(|a, b| {
        if a.kind != b.kind {
            if a.kind == "WALL_PUNCH" {
                std::cmp::Ordering::Less
            } else {
                std::cmp::Ordering::Greater
            }
        } else {
            b.depth_mm
                .total_cmp(&a.depth_mm)
                .then_with(|| a.route.cmp(&b.route))
                .then_with(|| a.source.cmp(&b.source))
        }
    });
    out
}
