use std::collections::BTreeSet;

use super::ribbon::{is_ribbon_station_bvh_safe, ribbon_strand_pos};
use super::ribbon_guard::ensure_ribbon_sweep_safe_spline;
use super::strand::is_bvh_safe_segment_pt;
use super::strand_guard::ensure_sweep_safe_spline;
use super::types::{RibbonSpine, SolvedRoute, SolverState};
use crate::bvh::Bvh;
use crate::math3d::{
    Vec3, add, add_scaled, any_perpendicular, dist, lerp, normalize, normalize_default,
    project_orthogonal, segment_segment_closest, sub,
};
use crate::spline::sample_cubic_spline;

fn strand_aabb(pts: &[Vec3], pad: f64) -> [f64; 6] {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut min_z = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut max_z = f64::NEG_INFINITY;
    for p in pts {
        min_x = min_x.min(p[0]);
        min_y = min_y.min(p[1]);
        min_z = min_z.min(p[2]);
        max_x = max_x.max(p[0]);
        max_y = max_y.max(p[1]);
        max_z = max_z.max(p[2]);
    }
    [
        min_x - pad,
        min_y - pad,
        min_z - pad,
        max_x + pad,
        max_y + pad,
        max_z + pad,
    ]
}

#[inline]
fn aabbs_touch(a: &[f64; 6], b: &[f64; 6]) -> bool {
    a[0] <= b[3] && a[3] >= b[0] && a[1] <= b[4] && a[4] >= b[1] && a[2] <= b[5] && a[5] >= b[2]
}

pub(crate) fn separate_final_strands(
    routes: &mut [SolvedRoute],
    states: &mut [SolverState],
    spines: &mut [Option<RibbonSpine>],
    bvh: Option<&Bvh>,
) {
    let target_gap = 0.25;

    let try_push_single = |pts: &mut [Vec3],
                           idx: usize,
                           delta: Vec3,
                           start_face: Vec3,
                           end_face: Vec3,
                           st_ref: &SolverState,
                           clr: f64|
     -> bool {
        let cand = add(pts[idx], delta);
        if !is_bvh_safe_segment_pt(
            cand,
            pts[idx - 1],
            pts[idx + 1],
            start_face,
            end_face,
            bvh,
            st_ref,
            clr - 0.05,
        ) {
            return false;
        }
        pts[idx] = cand;
        true
    };

    let try_push_ribbon_station = |r_idx: usize,
                                   knot_idx: usize,
                                   delta: Vec3,
                                   clr: f64,
                                   routes: &mut [SolvedRoute],
                                   states: &[SolverState],
                                   spines: &mut [Option<RibbonSpine>]|
     -> bool {
        let Some(spine) = spines[r_idx].as_mut() else {
            return false;
        };
        if knot_idx < 2 {
            return false;
        }
        let s_idx = knot_idx - 2;
        let k_len = spine.interior_center.len();
        if s_idx >= k_len {
            return false;
        }
        let st = &states[r_idx];
        let m = spine.start_faces.len();
        let start_center = lerp(spine.start_faces[0], spine.start_faces[m - 1], 0.5);
        let end_center = lerp(spine.end_faces[0], spine.end_faces[m - 1], 0.5);
        let cand_c = add(spine.interior_center[s_idx], delta);
        let (prev_c, prev_d1, prev_p) = if s_idx > 0 {
            (
                spine.interior_center[s_idx - 1],
                spine.interior_d1[s_idx - 1],
                spine.interior_pitch[s_idx - 1],
            )
        } else {
            (
                add_scaled(start_center, st.start_dir, spine.lead_start_mm),
                spine.start_row,
                spine.start_pitch,
            )
        };
        let (next_c, next_d1, next_p) = if s_idx + 1 < k_len {
            (
                spine.interior_center[s_idx + 1],
                spine.interior_d1[s_idx + 1],
                spine.interior_pitch[s_idx + 1],
            )
        } else {
            (
                add_scaled(end_center, st.end_dir, spine.lead_end_mm),
                spine.end_row,
                spine.end_pitch,
            )
        };
        let tang = normalize(sub(next_c, prev_c), [0.0, 0.0, 1.0]);
        let cand_d1 = normalize(
            project_orthogonal(spine.interior_d1[s_idx], tang),
            spine.interior_d1[s_idx],
        );
        if !is_ribbon_station_bvh_safe(
            cand_c,
            cand_d1,
            spine.interior_pitch[s_idx],
            prev_c,
            prev_d1,
            prev_p,
            next_c,
            next_d1,
            next_p,
            m,
            &spine.start_faces,
            &spine.end_faces,
            bvh,
            st,
            clr - 0.05,
        ) {
            return false;
        }
        spine.interior_center[s_idx] = cand_c;
        spine.interior_d1[s_idx] = cand_d1;
        let pitch_s = spine.interior_pitch[s_idx];
        for (k, strand) in routes[r_idx].strands.iter_mut().enumerate().take(m) {
            strand.points[knot_idx] = ribbon_strand_pos(cand_c, cand_d1, pitch_s, k, m);
        }
        true
    };

    for _ in 0..3 {
        let mut modified_routes: BTreeSet<usize> = BTreeSet::new();

        for a in 0..routes.len() {
            if spines[a].is_none() {
                continue;
            }
            let m = routes[a].strands.len();
            let subs = 3usize;
            let sampled: Vec<Vec<Vec3>> = routes[a]
                .strands
                .iter()
                .map(|s| sample_cubic_spline(&s.points, subs, false))
                .collect();
            let clear_a =
                states[a].spec.strand_od * 0.5 + states[a].spec.clearance_margin.unwrap_or(0.35);
            let mut bad_stations: Vec<usize> = Vec::new();
            for si in 0..m {
                let s_a = &routes[a].strands[si];
                for sj in (si + 1)..m {
                    let s_b = &routes[a].strands[sj];
                    let r_sum = 0.5 * (s_a.diameter + s_b.diameter);
                    for i in 0..sampled[si].len().saturating_sub(1) {
                        for j in 0..sampled[sj].len().saturating_sub(1) {
                            if i.abs_diff(j) < subs && sj == si + 1 {
                                continue;
                            }
                            let hit = segment_segment_closest(
                                sampled[si][i],
                                sampled[si][i + 1],
                                sampled[sj][j],
                                sampled[sj][j + 1],
                            );
                            if hit.dist_sq.sqrt() - r_sum < -0.02 {
                                let k_a = i / subs;
                                let k_b = j / subs;
                                if k_a >= 2 && k_a + 3 <= s_a.points.len() {
                                    bad_stations.push(k_a);
                                }
                                if k_b >= 2 && k_b + 3 <= s_b.points.len() {
                                    bad_stations.push(k_b);
                                }
                            }
                        }
                    }
                }
            }
            bad_stations.sort_unstable();
            bad_stations.dedup();
            if !bad_stations.is_empty() {
                let (k_len, start_center, end_center, lead_s, lead_e) = {
                    let sp = spines[a].as_ref().unwrap();
                    (
                        sp.interior_center.len(),
                        lerp(sp.start_faces[0], sp.start_faces[m - 1], 0.5),
                        lerp(sp.end_faces[0], sp.end_faces[m - 1], 0.5),
                        sp.lead_start_mm,
                        sp.lead_end_mm,
                    )
                };
                for knot_idx in bad_stations {
                    let s_idx = knot_idx - 2;
                    let delta = {
                        let sp = spines[a].as_ref().unwrap();
                        let prev_c = if s_idx > 0 {
                            sp.interior_center[s_idx - 1]
                        } else {
                            add_scaled(start_center, states[a].start_dir, lead_s)
                        };
                        let next_c = if s_idx + 1 < k_len {
                            sp.interior_center[s_idx + 1]
                        } else {
                            add_scaled(end_center, states[a].end_dir, lead_e)
                        };
                        let mid_c = lerp(prev_c, next_c, 0.5);
                        sub(
                            lerp(sp.interior_center[s_idx], mid_c, 0.35),
                            sp.interior_center[s_idx],
                        )
                    };
                    if try_push_ribbon_station(a, knot_idx, delta, clear_a, routes, states, spines)
                    {
                        modified_routes.insert(a);
                    }
                }
            }
        }

        for _ in 0..12 {
            let mut any_moved = false;
            for a in 0..routes.len() {
                let is_rib_a = spines[a].is_some();
                for b in (a + 1)..routes.len() {
                    let is_rib_b = spines[b].is_some();
                    let mut splits = Vec::new();
                    for pa in [routes[a].spec.start.pos, routes[a].spec.end.pos] {
                        for pb in [routes[b].spec.start.pos, routes[b].spec.end.pos] {
                            if dist(pa, pb) <= 2.0 {
                                splits.push(lerp(pa, pb, 0.5));
                            }
                        }
                    }
                    let near_split =
                        |pt: Vec3| -> bool { splits.iter().any(|&sp| dist(pt, sp) <= 6.0) };

                    let n_sa = routes[a].strands.len();
                    let n_sb = routes[b].strands.len();
                    for si in 0..n_sa {
                        let clear_a = routes[a].strands[si].diameter * 0.5
                            + routes[a].spec.clearance_margin.unwrap_or(0.35);
                        let a_len = routes[a].strands[si].points.len();
                        let a_start_lock = 2usize;
                        let a_end_lock = a_len.saturating_sub(3);
                        let box_a = strand_aabb(
                            &routes[a].strands[si].points,
                            routes[a].strands[si].diameter * 0.5 + 1.5,
                        );
                        for sj in 0..n_sb {
                            let box_b = strand_aabb(
                                &routes[b].strands[sj].points,
                                routes[b].strands[sj].diameter * 0.5 + 1.5,
                            );
                            if !aabbs_touch(&box_a, &box_b) {
                                continue;
                            }
                            let clear_b = routes[b].strands[sj].diameter * 0.5
                                + routes[b].spec.clearance_margin.unwrap_or(0.35);
                            let b_len = routes[b].strands[sj].points.len();
                            let b_start_lock = 2usize;
                            let b_end_lock = b_len.saturating_sub(3);
                            let r_sum = 0.5
                                * (routes[a].strands[si].diameter + routes[b].strands[sj].diameter);

                            for i in 0..a_len.saturating_sub(1) {
                                let p0 = routes[a].strands[si].points[i];
                                let p1 = routes[a].strands[si].points[i + 1];
                                if !splits.is_empty() && near_split(lerp(p0, p1, 0.5)) {
                                    continue;
                                }
                                let a_can0 = i >= a_start_lock && i <= a_end_lock;
                                let a_can1 = i + 1 >= a_start_lock && i < a_end_lock;
                                for j in 0..b_len.saturating_sub(1) {
                                    let q0 = routes[b].strands[sj].points[j];
                                    let q1 = routes[b].strands[sj].points[j + 1];
                                    if !splits.is_empty() && near_split(lerp(q0, q1, 0.5)) {
                                        continue;
                                    }
                                    let b_can0 = j >= b_start_lock && j <= b_end_lock;
                                    let b_can1 = j + 1 >= b_start_lock && j < b_end_lock;
                                    if !a_can0 && !a_can1 && !b_can0 && !b_can1 {
                                        continue;
                                    }
                                    let p0 = routes[a].strands[si].points[i];
                                    let p1 = routes[a].strands[si].points[i + 1];
                                    let hit = segment_segment_closest(p0, p1, q0, q1);
                                    let d = hit.dist_sq.sqrt();
                                    let gap = d - r_sum;
                                    if gap >= target_gap {
                                        continue;
                                    }
                                    let a_movable = a_can0 || a_can1;
                                    let b_movable = b_can0 || b_can1;
                                    let push = (if a_movable && b_movable { 0.55 } else { 1.0 })
                                        * (target_gap - gap);
                                    let n_vec = if d > 1e-4 {
                                        normalize_default(sub(hit.cp, hit.cq))
                                    } else {
                                        any_perpendicular(normalize_default(sub(p1, p0)))
                                    };
                                    let d_a0 = [
                                        n_vec[0] * push * (1.0 - hit.s),
                                        n_vec[1] * push * (1.0 - hit.s),
                                        n_vec[2] * push * (1.0 - hit.s),
                                    ];
                                    let d_a1 = [
                                        n_vec[0] * push * hit.s,
                                        n_vec[1] * push * hit.s,
                                        n_vec[2] * push * hit.s,
                                    ];
                                    let d_b0 = [
                                        -n_vec[0] * push * (1.0 - hit.t),
                                        -n_vec[1] * push * (1.0 - hit.t),
                                        -n_vec[2] * push * (1.0 - hit.t),
                                    ];
                                    let d_b1 = [
                                        -n_vec[0] * push * hit.t,
                                        -n_vec[1] * push * hit.t,
                                        -n_vec[2] * push * hit.t,
                                    ];

                                    let mut push_end =
                                        |r_idx: usize,
                                         s_idx: usize,
                                         pt_idx: usize,
                                         delta: Vec3,
                                         is_rib: bool,
                                         clr: f64| {
                                            let ok = if is_rib {
                                                try_push_ribbon_station(
                                                    r_idx, pt_idx, delta, clr, routes, states,
                                                    spines,
                                                )
                                            } else {
                                                let sf = routes[r_idx].strands[s_idx].start_face;
                                                let ef = routes[r_idx].strands[s_idx].end_face;
                                                try_push_single(
                                                    &mut routes[r_idx].strands[s_idx].points,
                                                    pt_idx,
                                                    delta,
                                                    sf,
                                                    ef,
                                                    &states[r_idx],
                                                    clr,
                                                )
                                            };
                                            if ok {
                                                any_moved = true;
                                                modified_routes.insert(r_idx);
                                            }
                                        };
                                    if a_can0 {
                                        push_end(a, si, i, d_a0, is_rib_a, clear_a);
                                    }
                                    if a_can1 {
                                        push_end(a, si, i + 1, d_a1, is_rib_a, clear_a);
                                    }
                                    if b_can0 {
                                        push_end(b, sj, j, d_b0, is_rib_b, clear_b);
                                    }
                                    if b_can1 {
                                        push_end(b, sj, j + 1, d_b1, is_rib_b, clear_b);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if !any_moved {
                break;
            }
        }

        if modified_routes.is_empty() {
            break;
        }
        let mut mod_sorted: Vec<usize> = modified_routes.into_iter().collect();
        mod_sorted.sort_unstable();
        for r_idx in mod_sorted {
            let clear_r = states[r_idx].spec.strand_od * 0.5
                + states[r_idx].spec.clearance_margin.unwrap_or(0.35);
            if let Some(spine) = spines[r_idx].as_mut() {
                let guarded_strands =
                    ensure_ribbon_sweep_safe_spline(spine, bvh, &states[r_idx], clear_r);
                states[r_idx].lead_start_mm = spine.lead_start_mm;
                states[r_idx].lead_end_mm = spine.lead_end_mm;
                for (k, pts) in guarded_strands.into_iter().enumerate() {
                    routes[r_idx].strands[k].points = pts;
                }
            } else {
                let s = &mut routes[r_idx].strands[0];
                let mut interior_mid = if s.points.len() > 4 {
                    s.points[2..s.points.len() - 2].to_vec()
                } else {
                    Vec::new()
                };
                let (pts, ls, le) = ensure_sweep_safe_spline(
                    &mut interior_mid,
                    s.start_face,
                    s.end_face,
                    states[r_idx].start_dir,
                    states[r_idx].end_dir,
                    s.start_seat_mm,
                    s.end_seat_mm,
                    states[r_idx].lead_start_mm,
                    states[r_idx].lead_end_mm,
                    bvh,
                    &states[r_idx],
                    clear_r,
                );
                s.points = pts;
                states[r_idx].lead_start_mm = ls;
                states[r_idx].lead_end_mm = le;
            }
        }
    }
}
