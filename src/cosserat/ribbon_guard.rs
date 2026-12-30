use super::ribbon::{assemble_ribbon_strands, is_ribbon_station_bvh_safe};
use super::types::{RibbonSpine, SolverState};
use crate::bvh::Bvh;
use crate::math3d::{Vec3, add_scaled, len, lerp, normalize, project_orthogonal, sub};
use crate::spline::{evaluate_cubic_spline_curvature, min_safe_pipe_radius};

pub(crate) fn worst_ribbon_curvature(strands: &[Vec<Vec3>]) -> (f64, usize) {
    let mut min_radius_mm = f64::INFINITY;
    let mut worst_span_idx = 0usize;
    for pts in strands {
        let curv = evaluate_cubic_spline_curvature(pts, 12);
        if curv.min_radius_mm < min_radius_mm {
            min_radius_mm = curv.min_radius_mm;
            worst_span_idx = curv.worst_span_idx;
        }
    }
    (min_radius_mm, worst_span_idx)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn reortho_ribbon_d1_around(
    interior_center: &[Vec3],
    interior_d1: &mut [Vec3],
    start_center: Vec3,
    end_center: Vec3,
    start_dir: Vec3,
    end_dir: Vec3,
    lead_start_mm: f64,
    lead_end_mm: f64,
    idx_lo: isize,
    idx_hi: isize,
) {
    let n = interior_center.len();
    if n == 0 {
        return;
    }
    let lo = idx_lo.max(0) as usize;
    let hi = idx_hi.min(n as isize - 1).max(0) as usize;
    let start_lead_pt = add_scaled(start_center, start_dir, lead_start_mm);
    let end_lead_pt = add_scaled(end_center, end_dir, lead_end_mm);
    for i in lo..=hi {
        let prev_pt = if i > 0 {
            interior_center[i - 1]
        } else {
            start_lead_pt
        };
        let next_pt = if i + 1 < n {
            interior_center[i + 1]
        } else {
            end_lead_pt
        };
        let tang = normalize(sub(next_pt, prev_pt), [0.0, 0.0, 1.0]);
        interior_d1[i] = normalize(project_orthogonal(interior_d1[i], tang), interior_d1[i]);
    }
}

pub(crate) fn ensure_ribbon_sweep_safe_spline(
    spine: &mut RibbonSpine,
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) -> Vec<Vec<Vec3>> {
    let m = spine.start_faces.len();
    let start_center = lerp(spine.start_faces[0], spine.start_faces[m - 1], 0.5);
    let end_center = lerp(spine.end_faces[0], spine.end_faces[m - 1], 0.5);
    let safe_r = min_safe_pipe_radius(st.spec.strand_od);
    let start_lead_idx = 1usize;
    let lead_floor = (st.spec.strand_od * 0.58).max(0.65);

    let mut strands = assemble_ribbon_strands(
        &spine.interior_center,
        &spine.interior_d1,
        &spine.interior_pitch,
        &spine.start_faces,
        &spine.end_faces,
        st.start_dir,
        st.end_dir,
        spine.seat_start_mm,
        spine.seat_end_mm,
        spine.lead_start_mm,
        spine.lead_end_mm,
    );

    for _ in 0..28 {
        let (min_r, span) = worst_ribbon_curvature(&strands);
        if min_r >= safe_r {
            break;
        }
        let k_len = spine.interior_center.len();
        if k_len == 0 {
            break;
        }
        let end_lead_idx = k_len + 2;
        let mut improved = false;

        let try_mutate = |spine: &mut RibbonSpine,
                          strands: &mut Vec<Vec<Vec3>>,
                          next_lead_s: f64,
                          next_lead_e: f64,
                          changes: &[(usize, Vec3)]|
         -> bool {
            let saved_c: Vec<Vec3> = changes
                .iter()
                .map(|&(idx, _)| spine.interior_center[idx])
                .collect();
            let saved_d1 = spine.interior_d1.clone();
            let mut min_idx = usize::MAX;
            let mut max_idx = 0usize;
            for &(idx, c) in changes {
                spine.interior_center[idx] = c;
                min_idx = min_idx.min(idx);
                max_idx = max_idx.max(idx);
            }
            reortho_ribbon_d1_around(
                &spine.interior_center,
                &mut spine.interior_d1,
                start_center,
                end_center,
                st.start_dir,
                st.end_dir,
                next_lead_s,
                next_lead_e,
                min_idx as isize - 1,
                max_idx as isize + 1,
            );

            let mut ok = true;
            for &(idx, _) in changes {
                let (prev_c, prev_d1, prev_p) = if idx > 0 {
                    (
                        spine.interior_center[idx - 1],
                        spine.interior_d1[idx - 1],
                        spine.interior_pitch[idx - 1],
                    )
                } else {
                    (
                        add_scaled(start_center, st.start_dir, next_lead_s),
                        spine.start_row,
                        spine.start_pitch,
                    )
                };
                let (next_c, next_d1, next_p) = if idx + 1 < spine.interior_center.len() {
                    (
                        spine.interior_center[idx + 1],
                        spine.interior_d1[idx + 1],
                        spine.interior_pitch[idx + 1],
                    )
                } else {
                    (
                        add_scaled(end_center, st.end_dir, next_lead_e),
                        spine.end_row,
                        spine.end_pitch,
                    )
                };
                if !is_ribbon_station_bvh_safe(
                    spine.interior_center[idx],
                    spine.interior_d1[idx],
                    spine.interior_pitch[idx],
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
                    clear_r,
                ) {
                    ok = false;
                    break;
                }
            }
            if ok && (next_lead_s - spine.lead_start_mm).abs() > 0.0 {
                let next_lead_pt = add_scaled(start_center, st.start_dir, next_lead_s);
                if !is_ribbon_station_bvh_safe(
                    next_lead_pt,
                    spine.start_row,
                    spine.start_pitch,
                    start_center,
                    spine.start_row,
                    spine.start_pitch,
                    spine.interior_center[0],
                    spine.interior_d1[0],
                    spine.interior_pitch[0],
                    m,
                    &spine.start_faces,
                    &spine.end_faces,
                    bvh,
                    st,
                    clear_r,
                ) {
                    ok = false;
                }
            }
            if ok && (next_lead_e - spine.lead_end_mm).abs() > 0.0 {
                let next_lead_pt = add_scaled(end_center, st.end_dir, next_lead_e);
                let last = spine.interior_center.len() - 1;
                if !is_ribbon_station_bvh_safe(
                    next_lead_pt,
                    spine.end_row,
                    spine.end_pitch,
                    spine.interior_center[last],
                    spine.interior_d1[last],
                    spine.interior_pitch[last],
                    end_center,
                    spine.end_row,
                    spine.end_pitch,
                    m,
                    &spine.start_faces,
                    &spine.end_faces,
                    bvh,
                    st,
                    clear_r,
                ) {
                    ok = false;
                }
            }
            if ok {
                let test_strands = assemble_ribbon_strands(
                    &spine.interior_center,
                    &spine.interior_d1,
                    &spine.interior_pitch,
                    &spine.start_faces,
                    &spine.end_faces,
                    st.start_dir,
                    st.end_dir,
                    spine.seat_start_mm,
                    spine.seat_end_mm,
                    next_lead_s,
                    next_lead_e,
                );
                let (test_min_r, _) = worst_ribbon_curvature(&test_strands);
                if test_min_r > min_r + 0.01 {
                    spine.lead_start_mm = next_lead_s;
                    spine.lead_end_mm = next_lead_e;
                    *strands = test_strands;
                    return true;
                }
            }
            for (i, &(idx, _)) in changes.iter().enumerate() {
                spine.interior_center[idx] = saved_c[i];
            }
            spine.interior_d1 = saved_d1;
            false
        };

        if span <= start_lead_idx {
            let lead_pt = add_scaled(start_center, st.start_dir, spine.lead_start_mm);
            let next_pt = if k_len > 1 {
                spine.interior_center[1]
            } else {
                add_scaled(end_center, st.end_dir, spine.lead_end_mm)
            };
            let old_pt = spine.interior_center[0];
            if k_len >= 3 {
                let anchor = spine.interior_center[2];
                let h_vec = project_orthogonal(sub(anchor, lead_pt), st.start_dir);
                let h_mag = len(h_vec);
                if h_mag > 0.5 {
                    let horiz_u = [h_vec[0] / h_mag, h_vec[1] / h_mag, h_vec[2] / h_mag];
                    let r = safe_r * 1.15;
                    let p1 = add_scaled(
                        add_scaled(lead_pt, st.start_dir, r * 0.707),
                        horiz_u,
                        r * 0.293,
                    );
                    let p2 = lerp(
                        add_scaled(
                            add_scaled(lead_pt, st.start_dir, r * 0.966),
                            horiz_u,
                            r * 0.741,
                        ),
                        anchor,
                        0.3,
                    );
                    for w in [0.85, 0.55, 0.3] {
                        let c0 = lerp(old_pt, p1, w);
                        let orig1 = spine.interior_center[1];
                        let c1 = lerp(orig1, p2, w);
                        let mut changes = vec![(0, c0), (1, c1)];
                        if k_len >= 4 {
                            changes.push((
                                2,
                                add_scaled(spine.interior_center[2], sub(c1, orig1), 0.35),
                            ));
                        }
                        if try_mutate(
                            spine,
                            &mut strands,
                            spine.lead_start_mm,
                            spine.lead_end_mm,
                            &changes,
                        ) {
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if !improved {
                let horiz = project_orthogonal(sub(next_pt, lead_pt), st.start_dir);
                let h_len = len(horiz);
                if h_len > 0.5 {
                    let arc_mid = add_scaled(
                        add_scaled(lead_pt, horiz, 0.45),
                        st.start_dir,
                        (safe_r * 0.65).min(h_len * 0.45),
                    );
                    for w in [1.0, 0.7, 0.4] {
                        let c0 = lerp(old_pt, arc_mid, w);
                        let mut changes = vec![(0, c0)];
                        if k_len > 2 {
                            changes.push((
                                1,
                                add_scaled(spine.interior_center[1], sub(c0, old_pt), 0.5),
                            ));
                        }
                        if try_mutate(
                            spine,
                            &mut strands,
                            spine.lead_start_mm,
                            spine.lead_end_mm,
                            &changes,
                        ) {
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if !improved {
                let mid_target = lerp(lead_pt, next_pt, 0.5);
                for w in [0.55, 0.35, 0.2] {
                    let c0 = lerp(old_pt, mid_target, w);
                    let mut changes = vec![(0, c0)];
                    if k_len > 2 {
                        changes.push((
                            1,
                            add_scaled(spine.interior_center[1], sub(c0, old_pt), 0.35),
                        ));
                    }
                    if try_mutate(
                        spine,
                        &mut strands,
                        spine.lead_start_mm,
                        spine.lead_end_mm,
                        &changes,
                    ) {
                        improved = true;
                        break;
                    }
                }
            }
            if !improved && spine.lead_start_mm > lead_floor {
                let next_lead = (spine.lead_start_mm * 0.82).max(lead_floor);
                if next_lead < spine.lead_start_mm - 0.02
                    && (try_mutate(
                        spine,
                        &mut strands,
                        next_lead,
                        spine.lead_end_mm,
                        &[(0, old_pt)],
                    ) || try_mutate(
                        spine,
                        &mut strands,
                        next_lead,
                        spine.lead_end_mm,
                        &[(
                            0,
                            add_scaled(old_pt, st.start_dir, next_lead - spine.lead_start_mm),
                        )],
                    ))
                {
                    improved = true;
                }
            }
        } else if span >= end_lead_idx.saturating_sub(1) {
            let last_i = k_len - 1;
            let lead_pt = add_scaled(end_center, st.end_dir, spine.lead_end_mm);
            let prev_pt = if last_i > 0 {
                spine.interior_center[last_i - 1]
            } else {
                add_scaled(start_center, st.start_dir, spine.lead_start_mm)
            };
            let old_pt = spine.interior_center[last_i];
            if k_len >= 3 {
                let anchor = spine.interior_center[last_i - 2];
                let h_vec = project_orthogonal(sub(anchor, lead_pt), st.end_dir);
                let h_mag = len(h_vec);
                if h_mag > 0.5 {
                    let horiz_u = [h_vec[0] / h_mag, h_vec[1] / h_mag, h_vec[2] / h_mag];
                    let r = safe_r * 1.15;
                    let p1 = add_scaled(
                        add_scaled(lead_pt, st.end_dir, r * 0.707),
                        horiz_u,
                        r * 0.293,
                    );
                    let p2 = lerp(
                        add_scaled(
                            add_scaled(lead_pt, st.end_dir, r * 0.966),
                            horiz_u,
                            r * 0.741,
                        ),
                        anchor,
                        0.3,
                    );
                    for w in [0.85, 0.55, 0.3] {
                        let c_l = lerp(old_pt, p1, w);
                        let orig_p = spine.interior_center[last_i - 1];
                        let c_p = lerp(orig_p, p2, w);
                        let mut changes = vec![(last_i, c_l), (last_i - 1, c_p)];
                        if last_i >= 3 {
                            changes.push((
                                last_i - 2,
                                add_scaled(
                                    spine.interior_center[last_i - 2],
                                    sub(c_p, orig_p),
                                    0.35,
                                ),
                            ));
                        }
                        if try_mutate(
                            spine,
                            &mut strands,
                            spine.lead_start_mm,
                            spine.lead_end_mm,
                            &changes,
                        ) {
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if !improved {
                let horiz = project_orthogonal(sub(prev_pt, lead_pt), st.end_dir);
                let h_len = len(horiz);
                if h_len > 0.5 {
                    let arc_mid = add_scaled(
                        add_scaled(lead_pt, horiz, 0.45),
                        st.end_dir,
                        (safe_r * 0.65).min(h_len * 0.45),
                    );
                    for w in [1.0, 0.7, 0.4] {
                        let c_l = lerp(old_pt, arc_mid, w);
                        let mut changes = vec![(last_i, c_l)];
                        if last_i >= 2 {
                            changes.push((
                                last_i - 1,
                                add_scaled(
                                    spine.interior_center[last_i - 1],
                                    sub(c_l, old_pt),
                                    0.5,
                                ),
                            ));
                        }
                        if try_mutate(
                            spine,
                            &mut strands,
                            spine.lead_start_mm,
                            spine.lead_end_mm,
                            &changes,
                        ) {
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if !improved {
                let mid_target = lerp(lead_pt, prev_pt, 0.5);
                for w in [0.55, 0.35, 0.2] {
                    let c_l = lerp(old_pt, mid_target, w);
                    let mut changes = vec![(last_i, c_l)];
                    if last_i >= 2 {
                        changes.push((
                            last_i - 1,
                            add_scaled(spine.interior_center[last_i - 1], sub(c_l, old_pt), 0.35),
                        ));
                    }
                    if try_mutate(
                        spine,
                        &mut strands,
                        spine.lead_start_mm,
                        spine.lead_end_mm,
                        &changes,
                    ) {
                        improved = true;
                        break;
                    }
                }
            }
            if !improved && spine.lead_end_mm > lead_floor {
                let next_lead = (spine.lead_end_mm * 0.82).max(lead_floor);
                if next_lead < spine.lead_end_mm - 0.02
                    && (try_mutate(
                        spine,
                        &mut strands,
                        spine.lead_start_mm,
                        next_lead,
                        &[(last_i, old_pt)],
                    ) || try_mutate(
                        spine,
                        &mut strands,
                        spine.lead_start_mm,
                        next_lead,
                        &[(
                            last_i,
                            add_scaled(old_pt, st.end_dir, next_lead - spine.lead_end_mm),
                        )],
                    ))
                {
                    improved = true;
                }
            }
        } else {
            let raw_cands = [
                span as isize - start_lead_idx as isize - 1,
                span as isize - start_lead_idx as isize,
            ];
            for rc in raw_cands {
                if rc < 0 || rc >= k_len as isize {
                    continue;
                }
                let k = rc as usize;
                let prev_pt = if k > 0 {
                    spine.interior_center[k - 1]
                } else {
                    add_scaled(start_center, st.start_dir, spine.lead_start_mm)
                };
                let next_pt = if k + 1 < k_len {
                    spine.interior_center[k + 1]
                } else {
                    add_scaled(end_center, st.end_dir, spine.lead_end_mm)
                };
                let mid = lerp(prev_pt, next_pt, 0.5);
                for w in [0.35, 0.18] {
                    if try_mutate(
                        spine,
                        &mut strands,
                        spine.lead_start_mm,
                        spine.lead_end_mm,
                        &[(k, lerp(spine.interior_center[k], mid, w))],
                    ) {
                        improved = true;
                        break;
                    }
                }
                if improved {
                    break;
                }
            }
            if !improved {
                let k_lo = (span as isize - start_lead_idx as isize - 2).max(0) as usize;
                let k_hi =
                    (span as isize - start_lead_idx as isize + 1).min(k_len as isize - 1) as usize;
                if k_lo <= k_hi {
                    for w in [0.35, 0.2] {
                        let changes: Vec<(usize, Vec3)> = (k_lo..=k_hi)
                            .map(|k| {
                                let prev_pt = if k > 0 {
                                    spine.interior_center[k - 1]
                                } else {
                                    add_scaled(start_center, st.start_dir, spine.lead_start_mm)
                                };
                                let next_pt = if k + 1 < k_len {
                                    spine.interior_center[k + 1]
                                } else {
                                    add_scaled(end_center, st.end_dir, spine.lead_end_mm)
                                };
                                (
                                    k,
                                    lerp(spine.interior_center[k], lerp(prev_pt, next_pt, 0.5), w),
                                )
                            })
                            .collect();
                        if try_mutate(
                            spine,
                            &mut strands,
                            spine.lead_start_mm,
                            spine.lead_end_mm,
                            &changes,
                        ) {
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if !improved && span == start_lead_idx + 1 && spine.lead_start_mm > lead_floor {
                let next_lead = (spine.lead_start_mm * 0.82).max(lead_floor);
                if next_lead < spine.lead_start_mm - 0.02 {
                    let old0 = spine.interior_center[0];
                    let _ = try_mutate(
                        spine,
                        &mut strands,
                        next_lead,
                        spine.lead_end_mm,
                        &[(
                            0,
                            add_scaled(old0, st.start_dir, next_lead - spine.lead_start_mm),
                        )],
                    );
                    improved = true;
                }
            }
            if !improved && span == end_lead_idx.saturating_sub(2) && spine.lead_end_mm > lead_floor
            {
                let next_lead = (spine.lead_end_mm * 0.82).max(lead_floor);
                if next_lead < spine.lead_end_mm - 0.02 {
                    let last_i = k_len - 1;
                    let old_l = spine.interior_center[last_i];
                    let _ = try_mutate(
                        spine,
                        &mut strands,
                        spine.lead_start_mm,
                        next_lead,
                        &[(
                            last_i,
                            add_scaled(old_l, st.end_dir, next_lead - spine.lead_end_mm),
                        )],
                    );
                    improved = true;
                }
            }
        }

        if !improved {
            break;
        }
    }

    strands
}
