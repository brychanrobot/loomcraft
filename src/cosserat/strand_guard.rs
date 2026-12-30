use super::strand::{assemble_strand_points, is_bvh_safe_segment_pt};
use super::types::SolverState;
use crate::bvh::Bvh;
use crate::math3d::{Vec3, add_scaled, len, lerp, project_orthogonal, sub};
use crate::spline::{evaluate_cubic_spline_curvature, min_safe_pipe_radius};

#[allow(clippy::too_many_arguments)]
pub(crate) fn ensure_sweep_safe_spline(
    interior_mid: &mut [Vec3],
    strand_start_face: Vec3,
    strand_end_face: Vec3,
    start_dir: Vec3,
    end_dir: Vec3,
    seat_start_mm: f64,
    seat_end_mm: f64,
    mut cur_lead_start: f64,
    mut cur_lead_end: f64,
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) -> (Vec<Vec3>, f64, f64) {
    let safe_r = min_safe_pipe_radius(st.spec.strand_od);
    let start_lead_idx = 1usize;
    let lead_floor = (st.spec.strand_od * 0.58).max(0.65);

    let mut pts = assemble_strand_points(
        strand_start_face,
        strand_end_face,
        start_dir,
        end_dir,
        seat_start_mm,
        seat_end_mm,
        cur_lead_start,
        cur_lead_end,
        interior_mid,
    );

    for _ in 0..28 {
        let curv = evaluate_cubic_spline_curvature(&pts, 12);
        if curv.min_radius_mm >= safe_r {
            break;
        }
        let end_lead_idx = pts.len() - 2;
        let span = curv.worst_span_idx;
        let mut improved = false;

        if span <= start_lead_idx && !interior_mid.is_empty() {
            let lead_pt = add_scaled(strand_start_face, start_dir, cur_lead_start);
            let next_pt = if interior_mid.len() > 1 {
                interior_mid[1]
            } else {
                add_scaled(strand_end_face, end_dir, cur_lead_end)
            };
            let old_pt = interior_mid[0];
            if interior_mid.len() >= 3 {
                let anchor = interior_mid[2];
                let h_vec = project_orthogonal(sub(anchor, lead_pt), start_dir);
                let h_mag = len(h_vec);
                if h_mag > 0.5 {
                    let horiz_u = [h_vec[0] / h_mag, h_vec[1] / h_mag, h_vec[2] / h_mag];
                    let r = safe_r * 1.15;
                    let p1 = add_scaled(
                        add_scaled(lead_pt, start_dir, r * 0.707),
                        horiz_u,
                        r * 0.293,
                    );
                    let p2_circ = add_scaled(
                        add_scaled(lead_pt, start_dir, r * 0.966),
                        horiz_u,
                        r * 0.741,
                    );
                    let p2 = lerp(p2_circ, anchor, 0.3);
                    for w in [0.85, 0.55, 0.3] {
                        let saved0 = interior_mid[0];
                        let saved1 = interior_mid[1];
                        let saved2 = (interior_mid.len() >= 4).then(|| interior_mid[2]);
                        let cand0 = lerp(saved0, p1, w);
                        let cand1 = lerp(saved1, p2, w);
                        if !is_bvh_safe_segment_pt(
                            cand0,
                            lead_pt,
                            cand1,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) || !is_bvh_safe_segment_pt(
                            cand1,
                            cand0,
                            anchor,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            continue;
                        }
                        interior_mid[0] = cand0;
                        interior_mid[1] = cand1;
                        if let Some(s2) = saved2 {
                            let cand2 = add_scaled(s2, sub(cand1, saved1), 0.35);
                            if is_bvh_safe_segment_pt(
                                cand2,
                                cand1,
                                interior_mid[3],
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) {
                                interior_mid[2] = cand2;
                            }
                        }
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            cur_lead_start,
                            cur_lead_end,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.01
                        {
                            pts = test_pts;
                            improved = true;
                            break;
                        }
                        interior_mid[0] = saved0;
                        interior_mid[1] = saved1;
                        if let Some(s2) = saved2 {
                            interior_mid[2] = s2;
                        }
                    }
                }
            }
            if !improved {
                let horiz = project_orthogonal(sub(next_pt, lead_pt), start_dir);
                let h_len = len(horiz);
                if h_len > 0.5 {
                    let dir_lift = (safe_r * 0.65).min(h_len * 0.45);
                    let arc_mid = add_scaled(add_scaled(lead_pt, horiz, 0.45), start_dir, dir_lift);
                    for w in [1.0, 0.7, 0.4] {
                        let cand = lerp(old_pt, arc_mid, w);
                        if !is_bvh_safe_segment_pt(
                            cand,
                            lead_pt,
                            next_pt,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            continue;
                        }
                        let saved0 = interior_mid[0];
                        let saved1 = (interior_mid.len() > 1).then(|| interior_mid[1]);
                        interior_mid[0] = cand;
                        if interior_mid.len() > 2 {
                            let cand1 = add_scaled(interior_mid[1], sub(cand, old_pt), 0.5);
                            if is_bvh_safe_segment_pt(
                                cand1,
                                cand,
                                interior_mid[2],
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) {
                                interior_mid[1] = cand1;
                            }
                        }
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            cur_lead_start,
                            cur_lead_end,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.02
                        {
                            pts = test_pts;
                            improved = true;
                            break;
                        }
                        interior_mid[0] = saved0;
                        if let Some(s1) = saved1 {
                            interior_mid[1] = s1;
                        }
                    }
                }
            }
            if !improved {
                let mid_target = lerp(lead_pt, next_pt, 0.5);
                for w in [0.55, 0.35, 0.2] {
                    let cand = lerp(old_pt, mid_target, w);
                    if !is_bvh_safe_segment_pt(
                        cand,
                        lead_pt,
                        next_pt,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        continue;
                    }
                    let saved0 = interior_mid[0];
                    let saved1 = (interior_mid.len() > 1).then(|| interior_mid[1]);
                    interior_mid[0] = cand;
                    if interior_mid.len() > 2 {
                        let cand1 = add_scaled(interior_mid[1], sub(cand, old_pt), 0.35);
                        if is_bvh_safe_segment_pt(
                            cand1,
                            cand,
                            interior_mid[2],
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            interior_mid[1] = cand1;
                        }
                    }
                    let test_pts = assemble_strand_points(
                        strand_start_face,
                        strand_end_face,
                        start_dir,
                        end_dir,
                        seat_start_mm,
                        seat_end_mm,
                        cur_lead_start,
                        cur_lead_end,
                        interior_mid,
                    );
                    if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                        > curv.min_radius_mm + 0.02
                    {
                        pts = test_pts;
                        improved = true;
                        break;
                    }
                    interior_mid[0] = saved0;
                    if let Some(s1) = saved1 {
                        interior_mid[1] = s1;
                    }
                }
            }
            if !improved && cur_lead_start > lead_floor {
                let next_lead = (cur_lead_start * 0.82).max(lead_floor);
                if next_lead < cur_lead_start - 0.02 {
                    let next_lead_pt = add_scaled(strand_start_face, start_dir, next_lead);
                    if is_bvh_safe_segment_pt(
                        next_lead_pt,
                        strand_start_face,
                        interior_mid[0],
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            next_lead,
                            cur_lead_end,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.02
                        {
                            cur_lead_start = next_lead;
                            pts = test_pts;
                            improved = true;
                        }
                    }
                    if !improved {
                        let cand_shift = add_scaled(old_pt, start_dir, next_lead - cur_lead_start);
                        if is_bvh_safe_segment_pt(
                            next_lead_pt,
                            strand_start_face,
                            cand_shift,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) && is_bvh_safe_segment_pt(
                            cand_shift,
                            next_lead_pt,
                            next_pt,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            let saved0 = interior_mid[0];
                            interior_mid[0] = cand_shift;
                            let test_pts = assemble_strand_points(
                                strand_start_face,
                                strand_end_face,
                                start_dir,
                                end_dir,
                                seat_start_mm,
                                seat_end_mm,
                                next_lead,
                                cur_lead_end,
                                interior_mid,
                            );
                            if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                                > curv.min_radius_mm + 0.02
                            {
                                cur_lead_start = next_lead;
                                pts = test_pts;
                                improved = true;
                            } else {
                                interior_mid[0] = saved0;
                            }
                        }
                    }
                    if !improved {
                        let horiz_next = project_orthogonal(sub(next_pt, next_lead_pt), start_dir);
                        let h_len_next = len(horiz_next);
                        if h_len_next > 0.5 {
                            let arc_mid_next = add_scaled(
                                add_scaled(next_lead_pt, horiz_next, 0.45),
                                start_dir,
                                (safe_r * 0.65).min(h_len_next * 0.45),
                            );
                            let cand_adj = lerp(old_pt, arc_mid_next, 0.75);
                            if is_bvh_safe_segment_pt(
                                next_lead_pt,
                                strand_start_face,
                                cand_adj,
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) && is_bvh_safe_segment_pt(
                                cand_adj,
                                next_lead_pt,
                                next_pt,
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) {
                                let saved0 = interior_mid[0];
                                interior_mid[0] = cand_adj;
                                let test_pts = assemble_strand_points(
                                    strand_start_face,
                                    strand_end_face,
                                    start_dir,
                                    end_dir,
                                    seat_start_mm,
                                    seat_end_mm,
                                    next_lead,
                                    cur_lead_end,
                                    interior_mid,
                                );
                                if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                                    > curv.min_radius_mm + 0.02
                                {
                                    cur_lead_start = next_lead;
                                    pts = test_pts;
                                    improved = true;
                                } else {
                                    interior_mid[0] = saved0;
                                }
                            }
                        }
                    }
                }
            }
        } else if span >= end_lead_idx.saturating_sub(1) && !interior_mid.is_empty() {
            let last_i = interior_mid.len() - 1;
            let lead_pt = add_scaled(strand_end_face, end_dir, cur_lead_end);
            let prev_pt = if last_i > 0 {
                interior_mid[last_i - 1]
            } else {
                add_scaled(strand_start_face, start_dir, cur_lead_start)
            };
            let old_pt = interior_mid[last_i];
            if interior_mid.len() >= 3 {
                let anchor = interior_mid[last_i - 2];
                let h_vec = project_orthogonal(sub(anchor, lead_pt), end_dir);
                let h_mag = len(h_vec);
                if h_mag > 0.5 {
                    let horiz_u = [h_vec[0] / h_mag, h_vec[1] / h_mag, h_vec[2] / h_mag];
                    let r = safe_r * 1.15;
                    let p1 =
                        add_scaled(add_scaled(lead_pt, end_dir, r * 0.707), horiz_u, r * 0.293);
                    let p2_circ =
                        add_scaled(add_scaled(lead_pt, end_dir, r * 0.966), horiz_u, r * 0.741);
                    let p2 = lerp(p2_circ, anchor, 0.3);
                    for w in [0.85, 0.55, 0.3] {
                        let saved_l = interior_mid[last_i];
                        let saved_p = interior_mid[last_i - 1];
                        let saved2 = (last_i >= 3).then(|| interior_mid[last_i - 2]);
                        let cand_l = lerp(saved_l, p1, w);
                        let cand_p = lerp(saved_p, p2, w);
                        if !is_bvh_safe_segment_pt(
                            cand_l,
                            cand_p,
                            lead_pt,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) || !is_bvh_safe_segment_pt(
                            cand_p,
                            anchor,
                            cand_l,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            continue;
                        }
                        interior_mid[last_i] = cand_l;
                        interior_mid[last_i - 1] = cand_p;
                        if let Some(s2) = saved2 {
                            let cand2 = add_scaled(s2, sub(cand_p, saved_p), 0.35);
                            if is_bvh_safe_segment_pt(
                                cand2,
                                interior_mid[last_i - 3],
                                cand_p,
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) {
                                interior_mid[last_i - 2] = cand2;
                            }
                        }
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            cur_lead_start,
                            cur_lead_end,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.01
                        {
                            pts = test_pts;
                            improved = true;
                            break;
                        }
                        interior_mid[last_i] = saved_l;
                        interior_mid[last_i - 1] = saved_p;
                        if let Some(s2) = saved2 {
                            interior_mid[last_i - 2] = s2;
                        }
                    }
                }
            }
            if !improved {
                let horiz = project_orthogonal(sub(prev_pt, lead_pt), end_dir);
                let h_len = len(horiz);
                if h_len > 0.5 {
                    let dir_lift = (safe_r * 0.65).min(h_len * 0.45);
                    let arc_mid = add_scaled(add_scaled(lead_pt, horiz, 0.45), end_dir, dir_lift);
                    for w in [1.0, 0.7, 0.4] {
                        let cand = lerp(old_pt, arc_mid, w);
                        if !is_bvh_safe_segment_pt(
                            cand,
                            prev_pt,
                            lead_pt,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            continue;
                        }
                        let saved_l = interior_mid[last_i];
                        let saved_p = (last_i > 0).then(|| interior_mid[last_i - 1]);
                        interior_mid[last_i] = cand;
                        if last_i >= 2 {
                            let cand_p =
                                add_scaled(interior_mid[last_i - 1], sub(cand, old_pt), 0.5);
                            if is_bvh_safe_segment_pt(
                                cand_p,
                                interior_mid[last_i - 2],
                                cand,
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) {
                                interior_mid[last_i - 1] = cand_p;
                            }
                        }
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            cur_lead_start,
                            cur_lead_end,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.02
                        {
                            pts = test_pts;
                            improved = true;
                            break;
                        }
                        interior_mid[last_i] = saved_l;
                        if let Some(sp) = saved_p {
                            interior_mid[last_i - 1] = sp;
                        }
                    }
                }
            }
            if !improved {
                let mid_target = lerp(lead_pt, prev_pt, 0.5);
                for w in [0.55, 0.35, 0.2] {
                    let cand = lerp(old_pt, mid_target, w);
                    if !is_bvh_safe_segment_pt(
                        cand,
                        prev_pt,
                        lead_pt,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        continue;
                    }
                    let saved_l = interior_mid[last_i];
                    let saved_p = (last_i > 0).then(|| interior_mid[last_i - 1]);
                    interior_mid[last_i] = cand;
                    if last_i >= 2 {
                        let cand_p = add_scaled(interior_mid[last_i - 1], sub(cand, old_pt), 0.35);
                        if is_bvh_safe_segment_pt(
                            cand_p,
                            interior_mid[last_i - 2],
                            cand,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            interior_mid[last_i - 1] = cand_p;
                        }
                    }
                    let test_pts = assemble_strand_points(
                        strand_start_face,
                        strand_end_face,
                        start_dir,
                        end_dir,
                        seat_start_mm,
                        seat_end_mm,
                        cur_lead_start,
                        cur_lead_end,
                        interior_mid,
                    );
                    if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                        > curv.min_radius_mm + 0.02
                    {
                        pts = test_pts;
                        improved = true;
                        break;
                    }
                    interior_mid[last_i] = saved_l;
                    if let Some(sp) = saved_p {
                        interior_mid[last_i - 1] = sp;
                    }
                }
            }
            if !improved && cur_lead_end > lead_floor {
                let next_lead = (cur_lead_end * 0.82).max(lead_floor);
                if next_lead < cur_lead_end - 0.02 {
                    let next_lead_pt = add_scaled(strand_end_face, end_dir, next_lead);
                    if is_bvh_safe_segment_pt(
                        next_lead_pt,
                        interior_mid[last_i],
                        strand_end_face,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            cur_lead_start,
                            next_lead,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.02
                        {
                            cur_lead_end = next_lead;
                            pts = test_pts;
                            improved = true;
                        }
                    }
                    if !improved {
                        let cand_shift = add_scaled(old_pt, end_dir, next_lead - cur_lead_end);
                        if is_bvh_safe_segment_pt(
                            next_lead_pt,
                            cand_shift,
                            strand_end_face,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) && is_bvh_safe_segment_pt(
                            cand_shift,
                            prev_pt,
                            next_lead_pt,
                            strand_start_face,
                            strand_end_face,
                            bvh,
                            st,
                            clear_r,
                        ) {
                            let saved_l = interior_mid[last_i];
                            interior_mid[last_i] = cand_shift;
                            let test_pts = assemble_strand_points(
                                strand_start_face,
                                strand_end_face,
                                start_dir,
                                end_dir,
                                seat_start_mm,
                                seat_end_mm,
                                cur_lead_start,
                                next_lead,
                                interior_mid,
                            );
                            if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                                > curv.min_radius_mm + 0.02
                            {
                                cur_lead_end = next_lead;
                                pts = test_pts;
                                improved = true;
                            } else {
                                interior_mid[last_i] = saved_l;
                            }
                        }
                    }
                    if !improved {
                        let horiz_next = project_orthogonal(sub(prev_pt, next_lead_pt), end_dir);
                        let h_len_next = len(horiz_next);
                        if h_len_next > 0.5 {
                            let arc_mid_next = add_scaled(
                                add_scaled(next_lead_pt, horiz_next, 0.45),
                                end_dir,
                                (safe_r * 0.65).min(h_len_next * 0.45),
                            );
                            let cand_adj = lerp(old_pt, arc_mid_next, 0.75);
                            if is_bvh_safe_segment_pt(
                                next_lead_pt,
                                cand_adj,
                                strand_end_face,
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) && is_bvh_safe_segment_pt(
                                cand_adj,
                                prev_pt,
                                next_lead_pt,
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) {
                                let saved_l = interior_mid[last_i];
                                interior_mid[last_i] = cand_adj;
                                let test_pts = assemble_strand_points(
                                    strand_start_face,
                                    strand_end_face,
                                    start_dir,
                                    end_dir,
                                    seat_start_mm,
                                    seat_end_mm,
                                    cur_lead_start,
                                    next_lead,
                                    interior_mid,
                                );
                                if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                                    > curv.min_radius_mm + 0.02
                                {
                                    cur_lead_end = next_lead;
                                    pts = test_pts;
                                    improved = true;
                                } else {
                                    interior_mid[last_i] = saved_l;
                                }
                            }
                        }
                    }
                }
            }
        } else if !interior_mid.is_empty() {
            let m_len = interior_mid.len();
            let raw_cands = [
                span as isize - start_lead_idx as isize - 1,
                span as isize - start_lead_idx as isize,
            ];
            for rc in raw_cands {
                if rc < 0 || rc >= m_len as isize {
                    continue;
                }
                let k = rc as usize;
                let prev_pt = if k > 0 {
                    interior_mid[k - 1]
                } else {
                    add_scaled(strand_start_face, start_dir, cur_lead_start)
                };
                let next_pt = if k + 1 < m_len {
                    interior_mid[k + 1]
                } else {
                    add_scaled(strand_end_face, end_dir, cur_lead_end)
                };
                let saved = interior_mid[k];
                for w in [0.35, 0.18] {
                    let cand = lerp(saved, lerp(prev_pt, next_pt, 0.5), w);
                    if !is_bvh_safe_segment_pt(
                        cand,
                        prev_pt,
                        next_pt,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        continue;
                    }
                    interior_mid[k] = cand;
                    let test_pts = assemble_strand_points(
                        strand_start_face,
                        strand_end_face,
                        start_dir,
                        end_dir,
                        seat_start_mm,
                        seat_end_mm,
                        cur_lead_start,
                        cur_lead_end,
                        interior_mid,
                    );
                    if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                        > curv.min_radius_mm + 0.01
                    {
                        pts = test_pts;
                        improved = true;
                        break;
                    }
                    interior_mid[k] = saved;
                }
            }
            if !improved {
                let k_lo = (span as isize - start_lead_idx as isize - 2).max(0) as usize;
                let k_hi =
                    (span as isize - start_lead_idx as isize + 1).min(m_len as isize - 1) as usize;
                let orig = interior_mid.to_vec();
                if k_lo <= k_hi {
                    for w in [0.35, 0.2] {
                        let mut moved_any = false;
                        for k in k_lo..=k_hi {
                            let prev_pt = if k > 0 {
                                orig[k - 1]
                            } else {
                                add_scaled(strand_start_face, start_dir, cur_lead_start)
                            };
                            let next_pt = if k + 1 < m_len {
                                orig[k + 1]
                            } else {
                                add_scaled(strand_end_face, end_dir, cur_lead_end)
                            };
                            let cand = lerp(orig[k], lerp(prev_pt, next_pt, 0.5), w);
                            if is_bvh_safe_segment_pt(
                                cand,
                                prev_pt,
                                next_pt,
                                strand_start_face,
                                strand_end_face,
                                bvh,
                                st,
                                clear_r,
                            ) {
                                interior_mid[k] = cand;
                                moved_any = true;
                            }
                        }
                        if !moved_any {
                            continue;
                        }
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            cur_lead_start,
                            cur_lead_end,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.005
                        {
                            pts = test_pts;
                            improved = true;
                            break;
                        }
                        interior_mid[k_lo..=k_hi].copy_from_slice(&orig[k_lo..=k_hi]);
                    }
                }
            }
            if !improved && span == start_lead_idx + 1 && cur_lead_start > lead_floor {
                let next_lead = (cur_lead_start * 0.82).max(lead_floor);
                if next_lead < cur_lead_start - 0.02 {
                    let next_lead_pt = add_scaled(strand_start_face, start_dir, next_lead);
                    let next_pt = if m_len > 1 {
                        interior_mid[1]
                    } else {
                        add_scaled(strand_end_face, end_dir, cur_lead_end)
                    };
                    let cand_shift =
                        add_scaled(interior_mid[0], start_dir, next_lead - cur_lead_start);
                    if is_bvh_safe_segment_pt(
                        next_lead_pt,
                        strand_start_face,
                        cand_shift,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) && is_bvh_safe_segment_pt(
                        cand_shift,
                        next_lead_pt,
                        next_pt,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        let saved0 = interior_mid[0];
                        interior_mid[0] = cand_shift;
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            next_lead,
                            cur_lead_end,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.02
                        {
                            cur_lead_start = next_lead;
                            pts = test_pts;
                            improved = true;
                        } else {
                            interior_mid[0] = saved0;
                        }
                    }
                }
            }
            if !improved && span == end_lead_idx.saturating_sub(2) && cur_lead_end > lead_floor {
                let next_lead = (cur_lead_end * 0.82).max(lead_floor);
                if next_lead < cur_lead_end - 0.02 {
                    let last_i = m_len - 1;
                    let next_lead_pt = add_scaled(strand_end_face, end_dir, next_lead);
                    let prev_pt = if last_i > 0 {
                        interior_mid[last_i - 1]
                    } else {
                        add_scaled(strand_start_face, start_dir, cur_lead_start)
                    };
                    let cand_shift =
                        add_scaled(interior_mid[last_i], end_dir, next_lead - cur_lead_end);
                    if is_bvh_safe_segment_pt(
                        next_lead_pt,
                        cand_shift,
                        strand_end_face,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) && is_bvh_safe_segment_pt(
                        cand_shift,
                        prev_pt,
                        next_lead_pt,
                        strand_start_face,
                        strand_end_face,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        let saved_l = interior_mid[last_i];
                        interior_mid[last_i] = cand_shift;
                        let test_pts = assemble_strand_points(
                            strand_start_face,
                            strand_end_face,
                            start_dir,
                            end_dir,
                            seat_start_mm,
                            seat_end_mm,
                            cur_lead_start,
                            next_lead,
                            interior_mid,
                        );
                        if evaluate_cubic_spline_curvature(&test_pts, 12).min_radius_mm
                            > curv.min_radius_mm + 0.02
                        {
                            cur_lead_end = next_lead;
                            pts = test_pts;
                            improved = true;
                        } else {
                            interior_mid[last_i] = saved_l;
                        }
                    }
                }
            }
        }

        if !improved {
            break;
        }
    }

    (pts, cur_lead_start, cur_lead_end)
}
