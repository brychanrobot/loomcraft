use super::physics::{apply_bvh_push_out, enforce_pins, update_bishop_frame};
use super::ribbon::{
    apply_ribbon_hermite_lead_shoulders, compute_pitch_at_arc, project_ribbon_spine_clear_of_bvh,
    relax_ribbon_spine_cusps,
};
use super::ribbon_guard::ensure_ribbon_sweep_safe_spline;
use super::strand::{
    apply_hermite_lead_shoulders, project_strand_clear_of_bvh, relax_strand_cusps,
};
use super::strand_guard::ensure_sweep_safe_spline;
use super::types::{
    RibbonSpine, RouteMetrics, SolvedRoute, SolvedStrand, SolverState, is_strand_point_excluded,
};
use crate::bvh::{Bvh, signed_distance_to_bvh};
use crate::math3d::{
    Vec3, add_scaled, clamp, dist, dot, len, lerp, normalize, normalize_default,
    project_orthogonal, resample_polyline_uniform, round2, sub,
};
use crate::spec::RouteKind;

pub(crate) fn build_solved_route(
    mut st: SolverState,
    bvh: Option<&Bvh>,
) -> (SolverState, SolvedRoute, Option<RibbonSpine>) {
    let n = st.p.len();
    let i_lo = st.lead_idx_start + 1;
    let i_hi = n.saturating_sub(2 + st.lead_idx_end);
    let max_spacing = st.spec.spline_spacing.unwrap_or(5.5);
    let clear_r = st.spec.strand_od * 0.5 + st.spec.clearance_margin.unwrap_or(0.35);

    if i_lo <= i_hi {
        let mut copy_p = vec![[0.0, 0.0, 0.0]; n];
        for _ in 0..2 {
            copy_p.copy_from_slice(&st.p);
            for i in i_lo..=i_hi {
                st.p[i] = [
                    0.25 * copy_p[i - 1][0] + 0.5 * copy_p[i][0] + 0.25 * copy_p[i + 1][0],
                    0.25 * copy_p[i - 1][1] + 0.5 * copy_p[i][1] + 0.25 * copy_p[i + 1][1],
                    0.25 * copy_p[i - 1][2] + 0.5 * copy_p[i][2] + 0.25 * copy_p[i + 1][2],
                ];
            }
        }
    }
    apply_bvh_push_out(&mut st, bvh, 1.0);
    enforce_pins(&mut st);
    update_bishop_frame(&mut st);

    let mut cum_len = vec![0.0f64; n];
    for i in 1..n {
        cum_len[i] = cum_len[i - 1] + dist(st.p[i - 1], st.p[i]);
    }
    let total_len = cum_len[n - 1];
    let interior_len = (total_len - st.lead_start_mm - st.lead_end_mm).max(0.0);

    let m = st.spec.strands.len();
    let start_pitch = st.spec.start.pin_pitch_mm.unwrap_or(st.strand_pitch);
    let end_pitch = st.spec.end.pin_pitch_mm.unwrap_or(st.strand_pitch);
    let max_fan_delta = (start_pitch - st.strand_pitch)
        .abs()
        .max((end_pitch - st.strand_pitch).abs());
    let fan_len = (interior_len * 0.45)
        .min((max_fan_delta * (m.saturating_sub(1).max(1) as f64) * 2.4).max(8.0));

    let strand_start_faces: Vec<Vec3> = (0..m)
        .map(|k| {
            add_scaled(
                st.spec.start.pos,
                st.start_row,
                (k as f64 - (m - 1) as f64 * 0.5) * start_pitch,
            )
        })
        .collect();
    let strand_end_faces: Vec<Vec3> = (0..m)
        .map(|k| {
            add_scaled(
                st.spec.end.pos,
                st.end_row,
                (k as f64 - (m - 1) as f64 * 0.5) * end_pitch,
            )
        })
        .collect();

    let mut smooth_d1 = st.d1.clone();
    if i_lo <= i_hi {
        for _ in 0..2 {
            let prev_d1 = smooth_d1.clone();
            for d1_item in smooth_d1.iter_mut().take(st.lead_idx_start.min(n - 1) + 1) {
                *d1_item = st.start_row;
            }
            for (i, d1_item) in smooth_d1.iter_mut().enumerate().take(i_hi + 1).skip(i_lo) {
                let avg = [
                    0.25 * prev_d1[i - 1][0] + 0.5 * prev_d1[i][0] + 0.25 * prev_d1[i + 1][0],
                    0.25 * prev_d1[i - 1][1] + 0.5 * prev_d1[i][1] + 0.25 * prev_d1[i + 1][1],
                    0.25 * prev_d1[i - 1][2] + 0.5 * prev_d1[i][2] + 0.25 * prev_d1[i + 1][2],
                ];
                *d1_item = normalize(project_orthogonal(avg, st.t[i]), prev_d1[i]);
            }
            for d1_item in smooth_d1
                .iter_mut()
                .take(n)
                .skip((n - 1).saturating_sub(st.lead_idx_end))
            {
                *d1_item = st.end_row;
            }
        }
    }

    if let Some(b) = bvh
        && !st.spec.skip_bvh
        && m > 1
        && i_lo <= i_hi
    {
        for _ in 0..6 {
            let mut cur_cum = vec![0.0f64; n];
            for i in 1..n {
                cur_cum[i] = cur_cum[i - 1] + dist(st.p[i - 1], st.p[i]);
            }
            let cur_total = cur_cum[n - 1];
            let mut pushes = vec![[0.0, 0.0, 0.0]; n];
            let mut push_mag = vec![0.0f64; n];
            let mut any_hit = false;
            for i in i_lo..=i_hi {
                let pitch = compute_pitch_at_arc(
                    cur_cum[i],
                    cur_total,
                    st.lead_start_mm,
                    st.lead_end_mm,
                    fan_len,
                    start_pitch,
                    end_pitch,
                    st.strand_pitch,
                    m,
                );
                for k in 0..m {
                    let idx_off = k as f64 - (m - 1) as f64 * 0.5;
                    let q = add_scaled(st.p[i], smooth_d1[i], idx_off * pitch);
                    if !is_strand_point_excluded(q, strand_start_faces[k], strand_end_faces[k], &st)
                        && let Some(hit) =
                            signed_distance_to_bvh(b, q, 10.0, st.skip_mask.as_deref())
                        && hit.signed_dist < clear_r
                    {
                        let cap = if hit.inside { 2.0 } else { 1.2 };
                        let mag = (clear_r - hit.signed_dist + 0.05).min(cap);
                        if mag > push_mag[i] {
                            push_mag[i] = mag;
                            pushes[i] = [
                                hit.normal[0] * mag,
                                hit.normal[1] * mag,
                                hit.normal[2] * mag,
                            ];
                            any_hit = true;
                        }
                    }
                    if i < i_hi {
                        let next_pitch = compute_pitch_at_arc(
                            cur_cum[i + 1],
                            cur_total,
                            st.lead_start_mm,
                            st.lead_end_mm,
                            fan_len,
                            start_pitch,
                            end_pitch,
                            st.strand_pitch,
                            m,
                        );
                        let q_next =
                            add_scaled(st.p[i + 1], smooth_d1[i + 1], idx_off * next_pitch);
                        let mid = lerp(q, q_next, 0.5);
                        if !is_strand_point_excluded(
                            mid,
                            strand_start_faces[k],
                            strand_end_faces[k],
                            &st,
                        ) && let Some(hit) =
                            signed_distance_to_bvh(b, mid, 10.0, st.skip_mask.as_deref())
                            && hit.signed_dist < clear_r
                        {
                            let cap = if hit.inside { 1.8 } else { 1.0 };
                            let mag = (clear_r - hit.signed_dist + 0.05).min(cap) * 0.5;
                            if mag > push_mag[i] {
                                push_mag[i] = mag;
                                pushes[i] = [
                                    hit.normal[0] * mag,
                                    hit.normal[1] * mag,
                                    hit.normal[2] * mag,
                                ];
                                any_hit = true;
                            }
                            if mag > push_mag[i + 1] {
                                push_mag[i + 1] = mag;
                                pushes[i + 1] = [
                                    hit.normal[0] * mag,
                                    hit.normal[1] * mag,
                                    hit.normal[2] * mag,
                                ];
                                any_hit = true;
                            }
                        }
                    }
                }
            }
            if !any_hit {
                break;
            }
            for i in i_lo..=i_hi {
                let pm = push_mag[i];
                if pm > 0.0 {
                    let cap_scale = if pm > 2.0 { 2.0 / pm } else { 1.0 };
                    st.p[i] = add_scaled(st.p[i], pushes[i], cap_scale);
                }
            }
            enforce_pins(&mut st);
            for (i, d1_item) in smooth_d1.iter_mut().enumerate().take(i_hi + 1).skip(i_lo) {
                st.t[i] = normalize(
                    sub(st.p[(i + 1).min(n - 1)], st.p[i.saturating_sub(1)]),
                    st.t[i],
                );
                *d1_item = normalize(project_orthogonal(*d1_item, st.t[i]), *d1_item);
            }
        }
        cum_len[0] = 0.0;
        for i in 1..n {
            cum_len[i] = cum_len[i - 1] + dist(st.p[i - 1], st.p[i]);
        }
    }

    let final_total_len = cum_len[n - 1];
    let cusp_min_r = st.spec.strand_od * 1.65;
    let final_strands: Vec<SolvedStrand>;
    let mut ribbon_spine: Option<RibbonSpine> = None;

    if m > 1 && st.spec.kind == RouteKind::Ribbon {
        let mut center_raw = vec![add_scaled(
            st.spec.start.pos,
            st.start_dir,
            st.lead_start_mm,
        )];
        let mut raw_d1 = vec![st.start_row];
        let mut raw_pitch = vec![start_pitch];
        if i_lo <= i_hi {
            for i in i_lo..=i_hi {
                center_raw.push(st.p[i]);
                raw_d1.push(smooth_d1[i]);
                raw_pitch.push(compute_pitch_at_arc(
                    cum_len[i],
                    final_total_len,
                    st.lead_start_mm,
                    st.lead_end_mm,
                    fan_len,
                    start_pitch,
                    end_pitch,
                    st.strand_pitch,
                    m,
                ));
            }
        }
        center_raw.push(add_scaled(st.spec.end.pos, st.end_dir, st.lead_end_mm));
        raw_d1.push(st.end_row);
        raw_pitch.push(end_pitch);

        let mut buf = center_raw.clone();
        for _ in 0..2 {
            buf.copy_from_slice(&center_raw);
            for i in 1..center_raw.len() - 1 {
                center_raw[i] = [
                    0.25 * buf[i - 1][0] + 0.5 * buf[i][0] + 0.25 * buf[i + 1][0],
                    0.25 * buf[i - 1][1] + 0.5 * buf[i][1] + 0.25 * buf[i + 1][1],
                    0.25 * buf[i - 1][2] + 0.5 * buf[i][2] + 0.25 * buf[i + 1][2],
                ];
            }
        }

        let mut raw_cum = vec![0.0f64; center_raw.len()];
        for i in 1..center_raw.len() {
            raw_cum[i] = raw_cum[i - 1] + dist(center_raw[i - 1], center_raw[i]);
        }
        let raw_total = raw_cum.last().copied().unwrap_or(0.0).max(1e-6);
        let mut center_resampled =
            resample_polyline_uniform(&center_raw, max_spacing.max(2.2), None);
        let s_len = center_resampled.len();
        let mut synced_d1 = vec![[0.0, 1.0, 0.0]; s_len];
        let mut synced_pitch = vec![st.strand_pitch; s_len];
        let mut cursor = 0usize;
        for s in 0..s_len {
            let arc = (raw_total * s as f64) / (s_len - 1) as f64;
            while cursor + 2 < raw_cum.len() && raw_cum[cursor + 1] < arc {
                cursor += 1;
            }
            let seg_l = raw_cum[cursor + 1] - raw_cum[cursor];
            let u = if seg_l > 1e-9 {
                clamp((arc - raw_cum[cursor]) / seg_l, 0.0, 1.0)
            } else {
                0.0
            };
            let interp_d1 = normalize(lerp(raw_d1[cursor], raw_d1[cursor + 1], u), raw_d1[cursor]);
            if s == 0 {
                synced_d1[s] = st.start_row;
                synced_pitch[s] = start_pitch;
            } else if s == s_len - 1 {
                synced_d1[s] = st.end_row;
                synced_pitch[s] = end_pitch;
            } else {
                let tang = normalize(
                    sub(center_resampled[s + 1], center_resampled[s - 1]),
                    [0.0, 0.0, 1.0],
                );
                synced_d1[s] = normalize(project_orthogonal(interp_d1, tang), interp_d1);
                synced_pitch[s] = compute_pitch_at_arc(
                    arc + st.lead_start_mm,
                    raw_total + st.lead_start_mm + st.lead_end_mm,
                    st.lead_start_mm,
                    st.lead_end_mm,
                    fan_len,
                    start_pitch,
                    end_pitch,
                    st.strand_pitch,
                    m,
                );
            }
        }

        project_ribbon_spine_clear_of_bvh(
            &mut center_resampled,
            &mut synced_d1,
            &synced_pitch,
            clear_r,
            bvh,
            &st,
            8,
            &strand_start_faces,
            &strand_end_faces,
        );
        let (mut rel_c, mut rel_d1, mut rel_p) = relax_ribbon_spine_cusps(
            &center_resampled,
            &synced_d1,
            &synced_pitch,
            cusp_min_r,
            bvh,
            &st,
            clear_r,
            &strand_start_faces,
            &strand_end_faces,
        );
        project_ribbon_spine_clear_of_bvh(
            &mut rel_c,
            &mut rel_d1,
            &rel_p,
            clear_r,
            bvh,
            &st,
            4,
            &strand_start_faces,
            &strand_end_faces,
        );
        apply_ribbon_hermite_lead_shoulders(
            &mut rel_c,
            &mut rel_d1,
            &mut rel_p,
            st.start_dir,
            st.end_dir,
            st.spec.strand_od,
            &strand_start_faces,
            &strand_end_faces,
            bvh,
            &st,
            clear_r,
        );

        let start_lead_center = rel_c[0];
        let end_lead_center = *rel_c.last().unwrap();
        let mut interior_center = Vec::new();
        let mut interior_d1 = Vec::new();
        let mut interior_pitch = Vec::new();
        for i in 1..rel_c.len().saturating_sub(1) {
            if dist(rel_c[i], start_lead_center) >= 1.4 && dist(rel_c[i], end_lead_center) >= 1.4 {
                interior_center.push(rel_c[i]);
                interior_d1.push(rel_d1[i]);
                interior_pitch.push(rel_p[i]);
            }
        }

        let mut spine = RibbonSpine {
            interior_center,
            interior_d1,
            interior_pitch,
            start_faces: strand_start_faces.clone(),
            end_faces: strand_end_faces.clone(),
            start_row: st.start_row,
            end_row: st.end_row,
            start_pitch,
            end_pitch,
            seat_start_mm: st.seat_start_mm,
            seat_end_mm: st.seat_end_mm,
            lead_start_mm: st.lead_start_mm,
            lead_end_mm: st.lead_end_mm,
        };
        let guarded_strands = ensure_ribbon_sweep_safe_spline(&mut spine, bvh, &st, clear_r);
        st.lead_start_mm = spine.lead_start_mm;
        st.lead_end_mm = spine.lead_end_mm;

        final_strands = st
            .spec
            .strands
            .iter()
            .enumerate()
            .map(|(k, s_spec)| SolvedStrand {
                label: s_spec.label.clone(),
                color: s_spec.color.clone(),
                diameter: st.spec.strand_od,
                points: guarded_strands[k].clone(),
                start_face: strand_start_faces[k],
                end_face: strand_end_faces[k],
                start_seat_mm: st.seat_start_mm,
                end_seat_mm: st.seat_end_mm,
            })
            .collect();
        ribbon_spine = Some(spine);
    } else {
        let start_lead_pt = add_scaled(strand_start_faces[0], st.start_dir, st.lead_start_mm);
        let end_lead_pt = add_scaled(strand_end_faces[0], st.end_dir, st.lead_end_mm);
        let mut interior_raw = vec![start_lead_pt];
        if i_lo <= i_hi {
            interior_raw.extend_from_slice(&st.p[i_lo..=i_hi]);
        }
        interior_raw.push(end_lead_pt);

        let mut buf = interior_raw.clone();
        for _ in 0..2 {
            buf.copy_from_slice(&interior_raw);
            for i in 1..interior_raw.len() - 1 {
                interior_raw[i] = [
                    0.25 * buf[i - 1][0] + 0.5 * buf[i][0] + 0.25 * buf[i + 1][0],
                    0.25 * buf[i - 1][1] + 0.5 * buf[i][1] + 0.25 * buf[i + 1][1],
                    0.25 * buf[i - 1][2] + 0.5 * buf[i][2] + 0.25 * buf[i + 1][2],
                ];
            }
        }
        let mut resampled = resample_polyline_uniform(&interior_raw, max_spacing.max(2.2), None);
        project_strand_clear_of_bvh(&mut resampled, clear_r, bvh, &st, 8);
        let mut relaxed = relax_strand_cusps(&resampled, cusp_min_r, bvh, &st, clear_r);
        project_strand_clear_of_bvh(&mut relaxed, clear_r, bvh, &st, 4);
        apply_hermite_lead_shoulders(
            &mut relaxed,
            st.start_dir,
            st.end_dir,
            st.spec.strand_od,
            strand_start_faces[0],
            strand_end_faces[0],
            bvh,
            &st,
            clear_r,
        );

        let mut interior_mid: Vec<Vec3> = relaxed
            .iter()
            .skip(1)
            .take(relaxed.len().saturating_sub(2))
            .copied()
            .filter(|&pt| dist(pt, start_lead_pt) >= 1.4 && dist(pt, end_lead_pt) >= 1.4)
            .collect();

        let (points, ls, le) = ensure_sweep_safe_spline(
            &mut interior_mid,
            strand_start_faces[0],
            strand_end_faces[0],
            st.start_dir,
            st.end_dir,
            st.seat_start_mm,
            st.seat_end_mm,
            st.lead_start_mm,
            st.lead_end_mm,
            bvh,
            &st,
            clear_r,
        );
        st.lead_start_mm = ls;
        st.lead_end_mm = le;

        final_strands = vec![SolvedStrand {
            label: st.spec.strands[0].label.clone(),
            color: st.spec.strands[0].color.clone(),
            diameter: st.spec.strand_od,
            points,
            start_face: strand_start_faces[0],
            end_face: strand_end_faces[0],
            start_seat_mm: st.seat_start_mm,
            end_seat_mm: st.seat_end_mm,
        }];
    }

    let mut min_bend_radius_mm = f64::INFINITY;
    let mut min_bend_at = st.p[0];
    let mut min_bend_idx = 0usize;
    let mut max_edgewise_deg_per_mm = 0.0f64;
    let mut max_edge_at = st.p[0];
    let mut min_bvh_clearance_mm = f64::INFINITY;
    let mut min_clr_at = st.p[0];

    for i in 1..n.saturating_sub(1) {
        let v1 = sub(st.p[i], st.p[i - 1]);
        let v2 = sub(st.p[i + 1], st.p[i]);
        let l1 = len(v1);
        let l2 = len(v2);
        let u1 = normalize_default(v1);
        let u2 = normalize_default(v2);
        let ang = clamp(dot(u1, u2), -1.0, 1.0).acos();
        let avg_l = 0.5 * (l1 + l2);
        if ang > 1e-4 {
            let r = avg_l / ang;
            if r < min_bend_radius_mm {
                min_bend_radius_mm = r;
                min_bend_at = st.p[i];
                min_bend_idx = i;
            }
        }
        if st.spec.kind == RouteKind::Ribbon {
            let turn_vec = sub(u2, u1);
            let edge_turn_deg = dot(turn_vec, st.d1[i]).abs().to_degrees();
            let rate = edge_turn_deg / avg_l.max(1e-3);
            if rate > max_edgewise_deg_per_mm {
                max_edgewise_deg_per_mm = rate;
                max_edge_at = st.p[i];
            }
        }
    }

    if let Some(b) = bvh
        && !st.spec.skip_bvh
    {
        for s in &final_strands {
            let half_od = s.diameter * 0.5;
            for i in 0..s.points.len() {
                let pt = s.points[i];
                if !is_strand_point_excluded(pt, s.start_face, s.end_face, &st)
                    && let Some(hit) = signed_distance_to_bvh(b, pt, 10.0, st.skip_mask.as_deref())
                {
                    let clr = hit.signed_dist - half_od;
                    if clr < min_bvh_clearance_mm {
                        min_bvh_clearance_mm = clr;
                        min_clr_at = pt;
                    }
                }
                if i + 1 < s.points.len() {
                    let mid = lerp(pt, s.points[i + 1], 0.5);
                    if !is_strand_point_excluded(mid, s.start_face, s.end_face, &st)
                        && let Some(hit) =
                            signed_distance_to_bvh(b, mid, 10.0, st.skip_mask.as_deref())
                    {
                        let clr = hit.signed_dist - half_od;
                        if clr < min_bvh_clearance_mm {
                            min_bvh_clearance_mm = clr;
                            min_clr_at = mid;
                        }
                    }
                }
            }
        }
    }

    let route = SolvedRoute {
        spec: st.spec.clone(),
        nodes: st.p.clone(),
        tangents: st.t.clone(),
        d1: st.d1.clone(),
        d2: st.d2.clone(),
        strands: final_strands,
        metrics: RouteMetrics {
            length_mm: round2(total_len),
            min_bend_radius_mm: if min_bend_radius_mm.is_infinite() {
                999.0
            } else {
                round2(min_bend_radius_mm)
            },
            min_bend_at,
            min_bend_idx,
            max_edgewise_deg_per_mm: round2(max_edgewise_deg_per_mm),
            max_edge_at,
            min_bvh_clearance_mm: if min_bvh_clearance_mm.is_infinite() {
                99.0
            } else {
                round2(min_bvh_clearance_mm)
            },
            min_clr_at,
        },
    };
    (st, route, ribbon_spine)
}
