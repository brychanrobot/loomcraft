use super::types::{SolverState, is_centerline_excluded_for_bvh, is_excluded};
use crate::bvh::{Bvh, segment_hits_bvh, signed_distance_to_bvh};
use crate::math3d::{
    Vec3, add, add_scaled, any_perpendicular, clamp, cross, dist, dot, len, lerp, normalize,
    normalize_default, parallel_transport, project_orthogonal, rotate_around_axis,
    segment_segment_closest, signed_angle_around, sub,
};
use crate::spec::{GuideType, RouteKind};

pub(crate) fn update_bishop_frame(st: &mut SolverState) {
    let n = st.p.len();
    if n < 2 {
        return;
    }
    let i_first_int = st.lead_idx_start.min(n - 1);
    let i_last_int = (n - 1).saturating_sub(st.lead_idx_end).max(i_first_int);

    for i in 0..=i_first_int {
        st.t[i] = st.start_dir;
    }
    for i in (i_first_int + 1)..i_last_int {
        let i0 = i.saturating_sub(2).max(i_first_int);
        let i1 = (i + 2).min(i_last_int);
        st.t[i] = normalize(sub(st.p[i1], st.p[i0]), st.t[i - 1]);
    }
    let neg_end = [-st.end_dir[0], -st.end_dir[1], -st.end_dir[2]];
    for t in st.t.iter_mut().take(n).skip(i_last_int) {
        *t = neg_end;
    }

    let mut straightness = vec![1.0f64; n];
    for (i, s_val) in straightness
        .iter_mut()
        .enumerate()
        .take(i_last_int)
        .skip(i_first_int + 1)
    {
        let a = normalize(sub(st.p[i], st.p[i - 1]), st.t[i]);
        let b = normalize(sub(st.p[i + 1], st.p[i]), st.t[i]);
        let turn = clamp(dot(a, b), -1.0, 1.0).acos();
        *s_val = 1.0 / (0.15 + turn * 4.0);
    }

    let mut pins: Vec<(usize, Vec3)> = vec![(i_first_int, st.start_row)];
    for g in &st.spec.guides {
        let Some(hint) = g.pin_row_hint else {
            continue;
        };
        let s_lo = (g.s_min.unwrap_or(0.0) * (n - 1) as f64).floor() as isize;
        let s_hi = (g.s_max.unwrap_or(1.0) * (n - 1) as f64).ceil() as isize;
        let mut best_idx: Option<usize> = None;
        let mut best_d = f64::INFINITY;
        let target = g.p1.map_or(g.p0, |p1| lerp(g.p0, p1, 0.5));
        let lo = (i_first_int + 1).max(s_lo.max(0) as usize);
        let hi = i_last_int.saturating_sub(1).min(s_hi.max(0) as usize);
        if lo <= hi {
            for (i, &pt) in st.p.iter().enumerate().take(hi + 1).skip(lo) {
                let dd = dist(pt, target);
                if dd < best_d {
                    best_d = dd;
                    best_idx = Some(i);
                }
            }
        }
        if let Some(idx) = best_idx
            && idx > i_first_int
            && idx < i_last_int
        {
            let hint_proj = project_orthogonal(hint, st.t[idx]);
            if len(hint_proj) > 0.15 {
                pins.push((idx, normalize_default(hint_proj)));
            }
        }
    }
    pins.push((i_last_int, st.end_row));
    pins.sort_by_key(|p| p.0);

    for i in 0..=i_first_int {
        st.d1[i] = st.start_row;
    }
    for s in 0..pins.len() - 1 {
        let (a_idx, a_row) = pins[s];
        let (b_idx, b_row) = pins[s + 1];
        if b_idx <= a_idx {
            continue;
        }
        let mut cur = normalize(
            project_orthogonal(a_row, st.t[a_idx]),
            any_perpendicular(st.t[a_idx]),
        );
        st.d1[a_idx] = cur;
        for i in (a_idx + 1)..=b_idx {
            cur = parallel_transport(cur, st.t[i - 1], st.t[i]);
            st.d1[i] = cur;
        }

        let err = signed_angle_around(st.d1[b_idx], b_row, st.t[b_idx]);
        let mut w_sum = 0.0;
        let mut weights = Vec::with_capacity(b_idx - a_idx);
        for i in a_idx..b_idx {
            let w = 0.5 * (straightness[i] + straightness[i + 1]);
            weights.push(w);
            w_sum += w;
        }
        let mut acc = 0.0;
        let denom = w_sum.max(1e-9);
        for i in (a_idx + 1)..=b_idx {
            acc += weights[i - a_idx - 1] / denom;
            st.d1[i] = normalize(
                rotate_around_axis(st.d1[i], st.t[i], err * acc),
                any_perpendicular(st.t[i]),
            );
        }
    }
    for i in i_last_int..n {
        st.d1[i] = st.end_row;
    }
    for i in 0..n {
        st.d2[i] = normalize(cross(st.t[i], st.d1[i]), any_perpendicular(st.t[i]));
    }
}

pub(crate) fn enforce_length_constraints(st: &mut SolverState, passes: usize) {
    let n = st.p.len();
    let lo = st.lead_idx_start;
    let hi = (n - 1).saturating_sub(st.lead_idx_end);
    if hi < lo + 2 {
        return;
    }
    let seg_len = st.seg_len;
    for _ in 0..passes {
        for i in lo..hi {
            let j = i + 1;
            let diff = sub(st.p[j], st.p[i]);
            let d = len(diff);
            if d < 1e-9 {
                continue;
            }
            let corr = (d - seg_len) / d;
            if i == lo {
                st.p[j] = add_scaled(st.p[j], diff, -corr);
            } else if j == hi {
                st.p[i] = add_scaled(st.p[i], diff, corr);
            } else {
                st.p[i] = add_scaled(st.p[i], diff, 0.5 * corr);
                st.p[j] = add_scaled(st.p[j], diff, -0.5 * corr);
            }
        }
        for i in (lo..hi).rev() {
            let j = i + 1;
            let diff = sub(st.p[j], st.p[i]);
            let d = len(diff);
            if d < 1e-9 {
                continue;
            }
            let corr = (d - seg_len) / d;
            if i == lo {
                st.p[j] = add_scaled(st.p[j], diff, -corr);
            } else if j == hi {
                st.p[i] = add_scaled(st.p[i], diff, corr);
            } else {
                st.p[i] = add_scaled(st.p[i], diff, 0.5 * corr);
                st.p[j] = add_scaled(st.p[j], diff, -0.5 * corr);
            }
        }
    }
}

pub(crate) fn enforce_pins(st: &mut SolverState) {
    let n = st.p.len();
    let ls_denom = st.lead_idx_start.max(1) as f64;
    for i in 0..=st.lead_idx_start.min(n - 1) {
        st.p[i] = add_scaled(
            st.spec.start.pos,
            st.start_dir,
            (st.lead_start_mm * i as f64) / ls_denom,
        );
    }
    let le_denom = st.lead_idx_end.max(1) as f64;
    for i in 0..=st.lead_idx_end.min(n - 1) {
        st.p[n - 1 - i] = add_scaled(
            st.spec.end.pos,
            st.end_dir,
            (st.lead_end_mm * i as f64) / le_denom,
        );
    }
}

pub(crate) fn apply_guides(st: &mut SolverState) {
    if st.spec.guides.is_empty() {
        return;
    }
    let n = st.p.len();
    let i_lo_lim = st.lead_idx_start + 1;
    let i_hi_lim = n.saturating_sub(2 + st.lead_idx_end);
    if i_lo_lim > i_hi_lim {
        return;
    }
    for g in &st.spec.guides {
        let stiff_base = g.stiffness.unwrap_or(0.85);
        if stiff_base <= 0.0 {
            continue;
        }
        let s_lo = i_lo_lim.max((g.s_min.unwrap_or(0.0) * (n - 1) as f64).floor() as usize);
        let s_hi = i_hi_lim.min((g.s_max.unwrap_or(1.0) * (n - 1) as f64).ceil() as usize);
        if s_lo > s_hi {
            continue;
        }
        let fade = 3usize;
        for (i, pt) in st.p.iter_mut().enumerate().take(s_hi + 1).skip(s_lo) {
            let mut win = 1.0f64;
            if g.s_min.is_some() && i - s_lo < fade {
                win = win.min((i - s_lo + 1) as f64 / (fade + 1) as f64);
            }
            if g.s_max.is_some() && s_hi - i < fade {
                win = win.min((s_hi - i + 1) as f64 / (fade + 1) as f64);
            }
            let stiff = stiff_base * win;
            match g.guide_type {
                GuideType::Ring => {
                    if let Some(radius) = g.radius {
                        let d = dist(*pt, g.p0);
                        if d > radius {
                            let to_center = normalize_default(sub(g.p0, *pt));
                            *pt = add_scaled(*pt, to_center, (d - radius) * stiff);
                        }
                    }
                }
                GuideType::Tube => {
                    if let (Some(p1), Some(radius)) = (g.p1, g.radius) {
                        let ab = sub(p1, g.p0);
                        let ab_sq = dot(ab, ab);
                        if ab_sq < 1e-9 {
                            continue;
                        }
                        let raw_t = dot(sub(*pt, g.p0), ab) / ab_sq;
                        if !(-0.04..=1.04).contains(&raw_t) {
                            continue;
                        }
                        let end_fade = if raw_t < 0.0 {
                            clamp(1.0 + raw_t / 0.04, 0.0, 1.0)
                        } else if raw_t > 1.0 {
                            clamp(1.0 - (raw_t - 1.0) / 0.04, 0.0, 1.0)
                        } else {
                            1.0
                        };
                        let u = clamp(raw_t, 0.0, 1.0);
                        let proj = add_scaled(g.p0, ab, u);
                        let off = sub(*pt, proj);
                        let d = len(off);
                        if d > radius {
                            *pt = add_scaled(*pt, off, -((d - radius) / d) * stiff * end_fade);
                        }
                    }
                }
                GuideType::Box => {
                    if let Some(p1) = g.p1 {
                        let cx = clamp(pt[0], g.p0[0], p1[0]);
                        let cy = clamp(pt[1], g.p0[1], p1[1]);
                        let cz = clamp(pt[2], g.p0[2], p1[2]);
                        *pt = lerp(*pt, [cx, cy, cz], stiff);
                    }
                }
            }
        }
    }
}

pub(crate) fn apply_bvh_push_out(st: &mut SolverState, bvh: Option<&Bvh>, strength: f64) {
    let Some(bvh) = bvh else {
        return;
    };
    if st.spec.skip_bvh {
        return;
    }
    let n = st.p.len();
    let i_lo = st.lead_idx_start + 1;
    let i_hi = n.saturating_sub(2 + st.lead_idx_end);
    if i_lo > i_hi {
        return;
    }
    let r = st.spec.strand_od * 0.5 + st.spec.clearance_margin.unwrap_or(0.35);

    for i in i_lo..=i_hi {
        if is_centerline_excluded_for_bvh(st.p[i], st) {
            continue;
        }
        if let Some([x_lo, x_hi]) = st.spec.x_clamp {
            if st.p[i][0] < x_lo {
                st.p[i][0] = x_lo;
            }
            if st.p[i][0] > x_hi {
                st.p[i][0] = x_hi;
            }
        }

        if let Some(hit_c) = signed_distance_to_bvh(bvh, st.p[i], 12.0, st.skip_mask.as_deref())
            && hit_c.signed_dist < r
        {
            let cap = if hit_c.inside { 4.0 } else { 1.5 };
            let push = (r - hit_c.signed_dist) * strength;
            st.p[i] = add_scaled(st.p[i], hit_c.normal, push.min(cap));
        }

        if st.spec.kind == RouteKind::Ribbon && st.ribbon_half_w > 0.2 {
            let fracs: &[f64] = if st.spec.strands.len() >= 4 {
                &[-1.0, -0.5, 0.5, 1.0]
            } else {
                &[-1.0, 1.0]
            };
            for &f in fracs {
                let probe = add_scaled(st.p[i], st.d1[i], f * st.ribbon_half_w);
                if is_centerline_excluded_for_bvh(probe, st) {
                    continue;
                }
                if let Some(hit_e) =
                    signed_distance_to_bvh(bvh, probe, 8.0, st.skip_mask.as_deref())
                    && hit_e.signed_dist < r
                {
                    let cap = if hit_e.inside { 1.2 } else { 0.7 };
                    st.p[i] = add_scaled(
                        st.p[i],
                        hit_e.normal,
                        ((r - hit_e.signed_dist) * strength * 0.38).min(cap),
                    );
                }
            }
        }
    }

    for i in i_lo..i_hi {
        let mid = [
            (st.p[i][0] + st.p[i + 1][0]) * 0.5,
            (st.p[i][1] + st.p[i + 1][1]) * 0.5,
            (st.p[i][2] + st.p[i + 1][2]) * 0.5,
        ];
        if is_centerline_excluded_for_bvh(mid, st) {
            continue;
        }
        if let Some(mid_hit) = signed_distance_to_bvh(bvh, mid, 10.0, st.skip_mask.as_deref())
            && mid_hit.signed_dist < r
        {
            let push = 0.6 * ((r - mid_hit.signed_dist) * strength).min(3.0);
            st.p[i] = add_scaled(st.p[i], mid_hit.normal, push);
            if i < i_hi {
                st.p[i + 1] = add_scaled(st.p[i + 1], mid_hit.normal, push);
            }
            continue;
        }
        if let Some(seg_hit) = segment_hits_bvh(bvh, st.p[i], st.p[i + 1], st.skip_mask.as_deref())
        {
            let ref_pt = if i > 0 { st.p[i - 1] } else { st.p[i] };
            let side_sign = if dot(sub(ref_pt, seg_hit.point), seg_hit.normal) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            let push = (r * strength).min(2.0) * side_sign;
            st.p[i] = add_scaled(st.p[i], seg_hit.normal, push);
            if i < i_hi {
                st.p[i + 1] = add_scaled(st.p[i + 1], seg_hit.normal, push);
            }
        }
    }
}

pub(crate) fn apply_bend_relaxation(st: &mut SolverState, step_scale: f64) {
    let n = st.p.len();
    let i_lo = st.lead_idx_start + 1;
    let i_hi = n.saturating_sub(2 + st.lead_idx_end);
    if i_lo > i_hi {
        return;
    }
    let w_out = (st.spec.bend_stiffness.unwrap_or(0.12) * step_scale).min(0.22);
    let ratio = if st.spec.kind == RouteKind::Ribbon {
        st.spec.anisotropy.unwrap_or(16.0)
    } else {
        1.0
    };
    let w_in = (w_out * ratio.sqrt()).min(0.28);
    let min_r = st
        .spec
        .min_bend_radius
        .unwrap_or_else(|| (st.spec.strand_od * 2.5).max(4.0));

    let mut deltas = vec![[0.0, 0.0, 0.0]; n];
    for (i, delta) in deltas.iter_mut().enumerate().take(i_hi + 1).skip(i_lo) {
        let mid = [
            (st.p[i - 1][0] + st.p[i + 1][0]) * 0.5,
            (st.p[i - 1][1] + st.p[i + 1][1]) * 0.5,
            (st.p[i - 1][2] + st.p[i + 1][2]) * 0.5,
        ];
        let err = sub(mid, st.p[i]);
        let e_in = dot(err, st.d1[i]);
        let e_out = dot(err, st.d2[i]);

        let err_len = len(err);
        let max_err = (st.seg_len * st.seg_len) / min_r.max(0.5);
        let r_boost = if err_len > max_err {
            (err_len / max_err).min(1.6)
        } else {
            1.0
        };

        let shift_in = e_in * (w_in * r_boost).min(0.32);
        let shift_out = e_out * (w_out * r_boost).min(0.26);
        *delta = [
            st.d1[i][0] * shift_in + st.d2[i][0] * shift_out,
            st.d1[i][1] * shift_in + st.d2[i][1] * shift_out,
            st.d1[i][2] * shift_in + st.d2[i][2] * shift_out,
        ];
    }

    for (i, &delta) in deltas.iter().enumerate().take(i_hi + 1).skip(i_lo) {
        st.p[i] = add(st.p[i], delta);
    }

    if i_hi > i_lo {
        let start_target = add_scaled(st.p[st.lead_idx_start], st.start_dir, st.seg_len);
        let end_target = add_scaled(st.p[n - 1 - st.lead_idx_end], st.end_dir, st.seg_len);
        let exit_w = (w_out * 1.8).clamp(0.18, 0.45);
        st.p[i_lo] = lerp(st.p[i_lo], start_target, exit_w);
        st.p[i_hi] = lerp(st.p[i_hi], end_target, exit_w);
    }
}

pub(crate) fn apply_cable_repulsion(states: &mut [SolverState], strength: f64) {
    let margin = 0.6;
    let count = states.len();
    for a in 0..count {
        for b in (a + 1)..count {
            let (left, right) = states.split_at_mut(b);
            let sa = &mut left[a];
            let sb = &mut right[0];
            let a_lo = sa.lead_idx_start + 1;
            let a_hi = sa.p.len().saturating_sub(2 + sa.lead_idx_end);
            let b_lo = sb.lead_idx_start + 1;
            let b_hi = sb.p.len().saturating_sub(2 + sb.lead_idx_end);
            if a_lo >= a_hi || b_lo >= b_hi {
                continue;
            }
            let base_clear = sa.spec.strand_od * 0.5 + sb.spec.strand_od * 0.5 + margin;
            for i in a_lo..a_hi {
                if is_excluded(sa.p[i], sa) {
                    continue;
                }
                for j in b_lo..b_hi {
                    if is_excluded(sb.p[j], sb) {
                        continue;
                    }
                    let coplanar = dot(sa.d1[i], sb.d1[j]).abs();
                    let ribbon_extra = if coplanar > 0.55 {
                        0.5 * (sa.ribbon_half_w + sb.ribbon_half_w)
                    } else {
                        sa.ribbon_half_w.max(sb.ribbon_half_w) * 0.35
                    };
                    let min_clear = base_clear + ribbon_extra;
                    let hit = segment_segment_closest(sa.p[i], sa.p[i + 1], sb.p[j], sb.p[j + 1]);
                    if hit.dist_sq < min_clear * min_clear {
                        let d = hit.dist_sq.sqrt();
                        let push = (min_clear - d) * 0.5 * strength;
                        let mut n_vec = if d > 1e-4 {
                            normalize_default(sub(hit.cp, hit.cq))
                        } else {
                            any_perpendicular(sa.t[i])
                        };
                        if dot(sa.t[i], sb.t[j]).abs() < 0.7
                            && sa.t[i][2].abs() < 0.6
                            && sb.t[j][2].abs() < 0.6
                        {
                            let z_sign = if n_vec[2] >= 0.0 { 1.0 } else { -1.0 };
                            n_vec = normalize_default([
                                n_vec[0] * 0.45,
                                n_vec[1] * 0.45,
                                n_vec[2] * 0.45 + z_sign * 0.85,
                            ]);
                        }
                        sa.p[i] = add_scaled(sa.p[i], n_vec, push * (1.0 - hit.s));
                        sa.p[i + 1] = add_scaled(sa.p[i + 1], n_vec, push * hit.s);
                        sb.p[j] = add_scaled(sb.p[j], n_vec, -push * (1.0 - hit.t));
                        sb.p[j + 1] = add_scaled(sb.p[j + 1], n_vec, -push * hit.t);
                    }
                }
            }
        }
    }
}

pub(crate) fn smooth_tight_bends(st: &mut SolverState, min_r: f64) {
    let n = st.p.len();
    let i_lo = st.lead_idx_start + 1;
    let i_hi = n.saturating_sub(2 + st.lead_idx_end);
    if i_hi < i_lo + 1 {
        return;
    }
    let max_turn = clamp(st.seg_len / min_r.max(1.0), 0.08, 0.72);
    for i in i_lo..=i_hi {
        let u1 = normalize_default(sub(st.p[i], st.p[i - 1]));
        let u2 = normalize_default(sub(st.p[i + 1], st.p[i]));
        let turn = clamp(dot(u1, u2), -1.0, 1.0).acos();
        if turn > max_turn {
            let mid = [
                (st.p[i - 1][0] + st.p[i + 1][0]) * 0.5,
                (st.p[i - 1][1] + st.p[i + 1][1]) * 0.5,
                (st.p[i - 1][2] + st.p[i + 1][2]) * 0.5,
            ];
            let w = clamp((turn - max_turn) / turn, 0.1, 0.55);
            st.p[i] = lerp(st.p[i], mid, w);
        }
    }
}
