use super::strand::{cubic_bezier_pt, is_bvh_safe_segment_pt};
use super::types::{SolverState, is_strand_point_excluded};
use crate::bvh::{Bvh, segment_hits_bvh, signed_distance_to_bvh};
use crate::math3d::{
    Vec3, add_scaled, any_perpendicular, clamp, dist, dot, len, lerp, normalize, normalize_default,
    project_orthogonal, rotate_around_axis, sub,
};

#[allow(clippy::too_many_arguments)]
pub(crate) fn compute_pitch_at_arc(
    s: f64,
    total_len: f64,
    lead_start_mm: f64,
    lead_end_mm: f64,
    fan_len: f64,
    start_pitch: f64,
    end_pitch: f64,
    strand_pitch: f64,
    m: usize,
) -> f64 {
    let mut pitch = strand_pitch;
    if m > 1 && fan_len > 1e-3 {
        let s_after_start = s - lead_start_mm;
        let s_before_end = total_len - lead_end_mm - s;
        if s_after_start < fan_len {
            let u = clamp(s_after_start / fan_len, 0.0, 1.0);
            let sm = u * u * (3.0 - 2.0 * u);
            pitch = start_pitch + (strand_pitch - start_pitch) * sm;
        } else if s_before_end < fan_len {
            let u = clamp(s_before_end / fan_len, 0.0, 1.0);
            let sm = u * u * (3.0 - 2.0 * u);
            pitch = end_pitch + (strand_pitch - end_pitch) * sm;
        }
    }
    pitch
}

#[inline]
pub(crate) fn ribbon_strand_pos(c: Vec3, d1: Vec3, pitch: f64, k: usize, m: usize) -> Vec3 {
    add_scaled(c, d1, (k as f64 - (m - 1) as f64 * 0.5) * pitch)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn station_ribbon_clearance(
    c: Vec3,
    d1: Vec3,
    pitch: f64,
    m: usize,
    start_faces: &[Vec3],
    end_faces: &[Vec3],
    bvh: &Bvh,
    st: &SolverState,
    clear_r: f64,
) -> (f64, Vec3, bool, bool, Vec3) {
    let mut min_clr = f64::INFINITY;
    let mut worst_normal = [0.0, 0.0, 1.0];
    let mut worst_inside = false;
    let mut any_hit = false;
    let (mut push_x, mut push_y, mut push_z, mut push_w) = (0.0, 0.0, 0.0, 0.0);
    for k in 0..m {
        let q = ribbon_strand_pos(c, d1, pitch, k, m);
        if is_strand_point_excluded(q, start_faces[k], end_faces[k], st) {
            continue;
        }
        let Some(hit) = signed_distance_to_bvh(bvh, q, 10.0, st.skip_mask.as_deref()) else {
            continue;
        };
        any_hit = true;
        if hit.signed_dist < min_clr {
            min_clr = hit.signed_dist;
            worst_normal = hit.normal;
            worst_inside = hit.inside;
        }
        if hit.signed_dist < clear_r {
            let w = clear_r - hit.signed_dist + 0.05;
            push_x += hit.normal[0] * w;
            push_y += hit.normal[1] * w;
            push_z += hit.normal[2] * w;
            push_w += w;
        }
    }
    let avg_push = if push_w > 1e-9 {
        [push_x / push_w, push_y / push_w, push_z / push_w]
    } else {
        [0.0, 0.0, 0.0]
    };
    (min_clr, worst_normal, worst_inside, any_hit, avg_push)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn is_ribbon_station_bvh_safe(
    c: Vec3,
    d1: Vec3,
    pitch: f64,
    prev_c: Vec3,
    prev_d1: Vec3,
    prev_pitch: f64,
    next_c: Vec3,
    next_d1: Vec3,
    next_pitch: f64,
    m: usize,
    start_faces: &[Vec3],
    end_faces: &[Vec3],
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) -> bool {
    if bvh.is_none() || st.spec.skip_bvh {
        return true;
    }
    for k in 0..m {
        let q = ribbon_strand_pos(c, d1, pitch, k, m);
        let q_prev = ribbon_strand_pos(prev_c, prev_d1, prev_pitch, k, m);
        let q_next = ribbon_strand_pos(next_c, next_d1, next_pitch, k, m);
        if !is_bvh_safe_segment_pt(
            q,
            q_prev,
            q_next,
            start_faces[k],
            end_faces[k],
            bvh,
            st,
            clear_r,
        ) {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn is_ribbon_sample_chain_bvh_safe(
    prev_c: Vec3,
    prev_d1: Vec3,
    prev_pitch: f64,
    samples_c: &[Vec3],
    samples_d1: &[Vec3],
    samples_pitch: &[f64],
    end_c: Vec3,
    end_d1: Vec3,
    end_pitch: f64,
    m: usize,
    start_faces: &[Vec3],
    end_faces: &[Vec3],
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) -> bool {
    if bvh.is_none() || st.spec.skip_bvh {
        return true;
    }
    for i in 0..samples_c.len() {
        let (p_c, p_d1, p_p) = if i == 0 {
            (prev_c, prev_d1, prev_pitch)
        } else {
            (samples_c[i - 1], samples_d1[i - 1], samples_pitch[i - 1])
        };
        let (n_c, n_d1, n_p) = if i + 1 == samples_c.len() {
            (end_c, end_d1, end_pitch)
        } else {
            (samples_c[i + 1], samples_d1[i + 1], samples_pitch[i + 1])
        };
        if !is_ribbon_station_bvh_safe(
            samples_c[i],
            samples_d1[i],
            samples_pitch[i],
            p_c,
            p_d1,
            p_p,
            n_c,
            n_d1,
            n_p,
            m,
            start_faces,
            end_faces,
            bvh,
            st,
            clear_r,
        ) {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn project_ribbon_spine_clear_of_bvh(
    center: &mut [Vec3],
    d1: &mut [Vec3],
    pitch: &[f64],
    clear_r: f64,
    bvh: Option<&Bvh>,
    st: &SolverState,
    passes: usize,
    start_faces: &[Vec3],
    end_faces: &[Vec3],
) {
    let Some(bvh) = bvh else {
        return;
    };
    if st.spec.skip_bvh || center.len() < 3 {
        return;
    }
    let m = st.spec.strands.len();
    let s_len = center.len();
    let skip_mask = st.skip_mask.as_deref();
    let sub_ts = [0.25, 0.5, 0.75];
    let twist_degs = [6.0f64, -6.0, 12.0, -12.0, 20.0, -20.0, 30.0, -30.0];
    let max_neighbor_angle_cos = (35.0f64.to_radians()).cos();

    for _ in 0..passes {
        let mut moved = false;
        for s in 1..(s_len - 1) {
            let tang = normalize(sub(center[s + 1], center[s - 1]), [0.0, 0.0, 1.0]);
            d1[s] = normalize(project_orthogonal(d1[s], tang), d1[s]);

            let (min_clr, worst_normal, worst_inside, any_hit, avg_push) = station_ribbon_clearance(
                center[s],
                d1[s],
                pitch[s],
                m,
                start_faces,
                end_faces,
                bvh,
                st,
                clear_r,
            );
            if any_hit && min_clr < clear_r {
                let cap = if worst_inside { 3.5 } else { 1.8 };
                let need = (clear_r - min_clr + 0.05).min(cap);
                let c_trans = add_scaled(center[s], worst_normal, need);
                let (after_clr, _, _, _, _) = station_ribbon_clearance(
                    c_trans,
                    d1[s],
                    pitch[s],
                    m,
                    start_faces,
                    end_faces,
                    bvh,
                    st,
                    clear_r,
                );
                if after_clr > min_clr + 0.01 {
                    center[s] = c_trans;
                    moved = true;
                } else {
                    let neighbor_mid = normalize(
                        project_orthogonal(lerp(d1[s - 1], d1[s + 1], 0.5), tang),
                        d1[s],
                    );
                    let mut best_c = None;
                    let mut best_d1 = None;
                    let mut best_clr = min_clr + 0.01;
                    for deg in twist_degs {
                        let d1_cand =
                            normalize(rotate_around_axis(d1[s], tang, deg.to_radians()), d1[s]);
                        if dot(d1_cand, neighbor_mid) < max_neighbor_angle_cos {
                            continue;
                        }
                        for sc in [0.0, 0.5] {
                            let c_cand = if sc > 0.0 {
                                add_scaled(center[s], worst_normal, need * sc)
                            } else {
                                center[s]
                            };
                            let (res_clr, _, _, _, _) = station_ribbon_clearance(
                                c_cand,
                                d1_cand,
                                pitch[s],
                                m,
                                start_faces,
                                end_faces,
                                bvh,
                                st,
                                clear_r,
                            );
                            if res_clr > best_clr {
                                best_clr = res_clr;
                                best_c = Some(c_cand);
                                best_d1 = Some(d1_cand);
                            }
                        }
                    }
                    if let (Some(bc), Some(bd1)) = (best_c, best_d1) {
                        center[s] = bc;
                        d1[s] = bd1;
                        moved = true;
                        for nb in [s - 1, s + 1] {
                            if nb == 0 || nb >= s_len - 1 {
                                continue;
                            }
                            let nb_tang =
                                normalize(sub(center[nb + 1], center[nb - 1]), [0.0, 0.0, 1.0]);
                            let (nb_cur_clr, _, _, _, _) = station_ribbon_clearance(
                                center[nb],
                                d1[nb],
                                pitch[nb],
                                m,
                                start_faces,
                                end_faces,
                                bvh,
                                st,
                                clear_r,
                            );
                            let nb_cand = normalize(
                                project_orthogonal(lerp(d1[nb], bd1, 0.2), nb_tang),
                                d1[nb],
                            );
                            let (nb_after_clr, _, _, nb_after_hit, _) = station_ribbon_clearance(
                                center[nb],
                                nb_cand,
                                pitch[nb],
                                m,
                                start_faces,
                                end_faces,
                                bvh,
                                st,
                                clear_r,
                            );
                            if !nb_after_hit || nb_after_clr >= nb_cur_clr.min(clear_r) - 0.02 {
                                d1[nb] = nb_cand;
                            }
                        }
                    } else {
                        let avg_len = len(avg_push);
                        if avg_len > 1e-6 {
                            let sc = if avg_len > cap { cap / avg_len } else { 1.0 };
                            center[s] = add_scaled(center[s], avg_push, sc);
                            moved = true;
                        }
                    }
                }
            }
        }

        for s in 0..(s_len - 1) {
            let mut worst_push: Option<Vec3> = None;
            let mut worst_u = 0.5f64;
            let mut worst_depth = 0.0f64;
            for k in 0..m {
                let p0 = ribbon_strand_pos(center[s], d1[s], pitch[s], k, m);
                let p1 = ribbon_strand_pos(center[s + 1], d1[s + 1], pitch[s + 1], k, m);
                for u in sub_ts {
                    let q = lerp(p0, p1, u);
                    if is_strand_point_excluded(q, start_faces[k], end_faces[k], st) {
                        continue;
                    }
                    if let Some(hit) = signed_distance_to_bvh(bvh, q, 8.0, skip_mask)
                        && hit.signed_dist < clear_r
                    {
                        let depth = clear_r - hit.signed_dist;
                        if depth > worst_depth {
                            worst_depth = depth;
                            let cap = if hit.inside { 3.0 } else { 1.4 };
                            let push = (depth + 0.05).min(cap);
                            worst_push = Some([
                                hit.normal[0] * push,
                                hit.normal[1] * push,
                                hit.normal[2] * push,
                            ]);
                            worst_u = u;
                        }
                    }
                }
                let mid = lerp(p0, p1, 0.5);
                if !is_strand_point_excluded(mid, start_faces[k], end_faces[k], st)
                    && let Some(seg_hit) = segment_hits_bvh(bvh, p0, p1, skip_mask)
                {
                    let ref_pt = if s > 0 {
                        ribbon_strand_pos(center[s - 1], d1[s - 1], pitch[s - 1], k, m)
                    } else {
                        p0
                    };
                    let side_sign = if dot(sub(ref_pt, seg_hit.point), seg_hit.normal) >= 0.0 {
                        1.0
                    } else {
                        -1.0
                    };
                    let push = (clear_r * 0.85).min(1.8) * side_sign;
                    worst_push = Some([
                        seg_hit.normal[0] * push,
                        seg_hit.normal[1] * push,
                        seg_hit.normal[2] * push,
                    ]);
                    worst_u = 0.5;
                    worst_depth = worst_depth.max(clear_r);
                }
            }
            if let Some(wp) = worst_push {
                if s > 0 {
                    center[s] = add_scaled(center[s], wp, 1.0 - worst_u);
                    moved = true;
                }
                if s + 1 < s_len - 1 {
                    center[s + 1] = add_scaled(center[s + 1], wp, worst_u);
                    moved = true;
                }
            }
        }

        for s in 1..(s_len - 1) {
            let tang = normalize(sub(center[s + 1], center[s - 1]), [0.0, 0.0, 1.0]);
            d1[s] = normalize(project_orthogonal(d1[s], tang), d1[s]);
        }
        if !moved {
            break;
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn relax_ribbon_spine_cusps(
    center: &[Vec3],
    d1: &[Vec3],
    pitch: &[f64],
    min_r: f64,
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
    start_faces: &[Vec3],
    end_faces: &[Vec3],
) -> (Vec<Vec3>, Vec<Vec3>, Vec<f64>) {
    let m = st.spec.strands.len();
    let s_len = center.len();
    let mut keep_idx = vec![0usize];
    for s in 1..s_len.saturating_sub(1) {
        if dist(center[s], center[*keep_idx.last().unwrap()]) >= 1.5 {
            keep_idx.push(s);
        }
    }
    if keep_idx.len() > 1 && dist(center[s_len - 1], center[*keep_idx.last().unwrap()]) < 1.5 {
        keep_idx.pop();
    }
    keep_idx.push(s_len - 1);

    let mut out_c: Vec<Vec3> = keep_idx.iter().map(|&s| center[s]).collect();
    let mut out_d1: Vec<Vec3> = keep_idx.iter().map(|&s| d1[s]).collect();
    let out_pitch: Vec<f64> = keep_idx.iter().map(|&s| pitch[s]).collect();
    let k_len = keep_idx.len();
    let effective_min_r = min_r.max(st.ribbon_half_w + st.spec.strand_od * 1.1);

    for _ in 0..20 {
        let mut changed = false;
        for s in 1..k_len.saturating_sub(1) {
            let v1 = sub(out_c[s], out_c[s - 1]);
            let v2 = sub(out_c[s + 1], out_c[s]);
            let l1 = len(v1);
            let l2 = len(v2);
            if l1 < 1e-6 || l2 < 1e-6 {
                continue;
            }
            let u1 = normalize_default(v1);
            let u2 = normalize_default(v2);
            let c = clamp(dot(u1, u2), -1.0, 1.0);
            let turn = c.acos();
            let avg_l = 0.5 * (l1 + l2);
            let edge_turn = dot(sub(u2, u1), out_d1[s]).abs();
            let edge_min_r = st.ribbon_half_w + st.spec.strand_od * 1.4;
            let edge_tight = edge_turn > 1e-4 && avg_l / edge_turn < edge_min_r;
            if (turn > 1e-4 && avg_l / turn < effective_min_r) || c < 0.55 || edge_tight {
                let mid = [
                    (out_c[s - 1][0] + out_c[s + 1][0]) * 0.5,
                    (out_c[s - 1][1] + out_c[s + 1][1]) * 0.5,
                    (out_c[s - 1][2] + out_c[s + 1][2]) * 0.5,
                ];
                let cand_c = lerp(out_c[s], mid, 0.45);
                let tang = normalize(sub(out_c[s + 1], out_c[s - 1]), [0.0, 0.0, 1.0]);
                let cand_d1 = normalize(project_orthogonal(out_d1[s], tang), out_d1[s]);
                if is_ribbon_station_bvh_safe(
                    cand_c,
                    cand_d1,
                    out_pitch[s],
                    out_c[s - 1],
                    out_d1[s - 1],
                    out_pitch[s - 1],
                    out_c[s + 1],
                    out_d1[s + 1],
                    out_pitch[s + 1],
                    m,
                    start_faces,
                    end_faces,
                    bvh,
                    st,
                    clear_r - 0.10,
                ) {
                    out_c[s] = cand_c;
                    out_d1[s] = cand_d1;
                    changed = true;
                }
            }
            let tang = normalize(sub(out_c[s + 1], out_c[s - 1]), [0.0, 0.0, 1.0]);
            let d1_avg = [
                0.2 * out_d1[s - 1][0] + 0.6 * out_d1[s][0] + 0.2 * out_d1[s + 1][0],
                0.2 * out_d1[s - 1][1] + 0.6 * out_d1[s][1] + 0.2 * out_d1[s + 1][1],
                0.2 * out_d1[s - 1][2] + 0.6 * out_d1[s][2] + 0.2 * out_d1[s + 1][2],
            ];
            let d1_cand = normalize(project_orthogonal(d1_avg, tang), out_d1[s]);
            if dot(d1_cand, out_d1[s]) < 0.9999
                && is_ribbon_station_bvh_safe(
                    out_c[s],
                    d1_cand,
                    out_pitch[s],
                    out_c[s - 1],
                    out_d1[s - 1],
                    out_pitch[s - 1],
                    out_c[s + 1],
                    out_d1[s + 1],
                    out_pitch[s + 1],
                    m,
                    start_faces,
                    end_faces,
                    bvh,
                    st,
                    clear_r - 0.10,
                )
            {
                out_d1[s] = d1_cand;
            }
        }
        if !changed {
            break;
        }
    }
    (out_c, out_d1, out_pitch)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_ribbon_hermite_lead_shoulders(
    center: &mut Vec<Vec3>,
    d1: &mut Vec<Vec3>,
    pitch: &mut Vec<f64>,
    start_dir: Vec3,
    end_dir: Vec3,
    strand_od: f64,
    start_faces: &[Vec3],
    end_faces: &[Vec3],
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) {
    if center.len() < 4 {
        return;
    }
    let m = st.spec.strands.len();
    let target_span = (strand_od * 3.5).max(6.0);

    let sample_span =
        |span_c: &[Vec3], span_d1: &[Vec3], span_p: &[f64], u: f64| -> (Vec3, Vec3, f64) {
            let f = u * (span_c.len() - 1) as f64;
            let i0 = (span_c.len() - 2).min(f.floor() as usize);
            let frac = f - i0 as f64;
            (
                lerp(span_c[i0], span_c[i0 + 1], frac),
                normalize(lerp(span_d1[i0], span_d1[i0 + 1], frac), span_d1[i0]),
                span_p[i0] + (span_p[i0 + 1] - span_p[i0]) * frac,
            )
        };

    let mut start_kept_idx = 1usize;
    {
        let lead = center[0];
        let max_j = 3usize.min(center.len() - 2);
        let mut j = None;
        for (idx, &c_pt) in center.iter().enumerate().take(max_j + 1).skip(1) {
            if dist(lead, c_pt) >= target_span {
                j = Some(idx);
                break;
            }
        }
        let j = j.unwrap_or_else(|| 2usize.min(center.len() - 2));
        let p3 = center[j];
        let span_len = dist(lead, p3);
        if span_len > 1.0 {
            let chord_dir = normalize_default(sub(p3, lead));
            let t3 = if j + 1 < center.len() {
                normalize(sub(center[j + 1], center[j - 1]), chord_dir)
            } else {
                chord_dir
            };
            let max_c = (span_len * 0.45).min(5.5);
            let c_len = clamp(span_len * 0.36, max_c.min(1.5), max_c);
            let b1 = add_scaled(lead, start_dir, c_len);
            let b2 = add_scaled(p3, t3, -c_len);
            let ts: &[f64] = if span_len >= 7.5 {
                &[0.35, 0.7]
            } else {
                &[0.5]
            };
            let orig_c = center[..=j].to_vec();
            let orig_d1 = d1[..=j].to_vec();
            let orig_p = pitch[..=j].to_vec();
            for alpha in [1.0, 0.7, 0.4] {
                let mut s_c = Vec::with_capacity(ts.len());
                let mut s_d1 = Vec::with_capacity(ts.len());
                let mut s_p = Vec::with_capacity(ts.len());
                for &u in ts {
                    let bp = cubic_bezier_pt(lead, b1, b2, p3, u);
                    let (oc, od1, op) = sample_span(&orig_c, &orig_d1, &orig_p, u);
                    s_c.push(if alpha >= 1.0 {
                        bp
                    } else {
                        lerp(oc, bp, alpha)
                    });
                    s_d1.push(od1);
                    s_p.push(op);
                }
                for k in 0..s_c.len() {
                    let prev_c = if k == 0 { lead } else { s_c[k - 1] };
                    let next_c = if k + 1 == s_c.len() { p3 } else { s_c[k + 1] };
                    let tang = normalize(sub(next_c, prev_c), chord_dir);
                    s_d1[k] = normalize(project_orthogonal(s_d1[k], tang), s_d1[k]);
                }
                if is_ribbon_sample_chain_bvh_safe(
                    center[0],
                    d1[0],
                    pitch[0],
                    &s_c,
                    &s_d1,
                    &s_p,
                    center[j],
                    d1[j],
                    pitch[j],
                    m,
                    start_faces,
                    end_faces,
                    bvh,
                    st,
                    clear_r,
                ) {
                    let s_len = s_c.len();
                    center.splice(1..j, s_c);
                    d1.splice(1..j, s_d1);
                    pitch.splice(1..j, s_p);
                    start_kept_idx = 1 + s_len;
                    break;
                }
            }
        }
    }

    if center.len() >= 4 {
        let n = center.len();
        let lead = center[n - 1];
        let max_k = 3usize.min(n - 2);
        let mut k_end = None;
        for k in 1..=max_k {
            if n - 1 - k < start_kept_idx {
                break;
            }
            if dist(lead, center[n - 1 - k]) >= target_span {
                k_end = Some(k);
                break;
            }
        }
        let k_end = k_end.unwrap_or_else(|| 2usize.min((n - 1).saturating_sub(start_kept_idx)));
        if k_end >= 1 && n > k_end + start_kept_idx {
            let j_end = n - 1 - k_end;
            let p3 = center[j_end];
            let span_len = dist(lead, p3);
            if span_len > 1.0 {
                let chord_dir = normalize_default(sub(p3, lead));
                let t3 = if j_end >= 1 {
                    normalize(sub(center[j_end - 1], center[j_end + 1]), chord_dir)
                } else {
                    chord_dir
                };
                let max_c = (span_len * 0.45).min(5.5);
                let c_len = clamp(span_len * 0.36, max_c.min(1.5), max_c);
                let b1 = add_scaled(lead, end_dir, c_len);
                let b2 = add_scaled(p3, t3, -c_len);
                let ts: &[f64] = if span_len >= 7.5 {
                    &[0.35, 0.7]
                } else {
                    &[0.5]
                };
                let orig_c_rev: Vec<Vec3> = (j_end..n).rev().map(|idx| center[idx]).collect();
                let orig_d1_rev: Vec<Vec3> = (j_end..n).rev().map(|idx| d1[idx]).collect();
                let orig_p_rev: Vec<f64> = (j_end..n).rev().map(|idx| pitch[idx]).collect();
                for alpha in [1.0, 0.7, 0.4] {
                    let mut s_c = Vec::with_capacity(ts.len());
                    let mut s_d1 = Vec::with_capacity(ts.len());
                    let mut s_p = Vec::with_capacity(ts.len());
                    for &u in ts {
                        let bp = cubic_bezier_pt(lead, b1, b2, p3, u);
                        let (oc, od1, op) = sample_span(&orig_c_rev, &orig_d1_rev, &orig_p_rev, u);
                        s_c.push(if alpha >= 1.0 {
                            bp
                        } else {
                            lerp(oc, bp, alpha)
                        });
                        s_d1.push(od1);
                        s_p.push(op);
                    }
                    for k in 0..s_c.len() {
                        let prev_c = if k == 0 { lead } else { s_c[k - 1] };
                        let next_c = if k + 1 == s_c.len() { p3 } else { s_c[k + 1] };
                        let tang = normalize(sub(next_c, prev_c), chord_dir);
                        s_d1[k] = normalize(project_orthogonal(s_d1[k], tang), s_d1[k]);
                    }
                    if is_ribbon_sample_chain_bvh_safe(
                        center[n - 1],
                        d1[n - 1],
                        pitch[n - 1],
                        &s_c,
                        &s_d1,
                        &s_p,
                        center[j_end],
                        d1[j_end],
                        pitch[j_end],
                        m,
                        start_faces,
                        end_faces,
                        bvh,
                        st,
                        clear_r,
                    ) {
                        s_c.reverse();
                        s_d1.reverse();
                        s_p.reverse();
                        center.splice(j_end + 1..j_end + k_end, s_c);
                        d1.splice(j_end + 1..j_end + k_end, s_d1);
                        pitch.splice(j_end + 1..j_end + k_end, s_p);
                        break;
                    }
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_ribbon_strands(
    interior_center: &[Vec3],
    interior_d1: &[Vec3],
    interior_pitch: &[f64],
    start_faces: &[Vec3],
    end_faces: &[Vec3],
    start_dir: Vec3,
    end_dir: Vec3,
    seat_start_mm: f64,
    seat_end_mm: f64,
    lead_start_mm: f64,
    lead_end_mm: f64,
) -> Vec<Vec<Vec3>> {
    let m = start_faces.len();
    let start_center = lerp(start_faces[0], start_faces[m - 1], 0.5);
    let end_center = lerp(end_faces[0], end_faces[m - 1], 0.5);
    let start_lead_center = add_scaled(start_center, start_dir, lead_start_mm);
    let end_lead_center = add_scaled(end_center, end_dir, lead_end_mm);

    let ref_start = interior_center.first().copied().unwrap_or(end_lead_center);
    let perp_start = normalize(
        project_orthogonal(sub(ref_start, start_lead_center), start_dir),
        any_perpendicular(start_dir),
    );
    let nudge_start = (lead_start_mm * 0.015).clamp(0.015, 0.04);

    let ref_end = interior_center.last().copied().unwrap_or(start_lead_center);
    let perp_end = normalize(
        project_orthogonal(sub(ref_end, end_lead_center), end_dir),
        any_perpendicular(end_dir),
    );
    let nudge_end = (lead_end_mm * 0.015).clamp(0.015, 0.04);

    (0..m)
        .map(|k| {
            let start_face = start_faces[k];
            let end_face = end_faces[k];
            let start_anchor = if seat_start_mm > 0.0 {
                add_scaled(start_face, start_dir, -seat_start_mm)
            } else {
                start_face
            };
            let end_anchor = if seat_end_mm > 0.0 {
                add_scaled(end_face, end_dir, -seat_end_mm)
            } else {
                end_face
            };
            let start_lead_nudged = add_scaled(
                add_scaled(start_face, start_dir, lead_start_mm),
                perp_start,
                nudge_start,
            );
            let end_lead_nudged = add_scaled(
                add_scaled(end_face, end_dir, lead_end_mm),
                perp_end,
                nudge_end,
            );
            let mut pts = Vec::with_capacity(interior_center.len() + 4);
            pts.push(start_anchor);
            pts.push(start_lead_nudged);
            for s in 0..interior_center.len() {
                pts.push(ribbon_strand_pos(
                    interior_center[s],
                    interior_d1[s],
                    interior_pitch[s],
                    k,
                    m,
                ));
            }
            pts.push(end_lead_nudged);
            pts.push(end_anchor);
            pts
        })
        .collect()
}
