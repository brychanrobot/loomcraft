use super::types::{SolverState, is_strand_point_excluded};
use crate::bvh::{Bvh, segment_hits_bvh, signed_distance_to_bvh};
use crate::math3d::{
    Vec3, add_scaled, any_perpendicular, clamp, dist, dot, len, lerp, normalize, normalize_default,
    project_orthogonal, sub,
};

pub(crate) fn project_strand_clear_of_bvh(
    pts: &mut [Vec3],
    r: f64,
    bvh: Option<&Bvh>,
    st: &SolverState,
    passes: usize,
) {
    let Some(bvh) = bvh else {
        return;
    };
    if st.spec.skip_bvh || pts.len() < 3 {
        return;
    }
    let skip_mask = st.skip_mask.as_deref();
    let sub_ts = [0.25, 0.5, 0.75];
    let strand_start = pts[0];
    let strand_end = pts[pts.len() - 1];
    let last = pts.len() - 1;

    for _ in 0..passes {
        let mut moved = false;
        for pt in pts.iter_mut().take(last).skip(1) {
            if is_strand_point_excluded(*pt, strand_start, strand_end, st) {
                continue;
            }
            if let Some(hit) = signed_distance_to_bvh(bvh, *pt, 10.0, skip_mask)
                && hit.signed_dist < r
            {
                let cap = if hit.inside { 4.0 } else { 1.8 };
                *pt = add_scaled(*pt, hit.normal, (r - hit.signed_dist + 0.05).min(cap));
                moved = true;
            }
        }
        for i in 0..last {
            let p0 = pts[i];
            let p1 = pts[i + 1];
            for u in sub_ts {
                let q = lerp(p0, p1, u);
                if is_strand_point_excluded(q, strand_start, strand_end, st) {
                    continue;
                }
                if let Some(hit) = signed_distance_to_bvh(bvh, q, 8.0, skip_mask)
                    && hit.signed_dist < r
                {
                    let cap = if hit.inside { 3.5 } else { 1.5 };
                    let push = (r - hit.signed_dist + 0.05).min(cap);
                    if i > 0 && !is_strand_point_excluded(pts[i], strand_start, strand_end, st) {
                        pts[i] = add_scaled(pts[i], hit.normal, push * (1.0 - u));
                        moved = true;
                    }
                    if i + 1 < last
                        && !is_strand_point_excluded(pts[i + 1], strand_start, strand_end, st)
                    {
                        pts[i + 1] = add_scaled(pts[i + 1], hit.normal, push * u);
                        moved = true;
                    }
                }
            }
            let mid = lerp(p0, p1, 0.5);
            if !is_strand_point_excluded(mid, strand_start, strand_end, st)
                && let Some(seg_hit) = segment_hits_bvh(bvh, p0, p1, skip_mask)
            {
                let ref_pt = if i > 0 { pts[i - 1] } else { p0 };
                let side_sign = if dot(sub(ref_pt, seg_hit.point), seg_hit.normal) >= 0.0 {
                    1.0
                } else {
                    -1.0
                };
                let push = (r * 0.85).min(1.8) * side_sign;
                if i > 0 && !is_strand_point_excluded(pts[i], strand_start, strand_end, st) {
                    pts[i] = add_scaled(pts[i], seg_hit.normal, push);
                    moved = true;
                }
                if i + 1 < last
                    && !is_strand_point_excluded(pts[i + 1], strand_start, strand_end, st)
                {
                    pts[i + 1] = add_scaled(pts[i + 1], seg_hit.normal, push);
                    moved = true;
                }
            }
        }
        if !moved {
            break;
        }
    }
}

pub(crate) fn relax_strand_cusps(
    pts: &[Vec3],
    min_r: f64,
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) -> Vec<Vec3> {
    let mut out = vec![pts[0]];
    for &pt in pts.iter().take(pts.len().saturating_sub(1)).skip(1) {
        if dist(pt, *out.last().unwrap()) >= 1.5 {
            out.push(pt);
        }
    }
    let last = *pts.last().unwrap();
    if out.len() > 1 && dist(last, *out.last().unwrap()) < 1.5 {
        out.pop();
    }
    out.push(last);

    let active_bvh = bvh.filter(|_| !st.spec.skip_bvh);
    let out_last = out.len() - 1;
    for _ in 0..20 {
        let mut changed = false;
        for i in 1..out_last {
            let v1 = sub(out[i], out[i - 1]);
            let v2 = sub(out[i + 1], out[i]);
            let l1 = len(v1);
            let l2 = len(v2);
            if l1 < 1e-6 || l2 < 1e-6 {
                continue;
            }
            let c = clamp(dot(normalize_default(v1), normalize_default(v2)), -1.0, 1.0);
            let turn = c.acos();
            let avg_l = 0.5 * (l1 + l2);
            let tight = (turn > 1e-4 && avg_l / turn < min_r) || c < 0.55;
            if tight {
                let mid = [
                    (out[i - 1][0] + out[i + 1][0]) * 0.5,
                    (out[i - 1][1] + out[i + 1][1]) * 0.5,
                    (out[i - 1][2] + out[i + 1][2]) * 0.5,
                ];
                let cand = lerp(out[i], mid, 0.45);
                let mut safe = true;
                if let Some(b) = active_bvh {
                    let s0 = out[0];
                    let s1 = out[out_last];
                    if !is_strand_point_excluded(cand, s0, s1, st)
                        && let Some(hit) =
                            signed_distance_to_bvh(b, cand, 6.0, st.skip_mask.as_deref())
                        && hit.signed_dist < clear_r - 0.10
                    {
                        safe = false;
                    }
                    if safe
                        && !is_strand_point_excluded(lerp(out[i - 1], cand, 0.5), s0, s1, st)
                        && segment_hits_bvh(b, out[i - 1], cand, st.skip_mask.as_deref()).is_some()
                    {
                        safe = false;
                    }
                    if safe
                        && !is_strand_point_excluded(lerp(cand, out[i + 1], 0.5), s0, s1, st)
                        && segment_hits_bvh(b, cand, out[i + 1], st.skip_mask.as_deref()).is_some()
                    {
                        safe = false;
                    }
                }
                if safe {
                    out[i] = cand;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_strand_points(
    strand_start_face: Vec3,
    strand_end_face: Vec3,
    start_dir: Vec3,
    end_dir: Vec3,
    seat_start_mm: f64,
    seat_end_mm: f64,
    lead_start_mm: f64,
    lead_end_mm: f64,
    interior_mid: &[Vec3],
) -> Vec<Vec3> {
    let start_lead_pt = add_scaled(strand_start_face, start_dir, lead_start_mm);
    let end_lead_pt = add_scaled(strand_end_face, end_dir, lead_end_mm);

    let ref_start = interior_mid.first().copied().unwrap_or(end_lead_pt);
    let perp_start = normalize(
        project_orthogonal(sub(ref_start, start_lead_pt), start_dir),
        any_perpendicular(start_dir),
    );
    let nudge_start = (lead_start_mm * 0.015).clamp(0.015, 0.04);
    let start_lead_nudged = add_scaled(start_lead_pt, perp_start, nudge_start);

    let ref_end = interior_mid.last().copied().unwrap_or(start_lead_pt);
    let perp_end = normalize(
        project_orthogonal(sub(ref_end, end_lead_pt), end_dir),
        any_perpendicular(end_dir),
    );
    let nudge_end = (lead_end_mm * 0.015).clamp(0.015, 0.04);
    let end_lead_nudged = add_scaled(end_lead_pt, perp_end, nudge_end);

    let start_anchor = if seat_start_mm > 0.0 {
        add_scaled(strand_start_face, start_dir, -seat_start_mm)
    } else {
        strand_start_face
    };
    let end_anchor = if seat_end_mm > 0.0 {
        add_scaled(strand_end_face, end_dir, -seat_end_mm)
    } else {
        strand_end_face
    };

    let mut out = Vec::with_capacity(interior_mid.len() + 4);
    out.push(start_anchor);
    out.push(start_lead_nudged);
    out.extend_from_slice(interior_mid);
    out.push(end_lead_nudged);
    out.push(end_anchor);
    out
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn is_bvh_safe_segment_pt(
    cand: Vec3,
    a: Vec3,
    b: Vec3,
    start_face: Vec3,
    end_face: Vec3,
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) -> bool {
    let Some(bvh) = bvh else {
        return true;
    };
    if st.spec.skip_bvh {
        return true;
    }
    let check_pt = |q: Vec3| -> bool {
        if is_strand_point_excluded(q, start_face, end_face, st) {
            return true;
        }
        match signed_distance_to_bvh(bvh, q, 6.0, st.skip_mask.as_deref()) {
            Some(hit) => hit.signed_dist >= clear_r,
            None => true,
        }
    };
    if !check_pt(cand) {
        return false;
    }
    for u in [0.25, 0.5, 0.75] {
        if !check_pt(lerp(a, cand, u)) || !check_pt(lerp(cand, b, u)) {
            return false;
        }
    }
    if !is_strand_point_excluded(lerp(a, cand, 0.5), start_face, end_face, st)
        && segment_hits_bvh(bvh, a, cand, st.skip_mask.as_deref()).is_some()
    {
        return false;
    }
    if !is_strand_point_excluded(lerp(cand, b, 0.5), start_face, end_face, st)
        && segment_hits_bvh(bvh, cand, b, st.skip_mask.as_deref()).is_some()
    {
        return false;
    }
    true
}

pub(crate) fn cubic_bezier_pt(b0: Vec3, b1: Vec3, b2: Vec3, b3: Vec3, u: f64) -> Vec3 {
    let om = 1.0 - u;
    let om2 = om * om;
    let u2 = u * u;
    let w0 = om2 * om;
    let w1 = 3.0 * om2 * u;
    let w2 = 3.0 * om * u2;
    let w3 = u2 * u;
    [
        w0 * b0[0] + w1 * b1[0] + w2 * b2[0] + w3 * b3[0],
        w0 * b0[1] + w1 * b1[1] + w2 * b2[1] + w3 * b3[1],
        w0 * b0[2] + w1 * b1[2] + w2 * b2[2] + w3 * b3[2],
    ]
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_hermite_lead_shoulders(
    relaxed: &mut Vec<Vec3>,
    start_dir: Vec3,
    end_dir: Vec3,
    strand_od: f64,
    start_face: Vec3,
    end_face: Vec3,
    bvh: Option<&Bvh>,
    st: &SolverState,
    clear_r: f64,
) {
    if relaxed.len() < 4 {
        return;
    }
    let target_span = (strand_od * 3.5).max(6.0);

    let check_chain_safe = |lead: Vec3, samples: &[Vec3], p3: Vec3| -> bool {
        for k in 0..samples.len() {
            let prev = if k == 0 { lead } else { samples[k - 1] };
            let next = if k + 1 == samples.len() {
                p3
            } else {
                samples[k + 1]
            };
            if !is_bvh_safe_segment_pt(
                samples[k], prev, next, start_face, end_face, bvh, st, clear_r,
            ) {
                return false;
            }
        }
        true
    };

    let mut start_kept_idx = 1usize;
    {
        let lead = relaxed[0];
        let max_j = 3usize.min(relaxed.len() - 2);
        let mut j = None;
        for (idx, &r_pt) in relaxed.iter().enumerate().take(max_j + 1).skip(1) {
            if dist(lead, r_pt) >= target_span {
                j = Some(idx);
                break;
            }
        }
        let j = j.unwrap_or_else(|| 2usize.min(relaxed.len() - 2));
        let p3 = relaxed[j];
        let span_len = dist(lead, p3);
        if span_len > 1.0 {
            let chord_dir = normalize_default(sub(p3, lead));
            let t3 = if j + 1 < relaxed.len() {
                normalize(sub(relaxed[j + 1], relaxed[j - 1]), chord_dir)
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
            let orig_span: Vec<Vec3> = relaxed[..=j].to_vec();
            let sample_orig = |u: f64| -> Vec3 {
                let f = u * (orig_span.len() - 1) as f64;
                let i0 = (orig_span.len() - 2).min(f.floor() as usize);
                lerp(orig_span[i0], orig_span[i0 + 1], f - i0 as f64)
            };
            for alpha in [1.0, 0.7, 0.4] {
                let samples: Vec<Vec3> = ts
                    .iter()
                    .map(|&u| {
                        let bp = cubic_bezier_pt(lead, b1, b2, p3, u);
                        if alpha >= 1.0 {
                            bp
                        } else {
                            lerp(sample_orig(u), bp, alpha)
                        }
                    })
                    .collect();
                if check_chain_safe(lead, &samples, p3) {
                    let s_len = samples.len();
                    relaxed.splice(1..j, samples);
                    start_kept_idx = 1 + s_len;
                    break;
                }
            }
        }
    }

    if relaxed.len() >= 4 {
        let n = relaxed.len();
        let lead = relaxed[n - 1];
        let max_k = 3usize.min(n - 2);
        let mut k_end = None;
        for k in 1..=max_k {
            if n - 1 - k < start_kept_idx {
                break;
            }
            if dist(lead, relaxed[n - 1 - k]) >= target_span {
                k_end = Some(k);
                break;
            }
        }
        let k_end = k_end.unwrap_or_else(|| 2usize.min((n - 1).saturating_sub(start_kept_idx)));
        if k_end >= 1 && n > k_end + start_kept_idx {
            let j_end = n - 1 - k_end;
            let p3 = relaxed[j_end];
            let span_len = dist(lead, p3);
            if span_len > 1.0 {
                let chord_dir = normalize_default(sub(p3, lead));
                let t3 = if j_end >= 1 {
                    normalize(sub(relaxed[j_end - 1], relaxed[j_end + 1]), chord_dir)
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
                let orig_rev: Vec<Vec3> = (j_end..n).rev().map(|idx| relaxed[idx]).collect();
                let sample_orig = |u: f64| -> Vec3 {
                    let f = u * (orig_rev.len() - 1) as f64;
                    let i0 = (orig_rev.len() - 2).min(f.floor() as usize);
                    lerp(orig_rev[i0], orig_rev[i0 + 1], f - i0 as f64)
                };
                for alpha in [1.0, 0.7, 0.4] {
                    let mut samples_from_end: Vec<Vec3> = ts
                        .iter()
                        .map(|&u| {
                            let bp = cubic_bezier_pt(lead, b1, b2, p3, u);
                            if alpha >= 1.0 {
                                bp
                            } else {
                                lerp(sample_orig(u), bp, alpha)
                            }
                        })
                        .collect();
                    if check_chain_safe(lead, &samples_from_end, p3) {
                        samples_from_end.reverse();
                        relaxed.splice(j_end + 1..j_end + k_end, samples_from_end);
                        break;
                    }
                }
            }
        }
    }
}
