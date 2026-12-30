use std::collections::BTreeMap;

use super::{SolvedZipTie, TrapezoidParams, ZipTieSizePreset, zip_tie_preset};
use crate::cosserat::SolvedRoute;
use crate::math3d::{
    Mat4, Vec3, add_scaled, clamp, clean_neg_zero, cross, dot, normalize, project_orthogonal, sub,
};
use crate::spec::ZipTieSpec;
use crate::spline::sample_cubic_spline;

#[derive(Clone, Copy)]
struct Primitive2D {
    u: f64,
    v: f64,
    rad: f64,
}

#[derive(Clone, Copy)]
pub(crate) struct TrapGeom {
    pub(crate) nx_r: f64,
    pub(crate) ny_r: f64,
    pub(crate) nx_l: f64,
    pub(crate) ny_l: f64,
    pub(crate) cx_bl: f64,
    pub(crate) cx_br: f64,
    pub(crate) cx_tl: f64,
    pub(crate) cx_tr: f64,
    perimeter: f64,
}
fn frame_to_mat4(origin: Vec3, x_axis: Vec3, y_axis: Vec3, z_axis: Vec3) -> Mat4 {
    [
        clean_neg_zero(x_axis[0]),
        clean_neg_zero(y_axis[0]),
        clean_neg_zero(z_axis[0]),
        clean_neg_zero(origin[0]),
        clean_neg_zero(x_axis[1]),
        clean_neg_zero(y_axis[1]),
        clean_neg_zero(z_axis[1]),
        clean_neg_zero(origin[1]),
        clean_neg_zero(x_axis[2]),
        clean_neg_zero(y_axis[2]),
        clean_neg_zero(z_axis[2]),
        clean_neg_zero(origin[2]),
        0.0,
        0.0,
        0.0,
        1.0,
    ]
}

pub(crate) fn compute_trap_geom(
    x_bl: f64,
    x_br: f64,
    x_tl: f64,
    x_tr: f64,
    loop_h: f64,
    corner_r: f64,
) -> TrapGeom {
    let dx_r = x_tr - x_br;
    let l_r = dx_r.hypot(loop_h);
    let nx_r = loop_h / l_r;
    let ny_r = -dx_r / l_r;
    let dx_l = x_tl - x_bl;
    let l_l = dx_l.hypot(loop_h);
    let nx_l = -loop_h / l_l;
    let ny_l = dx_l / l_l;

    let cx_br = x_br - (corner_r * (l_r - dx_r)) / loop_h;
    let cx_tr = x_tr - (corner_r * (l_r + dx_r)) / loop_h;
    let cx_bl = x_bl + (corner_r * (l_l + dx_l)) / loop_h;
    let cx_tl = x_tl + (corner_r * (l_l - dx_l)) / loop_h;

    let ang_r = clamp(ny_r, -1.0, 1.0).acos();
    let ang_l = clamp(ny_l, -1.0, 1.0).acos();
    let bot_len = (cx_br - cx_bl).max(0.0);
    let top_len = (cx_tr - cx_tl).max(0.0);
    let right_len = (cx_tr - cx_br).hypot(loop_h - 2.0 * corner_r);
    let left_len = (cx_tl - cx_bl).hypot(loop_h - 2.0 * corner_r);
    let arc_total =
        corner_r * (std::f64::consts::PI - ang_r + ang_r + ang_l + std::f64::consts::PI - ang_l);
    let perimeter = bot_len + top_len + right_len + left_len + arc_total;

    TrapGeom {
        nx_r,
        ny_r,
        nx_l,
        ny_l,
        cx_bl,
        cx_br,
        cx_tl,
        cx_tr,
        perimeter,
    }
}

pub(crate) fn signed_dist_to_core_quad(u: f64, v: f64, g: &TrapGeom, h: f64, r: f64) -> f64 {
    let poly = [
        (g.cx_bl, r),
        (g.cx_br, r),
        (g.cx_tr, h - r),
        (g.cx_tl, h - r),
    ];
    let mut inside = true;
    let mut min_edge_dist_sq = f64::INFINITY;
    let mut max_outward_plane = f64::NEG_INFINITY;

    for i in 0..4 {
        let a = poly[i];
        let b = poly[(i + 1) & 3];
        let ex = b.0 - a.0;
        let ey = b.1 - a.1;
        let e_len = ex.hypot(ey);
        if e_len < 1e-9 {
            continue;
        }
        let nx = ey / e_len;
        let ny = -ex / e_len;
        let d_plane = (u - a.0) * nx + (v - a.1) * ny;
        if d_plane > 0.0 {
            inside = false;
        }
        if d_plane > max_outward_plane {
            max_outward_plane = d_plane;
        }
        let t = clamp(
            ((u - a.0) * ex + (v - a.1) * ey) / (e_len * e_len),
            0.0,
            1.0,
        );
        let px = a.0 + ex * t;
        let py = a.1 + ey * t;
        let d_sq = (u - px) * (u - px) + (v - py) * (v - py);
        if d_sq < min_edge_dist_sq {
            min_edge_dist_sq = d_sq;
        }
    }

    if inside {
        max_outward_plane
    } else {
        min_edge_dist_sq.sqrt()
    }
}

fn max_right_violation(
    x_bl: f64,
    x_br: f64,
    x_tl: f64,
    x_tr: f64,
    loop_h: f64,
    corner_r: f64,
    prims: &[Primitive2D],
) -> f64 {
    let g = compute_trap_geom(x_bl, x_br, x_tl, x_tr, loop_h, corner_r);
    if g.cx_br < g.cx_bl + 0.15 || g.cx_tr < g.cx_tl + 0.15 {
        return 1e6;
    }
    let mid_x = 0.5 * (x_bl.min(x_tl) + x_br.max(x_tr));
    let mut worst = f64::NEG_INFINITY;
    for p in prims {
        if p.u < mid_x - 10.0 {
            continue;
        }
        let sd = signed_dist_to_core_quad(p.u, p.v, &g, loop_h, corner_r);
        let viol = sd - (corner_r - p.rad);
        if viol > worst {
            worst = viol;
        }
    }
    worst
}

#[allow(clippy::too_many_arguments)]
fn min_bound_for_right(
    x_bl: f64,
    x_br: f64,
    x_tl: f64,
    x_tr: f64,
    loop_h: f64,
    corner_r: f64,
    prims: &[Primitive2D],
    is_br: bool,
) -> f64 {
    let right_check = |val: f64| -> bool {
        let br = if is_br { val } else { x_br };
        let tr = if is_br { x_tr } else { val };
        let g = compute_trap_geom(x_bl, br, x_tl, tr, loop_h, corner_r);
        if g.cx_br < g.cx_bl + 0.15 || g.cx_tr < g.cx_tl + 0.15 {
            return false;
        }
        for p in prims {
            let dx_r = (p.u - g.cx_br) * g.nx_r + (p.v - corner_r) * g.ny_r;
            if dx_r - (corner_r - p.rad) > 0.0 {
                return false;
            }
            let sd = signed_dist_to_core_quad(p.u, p.v, &g, loop_h, corner_r);
            if sd > corner_r - p.rad + 1e-4 {
                let test_r = compute_trap_geom(x_bl, br + 0.5, x_tl, tr + 0.5, loop_h, corner_r);
                let sd_test = signed_dist_to_core_quad(p.u, p.v, &test_r, loop_h, corner_r);
                if sd_test < sd - 1e-5 {
                    return false;
                }
            }
        }
        true
    };

    let mut lo = if is_br {
        x_bl + 2.0 * corner_r + 0.2
    } else {
        x_tl + 2.0 * corner_r + 0.2
    };
    let mut hi = prims
        .iter()
        .map(|p| p.u + p.rad + corner_r + 2.0)
        .fold((lo + 1.0).max(if is_br { x_br } else { x_tr }), f64::max);
    for _ in 0..6 {
        if right_check(hi) {
            break;
        }
        hi += 4.0;
    }
    if !right_check(hi) {
        return hi;
    }
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if right_check(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

#[allow(clippy::too_many_arguments)]
fn max_bound_for_left(
    x_bl: f64,
    x_br: f64,
    x_tl: f64,
    x_tr: f64,
    loop_h: f64,
    corner_r: f64,
    prims: &[Primitive2D],
    is_bl: bool,
) -> f64 {
    let left_check = |val: f64| -> bool {
        let bl = if is_bl { val } else { x_bl };
        let tl = if is_bl { x_tl } else { val };
        let g = compute_trap_geom(bl, x_br, tl, x_tr, loop_h, corner_r);
        if g.cx_br < g.cx_bl + 0.15 || g.cx_tr < g.cx_tl + 0.15 {
            return false;
        }
        for p in prims {
            let dx_l = (p.u - g.cx_bl) * g.nx_l + (p.v - corner_r) * g.ny_l;
            if dx_l - (corner_r - p.rad) > 0.0 {
                return false;
            }
            let sd = signed_dist_to_core_quad(p.u, p.v, &g, loop_h, corner_r);
            if sd > corner_r - p.rad + 1e-4 {
                let test_l = compute_trap_geom(bl - 0.5, x_br, tl - 0.5, x_tr, loop_h, corner_r);
                let sd_test = signed_dist_to_core_quad(p.u, p.v, &test_l, loop_h, corner_r);
                if sd_test < sd - 1e-5 {
                    return false;
                }
            }
        }
        true
    };

    let mut hi = if is_bl {
        x_br - 2.0 * corner_r - 0.2
    } else {
        x_tr - 2.0 * corner_r - 0.2
    };
    let mut lo = prims
        .iter()
        .map(|p| p.u - p.rad - corner_r - 2.0)
        .fold((hi - 1.0).min(if is_bl { x_bl } else { x_tl }), f64::min);
    for _ in 0..6 {
        if left_check(lo) {
            break;
        }
        lo -= 4.0;
    }
    if !left_check(lo) {
        return lo;
    }
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if left_check(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

fn solve_trapezoid_loop(
    spec: &ZipTieSpec,
    preset: &ZipTieSizePreset,
    strand_hits: &[(f64, f64, f64)],
) -> (TrapezoidParams, f64) {
    let fit_gap = spec.fit_gap_mm.unwrap_or(0.08);
    let b_off = spec.anchor.bridge_offset_mm.unwrap_or(0.0);
    let b_half = spec.anchor.bridge_width_mm * 0.5;
    let b_depth = spec.anchor.bridge_depth_mm;
    let c_back = spec.anchor.bridge_chamfer_back_mm.unwrap_or(0.0).max(0.0);
    let c_front = spec.anchor.bridge_chamfer_front_mm.unwrap_or(0.0).max(0.0);

    let mut max_strand_top = 0.0f64;
    for &(_, v, r) in strand_hits {
        max_strand_top = max_strand_top.max(v + r + fit_gap);
    }
    let loop_h = (b_depth + fit_gap).max(max_strand_top);
    let corner_r = spec
        .corner_r_mm
        .unwrap_or(0.9)
        .min(loop_h * 0.5 - 0.15)
        .max(0.4);

    let mut prims = Vec::new();
    let d_clamped = loop_h.min(b_depth);
    if c_back > 0.0 {
        let w = (b_half - c_back).max(0.0);
        prims.push(Primitive2D {
            u: b_off - w,
            v: 0.0,
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off + w,
            v: 0.0,
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off - b_half - fit_gap,
            v: d_clamped.min(c_back),
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off + b_half + fit_gap,
            v: d_clamped.min(c_back),
            rad: 0.0,
        });
    } else {
        prims.push(Primitive2D {
            u: b_off - b_half - fit_gap,
            v: 0.0,
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off + b_half + fit_gap,
            v: 0.0,
            rad: 0.0,
        });
    }
    if c_front > 0.0 {
        let w = (b_half - c_front).max(0.0);
        prims.push(Primitive2D {
            u: b_off - b_half - fit_gap,
            v: (d_clamped - c_front).max(0.0),
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off + b_half + fit_gap,
            v: (d_clamped - c_front).max(0.0),
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off - w,
            v: loop_h.min(d_clamped + fit_gap),
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off + w,
            v: loop_h.min(d_clamped + fit_gap),
            rad: 0.0,
        });
    } else {
        prims.push(Primitive2D {
            u: b_off - b_half - fit_gap,
            v: d_clamped,
            rad: 0.0,
        });
        prims.push(Primitive2D {
            u: b_off + b_half + fit_gap,
            v: d_clamped,
            rad: 0.0,
        });
    }
    for &(u, v, r) in strand_hits {
        prims.push(Primitive2D {
            u,
            v: clamp(v, r + fit_gap, loop_h - r - fit_gap),
            rad: r + fit_gap,
        });
    }

    let slot_inner_min = spec
        .anchor
        .slot_outer_min_mm
        .map_or(f64::NEG_INFINITY, |m| m + preset.strap_t + 0.05);
    let slot_inner_max = spec
        .anchor
        .slot_outer_max_mm
        .map_or(f64::INFINITY, |m| m - preset.strap_t - 0.05);

    let min_u = prims
        .iter()
        .map(|p| p.u - p.rad)
        .fold(f64::INFINITY, f64::min);
    let max_u = prims
        .iter()
        .map(|p| p.u + p.rad)
        .fold(f64::NEG_INFINITY, f64::max);
    let mut x_bl = (min_u - corner_r - 0.5).max(slot_inner_min);
    let mut x_br = (max_u + corner_r + 0.5).min(slot_inner_max);
    let mut x_tl = min_u - corner_r - 0.5;
    let mut x_tr = max_u + corner_r + 0.5;

    let min_req_bl = if c_back > 0.0 {
        b_off - (b_half - c_back).max(0.0)
    } else {
        b_off - b_half - fit_gap
    };
    let min_req_br = if c_back > 0.0 {
        b_off + (b_half - c_back).max(0.0)
    } else {
        b_off + b_half + fit_gap
    };
    if x_bl > min_req_bl {
        x_bl = min_req_bl;
    }
    if x_br < min_req_br {
        x_br = min_req_br;
    }

    for _ in 0..4 {
        x_tl = max_bound_for_left(x_bl, x_br, x_tl, x_tr, loop_h, corner_r, &prims, false);
        x_tr = min_bound_for_right(x_bl, x_br, x_tl, x_tr, loop_h, corner_r, &prims, false);
        let next_bl = max_bound_for_left(x_bl, x_br, x_tl, x_tr, loop_h, corner_r, &prims, true);
        let next_br = min_bound_for_right(x_bl, x_br, x_tl, x_tr, loop_h, corner_r, &prims, true);
        x_bl = next_bl.min(min_req_bl).max(slot_inner_min);
        x_br = next_br.max(min_req_br).min(slot_inner_max);
    }

    if max_right_violation(x_bl, x_br, x_tl, x_tr, loop_h, corner_r, &prims) > 1e-4 {
        x_tl = max_bound_for_left(x_bl, x_br, x_tl, x_tr, loop_h, corner_r, &prims, false);
        x_tr = min_bound_for_right(x_bl, x_br, x_tl, x_tr, loop_h, corner_r, &prims, false);
    }

    let g0 = compute_trap_geom(x_bl, x_br, x_tl, x_tr, loop_h, corner_r);
    if g0.cx_br - g0.cx_bl < 0.2 {
        let pad = (0.2 - (g0.cx_br - g0.cx_bl)) * 0.5;
        x_bl -= pad;
        x_br += pad;
    }
    if g0.cx_tr - g0.cx_tl < 0.2 {
        let pad = (0.2 - (g0.cx_tr - g0.cx_tl)) * 0.5;
        x_tl -= pad;
        x_tr += pad;
    }

    let g = compute_trap_geom(x_bl, x_br, x_tl, x_tr, loop_h, corner_r);
    let back_w = x_br - x_bl;
    let front_w = x_tr - x_tl;
    let back_center_shift = 0.5 * (x_bl + x_br);
    let front_offset = 0.5 * (x_tl + x_tr) - back_center_shift;

    (
        TrapezoidParams {
            back_w,
            front_w,
            front_offset,
            loop_h,
            corner_r,
            head_side_idx: spec.head_side.idx(),
            head_shift: spec.head_shift_mm.unwrap_or(0.0),
            tail_len: spec.tail_len_mm.unwrap_or(1.0),
            perimeter_mm: g.perimeter,
        },
        back_center_shift,
    )
}

fn collect_band_strand_crossings(
    pts: &[Vec3],
    origin: Vec3,
    x_axis: Vec3,
    y_axis: Vec3,
    z_axis: Vec3,
    half_band_z: f64,
    window_radius_mm: f64,
) -> Vec<(f64, f64)> {
    let dense = sample_cubic_spline(pts, 6, false);
    let mut out = Vec::new();
    let planes = [-half_band_z, 0.0, half_band_z];

    let to_local = |p: Vec3| -> (f64, f64, f64) {
        let rel = sub(p, origin);
        (dot(rel, x_axis), dot(rel, y_axis), dot(rel, z_axis))
    };

    for i in 0..dense.len() {
        let (u0, v0, z0) = to_local(dense[i]);
        if z0.abs() <= half_band_z && u0.hypot(v0) <= window_radius_mm {
            out.push((u0, v0));
        }
        if i + 1 == dense.len() {
            break;
        }
        let (u1, v1, z1) = to_local(dense[i + 1]);
        for zp in planes {
            let s0 = z0 - zp;
            let s1 = z1 - zp;
            if (s0 < 0.0 && s1 < 0.0) || (s0 > 0.0 && s1 > 0.0) {
                continue;
            }
            let denom = s0 - s1;
            let t = if denom.abs() > 1e-9 {
                clamp(s0 / denom, 0.0, 1.0)
            } else {
                0.5
            };
            let u = u0 + (u1 - u0) * t;
            let v = v0 + (v1 - v0) * t;
            if u.hypot(v) <= window_radius_mm {
                out.push((u, v));
            }
        }
    }
    out
}

pub fn solve_zip_ties(specs: &[ZipTieSpec], solved_routes: &[SolvedRoute]) -> Vec<SolvedZipTie> {
    let route_map: BTreeMap<&str, &SolvedRoute> = solved_routes
        .iter()
        .map(|r| (r.spec.name.as_str(), r))
        .collect();

    specs
        .iter()
        .map(|spec| {
            let preset = zip_tie_preset(spec.size);
            let x_axis = normalize(spec.frame.width_dir, [1.0, 0.0, 0.0]);
            let y_axis = normalize(
                project_orthogonal(spec.frame.depth_dir, x_axis),
                [0.0, 1.0, 0.0],
            );
            let z_axis = normalize(cross(x_axis, y_axis), [0.0, 0.0, 1.0]);
            let window_r = spec.window_radius_mm.unwrap_or(15.0);

            let mut strand_hits = Vec::new();
            let mut missing_routes = Vec::new();

            for r_name in &spec.routes {
                let Some(route) = route_map.get(r_name.as_str()) else {
                    missing_routes.push(r_name.clone());
                    continue;
                };
                let mut route_matched = false;
                for strand in &route.strands {
                    let sr = strand.diameter * 0.5;
                    let span_z = match spec.head_side {
                        crate::spec::ZipTieHeadSide::Front | crate::spec::ZipTieHeadSide::Back => {
                            preset.strap_w.max(preset.head_w)
                        }
                        _ => preset.strap_w,
                    };
                    let half_band_z = span_z * 0.5 + sr;
                    let crossings = collect_band_strand_crossings(
                        &strand.points,
                        spec.frame.origin,
                        x_axis,
                        y_axis,
                        z_axis,
                        half_band_z,
                        window_r,
                    );
                    if crossings.is_empty() {
                        continue;
                    }
                    for (u, v) in crossings {
                        strand_hits.push((u, v, sr));
                    }
                    route_matched = true;
                }
                if !route_matched {
                    missing_routes.push(r_name.clone());
                }
            }

            let (params, back_center_shift) = solve_trapezoid_loop(spec, &preset, &strand_hits);
            let origin_world = add_scaled(spec.frame.origin, x_axis, back_center_shift);
            let matrix = frame_to_mat4(origin_world, x_axis, y_axis, z_axis);

            SolvedZipTie {
                spec: spec.clone(),
                preset,
                params,
                origin_world,
                x_axis,
                y_axis,
                z_axis,
                matrix,
                missing_routes,
                min_clr_mm: f64::INFINITY,
                min_clr_at: origin_world,
                min_clr_source: String::new(),
            }
        })
        .collect()
}
pub(crate) fn compute_head_frame(
    params: &TrapezoidParams,
    g: &TrapGeom,
) -> (f64, f64, f64, f64, f64, f64) {
    let (loop_h, corner_r, head_side_idx, head_shift) = (
        params.loop_h,
        params.corner_r,
        params.head_side_idx,
        params.head_shift,
    );
    let hnx = match head_side_idx {
        1 => g.nx_r,
        3 => g.nx_l,
        _ => 0.0,
    };
    let hny = match head_side_idx {
        0 => 1.0,
        1 => g.ny_r,
        2 => -1.0,
        _ => g.ny_l,
    };
    let htx = -hny;
    let hty = hnx;
    let hx_base = match head_side_idx {
        0 => 0.5 * (g.cx_tl + g.cx_tr),
        1 => 0.5 * (g.cx_br + g.cx_tr) + corner_r * g.nx_r,
        2 => 0.5 * (g.cx_bl + g.cx_br),
        _ => 0.5 * (g.cx_bl + g.cx_tl) + corner_r * g.nx_l,
    };
    let hy_base = match head_side_idx {
        0 => loop_h,
        1 => 0.5 * loop_h + corner_r * g.ny_r,
        2 => 0.0,
        _ => 0.5 * loop_h + corner_r * g.ny_l,
    };
    (
        hnx,
        hny,
        htx,
        hty,
        hx_base + head_shift * htx,
        hy_base + head_shift * hty,
    )
}
