use super::{
    SolvedZipTie, ZipTieAuditIssue, compute_head_frame, compute_trap_geom, signed_dist_to_core_quad,
};
use crate::bvh::{Bvh, build_skip_mask, signed_distance_to_bvh};
use crate::cosserat::SolvedRoute;
use crate::math3d::{Vec3, dot, round3, sub};
use crate::spline::sample_cubic_spline;

fn local_to_world(tie: &SolvedZipTie, lx: f64, ly: f64, lz: f64) -> Vec3 {
    [
        tie.origin_world[0] + tie.x_axis[0] * lx + tie.y_axis[0] * ly + tie.z_axis[0] * lz,
        tie.origin_world[1] + tie.x_axis[1] * lx + tie.y_axis[1] * ly + tie.z_axis[1] * lz,
        tie.origin_world[2] + tie.x_axis[2] * lx + tie.y_axis[2] * ly + tie.z_axis[2] * lz,
    ]
}
fn sample_zip_tie_points(tie: &SolvedZipTie) -> Vec<(&'static str, Vec3)> {
    let p = &tie.params;
    let pr = &tie.preset;
    let g = compute_trap_geom(
        -p.back_w * 0.5,
        p.back_w * 0.5,
        p.front_offset - p.front_w * 0.5,
        p.front_offset + p.front_w * 0.5,
        p.loop_h,
        p.corner_r,
    );
    let r_out = p.corner_r + pr.strap_t;

    let mut loop2d = Vec::new();
    let push_line = |out: &mut Vec<(f64, f64)>, x0: f64, y0: f64, x1: f64, y1: f64, n: usize| {
        for i in 0..=n {
            let t = i as f64 / n as f64;
            out.push((x0 + (x1 - x0) * t, y0 + (y1 - y0) * t));
        }
    };
    let push_arc = |out: &mut Vec<(f64, f64)>, cx: f64, cy: f64, a0: f64, a1: f64, n: usize| {
        let mut d = a1 - a0;
        while d < 0.0 {
            d += std::f64::consts::PI * 2.0;
        }
        for i in 1..n {
            let a = a0 + (d * i as f64) / n as f64;
            out.push((cx + r_out * a.cos(), cy + r_out * a.sin()));
        }
    };
    let a_r = g.ny_r.atan2(g.nx_r);
    let a_l = g.ny_l.atan2(g.nx_l);
    push_line(&mut loop2d, g.cx_bl, -pr.strap_t, g.cx_br, -pr.strap_t, 4);
    push_arc(
        &mut loop2d,
        g.cx_br,
        p.corner_r,
        -std::f64::consts::FRAC_PI_2,
        a_r,
        3,
    );
    push_line(
        &mut loop2d,
        g.cx_br + r_out * g.nx_r,
        p.corner_r + r_out * g.ny_r,
        g.cx_tr + r_out * g.nx_r,
        p.loop_h - p.corner_r + r_out * g.ny_r,
        4,
    );
    push_arc(
        &mut loop2d,
        g.cx_tr,
        p.loop_h - p.corner_r,
        a_r,
        std::f64::consts::FRAC_PI_2,
        3,
    );
    push_line(
        &mut loop2d,
        g.cx_tr,
        p.loop_h + pr.strap_t,
        g.cx_tl,
        p.loop_h + pr.strap_t,
        4,
    );
    push_arc(
        &mut loop2d,
        g.cx_tl,
        p.loop_h - p.corner_r,
        std::f64::consts::FRAC_PI_2,
        a_l,
        3,
    );
    push_line(
        &mut loop2d,
        g.cx_tl + r_out * g.nx_l,
        p.loop_h - p.corner_r + r_out * g.ny_l,
        g.cx_bl + r_out * g.nx_l,
        p.corner_r + r_out * g.ny_l,
        4,
    );
    push_arc(
        &mut loop2d,
        g.cx_bl,
        p.corner_r,
        a_l,
        -std::f64::consts::FRAC_PI_2,
        3,
    );

    let mut pts = Vec::new();
    for (lx, ly) in loop2d {
        for lz in [-pr.strap_w * 0.5, 0.0, pr.strap_w * 0.5] {
            pts.push(("strap", local_to_world(tie, lx, ly, lz)));
        }
    }

    let (hnx, hny, htx, hty, hx0, hy0) = compute_head_frame(p, &g);
    let hb = 0.45;
    let head_poly = [
        (-pr.head_l * 0.5, pr.strap_t + 0.15),
        (pr.head_l * 0.5, pr.strap_t + 0.15),
        (pr.head_l * 0.5, pr.head_h - hb),
        (pr.head_l * 0.5 - hb, pr.head_h),
        (0.0, pr.head_h),
        (-pr.head_l * 0.5 + hb, pr.head_h),
        (-pr.head_l * 0.5, pr.head_h - hb),
        (pr.head_l * 0.5, 0.5 * (pr.strap_t + pr.head_h)),
        (-pr.head_l * 0.5, 0.5 * (pr.strap_t + pr.head_h)),
    ];
    for (s, n) in head_poly {
        let lx = hx0 + s * htx + n * hnx;
        let ly = hy0 + s * hty + n * hny;
        for lz in [-pr.head_w * 0.5, 0.0, pr.head_w * 0.5] {
            pts.push(("head", local_to_world(tie, lx, ly, lz)));
        }
    }

    if p.tail_len > 0.05 {
        for s in [-pr.strap_t * 0.5, pr.strap_t * 0.5] {
            for n in [pr.head_h + p.tail_len * 0.5, pr.head_h + p.tail_len] {
                let lx = hx0 + s * htx + n * hnx;
                let ly = hy0 + s * hty + n * hny;
                for lz in [-pr.strap_w * 0.5, pr.strap_w * 0.5] {
                    pts.push(("tail", local_to_world(tie, lx, ly, lz)));
                }
            }
        }
    }

    pts
}

pub fn audit_zip_ties(
    ties: &mut [SolvedZipTie],
    solved_routes: &[SolvedRoute],
    bvh: Option<&Bvh>,
) -> Vec<ZipTieAuditIssue> {
    let mut issues = Vec::new();
    for tie in ties.iter_mut() {
        for miss in &tie.missing_routes {
            issues.push(ZipTieAuditIssue {
                kind: "ZIPTIE_ROUTE_MISS",
                tie: tie.spec.name.clone(),
                detail: format!(
                    "route '{miss}' did not cross tie plane within {} mm",
                    tie.spec.window_radius_mm.unwrap_or(15.0)
                ),
                depth_mm: None,
                source: None,
                at: None,
            });
        }
        if let Some(max_h) = tie.spec.max_loop_height_mm
            && tie.params.loop_h > max_h + 1e-4
        {
            issues.push(ZipTieAuditIssue {
                kind: "ZIPTIE_LOOP_TOO_TALL",
                tie: tie.spec.name.clone(),
                detail: format!("loop_h={:.2} mm > max {:.2} mm", tie.params.loop_h, max_h),
                depth_mm: None,
                source: None,
                at: None,
            });
        }
        if tie.params.perimeter_mm > tie.preset.max_perimeter_mm {
            issues.push(ZipTieAuditIssue {
                kind: "ZIPTIE_PERIMETER_EXCEEDED",
                tie: tie.spec.name.clone(),
                detail: format!(
                    "perimeter={:.1} mm > max {:.1} mm",
                    tie.params.perimeter_mm, tie.preset.max_perimeter_mm
                ),
                depth_mm: None,
                source: None,
                at: None,
            });
        }

        if tie.spec.anchor.slot_outer_min_mm.is_some()
            || tie.spec.anchor.slot_outer_max_mm.is_some()
        {
            let shift = dot(sub(tie.origin_world, tie.spec.frame.origin), tie.x_axis);
            let outer_min = shift - tie.params.back_w * 0.5 - tie.preset.strap_t;
            let outer_max = shift + tie.params.back_w * 0.5 + tie.preset.strap_t;
            if let Some(s_min) = tie.spec.anchor.slot_outer_min_mm
                && outer_min < s_min - 0.05
            {
                issues.push(ZipTieAuditIssue {
                    kind: "ZIPTIE_SLOT_OVERFLOW",
                    tie: tie.spec.name.clone(),
                    detail: format!("outerMin={outer_min:.2} < slotMin={s_min:.2} mm"),
                    depth_mm: None,
                    source: None,
                    at: None,
                });
            }
            if let Some(s_max) = tie.spec.anchor.slot_outer_max_mm
                && outer_max > s_max + 0.05
            {
                issues.push(ZipTieAuditIssue {
                    kind: "ZIPTIE_SLOT_OVERFLOW",
                    tie: tie.spec.name.clone(),
                    detail: format!("outerMax={outer_max:.2} > slotMax={s_max:.2} mm"),
                    depth_mm: None,
                    source: None,
                    at: None,
                });
            }
        }

        let p = tie.params;
        let pr = tie.preset;
        let g = compute_trap_geom(
            -p.back_w * 0.5,
            p.back_w * 0.5,
            p.front_offset - p.front_w * 0.5,
            p.front_offset + p.front_w * 0.5,
            p.loop_h,
            p.corner_r,
        );
        let (hnx, hny, htx, hty, hx0, hy0) = compute_head_frame(&p, &g);

        for route in solved_routes {
            if route.spec.group != tie.spec.group {
                continue;
            }
            for strand in &route.strands {
                let r = strand.diameter * 0.5;
                let max_z = pr.head_w * 0.5 + r + 0.5;
                let dense = sample_cubic_spline(&strand.points, 6, false);
                let mut worst_depth = 0.0f64;
                let mut worst_part = "";
                let mut worst_pt = [0.0, 0.0, 0.0];
                for pt in dense {
                    let rel = sub(pt, tie.origin_world);
                    let lz = dot(rel, tie.z_axis);
                    if lz.abs() > max_z {
                        continue;
                    }
                    let lu = dot(rel, tie.x_axis);
                    let lv = dot(rel, tie.y_axis);
                    let sd = signed_dist_to_core_quad(lu, lv, &g, p.loop_h, p.corner_r);
                    if lz.abs() <= pr.strap_w * 0.5 + r {
                        let inner_pen = sd - (p.corner_r - r);
                        let outer_pen = (p.corner_r + pr.strap_t + r) - sd;
                        if inner_pen > 0.02 && outer_pen > 0.02 {
                            let d = inner_pen.min(outer_pen);
                            if d > worst_depth {
                                worst_depth = d;
                                worst_part = "strap";
                                worst_pt = pt;
                            }
                        }
                    }
                    if sd > p.corner_r - r + 0.02 {
                        let du = lu - hx0;
                        let dv = lv - hy0;
                        let s = du * htx + dv * hty;
                        let n = du * hnx + dv * hny;
                        if lz.abs() <= pr.head_w * 0.5 + r {
                            let s_pen = pr.head_l * 0.5 + r - s.abs();
                            let n_pen = (n + r).min(pr.head_h + r - n);
                            if s_pen > 0.02 && n_pen > 0.02 {
                                let d = s_pen.min(n_pen).min(sd - (p.corner_r - r));
                                if d > worst_depth {
                                    worst_depth = d;
                                    worst_part = "head";
                                    worst_pt = pt;
                                }
                            }
                        }
                        if p.tail_len > 0.0 && lz.abs() <= pr.strap_w * 0.5 + r {
                            let s_pen = pr.strap_t * 0.5 + r - s.abs();
                            let n_pen = (n - pr.head_h).min(pr.head_h + p.tail_len + r - n);
                            if s_pen > 0.02 && n_pen > 0.02 {
                                let d = s_pen.min(n_pen);
                                if d > worst_depth {
                                    worst_depth = d;
                                    worst_part = "tail";
                                    worst_pt = pt;
                                }
                            }
                        }
                    }
                }
                if worst_depth > 0.02 {
                    issues.push(ZipTieAuditIssue {
                        kind: "ZIPTIE_WIRE_HIT",
                        tie: tie.spec.name.clone(),
                        detail: format!(
                            "{}:{} penetrates {worst_part} by {worst_depth:.2} mm",
                            route.spec.name, strand.label
                        ),
                        depth_mm: Some(worst_depth),
                        source: Some(format!("{}:{}", route.spec.name, strand.label)),
                        at: Some([
                            round3(worst_pt[0]),
                            round3(worst_pt[1]),
                            round3(worst_pt[2]),
                        ]),
                    });
                }
            }
        }

        if let Some(bvh) = bvh {
            let skip_mask = build_skip_mask(bvh, tie.spec.skip_bvh_sources.as_deref());
            let mut worst_dist = f64::INFINITY;
            let mut worst_label = "";
            let mut worst_source = String::new();
            let mut worst_pt = tie.origin_world;

            for (label, pt) in sample_zip_tie_points(tie) {
                let Some(hit) = signed_distance_to_bvh(bvh, pt, 8.0, skip_mask.as_deref()) else {
                    continue;
                };
                if hit.signed_dist < worst_dist {
                    worst_dist = hit.signed_dist;
                    worst_label = label;
                    worst_source = hit.source;
                    worst_pt = pt;
                }
            }
            tie.min_clr_mm = worst_dist;
            tie.min_clr_at = worst_pt;
            tie.min_clr_source = worst_source.clone();

            if worst_dist < -0.05 {
                issues.push(ZipTieAuditIssue {
                    kind: "ZIPTIE_OBSTACLE_HIT",
                    tie: tie.spec.name.clone(),
                    detail: format!(
                        "{worst_label} penetrates {worst_source} by {:.2} mm",
                        -worst_dist
                    ),
                    depth_mm: Some(-worst_dist),
                    source: Some(worst_source),
                    at: Some([
                        round3(worst_pt[0]),
                        round3(worst_pt[1]),
                        round3(worst_pt[2]),
                    ]),
                });
            }
        }
    }
    issues
}
