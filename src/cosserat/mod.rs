use crate::bvh::{Bvh, build_skip_mask, ray_distance_to_bvh};
use crate::math3d::{
    Vec3, add, add_scaled, any_perpendicular, cross, normalize, normalize_default, polyline_length,
    project_orthogonal,
};
use crate::voxel_router::{
    AutoRouteQuery, build_group_distance_field, find_auto_route_waypoints, stamp_route_penalty,
};

mod build_route;
mod physics;
mod ribbon;
mod ribbon_guard;
mod separate;
mod strand;
mod strand_guard;
mod types;

use build_route::build_solved_route;
use physics::{
    apply_bend_relaxation, apply_bvh_push_out, apply_cable_repulsion, apply_guides,
    enforce_length_constraints, enforce_pins, smooth_tight_bends, update_bishop_frame,
};
use separate::separate_final_strands;
pub use types::{CPoint, RouteMetrics, RouteSpec, SolvedRoute, SolvedStrand};
use types::{SolverState, init_solver_state, requested_lead};

fn resolve_auto_lead_mm(
    spec: &RouteSpec,
    bvh: Option<&Bvh>,
    skip_mask: Option<&[u8]>,
) -> (f64, f64, Vec<String>) {
    let start_dir = normalize_default(spec.start.exit_dir);
    let end_dir = normalize_default(spec.end.exit_dir);
    let req_start = requested_lead(&spec.start);
    let req_end = requested_lead(&spec.end);
    let mut clamped_notes = Vec::new();
    let Some(bvh) = bvh else {
        return (req_start, req_end, clamped_notes);
    };
    if spec.skip_bvh {
        return (req_start, req_end, clamped_notes);
    }

    let bend_room = (spec.strand_od * 1.15).max(1.3);
    let mut clamp_end = |cp: &CPoint, dir: Vec3, requested: f64, label: &str| -> f64 {
        let row = normalize(
            project_orthogonal(cp.pin_row_dir, dir),
            any_perpendicular(dir),
        );
        let nrm = normalize_default(cross(dir, row));
        let half_od = spec.strand_od * 0.5;
        let pitch = cp
            .pin_pitch_mm
            .or(spec.strand_pitch)
            .unwrap_or(spec.strand_od * 1.03);
        let half_span = ((spec.strands.len().saturating_sub(1)) as f64 * pitch) * 0.5;
        let max_ray = requested + bend_room + 4.0;
        let offsets = [
            [0.0, 0.0, 0.0],
            add_scaled([0.0, 0.0, 0.0], nrm, half_od),
            add_scaled([0.0, 0.0, 0.0], nrm, -half_od),
            add_scaled([0.0, 0.0, 0.0], row, half_span + half_od),
            add_scaled([0.0, 0.0, 0.0], row, -(half_span + half_od)),
        ];
        let mut min_hit = f64::INFINITY;
        for off in offsets {
            let hit_t = ray_distance_to_bvh(bvh, add(cp.pos, off), dir, max_ray, skip_mask, 0.2);
            if hit_t < min_hit {
                min_hit = hit_t;
            }
        }
        let clamped = requested.min((min_hit - bend_room).max(0.7));
        if clamped < requested - 0.1 {
            clamped_notes.push(format!(
                "{}.{}: {:.2} -> {:.2} mm (wall @ {:.2} mm)",
                spec.name, label, requested, clamped, min_hit
            ));
        }
        clamped
    };

    let s = clamp_end(&spec.start, start_dir, req_start, "start");
    let e = clamp_end(&spec.end, end_dir, req_end, "end");
    (s, e, clamped_notes)
}

pub fn solve_harness_group(
    specs: &[RouteSpec],
    bvh: Option<&Bvh>,
    iterations: usize,
) -> Vec<SolvedRoute> {
    if specs.is_empty() {
        return Vec::new();
    }
    let mut working_specs: Vec<RouteSpec> = specs
        .iter()
        .map(|spec| {
            let mut clone = spec.clone();
            let skip_mask = bvh.and_then(|b| build_skip_mask(b, Some(&clone.skip_sources)));
            let (s_lead, e_lead, notes) = resolve_auto_lead_mm(&clone, bvh, skip_mask.as_deref());
            clone.start.straight_lead_mm = Some(s_lead);
            clone.end.straight_lead_mm = Some(e_lead);
            for note in notes {
                println!("  [auto-lead] {note}");
            }
            clone
        })
        .collect();

    let needs_auto = working_specs
        .iter()
        .any(|s| s.auto_route || s.waypoints.is_empty());
    if let Some(bvh) = bvh
        && needs_auto
    {
        let t_edt = std::time::Instant::now();
        let queries: Vec<AutoRouteQuery> = working_specs
            .iter()
            .map(|s| {
                let mut guide_points = Vec::new();
                for g in &s.guides {
                    guide_points.push(g.p0);
                    if let Some(p1) = g.p1 {
                        guide_points.push(p1);
                    }
                }
                AutoRouteQuery {
                    start_pos: s.start.pos,
                    end_pos: s.end.pos,
                    start_dir: normalize_default(s.start.exit_dir),
                    end_dir: normalize_default(s.end.exit_dir),
                    strand_od: s.strand_od,
                    endpoint_clear_radius: s.endpoint_clear_radius,
                    exclude_boxes: s.exclude_boxes.clone(),
                    exclude_spheres: s.exclude_spheres.clone(),
                    x_clamp: s.x_clamp,
                    via: s.via.clone(),
                    waypoints: s.waypoints.clone(),
                    guide_points,
                }
            })
            .collect();
        let mut field = build_group_distance_field(bvh, &queries, 1.5);
        let edt_ms = t_edt.elapsed().as_secs_f64() * 1000.0;

        let get_clear_r = |s: &RouteSpec| -> f64 {
            let pitch = s.strand_pitch.unwrap_or(s.strand_od * 1.03);
            let half_w = (s.strands.len().saturating_sub(1)) as f64 * pitch * 0.5;
            s.strand_od * 0.5 + half_w + 0.6
        };

        for s in &working_specs {
            if !s.auto_route && !s.waypoints.is_empty() {
                let s_dir = normalize_default(s.start.exit_dir);
                let e_dir = normalize_default(s.end.exit_dir);
                let s_lead =
                    add_scaled(s.start.pos, s_dir, s.start.straight_lead_mm.unwrap_or(3.5));
                let e_lead = add_scaled(s.end.pos, e_dir, s.end.straight_lead_mm.unwrap_or(3.5));
                let mut pts = Vec::with_capacity(s.waypoints.len() + 2);
                pts.push(s_lead);
                pts.extend_from_slice(&s.waypoints);
                pts.push(e_lead);
                stamp_route_penalty(&mut field, &pts, get_clear_r(s));
            }
        }

        for s in &working_specs {
            let s_dir = normalize_default(s.start.exit_dir);
            let e_dir = normalize_default(s.end.exit_dir);
            let s_lead_end = add_scaled(
                s.start.pos,
                s_dir,
                s.start.straight_lead_mm.unwrap_or(3.5) + 1.0,
            );
            let e_lead_end = add_scaled(
                s.end.pos,
                e_dir,
                s.end.straight_lead_mm.unwrap_or(3.5) + 1.0,
            );
            let stub_r = get_clear_r(s).min(2.5);
            stamp_route_penalty(&mut field, &[s.start.pos, s_lead_end], stub_r);
            stamp_route_penalty(&mut field, &[s.end.pos, e_lead_end], stub_r);
        }

        let mut auto_indices: Vec<usize> = (0..working_specs.len())
            .filter(|&i| working_specs[i].auto_route || working_specs[i].waypoints.is_empty())
            .collect();
        auto_indices.sort_by(|&ia, &ib| {
            let a = &working_specs[ia];
            let b = &working_specs[ib];
            let pa = a.priority.unwrap_or(
                a.strands.len() as f64 * a.strand_od * 10.0
                    + if a.guides.is_empty() { 0.0 } else { 5.0 },
            );
            let pb = b.priority.unwrap_or(
                b.strands.len() as f64 * b.strand_od * 10.0
                    + if b.guides.is_empty() { 0.0 } else { 5.0 },
            );
            pb.total_cmp(&pa)
        });

        let t_astar = std::time::Instant::now();
        for &idx in &auto_indices {
            let s = &working_specs[idx];
            let skip_mask = build_skip_mask(bvh, Some(&s.skip_sources));
            let s_dir = normalize_default(s.start.exit_dir);
            let e_dir = normalize_default(s.end.exit_dir);
            let s_lead = add_scaled(s.start.pos, s_dir, s.start.straight_lead_mm.unwrap_or(3.5));
            let e_lead = add_scaled(s.end.pos, e_dir, s.end.straight_lead_mm.unwrap_or(3.5));
            let clear_r = get_clear_r(s);
            let auto_wps = find_auto_route_waypoints(
                &mut field,
                bvh,
                &queries[idx],
                s_lead,
                e_lead,
                clear_r,
                skip_mask.as_deref(),
            );
            let mut stamped = Vec::with_capacity(auto_wps.len() + 2);
            stamped.push(s_lead);
            stamped.extend_from_slice(&auto_wps);
            stamped.push(e_lead);
            working_specs[idx].waypoints = auto_wps;
            stamp_route_penalty(&mut field, &stamped, clear_r);
        }
        let astar_ms = t_astar.elapsed().as_secs_f64() * 1000.0;
        println!(
            "  [voxel-route] group={} grid={}x{}x{}@{:.2}mm edt={:.0}ms a*={:.0}ms ({} auto)",
            working_specs[0].group,
            field.nx,
            field.ny,
            field.nz,
            field.voxel_mm,
            edt_ms,
            astar_ms,
            auto_indices.len()
        );
    }

    let mut states: Vec<SolverState> = working_specs
        .into_iter()
        .map(|s| init_solver_state(s, bvh))
        .collect();

    let iter_denom = iterations.saturating_sub(1).max(1) as f64;
    for iter in 0..iterations {
        let progress = iter as f64 / iter_denom;
        let step_scale = 0.25 + 0.75 * 0.5 * (1.0 + (std::f64::consts::PI * progress).cos());

        for st in &mut states {
            let g = st.spec.gravity.unwrap_or(0.08) * step_scale * 0.25;
            if g > 0.0 {
                let lo = st.lead_idx_start + 1;
                let hi = st.p.len().saturating_sub(1 + st.lead_idx_end);
                for pt in st.p.iter_mut().take(hi).skip(lo) {
                    pt[2] -= g;
                }
            }
            if iter % 2 == 0 {
                update_bishop_frame(st);
            }
            apply_bend_relaxation(st, step_scale);
            apply_guides(st);
            enforce_pins(st);
            enforce_length_constraints(st, 5);
            apply_bvh_push_out(st, bvh, 0.85);
            enforce_pins(st);
        }

        if iter > 0 && iter % 20 == 0 && (iter as f64) < (iterations as f64) * 0.7 {
            for st in &mut states {
                let actual_len = polyline_length(&st.p);
                let target_len = st.seg_len * (st.p.len().saturating_sub(1) as f64);
                if actual_len > target_len * 1.03 {
                    let max_seg_len = st.base_seg_len * 1.15;
                    st.seg_len = max_seg_len.min(
                        (actual_len / (st.p.len().saturating_sub(1).max(1) as f64)) * 0.5
                            + st.seg_len * 0.5,
                    );
                }
            }
        }
        if iter % 4 == 0 && (iter as f64) < (iterations as f64) * 0.85 {
            apply_cable_repulsion(&mut states, 0.65 * step_scale);
            for st in &mut states {
                enforce_pins(st);
                enforce_length_constraints(st, 3);
                apply_bvh_push_out(st, bvh, 0.75);
            }
        }
    }

    for _ in 0..10 {
        for st in &mut states {
            update_bishop_frame(st);
            apply_bend_relaxation(st, 0.35);
            let min_r = st
                .spec
                .min_bend_radius
                .unwrap_or(4.0)
                .max(st.spec.strand_od * 2.1);
            smooth_tight_bends(st, min_r);
            apply_guides(st);
            enforce_pins(st);
            enforce_length_constraints(st, 4);
            apply_bvh_push_out(st, bvh, 0.9);
            enforce_pins(st);
        }
    }
    for st in &mut states {
        let min_r = st
            .spec
            .min_bend_radius
            .unwrap_or(4.0)
            .max(st.spec.strand_od * 2.1);
        smooth_tight_bends(st, min_r);
        apply_bvh_push_out(st, bvh, 0.95);
        let od_r = st.spec.strand_od * 1.85;
        smooth_tight_bends(st, od_r);
        enforce_pins(st);
        update_bishop_frame(st);
    }

    let mut out_states = Vec::with_capacity(states.len());
    let mut solved = Vec::with_capacity(states.len());
    let mut spines = Vec::with_capacity(states.len());
    for st in states {
        let (st_out, route, spine) = build_solved_route(st, bvh);
        out_states.push(st_out);
        solved.push(route);
        spines.push(spine);
    }
    separate_final_strands(&mut solved, &mut out_states, &mut spines, bvh);
    solved
}
