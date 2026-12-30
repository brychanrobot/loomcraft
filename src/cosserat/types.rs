use crate::bvh::{Bvh, build_skip_mask};
use crate::math3d::{
    Vec3, add_scaled, any_perpendicular, catmull_rom_sample, dist, normalize, normalize_default,
    polyline_length, project_orthogonal,
};
use crate::spec::{ExcludeBox, ExcludeSphere, GuideConstraint, RouteKind, StrandSpec};

use super::physics::{enforce_pins, update_bishop_frame};

#[derive(Debug, Clone)]
pub struct CPoint {
    pub pos: Vec3,
    pub exit_dir: Vec3,
    pub pin_row_dir: Vec3,
    pub pin_pitch_mm: Option<f64>,
    pub strain_relief_mm: Option<f64>,
    pub straight_lead_mm: Option<f64>,
    pub seat_depth_mm: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct RouteSpec {
    pub name: String,
    pub group: String,
    pub kind: RouteKind,
    pub strands: Vec<StrandSpec>,
    pub strand_od: f64,
    pub strand_pitch: Option<f64>,
    pub start: CPoint,
    pub end: CPoint,
    pub waypoints: Vec<Vec3>,
    pub auto_route: bool,
    pub via: Vec<Vec3>,
    pub priority: Option<f64>,
    pub guides: Vec<GuideConstraint>,
    pub exclude_boxes: Vec<ExcludeBox>,
    pub exclude_spheres: Vec<ExcludeSphere>,
    pub slack: Option<f64>,
    pub gravity: Option<f64>,
    pub bend_stiffness: Option<f64>,
    pub anisotropy: Option<f64>,
    pub min_bend_radius: Option<f64>,
    pub node_spacing: Option<f64>,
    pub skip_bvh: bool,
    pub endpoint_clear_radius: Option<f64>,
    pub spline_spacing: Option<f64>,
    pub clearance_margin: Option<f64>,
    pub x_clamp: Option<[f64; 2]>,
    pub allow_overpass_with: Vec<String>,
    pub skip_sources: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct SolvedStrand {
    pub label: String,
    pub color: String,
    pub diameter: f64,
    pub points: Vec<Vec3>,
    pub start_face: Vec3,
    pub end_face: Vec3,
    pub start_seat_mm: f64,
    pub end_seat_mm: f64,
}

#[derive(Debug, Clone)]
pub struct RouteMetrics {
    pub length_mm: f64,
    pub min_bend_radius_mm: f64,
    pub min_bend_at: Vec3,
    pub min_bend_idx: usize,
    pub max_edgewise_deg_per_mm: f64,
    pub max_edge_at: Vec3,
    pub min_bvh_clearance_mm: f64,
    pub min_clr_at: Vec3,
}

#[derive(Debug, Clone)]
pub struct SolvedRoute {
    pub spec: RouteSpec,
    pub nodes: Vec<Vec3>,
    pub tangents: Vec<Vec3>,
    pub d1: Vec<Vec3>,
    pub d2: Vec<Vec3>,
    pub strands: Vec<SolvedStrand>,
    pub metrics: RouteMetrics,
}

pub(crate) struct SolverState {
    pub(crate) spec: RouteSpec,
    pub(crate) p: Vec<Vec3>,
    pub(crate) t: Vec<Vec3>,
    pub(crate) d1: Vec<Vec3>,
    pub(crate) d2: Vec<Vec3>,
    pub(crate) seg_len: f64,
    pub(crate) base_seg_len: f64,
    pub(crate) ribbon_half_w: f64,
    pub(crate) strand_pitch: f64,
    pub(crate) lead_start_mm: f64,
    pub(crate) lead_end_mm: f64,
    pub(crate) seat_start_mm: f64,
    pub(crate) seat_end_mm: f64,
    pub(crate) lead_idx_start: usize,
    pub(crate) lead_idx_end: usize,
    pub(crate) exclude_spheres: Vec<ExcludeSphere>,
    pub(crate) skip_mask: Option<Vec<u8>>,
    pub(crate) start_row: Vec3,
    pub(crate) end_row: Vec3,
    pub(crate) start_dir: Vec3,
    pub(crate) end_dir: Vec3,
}

pub(crate) struct RibbonSpine {
    pub(crate) interior_center: Vec<Vec3>,
    pub(crate) interior_d1: Vec<Vec3>,
    pub(crate) interior_pitch: Vec<f64>,
    pub(crate) start_faces: Vec<Vec3>,
    pub(crate) end_faces: Vec<Vec3>,
    pub(crate) start_row: Vec3,
    pub(crate) end_row: Vec3,
    pub(crate) start_pitch: f64,
    pub(crate) end_pitch: f64,
    pub(crate) seat_start_mm: f64,
    pub(crate) seat_end_mm: f64,
    pub(crate) lead_start_mm: f64,
    pub(crate) lead_end_mm: f64,
}

pub(crate) fn is_excluded_boxes(pt: Vec3, st: &SolverState) -> bool {
    for b in &st.spec.exclude_boxes {
        if pt[0] >= b.min[0]
            && pt[0] <= b.max[0]
            && pt[1] >= b.min[1]
            && pt[1] <= b.max[1]
            && pt[2] >= b.min[2]
            && pt[2] <= b.max[2]
        {
            return true;
        }
    }
    false
}

pub(crate) fn is_excluded(pt: Vec3, st: &SolverState) -> bool {
    for s in &st.exclude_spheres {
        if dist(pt, s.center) <= s.radius {
            return true;
        }
    }
    is_excluded_boxes(pt, st)
}

pub(crate) fn is_centerline_excluded_for_bvh(pt: Vec3, st: &SolverState) -> bool {
    let excl_r = st.spec.endpoint_clear_radius.unwrap_or(3.5) + st.ribbon_half_w;
    if dist(pt, st.spec.start.pos) <= excl_r || dist(pt, st.spec.end.pos) <= excl_r {
        return true;
    }
    for s in &st.spec.exclude_spheres {
        if dist(pt, s.center) <= s.radius {
            return true;
        }
    }
    is_excluded_boxes(pt, st)
}

pub(crate) fn is_strand_point_excluded(
    pt: Vec3,
    strand_start: Vec3,
    strand_end: Vec3,
    st: &SolverState,
) -> bool {
    let excl_r = st.spec.endpoint_clear_radius.unwrap_or(3.5);
    if dist(pt, strand_start) <= excl_r || dist(pt, strand_end) <= excl_r {
        return true;
    }
    for s in &st.spec.exclude_spheres {
        if dist(pt, s.center) <= s.radius {
            return true;
        }
    }
    is_excluded_boxes(pt, st)
}

pub(crate) fn requested_lead(cp: &CPoint) -> f64 {
    cp.straight_lead_mm
        .unwrap_or_else(|| cp.strain_relief_mm.unwrap_or(3.5).min(6.0))
}

pub(crate) fn init_solver_state(spec: RouteSpec, bvh: Option<&Bvh>) -> SolverState {
    let start_dir = normalize_default(spec.start.exit_dir);
    let end_dir = normalize_default(spec.end.exit_dir);
    let lead_start_mm = requested_lead(&spec.start);
    let lead_end_mm = requested_lead(&spec.end);
    let seat_start_mm = spec.start.seat_depth_mm.unwrap_or(1.5);
    let seat_end_mm = spec.end.seat_depth_mm.unwrap_or(1.5);
    let node_spacing = spec.node_spacing.unwrap_or(3.0);
    let strand_pitch = spec.strand_pitch.unwrap_or(spec.strand_od * 1.03);
    let ribbon_half_w = ((spec.strands.len().saturating_sub(1)) as f64 * strand_pitch) * 0.5;

    let mut seed_pts = Vec::with_capacity(spec.waypoints.len() + 4);
    seed_pts.push(spec.start.pos);
    seed_pts.push(add_scaled(
        spec.start.pos,
        start_dir,
        lead_start_mm.max(0.5),
    ));
    seed_pts.extend_from_slice(&spec.waypoints);
    seed_pts.push(add_scaled(spec.end.pos, end_dir, lead_end_mm.max(0.5)));
    seed_pts.push(spec.end.pos);

    let p = catmull_rom_sample(&seed_pts, node_spacing);
    let n = p.len();
    let base_len = polyline_length(&p);
    let slack = spec.slack.unwrap_or(0.025);
    let seg_len = (base_len * (1.0 + slack)) / (n.saturating_sub(1).max(1) as f64);
    let max_lead_idx = ((n.saturating_sub(4)) as f64 * 0.25).floor().max(1.0) as usize;
    let lead_idx_start = (lead_start_mm / seg_len.max(0.25))
        .round()
        .clamp(1.0, max_lead_idx as f64) as usize;
    let lead_idx_end = (lead_end_mm / seg_len.max(0.25))
        .round()
        .clamp(1.0, max_lead_idx as f64) as usize;

    let excl_r = spec.endpoint_clear_radius.unwrap_or(3.5);
    let mut exclude_spheres = vec![
        ExcludeSphere {
            center: spec.start.pos,
            radius: excl_r.max(seat_start_mm + 0.8),
        },
        ExcludeSphere {
            center: spec.end.pos,
            radius: excl_r.max(seat_end_mm + 0.8),
        },
    ];
    exclude_spheres.extend_from_slice(&spec.exclude_spheres);

    let skip_mask = bvh.and_then(|b| build_skip_mask(b, Some(&spec.skip_sources)));
    let start_row = normalize(
        project_orthogonal(spec.start.pin_row_dir, start_dir),
        any_perpendicular(start_dir),
    );
    let end_row = normalize(
        project_orthogonal(spec.end.pin_row_dir, end_dir),
        any_perpendicular(end_dir),
    );

    let mut st = SolverState {
        spec,
        p,
        t: vec![[1.0, 0.0, 0.0]; n],
        d1: vec![[0.0, 1.0, 0.0]; n],
        d2: vec![[0.0, 0.0, 1.0]; n],
        seg_len,
        base_seg_len: seg_len,
        ribbon_half_w,
        strand_pitch,
        lead_start_mm,
        lead_end_mm,
        seat_start_mm,
        seat_end_mm,
        lead_idx_start,
        lead_idx_end,
        exclude_spheres,
        skip_mask,
        start_row,
        end_row,
        start_dir,
        end_dir,
    };
    enforce_pins(&mut st);
    update_bishop_frame(&mut st);
    st
}
