use crate::cosserat::SolvedRoute;
use crate::math3d::{Vec3, add_scaled, cross, dist, dot, sub};

#[derive(Clone, Copy)]
pub(crate) struct Aabb {
    pub(crate) min_x: f64,
    pub(crate) min_y: f64,
    pub(crate) min_z: f64,
    pub(crate) max_x: f64,
    pub(crate) max_y: f64,
    pub(crate) max_z: f64,
}

pub(crate) fn polyline_aabb(pts: &[Vec3], pad: f64) -> Aabb {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut min_z = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut max_z = f64::NEG_INFINITY;
    for p in pts {
        min_x = min_x.min(p[0]);
        min_y = min_y.min(p[1]);
        min_z = min_z.min(p[2]);
        max_x = max_x.max(p[0]);
        max_y = max_y.max(p[1]);
        max_z = max_z.max(p[2]);
    }
    Aabb {
        min_x: min_x - pad,
        min_y: min_y - pad,
        min_z: min_z - pad,
        max_x: max_x + pad,
        max_y: max_y + pad,
        max_z: max_z + pad,
    }
}

#[inline]
pub(crate) fn aabb_overlap(a: &Aabb, b: &Aabb) -> bool {
    a.min_x <= b.max_x
        && a.max_x >= b.min_x
        && a.min_y <= b.max_y
        && a.max_y >= b.min_y
        && a.min_z <= b.max_z
        && a.max_z >= b.min_z
}

pub(crate) fn shared_split_points(a: &SolvedRoute, b: &SolvedRoute, tol_mm: f64) -> Vec<Vec3> {
    let mut out = Vec::new();
    for pa in [a.spec.start.pos, a.spec.end.pos] {
        for pb in [b.spec.start.pos, b.spec.end.pos] {
            if dist(pa, pb) <= tol_mm {
                out.push([
                    (pa[0] + pb[0]) * 0.5,
                    (pa[1] + pb[1]) * 0.5,
                    (pa[2] + pb[2]) * 0.5,
                ]);
            }
        }
    }
    out
}

#[inline]
pub(crate) fn near_any(p: Vec3, centers: &[Vec3], radius: f64) -> bool {
    centers.iter().any(|&c| dist(p, c) <= radius)
}

pub(crate) fn segment_triangle_hit(
    p0: Vec3,
    p1: Vec3,
    v0: Vec3,
    v1: Vec3,
    v2: Vec3,
) -> Option<(f64, Vec3)> {
    let dir = sub(p1, p0);
    let e1 = sub(v1, v0);
    let e2 = sub(v2, v0);
    let h = cross(dir, e2);
    let a = dot(e1, h);
    if a.abs() < 1e-10 {
        return None;
    }
    let f = 1.0 / a;
    let s = sub(p0, v0);
    let u = f * dot(s, h);
    if !(-1e-6..=1.0 + 1e-6).contains(&u) {
        return None;
    }
    let q = cross(s, e1);
    let v = f * dot(dir, q);
    if v < -1e-6 || u + v > 1.0 + 1e-6 {
        return None;
    }
    let t = f * dot(e2, q);
    if t > 0.01 && t < 0.99 {
        return Some((t, add_scaled(p0, dir, t)));
    }
    None
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn seg2d_intersect(
    a0x: f64,
    a0y: f64,
    a1x: f64,
    a1y: f64,
    b0x: f64,
    b0y: f64,
    b1x: f64,
    b1y: f64,
) -> Option<(f64, f64)> {
    let dax = a1x - a0x;
    let day = a1y - a0y;
    let dbx = b1x - b0x;
    let dby = b1y - b0y;
    let denom = dax * dby - day * dbx;
    if denom.abs() < 1e-9 {
        return None;
    }
    let rx = b0x - a0x;
    let ry = b0y - a0y;
    let s = (rx * dby - ry * dbx) / denom;
    let t = (rx * day - ry * dax) / denom;
    if s > 0.02 && s < 0.98 && t > 0.02 && t < 0.98 {
        return Some((s, t));
    }
    None
}

pub(crate) fn prefix_within_arc(nodes: &[Vec3], from_end: bool, max_arc_mm: f64) -> Vec<Vec3> {
    if nodes.is_empty() {
        return Vec::new();
    }
    let seq: Vec<Vec3> = if from_end {
        nodes.iter().rev().copied().collect()
    } else {
        nodes.to_vec()
    };
    let mut out = vec![seq[0]];
    let mut acc = 0.0;
    for i in 1..seq.len() {
        acc += dist(seq[i - 1], seq[i]);
        out.push(seq[i]);
        if acc >= max_arc_mm {
            break;
        }
    }
    out
}
pub(crate) fn route_box(route: &SolvedRoute) -> Aabb {
    let pitch = route.spec.strand_pitch.unwrap_or(route.spec.strand_od);
    let half_w = route.spec.strand_od * 0.5
        + (route.spec.strands.len().saturating_sub(1)) as f64 * pitch * 0.5
        + 2.0;
    let mut b = polyline_aabb(&route.nodes, half_w);
    for s in &route.strands {
        let sb = polyline_aabb(&s.points, s.diameter * 0.5 + 1.0);
        b.min_x = b.min_x.min(sb.min_x);
        b.min_y = b.min_y.min(sb.min_y);
        b.min_z = b.min_z.min(sb.min_z);
        b.max_x = b.max_x.max(sb.max_x);
        b.max_y = b.max_y.max(sb.max_y);
        b.max_z = b.max_z.max(sb.max_z);
    }
    b
}
