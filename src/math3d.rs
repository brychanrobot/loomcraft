pub type Vec3 = [f64; 3];
/// Row-major 4x4 transformation matrix (SolidCraft convention).
pub type Mat4 = [f64; 16];

pub const ZERO: Vec3 = [0.0, 0.0, 0.0];
pub const IDENTITY_MAT4: Mat4 = [
    1.0, 0.0, 0.0, 0.0, //
    0.0, 1.0, 0.0, 0.0, //
    0.0, 0.0, 1.0, 0.0, //
    0.0, 0.0, 0.0, 1.0, //
];

#[inline]
pub fn clean_neg_zero(v: f64) -> f64 {
    if v == 0.0 { 0.0 } else { v }
}

/// JavaScript `Math.round` semantics (half toward +infinity), avoiding `-0.0`.
#[inline]
pub fn js_round(v: f64) -> f64 {
    clean_neg_zero((v + 0.5).floor())
}

#[inline]
pub fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
pub fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub fn scale(a: Vec3, s: f64) -> Vec3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
pub fn add_scaled(a: Vec3, b: Vec3, s: f64) -> Vec3 {
    [a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s]
}

#[inline]
pub fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub fn len_sq(a: Vec3) -> f64 {
    a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
}

#[inline]
pub fn len(a: Vec3) -> f64 {
    len_sq(a).sqrt()
}

#[inline]
pub fn dist(a: Vec3, b: Vec3) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[inline]
pub fn normalize(a: Vec3, fallback: Vec3) -> Vec3 {
    let l = len(a);
    if l < 1e-12 {
        return fallback;
    }
    let inv = 1.0 / l;
    [a[0] * inv, a[1] * inv, a[2] * inv]
}

#[inline]
pub fn normalize_default(a: Vec3) -> Vec3 {
    normalize(a, [1.0, 0.0, 0.0])
}

#[inline]
pub fn lerp(a: Vec3, b: Vec3, t: f64) -> Vec3 {
    [
        a[0] + (b[0] - a[0]) * t,
        a[1] + (b[1] - a[1]) * t,
        a[2] + (b[2] - a[2]) * t,
    ]
}

#[inline]
pub fn clamp(v: f64, lo: f64, hi: f64) -> f64 {
    if v < lo {
        lo
    } else if v > hi {
        hi
    } else {
        v
    }
}

#[inline]
pub fn project_orthogonal(v: Vec3, axis_unit: Vec3) -> Vec3 {
    let d = dot(v, axis_unit);
    [
        v[0] - axis_unit[0] * d,
        v[1] - axis_unit[1] * d,
        v[2] - axis_unit[2] * d,
    ]
}

pub fn any_perpendicular(unit_axis: Vec3) -> Vec3 {
    let ref_v = if unit_axis[2].abs() < 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    normalize_default(cross(unit_axis, ref_v))
}

pub fn rotate_around_axis(v: Vec3, unit_axis: Vec3, angle_rad: f64) -> Vec3 {
    let c = angle_rad.cos();
    let s = angle_rad.sin();
    let kdotv = dot(unit_axis, v);
    let kxv = cross(unit_axis, v);
    [
        v[0] * c + kxv[0] * s + unit_axis[0] * kdotv * (1.0 - c),
        v[1] * c + kxv[1] * s + unit_axis[1] * kdotv * (1.0 - c),
        v[2] * c + kxv[2] * s + unit_axis[2] * kdotv * (1.0 - c),
    ]
}

/// Exact minimum-rotation parallel transport of `vec` from unit tangent `t0` to `t1`
/// (Bishop frame step, singularity-free except exact 180-deg reversal).
pub fn parallel_transport(vec: Vec3, t0: Vec3, t1: Vec3) -> Vec3 {
    let c = dot(t0, t1);
    if c > 1.0 - 1e-10 {
        return normalize(project_orthogonal(vec, t1), any_perpendicular(t1));
    }
    if c < -1.0 + 1e-10 {
        let axis = any_perpendicular(t0);
        return normalize(
            rotate_around_axis(vec, axis, std::f64::consts::PI),
            any_perpendicular(t1),
        );
    }
    let axis = cross(t0, t1);
    let axis_len = len(axis);
    if axis_len < 1e-12 {
        return normalize(project_orthogonal(vec, t1), any_perpendicular(t1));
    }
    let u = [axis[0] / axis_len, axis[1] / axis_len, axis[2] / axis_len];
    let angle = clamp(c, -1.0, 1.0).acos();
    normalize(rotate_around_axis(vec, u, angle), any_perpendicular(t1))
}

/// Signed angle from unit vector `a` to unit vector `b` about unit axis `t` in (-pi, pi].
pub fn signed_angle_around(a: Vec3, b: Vec3, t: Vec3) -> f64 {
    let au = normalize(project_orthogonal(a, t), any_perpendicular(t));
    let bu = normalize(project_orthogonal(b, t), any_perpendicular(t));
    let c = clamp(dot(au, bu), -1.0, 1.0);
    let s = dot(t, cross(au, bu));
    s.atan2(c)
}

/// Builds a right-handed row-major 4x4 matrix placing a connector whose local:
///   +Z = wire exit direction
///   +X = pin row direction
///   +Y = cross(exit_dir, pin_row_dir)
pub fn frame_to_matrix(origin: Vec3, exit_dir: Vec3, pin_row_dir: Vec3) -> Mat4 {
    let z = normalize(exit_dir, [0.0, 0.0, 1.0]);
    let mut x = project_orthogonal(pin_row_dir, z);
    if len_sq(x) < 1e-10 {
        x = any_perpendicular(z);
    } else {
        x = normalize_default(x);
    }
    let y = normalize_default(cross(z, x));
    let xr = normalize_default(cross(y, z));
    [
        clean_neg_zero(xr[0]),
        clean_neg_zero(y[0]),
        clean_neg_zero(z[0]),
        clean_neg_zero(origin[0]),
        clean_neg_zero(xr[1]),
        clean_neg_zero(y[1]),
        clean_neg_zero(z[1]),
        clean_neg_zero(origin[1]),
        clean_neg_zero(xr[2]),
        clean_neg_zero(y[2]),
        clean_neg_zero(z[2]),
        clean_neg_zero(origin[2]),
        0.0,
        0.0,
        0.0,
        1.0,
    ]
}

#[derive(Debug, Clone, Copy)]
pub struct SegSegClosest {
    pub s: f64,
    pub t: f64,
    pub cp: Vec3,
    pub cq: Vec3,
    pub dist_sq: f64,
}

/// Closest points between segments p0-p1 and q0-q1 (Ericson Real-Time Collision Detection).
pub fn segment_segment_closest(p0: Vec3, p1: Vec3, q0: Vec3, q1: Vec3) -> SegSegClosest {
    let d1 = sub(p1, p0);
    let d2 = sub(q1, q0);
    let r = sub(p0, q0);
    let a = dot(d1, d1);
    let e = dot(d2, d2);
    let f = dot(d2, r);
    const EPS: f64 = 1e-12;
    let mut s;
    let mut t;
    if a <= EPS && e <= EPS {
        return SegSegClosest {
            s: 0.0,
            t: 0.0,
            cp: p0,
            cq: q0,
            dist_sq: len_sq(r),
        };
    }
    if a <= EPS {
        s = 0.0;
        t = clamp(f / e, 0.0, 1.0);
    } else {
        let c = dot(d1, r);
        if e <= EPS {
            t = 0.0;
            s = clamp(-c / a, 0.0, 1.0);
        } else {
            let b = dot(d1, d2);
            let denom = a * e - b * b;
            s = if denom > EPS {
                clamp((b * f - c * e) / denom, 0.0, 1.0)
            } else {
                0.0
            };
            t = (b * s + f) / e;
            if t < 0.0 {
                t = 0.0;
                s = clamp(-c / a, 0.0, 1.0);
            } else if t > 1.0 {
                t = 1.0;
                s = clamp((b - c) / a, 0.0, 1.0);
            }
        }
    }
    let cp = add_scaled(p0, d1, s);
    let cq = add_scaled(q0, d2, t);
    let diff = sub(cp, cq);
    SegSegClosest {
        s,
        t,
        cp,
        cq,
        dist_sq: len_sq(diff),
    }
}

/// Catmull-Rom centripetal (alpha=0.5) evaluation over polyline control points.
pub fn catmull_rom_sample(pts: &[Vec3], target_spacing: f64) -> Vec3Vec {
    if pts.len() < 2 {
        return pts.to_vec();
    }
    if pts.len() == 2 {
        let d = dist(pts[0], pts[1]);
        let steps = (d / target_spacing).ceil().max(2.0) as usize;
        let mut out = Vec::with_capacity(steps + 1);
        for i in 0..=steps {
            out.push(lerp(pts[0], pts[1], i as f64 / steps as f64));
        }
        return out;
    }

    let mut clean: Vec<Vec3> = Vec::with_capacity(pts.len());
    clean.push(pts[0]);
    for &p in &pts[1..] {
        if dist(p, *clean.last().unwrap()) > 0.05 {
            clean.push(p);
        }
    }
    if clean.len() < 2 {
        return vec![pts[0], *pts.last().unwrap()];
    }
    if clean.len() == 2 {
        let d = dist(clean[0], clean[1]);
        let steps = (d / target_spacing).ceil().max(2.0) as usize;
        let mut out = Vec::with_capacity(steps + 1);
        for i in 0..=steps {
            out.push(lerp(clean[0], clean[1], i as f64 / steps as f64));
        }
        return out;
    }

    let first_ghost = sub(scale(clean[0], 2.0), clean[1]);
    let last_ghost = sub(scale(clean[clean.len() - 1], 2.0), clean[clean.len() - 2]);
    let mut ext = Vec::with_capacity(clean.len() + 2);
    ext.push(first_ghost);
    ext.extend_from_slice(&clean);
    ext.push(last_ghost);

    let mut dense = Vec::new();
    for seg in 1..ext.len() - 2 {
        let p0 = ext[seg - 1];
        let p1 = ext[seg];
        let p2 = ext[seg + 1];
        let p3 = ext[seg + 2];
        let t0 = 0.0;
        let t1 = t0 + dist(p0, p1).max(1e-4).sqrt();
        let t2 = t1 + dist(p1, p2).max(1e-4).sqrt();
        let t3 = t2 + dist(p2, p3).max(1e-4).sqrt();
        let sub_steps = (dist(p1, p2) / 0.5).ceil().max(8.0) as usize;
        for k in 0..sub_steps {
            let t = t1 + (t2 - t1) * (k as f64 / sub_steps as f64);
            let a1 = add_scaled(scale(p0, (t1 - t) / (t1 - t0)), p1, (t - t0) / (t1 - t0));
            let a2 = add_scaled(scale(p1, (t2 - t) / (t2 - t1)), p2, (t - t1) / (t2 - t1));
            let a3 = add_scaled(scale(p2, (t3 - t) / (t3 - t2)), p3, (t - t2) / (t3 - t2));
            let b1 = add_scaled(scale(a1, (t2 - t) / (t2 - t0)), a2, (t - t0) / (t2 - t0));
            let b2 = add_scaled(scale(a2, (t3 - t) / (t3 - t1)), a3, (t - t1) / (t3 - t1));
            let c = add_scaled(scale(b1, (t2 - t) / (t2 - t1)), b2, (t - t1) / (t2 - t1));
            dense.push(c);
        }
    }
    dense.push(*clean.last().unwrap());

    resample_polyline_uniform(&dense, target_spacing, None)
}

type Vec3Vec = Vec<Vec3>;

pub fn resample_polyline_uniform(
    dense: &[Vec3],
    target_spacing: f64,
    exact_count: Option<usize>,
) -> Vec<Vec3> {
    let mut cum_len = Vec::with_capacity(dense.len());
    cum_len.push(0.0);
    for i in 1..dense.len() {
        cum_len.push(cum_len[i - 1] + dist(dense[i - 1], dense[i]));
    }
    let total = *cum_len.last().unwrap();
    if total < 1e-6 {
        return vec![dense[0], *dense.last().unwrap()];
    }
    let n = exact_count.unwrap_or_else(|| (js_round(total / target_spacing) as usize + 1).max(4));
    let mut out = Vec::with_capacity(n);
    let mut cursor = 0usize;
    for i in 0..n {
        let s = (total * i as f64) / (n - 1) as f64;
        while cursor + 2 < cum_len.len() && cum_len[cursor + 1] < s {
            cursor += 1;
        }
        let seg_l = cum_len[cursor + 1] - cum_len[cursor];
        let u = if seg_l > 1e-9 {
            clamp((s - cum_len[cursor]) / seg_l, 0.0, 1.0)
        } else {
            0.0
        };
        out.push(lerp(dense[cursor], dense[cursor + 1], u));
    }
    out[0] = dense[0];
    out[n - 1] = *dense.last().unwrap();
    out
}

pub fn polyline_length(pts: &[Vec3]) -> f64 {
    let mut total = 0.0;
    for i in 1..pts.len() {
        total += dist(pts[i - 1], pts[i]);
    }
    total
}

#[inline]
pub fn round2(v: f64) -> f64 {
    clean_neg_zero(js_round(v * 100.0) / 100.0)
}

#[inline]
pub fn round3(v: f64) -> f64 {
    clean_neg_zero(js_round(v * 1000.0) / 1000.0)
}

#[inline]
pub fn round_pt(p: Vec3) -> Vec3 {
    [round3(p[0]), round3(p[1]), round3(p[2])]
}
