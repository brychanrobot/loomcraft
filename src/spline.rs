use crate::math3d::{Vec3, dist};

#[derive(Debug, Clone, Copy)]
pub struct SplineCurvatureReport {
    pub min_radius_mm: f64,
    pub worst_span_idx: usize,
    pub worst_at: Vec3,
}

/// Comfortably above SMLib's solid.pipe sweep self-intersection limit (2.5x tube radius).
#[inline]
pub fn min_safe_pipe_radius(strand_od: f64) -> f64 {
    strand_od * 1.25
}

/// Solves natural cubic spline second derivatives M[0..n-1] (M[0] = M[n-1] = 0)
/// for non-uniform chord lengths h[0..n-2] via O(n) Thomas tridiagonal elimination.
fn solve_natural_cubic_m(y: &[f64], h: &[f64], out_m: &mut [f64]) {
    let n = y.len();
    out_m[0] = 0.0;
    out_m[n - 1] = 0.0;
    if n <= 2 {
        return;
    }
    let interior = n - 2;
    let mut c_prime = vec![0.0f64; interior];
    let mut d_prime = vec![0.0f64; interior];

    for i in 0..interior {
        let k = i + 1;
        let h_prev = h[k - 1];
        let h_next = h[k];
        let a = if i == 0 { 0.0 } else { h_prev };
        let b = 2.0 * (h_prev + h_next);
        let c = if i == interior - 1 { 0.0 } else { h_next };
        let rhs = 6.0 * ((y[k + 1] - y[k]) / h_next - (y[k] - y[k - 1]) / h_prev);
        if i == 0 {
            c_prime[i] = c / b;
            d_prime[i] = rhs / b;
        } else {
            let denom = b - a * c_prime[i - 1];
            c_prime[i] = c / denom;
            d_prime[i] = (rhs - a * d_prime[i - 1]) / denom;
        }
    }

    out_m[n - 2] = d_prime[interior - 1];
    for i in (0..interior - 1).rev() {
        out_m[i + 1] = d_prime[i] - c_prime[i] * out_m[i + 2];
    }
}

fn eval_parameterized_curvature(
    pts: &[Vec3],
    centripetal: bool,
    samples_per_span: usize,
) -> SplineCurvatureReport {
    let n = pts.len();
    if n < 3 {
        return SplineCurvatureReport {
            min_radius_mm: f64::INFINITY,
            worst_span_idx: 0,
            worst_at: pts.first().copied().unwrap_or([0.0, 0.0, 0.0]),
        };
    }

    let mut h = vec![0.0f64; n - 1];
    let mut xs = vec![0.0f64; n];
    let mut ys = vec![0.0f64; n];
    let mut zs = vec![0.0f64; n];
    for i in 0..n {
        xs[i] = pts[i][0];
        ys[i] = pts[i][1];
        zs[i] = pts[i][2];
        if i + 1 < n {
            let d = dist(pts[i], pts[i + 1]).max(1e-6);
            h[i] = if centripetal { d.sqrt() } else { d };
        }
    }

    let mut mx = vec![0.0f64; n];
    let mut my = vec![0.0f64; n];
    let mut mz = vec![0.0f64; n];
    solve_natural_cubic_m(&xs, &h, &mut mx);
    solve_natural_cubic_m(&ys, &h, &mut my);
    solve_natural_cubic_m(&zs, &h, &mut mz);

    let mut max_kappa = 0.0f64;
    let mut worst_span_idx = 0usize;
    let mut worst_at = pts[0];

    for i in 0..n - 1 {
        let hi = h[i];
        let inv_h = 1.0 / hi;
        let inv_2h = 0.5 * inv_h;
        let inv_6h = inv_h / 6.0;
        let h_over_6 = hi / 6.0;

        let (x0, x1, mx0, mx1) = (xs[i], xs[i + 1], mx[i], mx[i + 1]);
        let (y0, y1, my0, my1) = (ys[i], ys[i + 1], my[i], my[i + 1]);
        let (z0, z1, mz0, mz1) = (zs[i], zs[i + 1], mz[i], mz[i + 1]);

        let cx1 = (x1 - x0) * inv_h - (mx1 - mx0) * h_over_6;
        let cy1 = (y1 - y0) * inv_h - (my1 - my0) * h_over_6;
        let cz1 = (z1 - z0) * inv_h - (mz1 - mz0) * h_over_6;

        let bx0 = x0 * inv_h - mx0 * h_over_6;
        let bx1 = x1 * inv_h - mx1 * h_over_6;
        let by0 = y0 * inv_h - my0 * h_over_6;
        let by1 = y1 * inv_h - my1 * h_over_6;
        let bz0 = z0 * inv_h - mz0 * h_over_6;
        let bz1 = z1 * inv_h - mz1 * h_over_6;

        for k in 0..=samples_per_span {
            let s = (hi * k as f64) / samples_per_span as f64;
            let a = hi - s;
            let b = s;
            let a2 = a * a;
            let b2 = b * b;

            let dpx = (-mx0 * a2 + mx1 * b2) * inv_2h + cx1;
            let dpy = (-my0 * a2 + my1 * b2) * inv_2h + cy1;
            let dpz = (-mz0 * a2 + mz1 * b2) * inv_2h + cz1;

            let ddpx = (mx0 * a + mx1 * b) * inv_h;
            let ddpy = (my0 * a + my1 * b) * inv_h;
            let ddpz = (mz0 * a + mz1 * b) * inv_h;

            let v_sq = dpx * dpx + dpy * dpy + dpz * dpz;
            if v_sq < 1e-12 {
                continue;
            }

            let crx = dpy * ddpz - dpz * ddpy;
            let cry = dpz * ddpx - dpx * ddpz;
            let crz = dpx * ddpy - dpy * ddpx;
            let kappa = (crx * crx + cry * cry + crz * crz).sqrt() / (v_sq * v_sq.sqrt());

            if kappa > max_kappa {
                max_kappa = kappa;
                worst_span_idx = i;
                worst_at = [
                    (mx0 * a2 * a + mx1 * b2 * b) * inv_6h + bx0 * a + bx1 * b,
                    (my0 * a2 * a + my1 * b2 * b) * inv_6h + by0 * a + by1 * b,
                    (mz0 * a2 * a + mz1 * b2 * b) * inv_6h + bz0 * a + bz1 * b,
                ];
            }
        }
    }

    SplineCurvatureReport {
        min_radius_mm: if max_kappa > 1e-6 {
            1.0 / max_kappa
        } else {
            f64::INFINITY
        },
        worst_span_idx,
        worst_at,
    }
}

/// Evaluates worst minimum radius of curvature across both chord-length and centripetal
/// natural cubic interpolating splines matching SolidCraft's `sketch.spline3d` curve.
pub fn evaluate_cubic_spline_curvature(
    pts: &[Vec3],
    samples_per_span: usize,
) -> SplineCurvatureReport {
    let chord = eval_parameterized_curvature(pts, false, samples_per_span);
    let cent = eval_parameterized_curvature(pts, true, samples_per_span);
    if cent.min_radius_mm < chord.min_radius_mm {
        cent
    } else {
        chord
    }
}

/// Samples a natural cubic interpolating spline matching SolidCraft's `sketch.spline3d` curve.
/// Includes every knot and `samples_per_span - 1` interior samples per span.
pub fn sample_cubic_spline(pts: &[Vec3], samples_per_span: usize, centripetal: bool) -> Vec<Vec3> {
    let n = pts.len();
    if n < 3 {
        return pts.to_vec();
    }
    let subs = samples_per_span.max(1);
    let mut h = vec![0.0f64; n - 1];
    let mut xs = vec![0.0f64; n];
    let mut ys = vec![0.0f64; n];
    let mut zs = vec![0.0f64; n];
    for i in 0..n {
        xs[i] = pts[i][0];
        ys[i] = pts[i][1];
        zs[i] = pts[i][2];
        if i + 1 < n {
            let d = dist(pts[i], pts[i + 1]).max(1e-6);
            h[i] = if centripetal { d.sqrt() } else { d };
        }
    }

    let mut mx = vec![0.0f64; n];
    let mut my = vec![0.0f64; n];
    let mut mz = vec![0.0f64; n];
    solve_natural_cubic_m(&xs, &h, &mut mx);
    solve_natural_cubic_m(&ys, &h, &mut my);
    solve_natural_cubic_m(&zs, &h, &mut mz);

    let mut out = Vec::with_capacity((n - 1) * subs + 1);
    for i in 0..n - 1 {
        let hi = h[i];
        let inv_h = 1.0 / hi;
        let inv_6h = inv_h / 6.0;
        let h_over_6 = hi / 6.0;

        let bx0 = xs[i] * inv_h - mx[i] * h_over_6;
        let bx1 = xs[i + 1] * inv_h - mx[i + 1] * h_over_6;
        let by0 = ys[i] * inv_h - my[i] * h_over_6;
        let by1 = ys[i + 1] * inv_h - my[i + 1] * h_over_6;
        let bz0 = zs[i] * inv_h - mz[i] * h_over_6;
        let bz1 = zs[i + 1] * inv_h - mz[i + 1] * h_over_6;

        for k in 0..subs {
            if k == 0 {
                out.push([xs[i], ys[i], zs[i]]);
                continue;
            }
            let s = (hi * k as f64) / subs as f64;
            let a = hi - s;
            let b = s;
            out.push([
                (mx[i] * a * a * a + mx[i + 1] * b * b * b) * inv_6h + bx0 * a + bx1 * b,
                (my[i] * a * a * a + my[i + 1] * b * b * b) * inv_6h + by0 * a + by1 * b,
                (mz[i] * a * a * a + mz[i + 1] * b * b * b) * inv_6h + bz0 * a + bz1 * b,
            ]);
        }
    }
    out.push([xs[n - 1], ys[n - 1], zs[n - 1]]);
    out
}
