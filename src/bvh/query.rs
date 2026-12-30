use super::{Bvh, ClosestHit, SegmentHit, SignedHit};
use crate::math3d::{Vec3, add_scaled, dot, normalize, sub};

const TIE_DSQ_EPS: f64 = 1e-8;
const TIE_CP_SQ_EPS: f64 = 1e-6;
const STACK_INLINE: usize = 128;

#[inline]
fn box_dist_sq_flat(nb: &[f64], off: usize, px: f64, py: f64, pz: f64) -> f64 {
    let min_x = nb[off];
    let max_x = nb[off + 3];
    let dx = if px < min_x {
        min_x - px
    } else if px > max_x {
        px - max_x
    } else {
        0.0
    };
    let min_y = nb[off + 1];
    let max_y = nb[off + 4];
    let dy = if py < min_y {
        min_y - py
    } else if py > max_y {
        py - max_y
    } else {
        0.0
    };
    let min_z = nb[off + 2];
    let max_z = nb[off + 5];
    let dz = if pz < min_z {
        min_z - pz
    } else if pz > max_z {
        pz - max_z
    } else {
        0.0
    };
    dx * dx + dy * dy + dz * dz
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn ray_hits_box_flat(
    nb: &[f64],
    off: usize,
    ox: f64,
    oy: f64,
    oz: f64,
    inv_dx: f64,
    inv_dy: f64,
    inv_dz: f64,
    max_t: f64,
) -> bool {
    let t1 = (nb[off] - ox) * inv_dx;
    let t2 = (nb[off + 3] - ox) * inv_dx;
    let mut t_min = t1.min(t2);
    let mut t_max = t1.max(t2);

    let t1 = (nb[off + 1] - oy) * inv_dy;
    let t2 = (nb[off + 4] - oy) * inv_dy;
    let y_min = t1.min(t2);
    let y_max = t1.max(t2);
    if y_min > t_min {
        t_min = y_min;
    }
    if y_max < t_max {
        t_max = y_max;
    }

    let t1 = (nb[off + 2] - oz) * inv_dz;
    let t2 = (nb[off + 5] - oz) * inv_dz;
    let z_min = t1.min(t2);
    let z_max = t1.max(t2);
    if z_min > t_min {
        t_min = z_min;
    }
    if z_max < t_max {
        t_max = z_max;
    }

    t_max >= t_min.max(0.0) && t_min <= max_t
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn ray_tri_hit_t_flat(
    ox: f64,
    oy: f64,
    oz: f64,
    dx: f64,
    dy: f64,
    dz: f64,
    verts: &[f64],
    v_off: usize,
) -> f64 {
    let ax = verts[v_off];
    let ay = verts[v_off + 1];
    let az = verts[v_off + 2];
    let e1x = verts[v_off + 3] - ax;
    let e1y = verts[v_off + 4] - ay;
    let e1z = verts[v_off + 5] - az;
    let e2x = verts[v_off + 6] - ax;
    let e2y = verts[v_off + 7] - ay;
    let e2z = verts[v_off + 8] - az;

    let hx = dy * e2z - dz * e2y;
    let hy = dz * e2x - dx * e2z;
    let hz = dx * e2y - dy * e2x;
    let a = e1x * hx + e1y * hy + e1z * hz;
    if a > -1e-10 && a < 1e-10 {
        return -1.0;
    }

    let f = 1.0 / a;
    let sx = ox - ax;
    let sy = oy - ay;
    let sz = oz - az;
    let u = f * (sx * hx + sy * hy + sz * hz);
    if !(-1e-6..=1.0 + 1e-6).contains(&u) {
        return -1.0;
    }

    let qx = sy * e1z - sz * e1y;
    let qy = sz * e1x - sx * e1z;
    let qz = sx * e1y - sy * e1x;
    let v = f * (dx * qx + dy * qy + dz * qz);
    if v < -1e-6 || u + v > 1.0 + 1e-6 {
        return -1.0;
    }

    f * (e2x * qx + e2y * qy + e2z * qz)
}

/// Ericson Real-Time Collision Detection closest point on triangle abc to p.
#[inline]
fn closest_point_on_tri_flat(px: f64, py: f64, pz: f64, verts: &[f64], v_off: usize) -> Vec3 {
    let ax = verts[v_off];
    let ay = verts[v_off + 1];
    let az = verts[v_off + 2];
    let bx = verts[v_off + 3];
    let by = verts[v_off + 4];
    let bz = verts[v_off + 5];
    let cx = verts[v_off + 6];
    let cy = verts[v_off + 7];
    let cz = verts[v_off + 8];
    let abx = bx - ax;
    let aby = by - ay;
    let abz = bz - az;
    let acx = cx - ax;
    let acy = cy - ay;
    let acz = cz - az;
    let apx = px - ax;
    let apy = py - ay;
    let apz = pz - az;

    let d1 = abx * apx + aby * apy + abz * apz;
    let d2 = acx * apx + acy * apy + acz * apz;
    if d1 <= 0.0 && d2 <= 0.0 {
        return [ax, ay, az];
    }

    let bpx = px - bx;
    let bpy = py - by;
    let bpz = pz - bz;
    let d3 = abx * bpx + aby * bpy + abz * bpz;
    let d4 = acx * bpx + acy * bpy + acz * bpz;
    if d3 >= 0.0 && d4 <= d3 {
        return [bx, by, bz];
    }

    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let denom = d1 - d3;
        return if denom > 0.0 {
            let v = d1 / denom;
            [ax + abx * v, ay + aby * v, az + abz * v]
        } else {
            [ax, ay, az]
        };
    }

    let cpx = px - cx;
    let cpy = py - cy;
    let cpz = pz - cz;
    let d5 = abx * cpx + aby * cpy + abz * cpz;
    let d6 = acx * cpx + acy * cpy + acz * cpz;
    if d6 >= 0.0 && d5 <= d6 {
        return [cx, cy, cz];
    }

    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let denom = d2 - d6;
        return if denom > 0.0 {
            let w = d2 / denom;
            [ax + acx * w, ay + acy * w, az + acz * w]
        } else {
            [ax, ay, az]
        };
    }

    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
        let denom = (d4 - d3) + (d5 - d6);
        return if denom > 0.0 {
            let w = (d4 - d3) / denom;
            [bx + (cx - bx) * w, by + (cy - by) * w, bz + (cz - bz) * w]
        } else {
            [bx, by, bz]
        };
    }

    let sum = va + vb + vc;
    if sum > 0.0 {
        let denom = 1.0 / sum;
        let v = vb * denom;
        let w = vc * denom;
        [
            ax + abx * v + acx * w,
            ay + aby * v + acy * w,
            az + abz * v + acz * w,
        ]
    } else {
        [ax, ay, az]
    }
}

pub fn closest_point_on_bvh(
    bvh: &Bvh,
    point: Vec3,
    max_dist: f64,
    skip_mask: Option<&[u8]>,
) -> Option<ClosestHit> {
    if bvh.root < 0 {
        return None;
    }
    let (px, py, pz) = (point[0], point[1], point[2]);
    let verts = &bvh.verts;
    let normals = &bvh.normals;
    let tri_source = &bvh.tri_source;
    let node_bounds = &bvh.node_bounds;
    let node_meta = &bvh.node_meta;

    let max_dist_sq = max_dist * max_dist;
    let mut best_dist_sq = max_dist_sq;
    let mut has_hit = false;
    let (mut bcx, mut bcy, mut bcz) = (0.0, 0.0, 0.0);
    let (mut bnx, mut bny, mut bnz) = (0.0, 0.0, 0.0);
    let mut best_src = 0u16;
    let (mut tie_nx, mut tie_ny, mut tie_nz) = (0.0, 0.0, 0.0);

    let mut inline_stack = [(0i32, 0.0f64); STACK_INLINE];
    let mut spill: Vec<(i32, f64)> = Vec::new();
    let mut sp = 0usize;
    inline_stack[0] = (
        bvh.root,
        box_dist_sq_flat(node_bounds, bvh.root as usize * 6, px, py, pz),
    );
    sp += 1;

    while sp > 0 {
        let (idx, d_box) = if let Some(top) = spill.pop() {
            sp -= 1;
            top
        } else {
            sp -= 1;
            inline_stack[sp]
        };
        if d_box > best_dist_sq + TIE_DSQ_EPS {
            continue;
        }
        let m_off = idx as usize * 4;
        let left = node_meta[m_off];
        if left == -1 {
            let start = node_meta[m_off + 2] as usize;
            let end = start + node_meta[m_off + 3] as usize;
            for (i, &src) in tri_source.iter().enumerate().take(end).skip(start) {
                if let Some(mask) = skip_mask
                    && mask[src as usize] == 1
                {
                    continue;
                }
                let cp = closest_point_on_tri_flat(px, py, pz, verts, i * 9);
                let dx = px - cp[0];
                let dy = py - cp[1];
                let dz = pz - cp[2];
                let d_sq = dx * dx + dy * dy + dz * dz;
                if d_sq > best_dist_sq + TIE_DSQ_EPS {
                    continue;
                }
                let n_off = i * 3;
                if !has_hit {
                    if d_sq > max_dist_sq {
                        continue;
                    }
                    has_hit = true;
                    best_dist_sq = d_sq;
                    bcx = cp[0];
                    bcy = cp[1];
                    bcz = cp[2];
                    bnx = normals[n_off];
                    bny = normals[n_off + 1];
                    bnz = normals[n_off + 2];
                    best_src = src;
                    tie_nx = bnx;
                    tie_ny = bny;
                    tie_nz = bnz;
                } else if d_sq < best_dist_sq - TIE_DSQ_EPS {
                    best_dist_sq = d_sq;
                    bcx = cp[0];
                    bcy = cp[1];
                    bcz = cp[2];
                    bnx = normals[n_off];
                    bny = normals[n_off + 1];
                    bnz = normals[n_off + 2];
                    best_src = src;
                    tie_nx = bnx;
                    tie_ny = bny;
                    tie_nz = bnz;
                } else {
                    let cdx = cp[0] - bcx;
                    let cdy = cp[1] - bcy;
                    let cdz = cp[2] - bcz;
                    if src == best_src && cdx * cdx + cdy * cdy + cdz * cdz < TIE_CP_SQ_EPS {
                        if d_sq < best_dist_sq {
                            best_dist_sq = d_sq;
                            bcx = cp[0];
                            bcy = cp[1];
                            bcz = cp[2];
                        }
                        tie_nx += normals[n_off];
                        tie_ny += normals[n_off + 1];
                        tie_nz += normals[n_off + 2];
                    } else if d_sq < best_dist_sq {
                        best_dist_sq = d_sq;
                        bcx = cp[0];
                        bcy = cp[1];
                        bcz = cp[2];
                        bnx = normals[n_off];
                        bny = normals[n_off + 1];
                        bnz = normals[n_off + 2];
                        best_src = src;
                        tie_nx = bnx;
                        tie_ny = bny;
                        tie_nz = bnz;
                    }
                }
            }
        } else {
            let right = node_meta[m_off + 1];
            let dl = box_dist_sq_flat(node_bounds, left as usize * 6, px, py, pz);
            let dr = box_dist_sq_flat(node_bounds, right as usize * 6, px, py, pz);
            let prune = best_dist_sq + TIE_DSQ_EPS;
            let mut push = |node: i32, d: f64| {
                if d <= prune {
                    if spill.is_empty() && sp < STACK_INLINE {
                        inline_stack[sp] = (node, d);
                    } else {
                        spill.push((node, d));
                    }
                    sp += 1;
                }
            };
            if dl < dr {
                push(right, dr);
                push(left, dl);
            } else {
                push(left, dl);
                push(right, dr);
            }
        }
    }

    if !has_hit {
        return None;
    }
    let d = best_dist_sq.sqrt();
    let best_normal = [bnx, bny, bnz];
    let tri_normal = normalize([tie_nx, tie_ny, tie_nz], best_normal);
    let diff = [px - bcx, py - bcy, pz - bcz];
    let side = dot(diff, tri_normal);
    let out_normal = if side >= 0.0 && d > 1e-4 {
        [diff[0] / d, diff[1] / d, diff[2] / d]
    } else {
        tri_normal
    };
    Some(ClosestHit {
        dist: d,
        dist_sq: best_dist_sq,
        closest: [bcx, bcy, bcz],
        tri_normal,
        normal: out_normal,
        source: bvh.sources[best_src as usize].clone(),
    })
}

/// Casts segment p0 -> p1 against the BVH and returns the earliest interior hit
/// with t in (0.005, 0.995), or None if clear.
pub fn segment_hits_bvh(
    bvh: &Bvh,
    p0: Vec3,
    p1: Vec3,
    skip_mask: Option<&[u8]>,
) -> Option<SegmentHit> {
    if bvh.root < 0 {
        return None;
    }
    let (ox, oy, oz) = (p0[0], p0[1], p0[2]);
    let (dx, dy, dz) = (p1[0] - ox, p1[1] - oy, p1[2] - oz);
    if dx * dx + dy * dy + dz * dz < 1e-12 {
        return None;
    }
    let inv_dx = if dx.abs() > 1e-12 { 1.0 / dx } else { 1e30 };
    let inv_dy = if dy.abs() > 1e-12 { 1.0 / dy } else { 1e30 };
    let inv_dz = if dz.abs() > 1e-12 { 1.0 / dz } else { 1e30 };

    let verts = &bvh.verts;
    let normals = &bvh.normals;
    let tri_source = &bvh.tri_source;
    let node_bounds = &bvh.node_bounds;
    let node_meta = &bvh.node_meta;

    let mut best_t = 0.995f64;
    let mut best_tri = -1i32;

    let mut inline_stack = [0i32; STACK_INLINE];
    let mut spill: Vec<i32> = Vec::new();
    let mut sp = 0usize;
    inline_stack[0] = bvh.root;
    sp += 1;

    while sp > 0 {
        let idx = if let Some(top) = spill.pop() {
            sp -= 1;
            top
        } else {
            sp -= 1;
            inline_stack[sp]
        };
        if !ray_hits_box_flat(
            node_bounds,
            idx as usize * 6,
            ox,
            oy,
            oz,
            inv_dx,
            inv_dy,
            inv_dz,
            best_t,
        ) {
            continue;
        }
        let m_off = idx as usize * 4;
        let left = node_meta[m_off];
        if left == -1 {
            let start = node_meta[m_off + 2] as usize;
            let end = start + node_meta[m_off + 3] as usize;
            for i in start..end {
                if let Some(mask) = skip_mask
                    && mask[tri_source[i] as usize] == 1
                {
                    continue;
                }
                let t = ray_tri_hit_t_flat(ox, oy, oz, dx, dy, dz, verts, i * 9);
                if t > 0.005 && t < best_t {
                    best_t = t;
                    best_tri = i as i32;
                }
            }
        } else {
            let right = node_meta[m_off + 1];
            for child in [left, right] {
                if spill.is_empty() && sp < STACK_INLINE {
                    inline_stack[sp] = child;
                } else {
                    spill.push(child);
                }
                sp += 1;
            }
        }
    }

    if best_tri < 0 {
        return None;
    }
    let tri = best_tri as usize;
    let n_off = tri * 3;
    Some(SegmentHit {
        t: best_t,
        point: add_scaled(p0, [dx, dy, dz], best_t),
        normal: [normals[n_off], normals[n_off + 1], normals[n_off + 2]],
        source: bvh.sources[tri_source[tri] as usize].clone(),
    })
}

/// Signed distance to the nearest BVH surface within `max_dist`, classified locally
/// using the tie-averaged pseudo-normal of the closest triangle(s) from the same source.
/// Negative = inside solid (normal points straight out to nearest exit).
/// Positive = outside solid (normal points away from nearest surface).
pub fn signed_distance_to_bvh(
    bvh: &Bvh,
    point: Vec3,
    max_dist: f64,
    skip_mask: Option<&[u8]>,
) -> Option<SignedHit> {
    let hit = closest_point_on_bvh(bvh, point, max_dist, skip_mask)?;
    let diff = sub(point, hit.closest);
    let side = dot(diff, hit.tri_normal);
    let inside = side < -1e-6;
    let out_normal = if inside {
        if hit.dist > 1e-4 {
            normalize(sub(hit.closest, point), hit.tri_normal)
        } else {
            hit.tri_normal
        }
    } else if hit.dist > 1e-4 {
        normalize(diff, hit.tri_normal)
    } else {
        hit.tri_normal
    };
    Some(SignedHit {
        signed_dist: if inside { -hit.dist } else { hit.dist },
        dist: hit.dist,
        closest: hit.closest,
        normal: out_normal,
        inside,
        source: hit.source,
    })
}

/// Allocation-free squared distance from point `(px, py, pz)` to triangle at `verts[v_off..v_off+9]`.
#[inline]
pub fn closest_point_dist_sq_to_tri(px: f64, py: f64, pz: f64, verts: &[f64], v_off: usize) -> f64 {
    let cp = closest_point_on_tri_flat(px, py, pz, verts, v_off);
    let dx = px - cp[0];
    let dy = py - cp[1];
    let dz = pz - cp[2];
    dx * dx + dy * dy + dz * dz
}

/// Casts ray `origin + t * dir` against the BVH and returns the shortest hit distance
/// `t` in `(min_t, max_dist]`, or `f64::INFINITY` if clear.
pub fn ray_distance_to_bvh(
    bvh: &Bvh,
    origin: Vec3,
    dir: Vec3,
    max_dist: f64,
    skip_mask: Option<&[u8]>,
    min_t: f64,
) -> f64 {
    if bvh.root < 0 {
        return f64::INFINITY;
    }
    let (ox, oy, oz) = (origin[0], origin[1], origin[2]);
    let (dx, dy, dz) = (dir[0], dir[1], dir[2]);
    let d_len_sq = dx * dx + dy * dy + dz * dz;
    if d_len_sq < 1e-12 {
        return f64::INFINITY;
    }
    let inv_len = 1.0 / d_len_sq.sqrt();
    let (ux, uy, uz) = (dx * inv_len, dy * inv_len, dz * inv_len);
    let inv_dx = if ux.abs() > 1e-12 { 1.0 / ux } else { 1e30 };
    let inv_dy = if uy.abs() > 1e-12 { 1.0 / uy } else { 1e30 };
    let inv_dz = if uz.abs() > 1e-12 { 1.0 / uz } else { 1e30 };

    let verts = &bvh.verts;
    let tri_source = &bvh.tri_source;
    let node_bounds = &bvh.node_bounds;
    let node_meta = &bvh.node_meta;

    let mut best_t = max_dist;
    let mut found = false;

    let mut inline_stack = [0i32; STACK_INLINE];
    let mut spill: Vec<i32> = Vec::new();
    let mut sp = 0usize;
    inline_stack[0] = bvh.root;
    sp += 1;

    while sp > 0 {
        let idx = if let Some(top) = spill.pop() {
            sp -= 1;
            top
        } else {
            sp -= 1;
            inline_stack[sp]
        };
        if !ray_hits_box_flat(
            node_bounds,
            idx as usize * 6,
            ox,
            oy,
            oz,
            inv_dx,
            inv_dy,
            inv_dz,
            best_t,
        ) {
            continue;
        }
        let m_off = idx as usize * 4;
        let left = node_meta[m_off];
        if left == -1 {
            let start = node_meta[m_off + 2] as usize;
            let end = start + node_meta[m_off + 3] as usize;
            for i in start..end {
                if let Some(mask) = skip_mask
                    && mask[tri_source[i] as usize] == 1
                {
                    continue;
                }
                let t = ray_tri_hit_t_flat(ox, oy, oz, ux, uy, uz, verts, i * 9);
                if t > min_t && t <= best_t {
                    best_t = t;
                    found = true;
                }
            }
        } else {
            let right = node_meta[m_off + 1];
            for child in [left, right] {
                if spill.is_empty() && sp < STACK_INLINE {
                    inline_stack[sp] = child;
                } else {
                    spill.push(child);
                }
                sp += 1;
            }
        }
    }

    if found { best_t } else { f64::INFINITY }
}
