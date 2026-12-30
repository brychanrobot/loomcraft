use std::sync::OnceLock;

use rayon::prelude::*;

use crate::bvh::{Bvh, closest_point_dist_sq_to_tri, segment_hits_bvh, signed_distance_to_bvh};
use crate::math3d::{Vec3, clamp, dist, dot, js_round, lerp, normalize_default};
use crate::spec::{ExcludeBox, ExcludeSphere};

#[derive(Debug, Clone)]
pub struct AutoRouteQuery {
    pub start_pos: Vec3,
    pub end_pos: Vec3,
    pub start_dir: Vec3,
    pub end_dir: Vec3,
    pub strand_od: f64,
    pub endpoint_clear_radius: Option<f64>,
    pub exclude_boxes: Vec<ExcludeBox>,
    pub exclude_spheres: Vec<ExcludeSphere>,
    pub x_clamp: Option<[f64; 2]>,
    pub via: Vec<Vec3>,
    pub waypoints: Vec<Vec3>,
    pub guide_points: Vec<Vec3>,
}

pub struct VoxelDistanceField {
    pub min_x: f64,
    pub min_y: f64,
    pub min_z: f64,
    pub voxel_mm: f64,
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub dist_mm: Vec<f32>,
    pub wire_penalty: Vec<f32>,
    g_score: Vec<f32>,
    parent: Vec<i32>,
    seen_gen: Vec<i32>,
    closed_gen: Vec<i32>,
    heap_idx: Vec<i32>,
    heap_f: Vec<f32>,
    epoch: i32,
}

const INF: f32 = 1e20;
const INF_F64: f64 = 1e20;
const MAX_VOXELS: usize = 1_200_000;

struct Neighbors {
    dx: [i32; 26],
    dy: [i32; 26],
    dz: [i32; 26],
    dist: [f32; 26],
    diag: [u8; 26],
}

fn neighbors() -> &'static Neighbors {
    static NBRS: OnceLock<Neighbors> = OnceLock::new();
    NBRS.get_or_init(|| {
        let mut dx_a = [0i32; 26];
        let mut dy_a = [0i32; 26];
        let mut dz_a = [0i32; 26];
        let mut dist_a = [0.0f32; 26];
        let mut diag_a = [0u8; 26];
        let mut k = 0;
        for dz in -1i32..=1 {
            for dy in -1i32..=1 {
                for dx in -1i32..=1 {
                    if dx == 0 && dy == 0 && dz == 0 {
                        continue;
                    }
                    dx_a[k] = dx;
                    dy_a[k] = dy;
                    dz_a[k] = dz;
                    dist_a[k] = ((dx * dx + dy * dy + dz * dz) as f32).sqrt();
                    diag_a[k] = u8::from(dx.abs() + dy.abs() + dz.abs() > 1);
                    k += 1;
                }
            }
        }
        Neighbors {
            dx: dx_a,
            dy: dy_a,
            dz: dz_a,
            dist: dist_a,
            diag: diag_a,
        }
    })
}

/// Exact Felzenszwalb-Huttenlocher 1D squared Euclidean distance transform.
/// Uses k = -1 initialization so all-empty lines stay INF without overflow.
fn edt1d(f: &[f32], d: &mut [f32], v: &mut [i32], z: &mut [f64], n: usize) {
    let mut k: isize = -1;
    for q in 0..n {
        let fq = f[q];
        if fq >= INF {
            continue;
        }
        if k < 0 {
            k = 0;
            v[0] = q as i32;
            z[0] = -INF_F64;
            z[1] = INF_F64;
            continue;
        }
        let fq64 = fq as f64;
        let q64 = q as f64;
        let mut s = 0.0f64;
        while k >= 0 {
            let r = v[k as usize] as f64;
            let fr = f[v[k as usize] as usize] as f64;
            s = ((fq64 + q64 * q64) - (fr + r * r)) / (2.0 * (q64 - r));
            if s <= z[k as usize] {
                k -= 1;
            } else {
                break;
            }
        }
        k += 1;
        v[k as usize] = q as i32;
        z[k as usize] = s;
        z[k as usize + 1] = INF_F64;
    }
    if k < 0 {
        d[..n].fill(INF);
        return;
    }
    let mut cursor = 0usize;
    for (q, dq) in d[..n].iter_mut().enumerate() {
        let q64 = q as f64;
        while z[cursor + 1] < q64 {
            cursor += 1;
        }
        let dx = q64 - v[cursor] as f64;
        *dq = (dx * dx + f[v[cursor] as usize] as f64) as f32;
    }
}

/// Builds a triangle-rasterized 3D exact Euclidean distance field enclosing all
/// route endpoints, via gates, waypoints, and guides in a kinematic group.
pub fn build_group_distance_field(
    bvh: &Bvh,
    routes: &[AutoRouteQuery],
    requested_voxel_mm: f64,
) -> VoxelDistanceField {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut min_z = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut max_z = f64::NEG_INFINITY;
    let mut expand = |p: Vec3| {
        min_x = min_x.min(p[0]);
        min_y = min_y.min(p[1]);
        min_z = min_z.min(p[2]);
        max_x = max_x.max(p[0]);
        max_y = max_y.max(p[1]);
        max_z = max_z.max(p[2]);
    };
    for r in routes {
        expand(r.start_pos);
        expand(r.end_pos);
        for &p in &r.via {
            expand(p);
        }
        for &p in &r.waypoints {
            expand(p);
        }
        for &p in &r.guide_points {
            expand(p);
        }
    }
    let pad = 22.0;
    min_x -= pad;
    min_y -= pad;
    min_z -= pad;
    max_x += pad;
    max_y += pad;
    max_z += pad;

    let mut voxel_mm = requested_voxel_mm;
    let mut nx = (((max_x - min_x) / voxel_mm).ceil() as usize + 1).max(2);
    let mut ny = (((max_y - min_y) / voxel_mm).ceil() as usize + 1).max(2);
    let mut nz = (((max_z - min_z) / voxel_mm).ceil() as usize + 1).max(2);
    while nx.saturating_mul(ny).saturating_mul(nz) > MAX_VOXELS {
        voxel_mm += 0.25;
        nx = (((max_x - min_x) / voxel_mm).ceil() as usize + 1).max(2);
        ny = (((max_y - min_y) / voxel_mm).ceil() as usize + 1).max(2);
        nz = (((max_z - min_z) / voxel_mm).ceil() as usize + 1).max(2);
    }

    let total = nx * ny * nz;
    let mut occ = vec![0u8; total];
    let inv_v = 1.0 / voxel_mm;
    let half_diag = voxel_mm * 0.87;
    let half_diag_sq = half_diag * half_diag;
    let stride_y = nx;
    let stride_z = nx * ny;

    let verts = &bvh.verts;
    let normals = &bvh.normals;
    for i in 0..bvh.tri_count {
        let v_off = i * 9;
        let (ax, ay, az) = (verts[v_off], verts[v_off + 1], verts[v_off + 2]);
        let (bx, by, bz) = (verts[v_off + 3], verts[v_off + 4], verts[v_off + 5]);
        let (cx, cy, cz) = (verts[v_off + 6], verts[v_off + 7], verts[v_off + 8]);
        let t_min_x = ax.min(bx).min(cx);
        let t_max_x = ax.max(bx).max(cx);
        if t_max_x < min_x - half_diag || t_min_x > max_x + half_diag {
            continue;
        }
        let t_min_y = ay.min(by).min(cy);
        let t_max_y = ay.max(by).max(cy);
        if t_max_y < min_y - half_diag || t_min_y > max_y + half_diag {
            continue;
        }
        let t_min_z = az.min(bz).min(cz);
        let t_max_z = az.max(bz).max(cz);
        if t_max_z < min_z - half_diag || t_min_z > max_z + half_diag {
            continue;
        }

        let ix0 = (((t_min_x - half_diag - min_x) * inv_v).floor() as isize).max(0) as usize;
        let ix1 =
            (((t_max_x + half_diag - min_x) * inv_v).ceil() as isize).min(nx as isize - 1) as usize;
        let iy0 = (((t_min_y - half_diag - min_y) * inv_v).floor() as isize).max(0) as usize;
        let iy1 =
            (((t_max_y + half_diag - min_y) * inv_v).ceil() as isize).min(ny as isize - 1) as usize;
        let iz0 = (((t_min_z - half_diag - min_z) * inv_v).floor() as isize).max(0) as usize;
        let iz1 =
            (((t_max_z + half_diag - min_z) * inv_v).ceil() as isize).min(nz as isize - 1) as usize;

        let n_off = i * 3;
        let (tnx, tny, tnz) = (normals[n_off], normals[n_off + 1], normals[n_off + 2]);

        for iz in iz0..=iz1 {
            let pz = min_z + iz as f64 * voxel_mm;
            let z_off = iz * stride_z;
            let dz_a = (pz - az) * tnz;
            for iy in iy0..=iy1 {
                let py = min_y + iy as f64 * voxel_mm;
                let y_off = z_off + iy * stride_y;
                let dyz_a = dz_a + (py - ay) * tny;
                for ix in ix0..=ix1 {
                    let idx = y_off + ix;
                    if occ[idx] != 0 {
                        continue;
                    }
                    let px = min_x + ix as f64 * voxel_mm;
                    let plane_d = (dyz_a + (px - ax) * tnx).abs();
                    if plane_d > half_diag {
                        continue;
                    }
                    if closest_point_dist_sq_to_tri(px, py, pz, verts, v_off) <= half_diag_sq {
                        occ[idx] = 1;
                    }
                }
            }
        }
    }

    let mut dist_arr: Vec<f32> = occ
        .iter()
        .map(|&v| if v != 0 { 0.0 } else { INF })
        .collect();
    let max_dim = nx.max(ny).max(nz);

    // Pass 1 (X) and Pass 2 (Y) run in parallel across independent Z slices.
    dist_arr.par_chunks_mut(stride_z).for_each(|slice| {
        let mut f_line = vec![0.0f32; max_dim];
        let mut d_line = vec![0.0f32; max_dim];
        let mut v_line = vec![0i32; max_dim];
        let mut z_line = vec![0.0f64; max_dim + 1];

        for iy in 0..ny {
            let row_off = iy * stride_y;
            f_line[..nx].copy_from_slice(&slice[row_off..row_off + nx]);
            edt1d(&f_line, &mut d_line, &mut v_line, &mut z_line, nx);
            slice[row_off..row_off + nx].copy_from_slice(&d_line[..nx]);
        }

        for ix in 0..nx {
            for iy in 0..ny {
                f_line[iy] = slice[iy * stride_y + ix];
            }
            edt1d(&f_line, &mut d_line, &mut v_line, &mut z_line, ny);
            for iy in 0..ny {
                slice[iy * stride_y + ix] = d_line[iy];
            }
        }
    });

    // Pass 3 (Z) computed in parallel across Y planes, then scattered back deterministically.
    let dist_ref = &dist_arr;
    let z_planes: Vec<Vec<f32>> = (0..ny)
        .into_par_iter()
        .map(|iy| {
            let y_off = iy * stride_y;
            let mut f_line = vec![0.0f32; nz];
            let mut d_line = vec![0.0f32; nz];
            let mut v_line = vec![0i32; nz];
            let mut z_line = vec![0.0f64; nz + 1];
            let mut out = vec![0.0f32; nx * nz];
            for ix in 0..nx {
                for iz in 0..nz {
                    f_line[iz] = dist_ref[iz * stride_z + y_off + ix];
                }
                edt1d(&f_line, &mut d_line, &mut v_line, &mut z_line, nz);
                let col_off = ix * nz;
                for iz in 0..nz {
                    let v = d_line[iz];
                    out[col_off + iz] = if v >= INF {
                        100.0
                    } else {
                        v.sqrt() * voxel_mm as f32
                    };
                }
            }
            out
        })
        .collect();

    for (iy, plane) in z_planes.iter().enumerate() {
        let y_off = iy * stride_y;
        for ix in 0..nx {
            let col_off = ix * nz;
            for iz in 0..nz {
                dist_arr[iz * stride_z + y_off + ix] = plane[col_off + iz];
            }
        }
    }

    let heap_cap = total.clamp(1024, 262_144);
    VoxelDistanceField {
        min_x,
        min_y,
        min_z,
        voxel_mm,
        nx,
        ny,
        nz,
        dist_mm: dist_arr,
        wire_penalty: vec![0.0f32; total],
        g_score: vec![0.0f32; total],
        parent: vec![-1i32; total],
        seen_gen: vec![0i32; total],
        closed_gen: vec![0i32; total],
        heap_idx: vec![0i32; heap_cap],
        heap_f: vec![0.0f32; heap_cap],
        epoch: 0,
    }
}

fn sample_wire_penalty(field: &VoxelDistanceField, p: Vec3) -> f32 {
    let ix = js_round((p[0] - field.min_x) / field.voxel_mm) as isize;
    let iy = js_round((p[1] - field.min_y) / field.voxel_mm) as isize;
    let iz = js_round((p[2] - field.min_z) / field.voxel_mm) as isize;
    if ix < 0
        || ix >= field.nx as isize
        || iy < 0
        || iy >= field.ny as isize
        || iz < 0
        || iz >= field.nz as isize
    {
        return 0.0;
    }
    field.wire_penalty[(iz as usize * field.ny + iy as usize) * field.nx + ix as usize]
}

/// Stamps a routed cable's swept radius into `field.wire_penalty` so subsequent
/// auto-routed wires naturally arch over or around already-reserved corridors.
pub fn stamp_route_penalty(field: &mut VoxelDistanceField, nodes: &[Vec3], clear_radius_mm: f64) {
    let (min_x, min_y, min_z, voxel_mm) = (field.min_x, field.min_y, field.min_z, field.voxel_mm);
    let (nx, ny, nz) = (field.nx, field.ny, field.nz);
    let inv_v = 1.0 / voxel_mm;
    let hard_r = clear_radius_mm + 0.8;
    let outer_r = clear_radius_mm + 3.0;
    let outer_r_sq = outer_r * outer_r;
    let hard_r_sq = hard_r * hard_r;
    let rad_vox = (outer_r * inv_v).ceil() as isize;
    let stride_y = nx;
    let stride_z = nx * ny;
    let step_mm = voxel_mm * 0.75;

    for i in 0..nodes.len().saturating_sub(1) {
        let p0 = nodes[i];
        let p1 = nodes[i + 1];
        let seg_l = dist(p0, p1);
        let steps = (seg_l / step_mm).ceil().max(1.0) as usize;
        for s in 0..=steps {
            if i > 0 && s == 0 {
                continue;
            }
            let q = lerp(p0, p1, s as f64 / steps as f64);
            let cx = js_round((q[0] - min_x) * inv_v) as isize;
            let cy = js_round((q[1] - min_y) * inv_v) as isize;
            let cz = js_round((q[2] - min_z) * inv_v) as isize;
            let ix0 = (cx - rad_vox).max(0) as usize;
            let ix1 = (cx + rad_vox).min(nx as isize - 1) as usize;
            let iy0 = (cy - rad_vox).max(0) as usize;
            let iy1 = (cy + rad_vox).min(ny as isize - 1) as usize;
            let iz0 = (cz - rad_vox).max(0) as usize;
            let iz1 = (cz + rad_vox).min(nz as isize - 1) as usize;

            for iz in iz0..=iz1 {
                let dz = min_z + iz as f64 * voxel_mm - q[2];
                let dz2 = dz * dz;
                let z_off = iz * stride_z;
                for iy in iy0..=iy1 {
                    let dy = min_y + iy as f64 * voxel_mm - q[1];
                    let dyz2 = dz2 + dy * dy;
                    if dyz2 > outer_r_sq {
                        continue;
                    }
                    let y_off = z_off + iy * stride_y;
                    for ix in ix0..=ix1 {
                        let dx = min_x + ix as f64 * voxel_mm - q[0];
                        let d_sq = dyz2 + dx * dx;
                        if d_sq > outer_r_sq {
                            continue;
                        }
                        let pen: f32 = if d_sq <= hard_r_sq {
                            18.0
                        } else {
                            let d = d_sq.sqrt();
                            let t = (outer_r - d) / (outer_r - hard_r);
                            (18.0 * t * t) as f32
                        };
                        let idx = y_off + ix;
                        if pen > field.wire_penalty[idx] {
                            field.wire_penalty[idx] = pen;
                        }
                    }
                }
            }
        }
    }
}

fn is_point_excluded(pt: Vec3, spec: &AutoRouteQuery) -> bool {
    let excl_r = spec.endpoint_clear_radius.unwrap_or(3.5).max(5.0);
    if dist(pt, spec.start_pos) <= excl_r || dist(pt, spec.end_pos) <= excl_r {
        return true;
    }
    for &v in &spec.via {
        if dist(pt, v) <= 3.5 {
            return true;
        }
    }
    for s in &spec.exclude_spheres {
        if dist(pt, s.center) <= s.radius {
            return true;
        }
    }
    for b in &spec.exclude_boxes {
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

#[allow(clippy::too_many_arguments)]
fn run_a_star_leg(
    field: &mut VoxelDistanceField,
    bvh: &Bvh,
    spec: &AutoRouteQuery,
    leg_start: Vec3,
    leg_end: Vec3,
    start_bias_dir: Option<Vec3>,
    end_bias_dir: Option<Vec3>,
    hard_min_mm: f64,
    pref_clear_mm: f64,
    skip_mask: Option<&[u8]>,
) -> Option<Vec<Vec3>> {
    let nbr = neighbors();
    let (min_x, min_y, min_z, voxel_mm) = (field.min_x, field.min_y, field.min_z, field.voxel_mm);
    let (nx, ny, nz) = (field.nx, field.ny, field.nz);
    let inv_v = 1.0 / voxel_mm;
    let stride_y = nx;
    let stride_z = nx * ny;
    let clamp_to_grid = |p: Vec3| -> (usize, usize, usize) {
        (
            clamp(js_round((p[0] - min_x) * inv_v), 0.0, (nx - 1) as f64) as usize,
            clamp(js_round((p[1] - min_y) * inv_v), 0.0, (ny - 1) as f64) as usize,
            clamp(js_round((p[2] - min_z) * inv_v), 0.0, (nz - 1) as f64) as usize,
        )
    };

    let (sx, sy, sz) = clamp_to_grid(leg_start);
    let (gx, gy, gz) = clamp_to_grid(leg_end);
    let start_idx = (sz * ny + sy) * nx + sx;
    let goal_idx = (gz * ny + gy) * nx + gx;
    if start_idx == goal_idx {
        return Some(vec![leg_start, leg_end]);
    }

    field.epoch += 1;
    let epoch = field.epoch;
    let mut heap_size = 0usize;

    let heap_push = |field: &mut VoxelDistanceField, heap_size: &mut usize, node: i32, f: f32| {
        if *heap_size >= field.heap_idx.len() {
            let next_cap = field.heap_idx.len() * 2;
            field.heap_idx.resize(next_cap, 0);
            field.heap_f.resize(next_cap, 0.0);
        }
        let mut pos = *heap_size;
        *heap_size += 1;
        while pos > 0 {
            let p_pos = (pos - 1) >> 1;
            if field.heap_f[p_pos] <= f {
                break;
            }
            field.heap_idx[pos] = field.heap_idx[p_pos];
            field.heap_f[pos] = field.heap_f[p_pos];
            pos = p_pos;
        }
        field.heap_idx[pos] = node;
        field.heap_f[pos] = f;
    };

    let heap_pop = |field: &mut VoxelDistanceField, heap_size: &mut usize| -> i32 {
        let top = field.heap_idx[0];
        *heap_size -= 1;
        let last_node = field.heap_idx[*heap_size];
        let last_f = field.heap_f[*heap_size];
        if *heap_size > 0 {
            let mut pos = 0usize;
            let half = *heap_size >> 1;
            while pos < half {
                let mut child = (pos << 1) + 1;
                let right = child + 1;
                if right < *heap_size && field.heap_f[right] < field.heap_f[child] {
                    child = right;
                }
                if last_f <= field.heap_f[child] {
                    break;
                }
                field.heap_idx[pos] = field.heap_idx[child];
                field.heap_f[pos] = field.heap_f[child];
                pos = child;
            }
            field.heap_idx[pos] = last_node;
            field.heap_f[pos] = last_f;
        }
        top
    };

    field.seen_gen[start_idx] = epoch;
    field.g_score[start_idx] = 0.0;
    field.parent[start_idx] = -1;
    let h0 = ((gx as f64 - sx as f64).powi(2)
        + (gy as f64 - sy as f64).powi(2)
        + (gz as f64 - sz as f64).powi(2))
    .sqrt()
        * voxel_mm;
    heap_push(field, &mut heap_size, start_idx as i32, h0 as f32);

    let diag_check_thresh = voxel_mm * 2.4;
    let x_min = spec.x_clamp.map_or(f64::NEG_INFINITY, |c| c[0]);
    let x_max = spec.x_clamp.map_or(f64::INFINITY, |c| c[1]);
    let max_expanded = field.dist_mm.len().min(200_000);
    let mut expanded = 0usize;

    while heap_size > 0 && expanded < max_expanded {
        let cur = heap_pop(field, &mut heap_size) as usize;
        if field.closed_gen[cur] == epoch {
            continue;
        }
        field.closed_gen[cur] = epoch;
        expanded += 1;

        if cur == goal_idx {
            let mut out = Vec::new();
            let mut trace = cur as i32;
            while trace != -1 {
                let t = trace as usize;
                let iz = t / stride_z;
                let rem = t - iz * stride_z;
                let iy = rem / stride_y;
                let ix = rem - iy * stride_y;
                out.push([
                    min_x + ix as f64 * voxel_mm,
                    min_y + iy as f64 * voxel_mm,
                    min_z + iz as f64 * voxel_mm,
                ]);
                trace = field.parent[t];
            }
            out.reverse();
            out[0] = leg_start;
            let last = out.len() - 1;
            out[last] = leg_end;
            return Some(out);
        }

        let cz = cur / stride_z;
        let rem = cur - cz * stride_z;
        let cy = rem / stride_y;
        let cx = rem - cy * stride_y;
        let p_cur = [
            min_x + cx as f64 * voxel_mm,
            min_y + cy as f64 * voxel_mm,
            min_z + cz as f64 * voxel_mm,
        ];
        let cur_dist = field.dist_mm[cur] as f64;
        let cur_g = field.g_score[cur] as f64;

        for m in 0..26 {
            let nx_i = cx as i32 + nbr.dx[m];
            let ny_i = cy as i32 + nbr.dy[m];
            let nz_i = cz as i32 + nbr.dz[m];
            if nx_i < 0
                || nx_i >= nx as i32
                || ny_i < 0
                || ny_i >= ny as i32
                || nz_i < 0
                || nz_i >= nz as i32
            {
                continue;
            }
            let (nx_u, ny_u, nz_u) = (nx_i as usize, ny_i as usize, nz_i as usize);
            let n_idx = (nz_u * ny + ny_u) * nx + nx_u;
            if field.closed_gen[n_idx] == epoch {
                continue;
            }

            let p_next = [
                min_x + nx_u as f64 * voxel_mm,
                min_y + ny_u as f64 * voxel_mm,
                min_z + nz_u as f64 * voxel_mm,
            ];
            if p_next[0] < x_min || p_next[0] > x_max {
                continue;
            }

            let near_end = n_idx == goal_idx
                || is_point_excluded(p_next, spec)
                || is_point_excluded(p_cur, spec);
            let d = field.dist_mm[n_idx] as f64;
            if !near_end && d < hard_min_mm {
                continue;
            }
            if !near_end
                && nbr.diag[m] == 1
                && cur_dist < diag_check_thresh
                && segment_hits_bvh(bvh, p_cur, p_next, skip_mask).is_some()
            {
                continue;
            }

            let step_dist = nbr.dist[m] as f64 * voxel_mm;
            let mut wall_pen = 0.0;
            if !near_end && d < pref_clear_mm {
                let u = (pref_clear_mm - d) / pref_clear_mm;
                wall_pen = 6.0 * u * u;
            }
            let near_own_stub = (start_bias_dir.is_some() && dist(p_next, leg_start) <= 3.0)
                || (end_bias_dir.is_some() && dist(p_next, leg_end) <= 3.0)
                || dist(p_next, spec.start_pos) <= 4.0
                || dist(p_next, spec.end_pos) <= 4.0;
            let wire_pen = if near_own_stub {
                0.0
            } else {
                field.wire_penalty[n_idx] as f64
            };

            let mut dir_pen = 0.0;
            if let Some(sb) = start_bias_dir
                && dist(p_cur, leg_start) <= 6.0
            {
                let sd = dot(
                    normalize_default([nbr.dx[m] as f64, nbr.dy[m] as f64, nbr.dz[m] as f64]),
                    sb,
                );
                if sd < 0.0 {
                    dir_pen += -sd * 2.5;
                }
            }
            if let Some(eb) = end_bias_dir
                && dist(p_next, leg_end) <= 6.0
            {
                let ed = dot(
                    normalize_default([-nbr.dx[m] as f64, -nbr.dy[m] as f64, -nbr.dz[m] as f64]),
                    eb,
                );
                if ed < 0.0 {
                    dir_pen += -ed * 2.5;
                }
            }

            let next_g = (cur_g + step_dist * (1.0 + wall_pen + wire_pen + dir_pen)) as f32;
            if field.seen_gen[n_idx] != epoch || next_g < field.g_score[n_idx] {
                field.seen_gen[n_idx] = epoch;
                field.g_score[n_idx] = next_g;
                field.parent[n_idx] = cur as i32;
                let h = (((gx as f64 - nx_u as f64).powi(2)
                    + (gy as f64 - ny_u as f64).powi(2)
                    + (gz as f64 - nz_u as f64).powi(2))
                .sqrt()
                    * voxel_mm) as f32;
                heap_push(field, &mut heap_size, n_idx as i32, next_g + h);
            }
        }
    }
    None
}

fn can_shortcut(
    field: &VoxelDistanceField,
    bvh: &Bvh,
    spec: &AutoRouteQuery,
    p_a: Vec3,
    p_b: Vec3,
    min_clear_mm: f64,
    skip_mask: Option<&[u8]>,
) -> bool {
    let seg_l = dist(p_a, p_b);
    if seg_l < 1e-3 {
        return true;
    }
    if !is_point_excluded(lerp(p_a, p_b, 0.5), spec)
        && segment_hits_bvh(bvh, p_a, p_b, skip_mask).is_some()
    {
        return false;
    }
    let steps = (seg_l / 1.5).ceil().max(2.0) as usize;
    for k in 1..steps {
        let q = lerp(p_a, p_b, k as f64 / steps as f64);
        if is_point_excluded(q, spec) {
            continue;
        }
        if sample_wire_penalty(field, q) > 4.0 {
            return false;
        }
        if let Some(hit) = signed_distance_to_bvh(bvh, q, min_clear_mm + 2.0, skip_mask)
            && hit.signed_dist < min_clear_mm
        {
            return false;
        }
    }
    true
}

/// Finds collision-free seed waypoints from `start_lead_pt` to `end_lead_pt` through optional
/// `spec.via` gates using clearance-weighted 26-neighbor 3D voxel A* and line-of-sight pulling.
pub fn find_auto_route_waypoints(
    field: &mut VoxelDistanceField,
    bvh: &Bvh,
    spec: &AutoRouteQuery,
    start_lead_pt: Vec3,
    end_lead_pt: Vec3,
    effective_radius_mm: f64,
    skip_mask: Option<&[u8]>,
) -> Vec<Vec3> {
    let mut chain = Vec::with_capacity(spec.via.len() + 2);
    chain.push(start_lead_pt);
    chain.extend_from_slice(&spec.via);
    chain.push(end_lead_pt);

    let mut full_path: Vec<Vec3> = Vec::new();
    let pref_clear_mm = effective_radius_mm + 3.5;
    let hard_fallbacks = [
        (effective_radius_mm + 0.25).max(1.0),
        (spec.strand_od * 0.5 + 0.1).max(0.75),
        0.4,
    ];

    for leg in 0..chain.len() - 1 {
        let s_bias = if leg == 0 { Some(spec.start_dir) } else { None };
        let e_bias = if leg == chain.len() - 2 {
            Some(spec.end_dir)
        } else {
            None
        };
        let mut leg_path = None;
        for &hard_min_mm in &hard_fallbacks {
            leg_path = run_a_star_leg(
                field,
                bvh,
                spec,
                chain[leg],
                chain[leg + 1],
                s_bias,
                e_bias,
                hard_min_mm,
                pref_clear_mm,
                skip_mask,
            );
            if leg_path.is_some() {
                break;
            }
        }
        let resolved = leg_path.unwrap_or_else(|| vec![chain[leg], chain[leg + 1]]);
        if leg == 0 {
            full_path.extend_from_slice(&resolved);
        } else {
            full_path.extend_from_slice(&resolved[1..]);
        }
    }

    let mut pulled = vec![full_path[0]];
    let shortcut_clear = effective_radius_mm + 0.35;
    let mut anchor = 0usize;
    while anchor + 1 < full_path.len() {
        let mut best = anchor + 1;
        let max_look = (full_path.len() - 1).min(anchor + 28);
        for j in (anchor + 2..=max_look).rev() {
            if can_shortcut(
                field,
                bvh,
                spec,
                full_path[anchor],
                full_path[j],
                shortcut_clear,
                skip_mask,
            ) {
                best = j;
                break;
            }
        }
        pulled.push(full_path[best]);
        anchor = best;
    }

    let mut dense = Vec::new();
    for i in 0..pulled.len() - 1 {
        let a = pulled[i];
        let b = pulled[i + 1];
        let seg_l = dist(a, b);
        let segs = (seg_l / 18.0).ceil().max(1.0) as usize;
        for k in 0..segs {
            if i == 0 && k == 0 {
                continue;
            }
            dense.push(lerp(a, b, k as f64 / segs as f64));
        }
    }
    dense
}
