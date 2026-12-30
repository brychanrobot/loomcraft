use std::collections::BTreeMap;

use crate::math3d::Vec3;

mod query;
mod stl;

pub use query::{
    closest_point_dist_sq_to_tri, closest_point_on_bvh, ray_distance_to_bvh, segment_hits_bvh,
    signed_distance_to_bvh,
};
pub use stl::append_stl_with_matrix;

const LEAF_SIZE: usize = 8;

pub struct MeshCollector {
    pub count: usize,
    pub verts: Vec<f64>,   // 9 doubles per triangle: ax,ay,az, bx,by,bz, cx,cy,cz
    pub normals: Vec<f64>, // 3 doubles per triangle: nx,ny,nz (unit outward)
    pub tri_source: Vec<u16>,
    pub sources: Vec<String>,
    pub source_index: BTreeMap<String, usize>,
}

pub struct Bvh {
    pub tri_count: usize,
    pub verts: Vec<f64>,
    pub normals: Vec<f64>,
    pub tri_source: Vec<u16>,
    pub sources: Vec<String>,
    pub source_index: BTreeMap<String, usize>,
    pub node_bounds: Vec<f64>, // 6 * node_count: minX,minY,minZ,maxX,maxY,maxZ
    pub node_meta: Vec<i32>,   // 4 * node_count: left, right, start, count
    pub root: i32,
}

#[derive(Debug, Clone)]
pub struct ClosestHit {
    pub dist: f64,
    pub dist_sq: f64,
    pub closest: Vec3,
    pub tri_normal: Vec3,
    pub normal: Vec3,
    pub source: String,
}

#[derive(Debug, Clone)]
pub struct SignedHit {
    pub signed_dist: f64,
    pub dist: f64,
    pub closest: Vec3,
    pub normal: Vec3,
    pub inside: bool,
    pub source: String,
}

#[derive(Debug, Clone)]
pub struct SegmentHit {
    pub t: f64,
    pub point: Vec3,
    pub normal: Vec3,
    pub source: String,
}
pub fn create_mesh_collector(initial_capacity: usize) -> MeshCollector {
    let cap = initial_capacity.max(64);
    MeshCollector {
        count: 0,
        verts: Vec::with_capacity(cap * 9),
        normals: Vec::with_capacity(cap * 3),
        tri_source: Vec::with_capacity(cap),
        sources: Vec::new(),
        source_index: BTreeMap::new(),
    }
}

struct BuildCtx<'a> {
    t_min_x: &'a [f64],
    t_min_y: &'a [f64],
    t_min_z: &'a [f64],
    t_max_x: &'a [f64],
    t_max_y: &'a [f64],
    t_max_z: &'a [f64],
    t_cx: &'a [f64],
    t_cy: &'a [f64],
    t_cz: &'a [f64],
    order: &'a mut [i32],
    node_bounds: Vec<f64>,
    node_meta: Vec<i32>,
}

impl BuildCtx<'_> {
    fn build_range(&mut self, start: usize, count: usize) -> i32 {
        let mut min_x = f64::INFINITY;
        let mut min_y = f64::INFINITY;
        let mut min_z = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        let mut max_z = f64::NEG_INFINITY;
        let mut c_min_x = f64::INFINITY;
        let mut c_min_y = f64::INFINITY;
        let mut c_min_z = f64::INFINITY;
        let mut c_max_x = f64::NEG_INFINITY;
        let mut c_max_y = f64::NEG_INFINITY;
        let mut c_max_z = f64::NEG_INFINITY;
        let end = start + count;
        for i in start..end {
            let ti = self.order[i] as usize;
            if self.t_min_x[ti] < min_x {
                min_x = self.t_min_x[ti];
            }
            if self.t_min_y[ti] < min_y {
                min_y = self.t_min_y[ti];
            }
            if self.t_min_z[ti] < min_z {
                min_z = self.t_min_z[ti];
            }
            if self.t_max_x[ti] > max_x {
                max_x = self.t_max_x[ti];
            }
            if self.t_max_y[ti] > max_y {
                max_y = self.t_max_y[ti];
            }
            if self.t_max_z[ti] > max_z {
                max_z = self.t_max_z[ti];
            }
            if self.t_cx[ti] < c_min_x {
                c_min_x = self.t_cx[ti];
            }
            if self.t_cy[ti] < c_min_y {
                c_min_y = self.t_cy[ti];
            }
            if self.t_cz[ti] < c_min_z {
                c_min_z = self.t_cz[ti];
            }
            if self.t_cx[ti] > c_max_x {
                c_max_x = self.t_cx[ti];
            }
            if self.t_cy[ti] > c_max_y {
                c_max_y = self.t_cy[ti];
            }
            if self.t_cz[ti] > c_max_z {
                c_max_z = self.t_cz[ti];
            }
        }

        let node_idx = (self.node_meta.len() / 4) as i32;
        self.node_bounds
            .extend_from_slice(&[min_x, min_y, min_z, max_x, max_y, max_z]);
        self.node_meta.extend_from_slice(&[-1, -1, start as i32, 0]);

        if count <= LEAF_SIZE {
            let m_off = node_idx as usize * 4;
            self.node_meta[m_off + 3] = count as i32;
            return node_idx;
        }

        let ex = c_max_x - c_min_x;
        let ey = c_max_y - c_min_y;
        let ez = c_max_z - c_min_z;
        let (c_arr, split_val) = if ex >= ey && ex >= ez {
            (self.t_cx, (c_min_x + c_max_x) * 0.5)
        } else if ey >= ez {
            (self.t_cy, (c_min_y + c_max_y) * 0.5)
        } else {
            (self.t_cz, (c_min_z + c_max_z) * 0.5)
        };

        let mut i = start;
        let mut j = end - 1;
        while i <= j {
            if c_arr[self.order[i] as usize] < split_val {
                i += 1;
            } else {
                self.order.swap(i, j);
                if j == 0 {
                    break;
                }
                j -= 1;
            }
        }

        let mut left_count = i - start;
        if left_count == 0 || left_count == count {
            left_count = count >> 1;
        }
        let left = self.build_range(start, left_count);
        let right = self.build_range(start + left_count, count - left_count);
        let m_off = node_idx as usize * 4;
        self.node_meta[m_off] = left;
        self.node_meta[m_off + 1] = right;
        self.node_meta[m_off + 2] = start as i32;
        self.node_meta[m_off + 3] = 0;
        node_idx
    }
}

pub fn build_bvh_from_collector(collector: MeshCollector) -> Bvh {
    let n = collector.count;
    if n == 0 {
        return Bvh {
            tri_count: 0,
            verts: Vec::new(),
            normals: Vec::new(),
            tri_source: Vec::new(),
            sources: collector.sources,
            source_index: collector.source_index,
            node_bounds: Vec::new(),
            node_meta: Vec::new(),
            root: -1,
        };
    }

    let mut t_min_x = vec![0.0f64; n];
    let mut t_min_y = vec![0.0f64; n];
    let mut t_min_z = vec![0.0f64; n];
    let mut t_max_x = vec![0.0f64; n];
    let mut t_max_y = vec![0.0f64; n];
    let mut t_max_z = vec![0.0f64; n];
    let mut t_cx = vec![0.0f64; n];
    let mut t_cy = vec![0.0f64; n];
    let mut t_cz = vec![0.0f64; n];
    let mut order: Vec<i32> = (0..n as i32).collect();

    let src_verts = &collector.verts;
    for i in 0..n {
        let o = i * 9;
        let (ax, ay, az) = (src_verts[o], src_verts[o + 1], src_verts[o + 2]);
        let (bx, by, bz) = (src_verts[o + 3], src_verts[o + 4], src_verts[o + 5]);
        let (cx, cy, cz) = (src_verts[o + 6], src_verts[o + 7], src_verts[o + 8]);
        t_min_x[i] = ax.min(bx).min(cx);
        t_min_y[i] = ay.min(by).min(cy);
        t_min_z[i] = az.min(bz).min(cz);
        t_max_x[i] = ax.max(bx).max(cx);
        t_max_y[i] = ay.max(by).max(cy);
        t_max_z[i] = az.max(bz).max(cz);
        t_cx[i] = (ax + bx + cx) / 3.0;
        t_cy[i] = (ay + by + cy) / 3.0;
        t_cz[i] = (az + bz + cz) / 3.0;
    }

    let node_cap = (((n as f64) / LEAF_SIZE as f64) * 2.5).ceil().max(16.0) as usize;
    let mut ctx = BuildCtx {
        t_min_x: &t_min_x,
        t_min_y: &t_min_y,
        t_min_z: &t_min_z,
        t_max_x: &t_max_x,
        t_max_y: &t_max_y,
        t_max_z: &t_max_z,
        t_cx: &t_cx,
        t_cy: &t_cy,
        t_cz: &t_cz,
        order: &mut order,
        node_bounds: Vec::with_capacity(node_cap * 6),
        node_meta: Vec::with_capacity(node_cap * 4),
    };
    let root = ctx.build_range(0, n);
    let node_bounds = ctx.node_bounds;
    let node_meta = ctx.node_meta;

    let mut verts = vec![0.0f64; n * 9];
    let mut normals = vec![0.0f64; n * 3];
    let mut tri_source = vec![0u16; n];
    for (i, &ti_i32) in order.iter().enumerate() {
        let ti = ti_i32 as usize;
        let dv = i * 9;
        let sv = ti * 9;
        verts[dv..dv + 9].copy_from_slice(&collector.verts[sv..sv + 9]);
        let dn = i * 3;
        let sn = ti * 3;
        normals[dn..dn + 3].copy_from_slice(&collector.normals[sn..sn + 3]);
        tri_source[i] = collector.tri_source[ti];
    }

    Bvh {
        tri_count: n,
        verts,
        normals,
        tri_source,
        sources: collector.sources,
        source_index: collector.source_index,
        node_bounds,
        node_meta,
        root,
    }
}

/// Converts source tag names into a dense byte lookup mask for O(1) triangle filtering.
pub fn build_skip_mask(bvh: &Bvh, skip_sources: Option<&[String]>) -> Option<Vec<u8>> {
    let list = skip_sources?;
    if list.is_empty() {
        return None;
    }
    let mut mask: Option<Vec<u8>> = None;
    for name in list {
        if let Some(&idx) = bvh.source_index.get(name) {
            mask.get_or_insert_with(|| vec![0u8; bvh.sources.len()])[idx] = 1;
        }
    }
    mask
}
