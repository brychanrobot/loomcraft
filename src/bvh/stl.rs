use anyhow::{Result, bail};

use super::MeshCollector;
use crate::math3d::Mat4;

#[inline]
fn mat_det3(m: &Mat4) -> f64 {
    m[0] * (m[5] * m[10] - m[6] * m[9]) - m[1] * (m[4] * m[10] - m[6] * m[8])
        + m[2] * (m[4] * m[9] - m[5] * m[8])
}

#[inline]
fn is_binary_stl(buf: &[u8]) -> bool {
    if buf.len() < 84 {
        return false;
    }
    let tri_count = u32::from_le_bytes([buf[80], buf[81], buf[82], buf[83]]) as usize;
    84usize.checked_add(tri_count.saturating_mul(50)) == Some(buf.len())
}
fn intern_source(c: &mut MeshCollector, source: &str) -> Result<u16> {
    if let Some(&existing) = c.source_index.get(source) {
        return Ok(existing as u16);
    }
    let id = c.sources.len();
    if id > 0xffff {
        bail!("BVH source table exceeded Uint16 capacity (65536, max ID 65535): {source}");
    }
    c.sources.push(source.to_string());
    c.source_index.insert(source.to_string(), id);
    Ok(id as u16)
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn push_triangle(
    c: &mut MeshCollector,
    ax: f64,
    ay: f64,
    az: f64,
    bx: f64,
    by: f64,
    bz: f64,
    cx: f64,
    cy: f64,
    cz: f64,
    src_id: u16,
) -> bool {
    let (abx, aby, abz) = (bx - ax, by - ay, bz - az);
    let (acx, acy, acz) = (cx - ax, cy - ay, cz - az);
    let crx = aby * acz - abz * acy;
    let cry = abz * acx - abx * acz;
    let crz = abx * acy - aby * acx;
    let n_sq = crx * crx + cry * cry + crz * crz;
    if n_sq < 1e-14 || !n_sq.is_finite() {
        return false;
    }
    let inv_len = 1.0 / n_sq.sqrt();
    c.verts
        .extend_from_slice(&[ax, ay, az, bx, by, bz, cx, cy, cz]);
    c.normals
        .extend_from_slice(&[crx * inv_len, cry * inv_len, crz * inv_len]);
    c.tri_source.push(src_id);
    c.count += 1;
    true
}

#[inline]
fn read_f32_le(buf: &[u8], off: usize) -> f64 {
    f32::from_le_bytes([buf[off], buf[off + 1], buf[off + 2], buf[off + 3]]) as f64
}

/// Parses binary or ASCII STL directly into flat vectors in `collector`, transforming by row-major 4x4 `matrix`.
pub fn append_stl_with_matrix(
    collector: &mut MeshCollector,
    buf: &[u8],
    matrix: &Mat4,
    source: &str,
) -> Result<usize> {
    let src_id = intern_source(collector, source)?;
    let flip_winding = mat_det3(matrix) < 0.0;
    let (m0, m1, m2, m3) = (matrix[0], matrix[1], matrix[2], matrix[3]);
    let (m4, m5, m6, m7) = (matrix[4], matrix[5], matrix[6], matrix[7]);
    let (m8, m9, m10, m11) = (matrix[8], matrix[9], matrix[10], matrix[11]);
    let start_count = collector.count;

    if is_binary_stl(buf) {
        let tri_count = u32::from_le_bytes([buf[80], buf[81], buf[82], buf[83]]) as usize;
        collector.verts.reserve(tri_count * 9);
        collector.normals.reserve(tri_count * 3);
        collector.tri_source.reserve(tri_count);
        for i in 0..tri_count {
            let o = 84 + i * 50 + 12;
            let (x0, y0, z0) = (
                read_f32_le(buf, o),
                read_f32_le(buf, o + 4),
                read_f32_le(buf, o + 8),
            );
            let (x1, y1, z1) = (
                read_f32_le(buf, o + 12),
                read_f32_le(buf, o + 16),
                read_f32_le(buf, o + 20),
            );
            let (x2, y2, z2) = (
                read_f32_le(buf, o + 24),
                read_f32_le(buf, o + 28),
                read_f32_le(buf, o + 32),
            );

            let ax = m0 * x0 + m1 * y0 + m2 * z0 + m3;
            let ay = m4 * x0 + m5 * y0 + m6 * z0 + m7;
            let az = m8 * x0 + m9 * y0 + m10 * z0 + m11;
            let bx = m0 * x1 + m1 * y1 + m2 * z1 + m3;
            let by = m4 * x1 + m5 * y1 + m6 * z1 + m7;
            let bz = m8 * x1 + m9 * y1 + m10 * z1 + m11;
            let cx = m0 * x2 + m1 * y2 + m2 * z2 + m3;
            let cy = m4 * x2 + m5 * y2 + m6 * z2 + m7;
            let cz = m8 * x2 + m9 * y2 + m10 * z2 + m11;

            if flip_winding {
                push_triangle(collector, ax, ay, az, cx, cy, cz, bx, by, bz, src_id);
            } else {
                push_triangle(collector, ax, ay, az, bx, by, bz, cx, cy, cz, src_id);
            }
        }
    } else {
        let text = std::str::from_utf8(buf).unwrap_or("");
        let mut k = 0u8;
        let (mut ax, mut ay, mut az) = (0.0, 0.0, 0.0);
        let (mut bx, mut by, mut bz) = (0.0, 0.0, 0.0);
        let mut iter = text.split_ascii_whitespace();
        while let Some(tok) = iter.next() {
            if tok != "vertex" {
                continue;
            }
            let (Some(sx), Some(sy), Some(sz)) = (iter.next(), iter.next(), iter.next()) else {
                break;
            };
            let (Ok(x), Ok(y), Ok(z)) = (sx.parse::<f64>(), sy.parse::<f64>(), sz.parse::<f64>())
            else {
                continue;
            };
            let tx = m0 * x + m1 * y + m2 * z + m3;
            let ty = m4 * x + m5 * y + m6 * z + m7;
            let tz = m8 * x + m9 * y + m10 * z + m11;
            if k == 0 {
                ax = tx;
                ay = ty;
                az = tz;
                k = 1;
            } else if k == 1 {
                bx = tx;
                by = ty;
                bz = tz;
                k = 2;
            } else {
                if flip_winding {
                    push_triangle(collector, ax, ay, az, tx, ty, tz, bx, by, bz, src_id);
                } else {
                    push_triangle(collector, ax, ay, az, bx, by, bz, tx, ty, tz, src_id);
                }
                k = 0;
            }
        }
    }
    Ok(collector.count - start_count)
}
