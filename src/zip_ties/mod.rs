use crate::math3d::{Mat4, Vec3};
use crate::spec::{ZipTieSize, ZipTieSpec};

mod audit;
mod script;
mod solver;

pub use audit::audit_zip_ties;
pub use script::build_zip_tie_group_script;
pub use solver::solve_zip_ties;
pub(crate) use solver::{compute_head_frame, compute_trap_geom, signed_dist_to_core_quad};

#[derive(Debug, Clone, Copy)]
pub struct ZipTieSizePreset {
    pub part_number: &'static str,
    pub strap_w: f64,
    pub strap_t: f64,
    pub head_w: f64,
    pub head_l: f64,
    pub head_h: f64,
    pub max_perimeter_mm: f64,
}

pub fn zip_tie_preset(size: ZipTieSize) -> ZipTieSizePreset {
    match size {
        ZipTieSize::Mini25x100 => ZipTieSizePreset {
            part_number: "ZIPTIE-2.5x100",
            strap_w: 2.5,
            strap_t: 1.05,
            head_w: 4.6,
            head_l: 4.5,
            head_h: 3.6,
            max_perimeter_mm: 95.0,
        },
        ZipTieSize::Micro18x80 => ZipTieSizePreset {
            part_number: "ZIPTIE-1.8x80",
            strap_w: 1.8,
            strap_t: 0.9,
            head_w: 3.5,
            head_l: 3.4,
            head_h: 2.8,
            max_perimeter_mm: 75.0,
        },
    }
}

#[derive(Debug, Clone, Copy)]
pub struct TrapezoidParams {
    pub back_w: f64,
    pub front_w: f64,
    pub front_offset: f64,
    pub loop_h: f64,
    pub corner_r: f64,
    pub head_side_idx: u8,
    pub head_shift: f64,
    pub tail_len: f64,
    pub perimeter_mm: f64,
}

#[derive(Debug, Clone)]
pub struct SolvedZipTie {
    pub spec: ZipTieSpec,
    pub preset: ZipTieSizePreset,
    pub params: TrapezoidParams,
    pub origin_world: Vec3,
    pub x_axis: Vec3,
    pub y_axis: Vec3,
    pub z_axis: Vec3,
    pub matrix: Mat4,
    pub missing_routes: Vec<String>,
    pub min_clr_mm: f64,
    pub min_clr_at: Vec3,
    pub min_clr_source: String,
}

#[derive(Debug, Clone)]
pub struct ZipTieAuditIssue {
    pub kind: &'static str,
    pub tie: String,
    pub detail: String,
    pub depth_mm: Option<f64>,
    pub source: Option<String>,
    pub at: Option<Vec3>,
}
