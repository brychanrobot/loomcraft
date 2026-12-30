use std::collections::BTreeMap;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::math3d::{Mat4, Vec3};

fn default_base_dir() -> Option<String> {
    None
}

fn default_group() -> String {
    "default".to_string()
}

fn default_wire_material() -> WireMaterialSpec {
    WireMaterialSpec {
        name: "Silicone Wire".to_string(),
        density_g_cm3: 1.8,
        color: "#333333".to_string(),
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct WireMaterialSpec {
    pub name: String,
    pub density_g_cm3: f64,
    pub color: String,
}

impl Default for WireMaterialSpec {
    fn default() -> Self {
        default_wire_material()
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum AssemblyEntry {
    Path(String),
    Detailed {
        path: String,
        #[serde(rename = "zOffsetMm", default)]
        z_offset_mm: Option<f64>,
    },
}

impl AssemblyEntry {
    pub fn path(&self) -> &str {
        match self {
            AssemblyEntry::Path(p) => p,
            AssemblyEntry::Detailed { path, .. } => path,
        }
    }

    pub fn z_offset_mm(&self, default_z: f64) -> f64 {
        match self {
            AssemblyEntry::Path(_) => default_z,
            AssemblyEntry::Detailed { z_offset_mm, .. } => z_offset_mm.unwrap_or(default_z),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ObstacleSpec {
    pub source: String,
    /// Path relative to `baseDir` (`.sc` or `.stl`).
    pub path: String,
    #[serde(default)]
    pub stl_name: Option<String>,
    #[serde(default)]
    pub chord: Option<f64>,
    #[serde(default)]
    pub matrix: Option<Mat4>,
    #[serde(default)]
    pub z_offset_mm: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct MateRef {
    pub assembly: String,
    pub occurrence: String,
    pub part: String,
    pub origin: String,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct EndpointMateRef {
    #[serde(default)]
    pub connector: Option<String>,
    #[serde(default)]
    pub assembly: Option<String>,
    #[serde(default)]
    pub occurrence: Option<String>,
    #[serde(default)]
    pub part: Option<String>,
    #[serde(default)]
    pub origin: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ConnectorPlacement {
    pub name: String,
    pub group: String,
    /// Filename relative to `connectorsDir` (e.g. `conn_xt30u_f.sc`).
    pub model: String,
    #[serde(default)]
    pub mate: Option<MateRef>,
    #[serde(default)]
    pub pos: Option<Vec3>,
    #[serde(default)]
    pub exit_dir: Option<Vec3>,
    #[serde(default)]
    pub pin_row_dir: Option<Vec3>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum RouteKind {
    Wire,
    Ribbon,
}

impl RouteKind {
    pub fn as_str(self) -> &'static str {
        match self {
            RouteKind::Wire => "wire",
            RouteKind::Ribbon => "ribbon",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct StrandSpec {
    pub color: String,
    pub label: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum GuideType {
    Tube,
    Ring,
    Box,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct GuideConstraint {
    #[serde(rename = "type")]
    pub guide_type: GuideType,
    pub p0: Vec3,
    #[serde(default)]
    pub p1: Option<Vec3>,
    #[serde(default)]
    pub radius: Option<f64>,
    #[serde(default)]
    pub pin_row_hint: Option<Vec3>,
    #[serde(default)]
    pub s_min: Option<f64>,
    #[serde(default)]
    pub s_max: Option<f64>,
    #[serde(default)]
    pub stiffness: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ExcludeBox {
    pub min: Vec3,
    pub max: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ExcludeSphere {
    pub center: Vec3,
    pub radius: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct RawRouteEndpoint {
    #[serde(default)]
    pub mate: Option<EndpointMateRef>,
    #[serde(default)]
    pub pos: Option<Vec3>,
    #[serde(default)]
    pub exit_dir: Option<Vec3>,
    #[serde(default)]
    pub pin_row_dir: Option<Vec3>,
    #[serde(default)]
    pub pin_pitch_mm: Option<f64>,
    #[serde(default)]
    pub strain_relief_mm: Option<f64>,
    #[serde(default)]
    pub straight_lead_mm: Option<f64>,
    #[serde(default)]
    pub seat_depth_mm: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct RawRouteSpec {
    pub name: String,
    #[serde(default = "default_group")]
    pub group: String,
    pub kind: RouteKind,
    pub strands: Vec<StrandSpec>,
    pub strand_od: f64,
    #[serde(default)]
    pub strand_pitch: Option<f64>,
    pub start: RawRouteEndpoint,
    pub end: RawRouteEndpoint,
    #[serde(default)]
    pub waypoints: Option<Vec<Vec3>>,
    #[serde(default)]
    pub auto_route: Option<bool>,
    #[serde(default)]
    pub via: Option<Vec<Vec3>>,
    #[serde(default)]
    pub priority: Option<f64>,
    #[serde(default)]
    pub guides: Option<Vec<GuideConstraint>>,
    #[serde(default)]
    pub exclude_boxes: Option<Vec<ExcludeBox>>,
    #[serde(default)]
    pub exclude_spheres: Option<Vec<ExcludeSphere>>,
    #[serde(default)]
    pub slack: Option<f64>,
    #[serde(default)]
    pub gravity: Option<f64>,
    #[serde(default)]
    pub bend_stiffness: Option<f64>,
    #[serde(default)]
    pub anisotropy: Option<f64>,
    #[serde(default)]
    pub min_bend_radius: Option<f64>,
    #[serde(default)]
    pub node_spacing: Option<f64>,
    #[serde(default)]
    pub skip_bvh: Option<bool>,
    #[serde(default)]
    pub endpoint_clear_radius: Option<f64>,
    #[serde(default)]
    pub spline_spacing: Option<f64>,
    #[serde(default)]
    pub clearance_margin: Option<f64>,
    #[serde(default)]
    pub x_clamp: Option<[f64; 2]>,
    #[serde(default)]
    pub allow_overpass_with: Option<Vec<String>>,
    #[serde(default)]
    pub skip_sources: Option<Vec<String>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub enum ZipTieSize {
    #[serde(rename = "mini_2.5x100")]
    Mini25x100,
    #[serde(rename = "micro_1.8x80")]
    Micro18x80,
}

impl ZipTieSize {
    pub fn as_str(self) -> &'static str {
        match self {
            ZipTieSize::Mini25x100 => "mini_2.5x100",
            ZipTieSize::Micro18x80 => "micro_1.8x80",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub enum ZipTieHeadSide {
    #[serde(rename = "front")]
    Front,
    #[serde(rename = "+w")]
    PlusW,
    #[serde(rename = "back")]
    Back,
    #[serde(rename = "-w")]
    MinusW,
}

impl ZipTieHeadSide {
    pub fn as_str(self) -> &'static str {
        match self {
            ZipTieHeadSide::Front => "front",
            ZipTieHeadSide::PlusW => "+w",
            ZipTieHeadSide::Back => "back",
            ZipTieHeadSide::MinusW => "-w",
        }
    }

    pub fn idx(self) -> u8 {
        match self {
            ZipTieHeadSide::Front => 0,
            ZipTieHeadSide::PlusW => 1,
            ZipTieHeadSide::Back => 2,
            ZipTieHeadSide::MinusW => 3,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ZipTieAnchorType {
    DualSlot,
    EdgeSlot,
    BridgeLoop,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ZipTieFrame {
    pub origin: Vec3,
    pub width_dir: Vec3,
    pub depth_dir: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ZipTieAnchor {
    #[serde(rename = "type")]
    pub anchor_type: ZipTieAnchorType,
    pub bridge_width_mm: f64,
    pub bridge_depth_mm: f64,
    #[serde(default)]
    pub bridge_offset_mm: Option<f64>,
    #[serde(default)]
    pub bridge_chamfer_back_mm: Option<f64>,
    #[serde(default)]
    pub bridge_chamfer_front_mm: Option<f64>,
    #[serde(default)]
    pub slot_outer_min_mm: Option<f64>,
    #[serde(default)]
    pub slot_outer_max_mm: Option<f64>,
    #[serde(default)]
    pub head_pocket_allow_side: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ZipTieSpec {
    pub name: String,
    #[serde(default = "default_group")]
    pub group: String,
    pub size: ZipTieSize,
    pub routes: Vec<String>,
    pub frame: ZipTieFrame,
    pub anchor: ZipTieAnchor,
    pub head_side: ZipTieHeadSide,
    #[serde(default)]
    pub head_shift_mm: Option<f64>,
    #[serde(default)]
    pub tail_len_mm: Option<f64>,
    #[serde(default)]
    pub corner_r_mm: Option<f64>,
    #[serde(default)]
    pub fit_gap_mm: Option<f64>,
    #[serde(default)]
    pub max_loop_height_mm: Option<f64>,
    #[serde(default)]
    pub window_radius_mm: Option<f64>,
    #[serde(default)]
    pub skip_bvh_sources: Option<Vec<String>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct HarnessSpec {
    #[serde(default = "default_base_dir")]
    pub base_dir: Option<String>,
    #[serde(default)]
    pub connectors_dir: Option<String>,
    #[serde(default)]
    pub zip_tie_model: Option<String>,
    #[serde(default)]
    pub part_number_prefix: Option<String>,
    #[serde(default)]
    pub wire_material: Option<WireMaterialSpec>,
    #[serde(default)]
    pub z_offset_mm: f64,
    #[serde(default)]
    pub iterations: Option<usize>,
    #[serde(default)]
    pub groups: Option<Vec<String>>,
    #[serde(default)]
    pub assemblies: BTreeMap<String, AssemblyEntry>,
    #[serde(default)]
    pub obstacles: Vec<ObstacleSpec>,
    #[serde(default)]
    pub connectors: Vec<ConnectorPlacement>,
    pub routes: Vec<RawRouteSpec>,
    #[serde(default)]
    pub zip_ties: Vec<ZipTieSpec>,
}

impl HarnessSpec {
    pub fn inferred_groups(&self) -> Vec<String> {
        if let Some(explicit) = &self.groups {
            return explicit.clone();
        }
        let mut out = Vec::new();
        let mut push_unique = |g: &str| {
            if !out.iter().any(|x: &String| x == g) {
                out.push(g.to_string());
            }
        };
        for c in &self.connectors {
            push_unique(&c.group);
        }
        for r in &self.routes {
            push_unique(&r.group);
        }
        for z in &self.zip_ties {
            push_unique(&z.group);
        }
        out
    }

    pub fn effective_wire_material(&self) -> WireMaterialSpec {
        self.wire_material.clone().unwrap_or_default()
    }

    pub fn connectors_dir_rel(&self) -> &str {
        self.connectors_dir.as_deref().unwrap_or(".")
    }

    pub fn harness_part_number(&self, group: &str) -> String {
        let g_upper = group.to_uppercase();
        match self.part_number_prefix.as_deref() {
            Some(p) if !p.is_empty() => format!("{p}-HARNESS-{g_upper}"),
            _ => format!("HARNESS-{g_upper}"),
        }
    }

    pub fn zip_tie_part_number(&self, group: &str) -> String {
        let g_upper = group.to_uppercase();
        match self.part_number_prefix.as_deref() {
            Some(p) if !p.is_empty() => format!("{p}-ZIPTIES-{g_upper}"),
            _ => format!("ZIPTIES-{g_upper}"),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct SolvedStrandOut {
    pub label: String,
    pub color: String,
    pub diameter: f64,
    pub points: Vec<Vec3>,
    pub start_face: Vec3,
    pub end_face: Vec3,
    pub start_seat_mm: f64,
    pub end_seat_mm: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct RouteMetricsOut {
    pub length_mm: f64,
    pub min_bend_radius_mm: f64,
    pub min_bend_at: Vec3,
    pub min_bend_idx: usize,
    pub max_edgewise_deg_per_mm: f64,
    pub max_edge_at: Vec3,
    pub min_bvh_clearance_mm: f64,
    pub min_clr_at: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct SolvedRouteOut {
    pub name: String,
    pub group: String,
    pub kind: RouteKind,
    pub strands: Vec<SolvedStrandOut>,
    pub metrics: RouteMetricsOut,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct SolvedZipTieOut {
    pub name: String,
    pub group: String,
    pub size: ZipTieSize,
    pub part_number: String,
    pub back_w_mm: f64,
    pub front_w_mm: f64,
    pub front_offset_mm: f64,
    pub loop_h_mm: f64,
    pub corner_r_mm: f64,
    pub head_side: ZipTieHeadSide,
    pub head_shift_mm: f64,
    pub tail_len_mm: f64,
    pub perimeter_mm: f64,
    pub matrix: Mat4,
    pub min_clr_mm: Option<f64>,
    pub min_clr_source: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct StrandCollisionOut {
    pub route_a: String,
    pub strand_a: String,
    pub route_b: String,
    pub strand_b: String,
    pub gap_mm: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct RibbonInterleavingOut {
    pub piercing_route: String,
    pub strand: String,
    pub pierced_ribbon: String,
    pub at: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct PortCrossoverOut {
    pub route_a: String,
    pub route_b: String,
    pub end_kind: String,
    pub at_a: Vec3,
    pub at_b: Vec3,
    pub vertical_gap_mm: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct VerticalOverpassOut {
    pub route_a: String,
    pub route_b: String,
    pub min_gap_mm: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ObstacleHitOut {
    pub kind: String,
    pub route: String,
    pub strand: String,
    pub source: String,
    pub depth_mm: f64,
    pub at: Vec3,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct OrthogonalityViolationOut {
    pub route: String,
    pub strand: String,
    pub end_kind: String,
    pub angle_deg: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct SweepCurvatureViolationOut {
    pub route: String,
    pub strand: String,
    pub min_radius_mm: f64,
    pub required_radius_mm: f64,
    pub at: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct RibbonCohesionViolationOut {
    pub kind: String,
    pub route: String,
    pub detail: String,
    pub at: Vec3,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct ZipTieIssueOut {
    pub kind: String,
    pub tie: String,
    pub detail: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub depth_mm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub at: Option<Vec3>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct AuditReportOut {
    pub min_inter_route_gap_mm: f64,
    pub worst_pair: String,
    pub collisions: Vec<StrandCollisionOut>,
    pub intra_ribbon_collisions: Vec<StrandCollisionOut>,
    pub interleavings: Vec<RibbonInterleavingOut>,
    pub port_crossovers: Vec<PortCrossoverOut>,
    pub overpasses: Vec<VerticalOverpassOut>,
    pub obstacle_hits: Vec<ObstacleHitOut>,
    pub orthogonality_violations: Vec<OrthogonalityViolationOut>,
    pub sweep_curvature_violations: Vec<SweepCurvatureViolationOut>,
    pub ribbon_cohesion_violations: Vec<RibbonCohesionViolationOut>,
    pub zip_tie_issues: Vec<ZipTieIssueOut>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "camelCase")]
pub struct SolvedHarnessOutput {
    pub groups: Vec<String>,
    pub routes: Vec<SolvedRouteOut>,
    pub zip_ties: Vec<SolvedZipTieOut>,
    pub audit: AuditReportOut,
}
