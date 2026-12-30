use serde_json::{Value, json};

use super::SolvedZipTie;
use crate::math3d::{clean_neg_zero, js_round};

fn sanitize_id(raw: &str) -> String {
    raw.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

fn fmt_mm(v: f64) -> String {
    let r = clean_neg_zero(js_round(v * 10000.0) / 10000.0);
    format!("{r:.4} mm")
}
pub fn build_zip_tie_group_script(
    group: &str,
    part_number: &str,
    zip_tie_sc_rel_path: &str,
    ties: &[SolvedZipTie],
) -> Value {
    let mut cmds: Vec<Value> = Vec::new();
    for tie in ties {
        let comp_name = format!("ZipTie_{}", sanitize_id(&tie.spec.name));
        cmds.push(json!({
            "command": "component.insert_design",
            "params": {
                "name": comp_name,
                "path": zip_tie_sc_rel_path,
                "configuration": tie.spec.size.as_str(),
                "parameters": {
                    "back_w": fmt_mm(tie.params.back_w),
                    "front_w": fmt_mm(tie.params.front_w),
                    "front_offset": fmt_mm(tie.params.front_offset),
                    "loop_h": fmt_mm(tie.params.loop_h),
                    "corner_r": fmt_mm(tie.params.corner_r),
                    "head_side": tie.params.head_side_idx.to_string(),
                    "head_shift": fmt_mm(tie.params.head_shift),
                    "tail_len": fmt_mm(tie.params.tail_len),
                },
                "matrix": tie.matrix,
            }
        }));
        cmds.push(json!({
            "command": "component.metadata.set",
            "params": {
                "component": comp_name,
                "bom_type": "purchased",
            }
        }));
    }
    cmds.push(json!({
        "command": "document.metadata.set",
        "params": {
            "values": {
                "part_number": part_number,
                "description": format!("Parameterized Nylon Cable Ties ({group})"),
            }
        }
    }));
    json!({ "commands": cmds })
}
