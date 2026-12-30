use std::fs;
use std::path::Path;

use anyhow::Result;
use schemars::schema_for;

use crate::spec::{HarnessSpec, SolvedHarnessOutput};

pub fn emit_schemas(out_dir: Option<&Path>) -> Result<()> {
    let spec_schema = serde_json::to_string_pretty(&schema_for!(HarnessSpec))?;
    let solved_schema = serde_json::to_string_pretty(&schema_for!(SolvedHarnessOutput))?;

    if let Some(dir) = out_dir {
        fs::create_dir_all(dir)?;
        fs::write(
            dir.join("harness_spec.schema.json"),
            format!("{spec_schema}\n"),
        )?;
        fs::write(
            dir.join("solved_harness.schema.json"),
            format!("{solved_schema}\n"),
        )?;
        println!(
            "Wrote schemas to {}/harness_spec.schema.json and {}/solved_harness.schema.json",
            dir.display(),
            dir.display()
        );
    } else {
        println!("{spec_schema}");
    }
    Ok(())
}
