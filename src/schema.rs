use std::fs;
use std::path::Path;

use anyhow::Result;
use schemars::schema_for;

use crate::spec::{HarnessSpec, SolvedHarnessOutput};

pub fn render_schemas() -> Result<(String, String)> {
    let spec_schema = serde_json::to_string_pretty(&schema_for!(HarnessSpec))?;
    let solved_schema = serde_json::to_string_pretty(&schema_for!(SolvedHarnessOutput))?;
    Ok((format!("{spec_schema}\n"), format!("{solved_schema}\n")))
}

pub fn emit_schemas(out_dir: Option<&Path>) -> Result<()> {
    let (spec_schema, solved_schema) = render_schemas()?;

    if let Some(dir) = out_dir {
        fs::create_dir_all(dir)?;
        fs::write(dir.join("harness_spec.schema.json"), &spec_schema)?;
        fs::write(dir.join("solved_harness.schema.json"), &solved_schema)?;
        println!(
            "Wrote schemas to {}/harness_spec.schema.json and {}/solved_harness.schema.json",
            dir.display(),
            dir.display()
        );
    } else {
        print!("{spec_schema}");
    }
    Ok(())
}
