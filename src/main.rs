use std::path::PathBuf;

use anyhow::Result;
use clap::{Parser, Subcommand};

use loomcraft::schema::emit_schemas;
use loomcraft::skill::run_skill;
use loomcraft::solidcraft::{PlanOptions, RunOptions, build_plan, run_harness};

#[derive(Parser)]
#[command(
    name = "loomcraft",
    version,
    about = "Fast pure-Rust 3D wire & bonded-ribbon harness router, BVH obstacle auditor, and parametric zip-tie solver"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Print embedded agent guides (`loomcraft skill loomcraft` before authoring a harness spec)
    Skill {
        /// Skill name (omit to list all built-in skills)
        name: Option<String>,
        /// Optional companion file inside the skill (e.g. `references/spec-schema.md`)
        file: Option<String>,
    },
    /// Route, audit, and emit SolidCraft scripts / compiled `.sc` subassemblies
    Run {
        #[arg(long, default_value = "harness_spec.json")]
        spec: PathBuf,
        #[arg(long)]
        out_dir: Option<PathBuf>,
        #[arg(long)]
        cache_dir: Option<PathBuf>,
        #[arg(long)]
        solidcraft_cli: Option<String>,
        #[arg(long)]
        emit_solved: Option<PathBuf>,
        #[arg(long)]
        json_only: bool,
        #[arg(long)]
        dry_run: bool,
        #[arg(long)]
        no_bvh: bool,
        #[arg(long)]
        no_strict: bool,
        #[arg(long)]
        force: bool,
        #[arg(long)]
        force_compile: bool,
        #[arg(long, value_delimiter = ',')]
        group: Vec<String>,
        #[arg(long)]
        route: Option<String>,
        #[arg(short = 'j', long)]
        jobs: Option<usize>,
    },
    /// Emit deterministic obstacle STL export and hash-input manifest for external build tools
    Plan {
        #[arg(long, default_value = "harness_spec.json")]
        spec: PathBuf,
        #[arg(long)]
        out_dir: Option<PathBuf>,
        #[arg(long)]
        cache_dir: Option<PathBuf>,
        #[arg(long)]
        json: bool,
    },
    /// Emit JSON Schemas for harness_spec.json and solved output
    Schema {
        #[arg(long)]
        out_dir: Option<PathBuf>,
    },
}

fn default_jobs() -> usize {
    std::thread::available_parallelism()
        .map_or(1, |n| n.get())
        .clamp(1, 4)
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Skill { name, file } => run_skill(name.as_deref(), file.as_deref()),
        Commands::Run {
            spec,
            out_dir,
            cache_dir,
            solidcraft_cli,
            emit_solved,
            json_only,
            dry_run,
            no_bvh,
            no_strict,
            force,
            force_compile,
            group,
            route,
            jobs,
        } => {
            let jobs = jobs.unwrap_or_else(default_jobs).max(1);
            let solidcraft_cli = solidcraft_cli
                .or_else(|| {
                    std::env::var("SOLIDCRAFT_CLI")
                        .ok()
                        .filter(|s| !s.trim().is_empty())
                })
                .unwrap_or_else(|| "solidcraft-cli".to_string());
            run_harness(&RunOptions {
                spec_path: spec,
                out_dir,
                cache_dir,
                solidcraft_cli,
                emit_solved,
                json_only,
                dry_run,
                no_bvh,
                no_strict,
                force,
                force_compile: force || force_compile,
                groups_filter: group,
                route_filter: route,
                jobs,
            })
        }
        Commands::Plan {
            spec,
            out_dir,
            cache_dir,
            json,
        } => {
            let plan = build_plan(&PlanOptions {
                spec_path: spec,
                out_dir,
                cache_dir,
            })?;
            if json {
                println!("{}", serde_json::to_string_pretty(&plan)?);
            } else {
                println!("loomcraft plan v{}", plan.version);
                println!("  groups: {}", plan.groups.join(", "));
                println!("  zip-tie groups: {}", plan.zip_tie_groups.join(", "));
                println!("  obstacles: {}", plan.obstacle_exports.len());
                println!("  connector models: {}", plan.connector_models.len());
                println!("  expected outputs: {}", plan.expected_outputs.len());
            }
            Ok(())
        }
        Commands::Schema { out_dir } => emit_schemas(out_dir.as_deref()),
    }
}
