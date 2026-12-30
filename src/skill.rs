use anyhow::{Result, bail};

struct SkillEntry {
    name: &'static str,
    summary: &'static str,
    files: &'static [(&'static str, &'static str)],
}

const SKILLS: &[SkillEntry] = &[SkillEntry {
    name: "loomcraft",
    summary: "Route, audit, and compile 3D wire harnesses, bonded ribbon cables, and parametric trapezoidal zip ties for SolidCraft and STL assemblies using the loomcraft CLI. Read before authoring or editing harness_spec.json.",
    files: &[
        ("SKILL.md", include_str!("../skills/loomcraft/SKILL.md")),
        (
            "references/spec-schema.md",
            include_str!("../skills/loomcraft/references/spec-schema.md"),
        ),
    ],
}];

pub fn run_skill(name: Option<&str>, file: Option<&str>) -> Result<()> {
    let Some(skill_name) = name else {
        println!(
            "Guides for AI agents, built into this program. Print one with `loomcraft skill NAME [FILE]`.\n"
        );
        for s in SKILLS {
            let file_list: Vec<&str> = s.files.iter().map(|(f, _)| *f).collect();
            println!("{}", s.name);
            println!("  {}", s.summary);
            println!("  files: {}\n", file_list.join(", "));
        }
        return Ok(());
    };

    let Some(entry) = SKILLS.iter().find(|s| s.name == skill_name) else {
        let names: Vec<&str> = SKILLS.iter().map(|s| s.name).collect();
        bail!(
            "Unknown skill '{skill_name}' (available: {})",
            names.join(", ")
        );
    };

    let req_file = file.unwrap_or("SKILL.md");
    let normalized = req_file.trim_start_matches("./");
    if let Some((_, content)) = entry.files.iter().find(|(f, _)| {
        *f == normalized
            || f.strip_prefix("references/")
                .is_some_and(|bare| bare == normalized)
    }) {
        print!("{content}");
        return Ok(());
    }

    let available: Vec<&str> = entry.files.iter().map(|(f, _)| *f).collect();
    bail!(
        "Unknown file '{req_file}' in skill '{skill_name}' (available: {})",
        available.join(", ")
    );
}
