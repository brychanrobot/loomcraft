# Loomcraft Proof-First Engineering Workflow (`AGENTS.md`)

All contributors and coding agents working in `loomcraft` MUST follow these six durable engineering rules. These rules are backed by automated tests, strict modularity/hygiene guards, and pre-push review.

---

## 1. Qualitative Harness Issues -> Deterministic Audit Check or Regression Fixture First

Whenever visual inspection in SolidCraft, a downstream CAD assembly build, or a routing report exposes a qualitative defect (obstacle clipping, ribbon warping/unbonding, kinked sweep, port crossover, or zip-tie misfit), **do not jump straight to patching solver heuristics**:

1. Encode a deterministic check in `src/audit/` or `src/zip_ties/audit.rs`, or add a minimal synthetic fixture in `tests/harness_tests.rs` reproducing the failure mode objectively.
2. Confirm the check or fixture reproduces the defect (**Red**).
3. Fix the underlying algorithm and prove the defect count drops to zero without regressions (**Green**).

---

## 2. Clean-Room Synthetic Fixtures & Determinism Non-Regression

- **Keep fixtures synthetic and clean-room**: Never commit customer, proprietary, or large binary CAD meshes (`.sc`, `.step`, multi-MB `.stl`) under `tests/`. Build small analytic box/barrier ASCII or binary STLs in-memory inside tests.
- **Repeated-run determinism**: Every routing run for the same spec and obstacle meshes MUST emit byte-identical solved coordinates, telemetry, zip-tie parameters, and audit reports. Verify determinism when modifying BVH traversal, voxel A* priority/tie-breaking, Cosserat iteration order, or parallel group execution.
- **Preserve downstream compatibility**: Before changing `HarnessSpec`, `HarnessPlan`, `compute_obstacle_hash`, or SolidCraft emitted JSON structure, verify downstream build consumers and regenerate schemas via `mise run schemas`.

---

## 3. Mandatory Independent Subagent Review Before Every Push

Every commit pushed to `origin/main` MUST first be reviewed by an independent read-only subagent inspecting the full `jj_diff`, `jj_status`, and verification command outputs (`mise run ci`), concluding with an explicit `VERDICT: APPROVED`.

---

## 4. Structured Diagnostics, Determinism Hygiene & Build Profile

- Never silently drop routing failures or audit findings — surface structured diagnostic codes (`WALL_PUNCH`, `BODY_PENETRATION`, `STRAND_COLLISION`, `INTRA_RIBBON_COLLISION`, `KNOT_COUNT_MISMATCH`, `PITCH_DEVIATION`, `CROSS_SECTION_WARP`, `RIBBON_INTERLEAVE`, `PORT_CROSSOVER`, `EXIT_NON_ORTHO`, `SWEEP_CURVATURE`, `ZIPTIE_*`) in both terminal output and `--emit-solved` JSON.
- **Zero `HashMap` / `HashSet` under `src/`**: Use `std::collections::BTreeMap` and `std::collections::BTreeSet` everywhere in `src/` for strict deterministic iteration order. Mechanically enforced with zero exemptions by `tests/hygiene.rs` (`sources_forbid_hashmap_and_hashset`, part of `mise run modularity-check`).
- Keep `cargo clippy --profile fast-release --all-targets -- -D warnings` clean and format all edited Rust files (`cargo fmt --all`).
- Use `--profile fast-release` (via `mise run build`, `mise run test`, `mise run lint`, `mise run modularity-check`, `mise run schemas`) instead of debug builds to avoid slow solver tests and `target/debug` bloat.

---

## 5. Modularity, File-Size Budget & Directory Architecture

- **Domain module layout**: Organize `src/` into cohesive directories (`audit/`, `bvh/`, `cosserat/`, `solidcraft/`, `zip_ties/`) plus compact standalone leaf modules (`math3d.rs`, `skill.rs`, `schema.rs`, `spec.rs`, `spline.rs`, `voxel_router.rs`).
- **1,500-line ceiling per `.rs` file**: Every Rust source file under `src/` and `tests/` (production modules and tests alike) MUST be at most `1,500` lines. Mechanically enforced with zero exceptions by `mise run modularity-check` (`all_rust_files_respect_modularity_line_budget`, wired into `mise run ci`).
- **Inline unit test ceiling (Option B hybrid policy)**: Small standalone production `.rs` files under `src/` MAY keep inline unit tests ONLY IF `total_lines <= 500` AND `inline_test_lines <= 150`. Larger production files MUST keep tests outside production files (`tests.rs`, `tests/*.rs`, or `<stem>_tests.rs`) — mechanically enforced by `production_files_forbid_large_inline_tests` in `mise run modularity-check`.
- **Preferred modularization strategies**:
  1. Convert growing `<name>.rs` files into `<name>/mod.rs` (thin facade with submodule declarations and re-exports) plus focused domain submodules (e.g., `types.rs`, `physics.rs`, `ribbon.rs`, `strand.rs`, `separate.rs`).
  2. Split strictly along natural domain boundaries — never slice arbitrarily into `part1.rs` / `part2.rs`.
  3. Extract tests out of production files into `tests/` (keeping each test file `<= 1,500` lines).
  4. Preserve stable `pub` / `pub(crate)` re-exports and prove zero behavioral drift via `mise run ci` and deterministic regression fixtures.

---

## 6. Embedded Plugin Skill & JSON Schema Lockstep

- `skills/loomcraft/SKILL.md` and `skills/loomcraft/references/spec-schema.md` are both the Antigravity plugin content and the compile-time source for `loomcraft skill [NAME [FILE]]` (embedded via `include_str!` in `src/skill.rs`). Update them in the same commit whenever CLI flags, `harness_spec.json` fields, or audit diagnostics change.
- Run `mise run schemas` whenever `src/spec.rs` changes so committed `schemas/harness_spec.schema.json` and `schemas/solved_harness.schema.json` always match `loomcraft schema`.
