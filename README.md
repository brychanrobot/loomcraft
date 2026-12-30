# loomcraft

Fast pure-Rust 3D wire and bonded-ribbon harness router, BVH obstacle engine, 3D voxel A* auto-router, strict routing/cohesion auditor, and parametric trapezoidal zip-tie solver for SolidCraft and STL assemblies.

MIT licensed.

## Install with `mise`

```toml
[tools]
"github:brychanrobot/loomcraft" = "0.1.0"
```

Then run:

```bash
mise install
```

## CLI Commands

```text
loomcraft skill [NAME [FILE]]   Print embedded agent guides (matches the pinned binary version)
loomcraft run [OPTIONS]         Route, audit, and emit SolidCraft scripts / compiled .sc files
loomcraft plan [OPTIONS]        Print deterministic obstacle/input/output plan JSON for build tools
loomcraft schema [OPTIONS]      Emit JSON Schemas for harness_spec.json and solved output
```

Run `loomcraft skill loomcraft` for the full workflow, Cosserat/ribbon/zip-tie tuning parameters, and audit troubleshooting table, or `loomcraft schema` for exact JSON Schema validation.

## Antigravity Plugin

`loomcraft` doubles as a standalone Antigravity plugin (with zero always-on rule overhead). Its embedded `loomcraft skill` output is compiled directly from `skills/loomcraft/`.

Install globally:

```bash
agy plugin install https://github.com/brychanrobot/loomcraft
```

Or add it to `~/.gemini/config/plugins.json`.

## Development & Quality Gates

Toolchains (`rust` with `clippy` and `rustfmt`, `mold`, `cargo-nextest`) are managed with `mise`:

```bash
mise run ci                 # fmt, clippy (-D warnings), modularity-check, tests, release build
mise run modularity-check   # enforce <= 1500 lines/file, Option B inline-test cap, zero HashMap/HashSet
mise run schemas            # regenerate schemas/*.schema.json
mise run test               # run unit & integration tests (fast-release)
```

See [AGENTS.md](AGENTS.md) for engineering rules, modularity standards, determinism hygiene, and review workflow, and [schemas/](schemas/) for generated JSON Schemas.

## License

[MIT](LICENSE)
