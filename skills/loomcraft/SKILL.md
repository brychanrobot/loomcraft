---
name: loomcraft
description: Route, audit, and compile 3D wire harnesses, bonded ribbon cables, and parametric trapezoidal zip ties for SolidCraft and STL assemblies using the loomcraft CLI. Use when authoring or editing harness_spec.json, running obstacle-avoiding Cosserat cable routing, diagnosing routing or ribbon-cohesion audit errors, or integrating wire harness builds into TypeScript/Python CAD pipelines.
---

# loomcraft

`loomcraft` is a deterministic, pure-Rust 3D wire and bonded-ribbon harness router with:
- Flat typed-array BVH obstacle engine (binary/ASCII STL, signed distance, raycast, anti-tunneling).
- 3D Euclidean Distance Transform + 26-neighbor voxel A* auto-router with priority-ordered corridor reservation.
- Coupled Cosserat/XPBD solver with Bishop parallel-transport twist framing, anisotropic ribbon bending, sliding guides, gravity drape, and orthogonal connector lead clamping.
- Strict auditing for obstacle hits, inter-route collisions, intra-ribbon collisions, ribbon cohesion, ribbon-sheet interleaving, adjacent-port crossovers, exit orthogonality, natural cubic-spline sweep curvature, and parametric zip-tie fit/clearance.
- SolidCraft JSON emitter + cached `.sc` compiler, embedded parametric `zip_tie.json`, and neutral `--emit-solved` JSON output.

Read the exact schema reference with `loomcraft skill loomcraft references/spec-schema.md` or emit machine-readable JSON Schemas with `loomcraft schema`.

## Quick Start

### 1. Run routing + audit (fast iteration)
```bash
loomcraft run --spec harness_spec.json --json-only
```
Use `--emit-solved solved.json` to inspect solved polylines, lengths, bend radii, clearances, zip-tie parameters, and structured audit findings. Use `--group <NAME>` or `--route <NAME>` while tuning a single route.

### 2. Compile SolidCraft `.sc` subassemblies
```bash
loomcraft run --spec harness_spec.json --cache-dir .cache/loomcraft --jobs 4
```
For direct STL-only workflows (no `solidcraft-cli` required when obstacles are `.stl` and endpoints use explicit `pos`/`exitDir`/`pinRowDir`):
```bash
loomcraft run --spec harness_spec.json --json-only --emit-solved solved.json
```

### 3. Build-system integration (`plan`)
External build orchestrators (e.g., TypeScript or Python CAD pipelines) can query required obstacle STL exports, hash inputs, and expected outputs via:
```bash
loomcraft plan --spec harness_spec.json --cache-dir .cache/loomcraft --json
```
Pass `--force` to re-export obstacle STLs and recompile `.sc` files, or `--force-compile` to skip STL re-export.

## Two Supported Workflows

1. **SolidCraft Mate-Origin Workflow**: Declare `assemblies` (`{ "chassis": "assemblies/chassis.sc" }`), `connectors` with `mate: { assembly, occurrence, part, origin }`, and route endpoints referencing either `mate: { connector, origin? }` or a part `joint.origin`. Obstacle `.sc` files are exported to cached STLs (`flat_faces = compact`).
2. **Explicit-Coordinate / STL Workflow**: Supply `.stl` paths in `obstacles` and explicit `{ pos, exitDir, pinRowDir }` frames on route `start`/`end`. Use `--emit-solved` to feed exact wire paths and lengths into Python CAD scripts, BOMs, or 3D viewers.

## Tuning Parameters

- `slack` (`0.02–0.14`): Extra natural arc length fraction. Increase slightly if a route pulls tight against walls.
- `gravity` (`0.0–0.10`): Gentle downward `-Z` sag per cosine-annealed iteration. Set `0.0` for planar test beds or gravity-neutral routing.
- `bendStiffness` (`0.04–0.22`): Out-of-plane bending relaxation weight.
- `anisotropy` (`1` for wire, `12–30` for ribbon): In-plane vs out-of-plane stiffness ratio keeping ribbons flat around bends.
- `minBendRadius` (mm): Target minimum centerline bend radius.
- `clearanceMargin` (mm, default `0.35`): Extra radial wall margin added to `strandOd / 2`.
- `straightLeadMm` (default `3.5`, auto-clamped by BVH raycast down to `0.7` mm): Straight orthogonal exit outside connector face before bending.
- `seatDepthMm` (default `1.5`, `0` for handoffs/pads): Depth seated inside connector housing along `-exitDir`.
- `guides`: `tube`, `ring`, or `box` constraints with optional `sMin`/`sMax` arc window, `stiffness` (`0.0` for pure `pinRowHint` twist station), and `pinRowHint` to orient ribbon width axis `d1`.
- `autoRoute` + `via` + `priority`: High-priority routes reserve corridors in the voxel A* penalty field first; `via` inserts intermediate gates.

## Audit Diagnostics & Fixes

| Diagnostic | Meaning | Typical Fix |
| :--- | :--- | :--- |
| `WALL_PUNCH` | Segment crosses through a thin obstacle wall | Add `via`/waypoints through the intended aperture, add a `tube` guide, or check `skipSources` / `excludeSpheres`. |
| `BODY_PENETRATION` | Strand surface penetrates an obstacle body > 0.05 mm | Increase `clearanceMargin`, add `via` away from the hit body (printed in parens), check `xClamp`, or verify connector `exitDir`. |
| `STRAND_COLLISION` | Two different routes overlap > 0.05 mm | Adjust `priority` order, add `via` separation in Z, or add `allowOverpassWith` if intentionally crossing vertically. |
| `INTRA_RIBBON_COLLISION` | Adjacent strands in one ribbon fold/overlap | Increase `minBendRadius`, reduce `slack`, smooth tight `via` corners, or adjust `pinRowHint` so bends are out-of-plane. |
| `KNOT_COUNT_MISMATCH` | Ribbon strands emitted unequal spline knot counts | Report as solver bug (ribbons must move on a synchronized spine). |
| `PITCH_DEVIATION` | Adjacent ribbon strand spacing drifted outside bonded/fan tolerance | Reduce extreme twist in short spans or increase `straightLeadMm` / fan-out distance. |
| `CROSS_SECTION_WARP` | Interior ribbon strand drifted > 0.35 mm off flat cross-section | Reduce conflicting `guides` or tight adjacent `via` points. |
| `RIBBON_INTERLEAVE` | A wire/strand pierces through a ribbon's 2D sheet | Separate routes onto distinct Z layers or reorder `priority` / add `via` clearance. |
| `PORT_CROSSOVER` | Nearby same-layer ports cross in 2D exit projection | Swap route paths, route one higher/lower (`vGap >= 12 mm`), or mark explicit `allowOverpassWith`. |
| `EXIT_NON_ORTHO` | First/last spline segment deviates > 3° from `exitDir` | Reduce abrupt corner right outside the connector face or increase `straightLeadMm`. |
| `SWEEP_CURVATURE` | Cubic spline radius drops below `0.85 * strandOd` | Give more turning room after `straightLeadMm`, relax sharp `via` corners, or shorten `straightLeadMm`. |
| `ZIPTIE_ROUTE_MISS` | Named route didn't cross the tie plane within `windowRadiusMm` | Verify `frame.origin` and `widthDir`/`depthDir` orientation or widen `windowRadiusMm`. |
| `ZIPTIE_LOOP_TOO_TALL` | Required strap height exceeds `maxLoopHeightMm` | Lower bundle height, increase `bridgeDepthMm` fit, or adjust `maxLoopHeightMm`. |
| `ZIPTIE_PERIMETER_EXCEEDED` | Loop perimeter exceeds selected tie size (`95` / `75` mm) | Switch from `micro_1.8x80` to `mini_2.5x100` or tighten bundle geometry. |
| `ZIPTIE_SLOT_OVERFLOW` | Strap outer width exceeds `slotOuterMinMm`/`slotOuterMaxMm` | Widen anchor slot or reduce bundle width / `fitGapMm`. |
| `ZIPTIE_WIRE_HIT` | Strap, locking head, or trimmed tail intersects a wire | Shift `headSide`/`headShiftMm`, adjust `frame.origin`, or trim `tailLenMm`. |
| `ZIPTIE_OBSTACLE_HIT` | Strap, head, or tail penetrates a CAD obstacle | Rotate `headSide`, shift `headShiftMm`, reduce `tailLenMm`, or add `skipBvhSources` for the anchor body itself. |
