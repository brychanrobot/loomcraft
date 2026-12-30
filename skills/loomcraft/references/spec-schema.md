# `harness_spec.json` Schema Reference

All fields use `camelCase`. Run `loomcraft schema --out-dir schemas` to generate formal JSON Schemas (`harness_spec.schema.json` and `solved_harness.schema.json`).

## Top-Level Fields

| Field | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `baseDir` | `string` | `"."` | Base directory for relative paths (resolved against the spec file's parent directory). |
| `connectorsDir` | `string` | `"."` | Directory under `baseDir` holding connector `.sc` models. |
| `zipTieModel` | `string?` | embedded `zip_tie.json` | Optional custom zip-tie `.sc` model under `baseDir`. If omitted, `loomcraft` compiles and caches its embedded parametric `zip_tie.json`. |
| `partNumberPrefix` | `string?` | `null` | Prefix for SolidCraft `document.metadata.set` (`{prefix}-HARNESS-{GROUP}` / `{prefix}-ZIPTIES-{GROUP}` when set; otherwise `HARNESS-{GROUP}` / `ZIPTIES-{GROUP}`). |
| `wireMaterial` | `{ name, densityGCm3, color }` | `"Silicone Wire", 1.8, "#333333"` | SolidCraft material assigned to all swept wire bodies. |
| `zOffsetMm` | `number` | `0.0` | Global Z translation applied to mated origins and obstacles without an explicit matrix. |
| `iterations` | `integer` | `280` | Cosserat/XPBD solver iteration count. |
| `groups` | `string[]?` | inferred | Explicit ordered list of kinematic groups (arbitrary names). |
| `assemblies` | `map<string, string \| { path, zOffsetMm? }>` | `{}` | SolidCraft assemblies used for `mate` origin lookup and hit-body diagnostics. |
| `obstacles` | `ObstacleSpec[]` | `[]` | `.sc` (auto-exported & cached to STL) or direct `.stl` obstacle meshes. |
| `connectors` | `ConnectorPlacement[]` | `[]` | Connector `.sc` instances inserted as reference BOM items in group scripts. |
| `routes` | `RawRouteSpec[]` | required | Wire and bonded ribbon route specifications. |
| `zipTies` | `ZipTieSpec[]` | `[]` | Parametric trapezoidal cable ties solved around routed bundles. |

## `ObstacleSpec`

- `source`: Unique BVH source tag (used in `skipSources`, `skipBvhSources`, and audit output).
- `path`: Path relative to `baseDir` (`.sc` or `.stl`).
- `stlName`: Optional cache filename (defaults to basename with `.stl` extension).
- `chord`: Tessellation chord tolerance in mm for `.sc` exports (default `0.6`).
- `matrix`: Optional row-major 4×4 transform (16 numbers). If omitted, translates Z by `zOffsetMm` (falling back to top-level `zOffsetMm`).
- `zOffsetMm`: Optional Z translation override when `matrix` is omitted.

## `ConnectorPlacement`

- `name`: Unique connector name.
- `group`: Kinematic group name.
- `model`: Filename relative to `connectorsDir` (e.g., `"conn_xt30u_f.sc"`).
- `mate`: Optional `{ assembly, occurrence, part, origin }`.
- `pos`, `exitDir`, `pinRowDir`: Explicit 3-vectors (required if `mate` is omitted).

## `RawRouteSpec`

- `name`, `group` (default `"default"`), `kind` (`"wire"` | `"ribbon"`).
- `strands`: `[{ color: "#rrggbb", label: "GND" }, ...]`.
- `strandOd`: Outer diameter per strand (mm).
- `strandPitch`: Center-to-center bonded ribbon pitch (default `strandOd * 1.03`).
- `start`, `end`: Endpoint with either `mate` (`{ connector, origin? }` or `{ assembly, occurrence, part, origin }`) or explicit `pos`, `exitDir`, `pinRowDir`, plus optional `pinPitchMm`, `straightLeadMm` (legacy alias `strainReliefMm`), `seatDepthMm`.
- Optional routing fields: `waypoints`, `autoRoute`, `via`, `priority`, `guides`, `excludeBoxes`, `excludeSpheres`, `slack`, `gravity`, `bendStiffness`, `anisotropy`, `minBendRadius`, `nodeSpacing`, `skipBvh`, `endpointClearRadius`, `splineSpacing`, `clearanceMargin`, `xClamp`, `allowOverpassWith`, `skipSources`.

## `ZipTieSpec`

- `name`, `group`, `size` (`"mini_2.5x100"` | `"micro_1.8x80"`), `routes` (`string[]`).
- `frame`: `{ origin: [x,y,z], widthDir: [x,y,z], depthDir: [x,y,z] }`.
- `anchor`: `{ type: "dual_slot" | "edge_slot" | "bridge_loop", bridgeWidthMm, bridgeDepthMm, bridgeOffsetMm?, bridgeChamferBackMm?, bridgeChamferFrontMm?, slotOuterMinMm?, slotOuterMaxMm?, headPocketAllowSide? }`.
- `headSide`: `"front" | "+w" | "back" | "-w"`, plus optional `headShiftMm`, `tailLenMm`, `cornerRMm`, `fitGapMm`, `maxLoopHeightMm`, `windowRadiusMm`, `skipBvhSources`.

## Minimal STL-Only Example

```json
{
  "obstacles": [
    { "source": "enclosure", "path": "enclosure.stl" }
  ],
  "routes": [
    {
      "name": "Speaker",
      "group": "main",
      "kind": "ribbon",
      "strands": [
        { "color": "#dc2626", "label": "SPK_P" },
        { "color": "#27272a", "label": "SPK_N" }
      ],
      "strandOd": 1.15,
      "strandPitch": 1.25,
      "autoRoute": true,
      "start": { "pos": [10, 10, 12], "exitDir": [0, 0, 1], "pinRowDir": [1, 0, 0], "pinPitchMm": 2.0 },
      "end": { "pos": [60, 20, 18], "exitDir": [-1, 0, 0], "pinRowDir": [0, 1, 0], "pinPitchMm": 1.25 }
    }
  ]
}
```
