# Gmsh ASCII import and solve settings

```sh
openexplicit --check-deck examples/m18_gmsh_beam_v4.msh --json
openexplicit --mesh-quality examples/m18_gmsh_beam_v4.msh --json --export-initial-vtu initial.vtu
openexplicit --deck examples/m18_gmsh_beam_v4.msh --gmsh-config examples/m18_gmsh_beam_config.json --backend cpu
```

Use SI units. All three commands accept `--gmsh-config FILE.json`. The flag with no value selects `<mesh-stem>.oe.json` next to the mesh. The CLI requires one of these forms for solving. Without the flag, inspection assumes reference steel (`E = 210 GPa`, `nu = 0.3`, `rho = 7850 kg/m³`), 1 mm shell thickness and 10 mm circular beam diameter. The report labels this estimate `reference_steel`. Supply real sections before using the predicted mass increase.

## Mesh and physical groups

The reader accepts ASCII 2.2 and 4.1 with positive 32-bit node and element IDs. It reads `$PhysicalNames`, `$Nodes`, `$Elements`, and the 4.1 `$Entities` table. Binary data and other versions raise input errors. Unknown cell types and unsupported sections such as `$Periodic` block preflight. Comments and postprocessing data (`$NodeData`, `$ElementData`, `$ElementNodeData`, `$InterpolationScheme`) are ignored.

| MSH type | Structural representation |
| --- | --- |
| 1 | Two-node beam, or truss with a configured area |
| 2, 3 | Tri3, Quad4 shell |
| 4 | Tet4 with nodal pressure, ELFORM 13 |
| 5 | One-point Hex8, ELFORM 1 |
| 6 | Two-point Wedge6, ELFORM 15 |
| 15 | Node anchor only |

Each physical name selects the union of its element nodes and the nodes classified on the entity and its boundaries in 4.1. This allows a fixed surface without shell elements. Names are case-sensitive. The model exposes external IDs in `named_node_sets`, `named_element_sets` and `named_part_ids`. An unnamed group uses `dimension:tag`, e.g. `3:7`. Ungrouped elements use tag 0. Without a 4.1 entity table the element block's entity tag serves as its group tag. Repeated names gain a `#dimension:tag` suffix. Physical tags become part IDs where available. If tags collide across dimensions the highest dimension retains the tag and others receive unused positive IDs.

Raw preflight counts all element records including anchors. Structural counts exclude points and any explicitly configured boundary-only elements. In raw mode the first physical tag selects the part. Configured elements require exactly one structural binding or an explicit boundary binding. Overlapping groups remain available for selecting nodes.

## JSON sidecar

The [cantilever settings](examples/m18_gmsh_beam_config.json) bind a 200 GPa steel beam to a nine-node clamp and nine loads of −2000 N each. Its [mesh](examples/m18_gmsh_beam_v4.msh) has 99 nodes and 40 reduced-integration Hex8 cells. The CPU double-precision static solution at node 95 is approximately −3.643 mm in Z. Compare against the same one-point formulation when checking parity.

The required objects are `materials`, `parts` and `analysis`. Unknown fields, invalid dimensions, duplicate keys and unresolved references fail validation.

| Field | Contents |
| --- | --- |
| `materials` | Object keyed by material name. Each entry needs `type` (`elastic` or `j2`), `E`, `nu`, `rho`. Bilinear J2 also requires `sigy` and accepts `etan` (default 0) and `beta` (default 1). |
| `parts` | Object keyed by physical group name. Use `material` to reference a material and `kind` to choose a section from the table below. |
| `analysis` | `type` is `explicit`, `static` or `modal`. Optional `tend` defaults to 1 s. Positive `dt` sets a fixed explicit step or an implicit increment. Zero or omitted selects automatic explicit CFL control or one implicit increment. Modal analysis requires positive integer `neig` and follows M12 preload rules. |
| `fixed` | Optional array of objects with `group` and `dofs`, e.g. `[1,2,3]`. |
| `prescribed` | Optional array of objects with `group`, `dof`, `value`, optional `type` (`displacement` by default or `velocity`) and optional `curve`. |
| `loads` | Optional array of objects with `group`, `dof`, `value` and optional `curve`. Each selected node receives the specified force or moment. |

| Part kind | Additional fields |
| --- | --- |
| `solid` (default) | None |
| `shell` | `thickness` |
| `beam` | `width` and `height` for a rectangle, or `diameter` for a circle. Optional `orientation` is a three-component local Y guide. |
| `truss` | `area` |
| `boundary` | Omit `material`. Use for mesh lines or surface facets that only select nodes. |

DOFs 1–3 denote global XYZ translation and 4–6 denote beam or shell rotation. Each prescribed motion or load multiplies its `value` by a piecewise-linear factor. The default ramps from zero at time 0 to one at `tend`. A table such as `"curve": [[0, 1]]` applies a constant factor. Times must increase strictly. Conflicting constraints on the same node and DOF are rejected.
