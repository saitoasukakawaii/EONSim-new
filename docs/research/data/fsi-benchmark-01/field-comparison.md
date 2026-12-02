# FSI-BENCHMARK-01 field comparison

The standalone core compares synchronized EONSim candidate snapshots against svFSI reference snapshots on the same original, registered Tet4 and Tri3 meshes. It computes spatial error metrics at each supplied physical time and returns probe time histories on the reference configuration. The focused tests use analytical manufactured fields.

## Run locally

Use Python 3.11 or newer with NumPy. Run from this evidence directory.

```powershell
python -B -m unittest -v
python -B compare_fields.py --reference svfsi.npz --candidate eonsim.npz --probes probes.json
```

`--probes` is optional. The command emits one JSON report to stdout on success. Refusals exit with code 2, write a diagnostic to stderr, and leave stdout empty. From Python, `compare_fields.compare(reference_path, candidate_path, probes_path=None)` returns the report as a dictionary or raises `ComparisonError` for invalid comparison inputs.

## NPZ integration contract, version 1

Produce one `numpy.savez` or `numpy.savez_compressed` archive from each run. Use the same schema keys in both archives. The arrays in the following tables are the complete schema. Floating arrays use float32 or float64 and must contain only finite values. Use the same authoritative float64 coordinates and timestamps in both archives when the native file precision differs.

| NPZ key | Shape | Meaning |
| --- | --- | --- |
| `metadata` | `()` | Unicode JSON string, saved as `np.array(json.dumps(metadata))` |
| `times` | `(T,)` | Strictly increasing physical timestamps, `T >= 1` |
| `<domain>_node_ids` | `(N,)` | Unique original stable node IDs for the domain, stored as integers in the signed 64-bit range |
| `<domain>_reference_xyz` | `(N, 3)` | Original reference coordinates in the corresponding node ID order |
| `<domain>_cells` | `(E, 4)` or `(E, 3)` | Original cell connectivity by stable node ID |

Use `fluid` and `wall` for the two Tet4 domains and `interface` for the Tri3 trace. Each mesh must contain cells with positive reference measure. Every supplied node must belong to the domain topology. The two runs may store nodes, cells, and cell vertices in different orders. After ordering by audited node ID, reference coordinates must match exactly. The core compares the full cell connectivity in stable IDs, independent of row order and local vertex order. It rejects unknown IDs, duplicated nodes or cells, repeated cell vertices, and topology mismatches. Compare the original mesh connectivity even when deformed coordinates are available in the solver output.

| Field name | Domain | Array shape | Required data |
| --- | --- | --- | --- |
| `fluid_velocity` | `fluid` | `(T, N, 3)` | Nodal physical fluid velocity |
| `fluid_pressure` | `fluid` | `(T, N)` | Nodal pressure in the common declared gauge |
| `wall_velocity` | `wall` | `(T, N, 3)` | Nodal physical wall velocity |
| `wall_displacement` | `wall` | `(T, N, 3)` | Wall displacement from the reference configuration |
| `ale_displacement` | `fluid` | `(T, N, 3)` | ALE mesh displacement from the reference configuration |
| `interface_motion` | `interface` | `(T, N, 3)` | Nodal interface displacement on the agreed trace, from the reference configuration |
| `interface_traction` | `interface` | `(T, N, 3)` | Optional equivalent nodal traction |
| `interface_force` | `interface` | `(T, 3)` | Optional equivalent total interface force supplied as a resultant |

Save each field under `field_<name>`. Time and node axes follow `times` and the corresponding domain's `node_ids`. Use Cartesian vector component order `x, y, z` in the declared coordinate frame. The interface trace can use its own canonical ID namespace. Its association with the fluid and wall faces belongs in the upstream registration audit.

The metadata object contains these exact keys at each level.

| Object | Keys and types |
| --- | --- |
| Root | `schema_version` (integer `1`), `source`, `registration`, `meshes`, `fields` |
| `source` | `run_id`, `audit_id` |
| `registration` | `coordinate_frame`, `coordinate_unit`, `reference_configuration`, `time_origin`, `time_unit` |
| `meshes` | One object each for `fluid`, `wall`, and `interface`, with `node_id_namespace` and `original_topology_id` |
| `fields` | One object for each supplied field, with `unit` and `definition` |
| `fields.fluid_pressure` | Also requires `gauge` |
| `fields.interface_traction`, `fields.interface_force` | When supplied, also require `surface_configuration` (`reference` or `current`) and `sign_convention` |

All leaf values except `schema_version` are nonempty strings. Use shared strings for the normalized registration, mesh identities, and field semantics. These declarations must match exactly across inputs. The per-run `source` identifies the raw run and its audit. Name the immutable original mesh or region manifest in `original_topology_id` and the canonical ID assignment in `node_id_namespace`. Timestamp schedules must agree exactly in length, order, and values. When the benchmark requires a specific schedule, the producer must attest its completeness against the run manifest.

Before exporting, audit the original mesh/region identity, the native IDs and reordering, the nodal P1 representation, the physical variable and component frame, field units and sign convention, the displacement origin and interface trace, and the timestamps and solver output stage. Keep the evidence referenced by `audit_id`. Use `definition` to identify the shared physical quantity and, for interface motion, the agreed trace or source side. Record the actual common pressure datum or upstream gauge normalization in `gauge`. Any unit conversion, gauge alignment, or timestamp normalization is an audited producer operation. The CLI compares the delivered numerical arrays as supplied.

Supply each optional field in both archives or omit it from both. For traction and force, specify the same action direction in `sign_convention`, the traction measure or force convention in `definition`, and the surface configuration used by the producer. Force also requires an equivalent integration region and resultant definition. Document those decisions in the audit. A supplied P1 traction uses reference-area weighting for the error metric even if the physical traction is defined per current area. The force report uses the vector norm of the supplied resultant and records its components at each time. Traction and force are evaluated independently. A field absent from both inputs reports `NOT RUN`.

## Metrics and probes

At each timestamp, set `e = candidate - reference`. The core integrates `sum(components**2)` for `e` and the reference field using the consistent P1 mass matrix on original reference volumes or areas. For a simplex with `k` vertices and measure `m`, its matrix is `m * (I + 11ᵀ) / (k * (k + 1))`, where `1` denotes the vector of ones. This evaluates the P1 squared norm exactly up to floating-point arithmetic. `absolute_l2` is the square root of the error integral. `relative_l2` divides it by `reference_l2`. `rms` is the absolute L2 norm divided by the square root of total reference measure. RMS and maximum absolute error have the same units as the field. Absolute L2 has field units times the square root of the domain measure units. Relative L2 is dimensionless.

The spatial maximum is the largest scalar absolute value or vector Euclidean magnitude at a node. On a P1 simplex, convexity of the magnitude makes the vertex maximum equal to the maximum over that simplex. The report includes `maximum_node_id`, using the smallest stable ID on ties. A zero reference norm produces `relative_l2: null` and either `zero_reference_zero_error` or `zero_reference_nonzero_error`. The absolute metrics remain available in both cases. Nonzero references use no zero cutoff. Inputs causing unrepresentable metric arithmetic are refused. All field and probe `series` entries follow the top-level `times` array. Input SHA-256 digests and source audit IDs are included for provenance.

Supply a JSON list of probes with unique names. Use a node ID or the IDs of a single cell with barycentric weights in the supplied vertex order. Use audited anatomical or benchmark probe positions when adapting the official runs. The values in this example are manufactured fixture IDs.

```json
[
  {"name": "pressure vertex", "field": "fluid_pressure", "node_id": 52},
  {"name": "interface interior", "field": "interface_motion",
   "cell_node_ids": [252, 240, 209], "barycentric": [0.25, 0.25, 0.5]}
]
```

Weights must be in `[0, 1]` and sum to one within `1e-12`. Accepted weights are normalized to sum to one within floating-point precision. The report records the interpolation weights and reference position, then the reference value, candidate value, signed difference, and error magnitude for each timestamp. Scalars appear as one-element component lists. With no probe file the spatial metrics and peak node IDs are still available at every sample.

## Verification and pending integration

The manufactured suite verifies affine Tet4 pressure and wall fields, a Tri3 vector field on unequal areas, exact node and cell permutations, vertex and interior probes, both zero-reference cases, pressure offsets and tiny nonzero references, optional traction and supplied force, and refusal of malformed or inconsistent inputs. The official svFSI snapshots have also exercised the native path and both reference comparisons. Cross-grid projection and the EONSim production trajectory remain open. Accuracy acceptance requires the separate benchmark evidence and error budget.

With Matplotlib installed, `python -B plot_compare_history.py comparison.json fluid_pressure pressure-history.svg` plots the RMS, maximum, relative L2 and pressure probe histories from a saved comparison report. Use a new output path for each experiment.

## EONSim VTU/PVTU adapter

```text
python -B adapt_eonsim_fields.py --repo <svFSI-Tests> --mesh-maps <official_mesh_maps.npz> --mesh-audit <audit.json> --fluid-pvd <fluid.pvd> --solid-pvd <solid.pvd> --ranks 32 --normalized <eonsim.npz> --run-id <run> --audit-id <audit>
```

The adapter checks both endpoint series, reconstructs the joined EONSim ID map from the audited original domains, checks physical tags and Tet4 connectivity, and verifies deformed coordinates against the original positions and nodal displacement. It reads ASCII and uncompressed raw-appended VTU, including rank pieces listed through PVTU, and checks owner and ghost consistency. Five targeted native-writer fixture tests pass. The production pipe series requires an actual EONSim run and its audit ID.
