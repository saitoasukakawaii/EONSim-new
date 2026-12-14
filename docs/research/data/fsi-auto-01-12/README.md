# Independent FSI evidence and ASYNC interface

## FSI-08 · 2026-12-14 · Explicit Schwarz leaf

Skip GAMG-only option injection for an explicit ASM leaf. Reuse the
collective vote to reject inconsistent LU/ASM requests. Check
verify_pc_plan on 1/2/4 ranks and separate the monolithic RAS control
from the frozen spectral diagnostic. No change to the production default.

## FSI-07 · 2026-12-14 · Rigid-mode Schwarz residual correction

With rigid_ras, form E Q through E^4 Q for E = I - BA from constrained
rigid seeds Q and restricted Schwarz B. Reorthogonalize twice and project
onto at most 24 directions. Refresh on numeric setup. Reject whole-domain
patches. Only the projected solve is replicated. No default change.

Slurm 1213 and 1215, 397c1432, 1027 unknowns, four steps and 2+2 restart
on 1/2/4 ranks, eight patches with overlap two and local LU. Independent
residual ratios below 0.494. Continuous Krylov totals 386/436/536.
1214 rejected strict two-rank rollback parity with fluid GAMG, last step
107 vs 106. Investigate fluid leaves. No performance qualification.


## FSI-03 - Selected linear operator evidence

Use -linear_operator_step N with -linear_evidence_prefix and optionally
matching -fsi_weak_form_step N. Keep the original PETSc four-vector record.
Require every rank's .rows file and the final .petsc marker. EONSimRows1
stores global size, local half-open range, P alias flag, local initial guess
then J rows and distinct P rows as row, count and column/value pairs.
Only assembled unscaled equations without late guess plugins are eligible.
P describes the KSP matrix, not the internal preconditioner factors.
Historical four-vector archives remain incomplete.

## FSI-14 · 2026-12-14 · Swept Tet4 balance

Check signed determinant Bernstein coefficients before integrating moving
face flux over linear segments. Uniform dilation gives 7 versus 6.75 with
midpoint quadrature. Run tests/test_async_fsi_stage_geometry.py. This
diagnostic does not certify the generalized-alpha trajectory or MASS_LIMITS.



## FSI-19 - Reuse the initial Jacobian policy vote

Retain the collective permission in the nonlinear workspace. A successful
reuse already requires unchanged options on all ranks. Save one policy
Allreduce on each retained Schur solve. Neither a tangent nor an acceptance
decision crosses the solve boundary. Keep the configuration safety check.
Exercise a single-rank veto, unchanged veto, removal and subsequent reuse.

## FSI-01 · 2026-12-14 · ALE block derivatives

Separate velocity, pressure and mesh directions and output rows in
verify_fsi_element. Record three central difference scales, gate the
original step and retain the combined regression. Global constraints,
solid interface and history assembly require separate tests.

## PC-II B · 结构单层与局部聚合

PC-II B（2026-12-13）a073278d 在 1111 通过 1/2/4 秩回归，1113 实际结构误差刚体投影范数比 0.9084。1114 rigid 和 1122 restart 60 均首校正触顶，1116 复核原门槛未过。1121 检查结构主块与消元响应。新增 -pc_plan_solid_modes aggregate，仅未缩放 physics；保持默认关闭，不作性能推荐。 1124 和 1126 的四秩单层 GMRES 发生 breakdown。仅对各秩一致确认的可逆数值对角阵用精确对角逆。非对角粗层仍用 GMRES。1131 的 1/2/4 秩回归通过。1133–1137 的 55 行聚合粗层能重现刚体方向，但外层仍触顶。点平滑器不再注入无效 ASM 子选项。 b50918e9 在 1139 通过 1/2/4 秩，1141 未消费选项归零，真残量仍未达标。


## FSI-11 · 2026-12-14 · Packed nodal Schur read map

Store compact node groups in one private vector and reserve the exact
COO pattern size. Preserve the plan, collective coverage validation and
fresh numerical inversion. Check verify_pc_plan on 1/2/4 ranks including
partial groups, empty owners and singular updates. Timing remains unmeasured.

## PC-II A · 冻结方程重放

a444a738 在 Slurm 1117 通过直接脚本回归，与 1109 输出一致。1075 和 1106 首次 J、b 字节相同。原结构方案 100 次触顶，局部算例整块 LU 八次残量比最高 0.496394。未恢复 P、初值或许可计时。


## FSI-17 / FSI-18 - Two adjacent correction directions

Optional -nonlinear_step_predict_history 2 with a positive prediction
ordinal. Reapply the current Jacobian, use two projection passes and
discard dependent history. Recheck the original residual. Preserve the
single-direction default and existing retry and context invalidation.
Slurm 1239 motivates a first-correction experiment. No timing claim.

## FSI-13 · 2026-12-14 · Incremental M94 diagnostic

Use invariants of the displacement gradient to avoid subtracting unit
determinants. Jobs 1175–1176 isolated the expression on eight B80 cells.
Check the standalone function against a 70-digit direct law. Keep the
original FP64 failures, solver and qualification paths unchanged.

## PC-II D · B80 舍入归因

b5f440bf 在 1115 通过 19 项回归，旧字段与 1071 一致。行 93410 在阶段位移舍入出现显著放大，单元 43544 的 M94 偏差最大。1.14925、1.29383 两处 FAIL 均保留。 关联结构证据 431bc885 的 1146 多秩回归通过，1148 仍触顶。1150–1152 在 100 组小例真实结构输入上验证前后平滑和 24 维粗校正，局部基底加一层重叠后仍有 8 组残量未收缩。未推广。


## FSI-10 / FSI-12 - Reuse the lower velocity response

Experimental nodal_correction in the unscaled physics split. Apply LOWER
once, then subtract H B p from the velocity in the PREONLY fluid result.
Reuse the current nodal inverse and reacquire B after numeric updates.
Reject FULL and auxiliary solves. Slurm 1230 found two velocity actions
per outer step even with an independent FULL upper solve. Validate this
replacement with per-object counters and independent residual replay.

## FSI-06 · 2026-12-14 · Local constrained interpolation

Preserve coarse moments by solving in the patch constraint nullspace. Job 1161
reproduced 1157 and reduced noncontracting RHS counts from 6/2/0 to 0/0/0
on one 357-row block (1113/1134/1141). Relative solution errors were
0.08480/0.10938/0.12562. These are Python diagnostics with a frozen
partition. Check the optional C++ setup kernel with verify_monolithic_fsi_mg
before PETSc integration. MPI and production speed remain untested.

## FSI Block PC 验证进展 · 2026-12-13

Slurm 1104–1106 cover the small fixture, rollback and independent linear residuals. No production timing authorization. [PC-01～18](../../../development/FSI_PC_8W.md)


## FSI-07 · 2026-12-14 · Frozen structure PETSc regression

The optional verify_pc_plan -pc_test_frozen_spectral replay reads the fixed 357-row
block, 24 moment-preserving modes and 300 RHS via fsi_spectral.py.
Job 1193 passed the prototype at 1/2/4 ranks with one residual restart
inside the shared 100-iteration cap. Keep the negative controls 1187–1192.
Eight overlapping local factors reached 307 rows. This is a small
algebraic diagnostic, not evidence for production scale or FSI acceptance.

## PC-II D · ALE 阶段几何

84ecad4f 在 1120 对 204705 个四面体与 38214 条压力行复核 B80 瞬时关系。末态体积导数与面通量差峰值 3.60e−20。跨时间步质量预算仍待独立审查。

## FSI Block PC 初始记录 · 2026-12-13

Development evidence only. The new Block PC candidates have no timing authorization. Existing signed scopes remain unchanged. [PC-01～18](../../../development/FSI_PC_8W.md)

## Historical and fresh work

The continuous 80-step controls are R865, A862, B863 and C864. They share
source baseline `c75fecabdbc7e1d837805652980cbedf74de1af9`, Open MPI compatibility
tree `c6c54f0c41899eed56727f503547c85e4235b0f8`, ELF
`fb227117f68963b4b64f09d8974dda42473ccaa5bac409bd97eb951ef1984a43`,
PETSc 3.23.7 Release, Open MPI 4.1.8 and 32 MPI ranks with one thread each.
The configured YAML SHA-256 is
`ea4b3625b427c1f6c47c1721cbf89e68d524b9e34a55758495f3451fe485b728`.
The audited input partition manifest SHA-256 is
`5ae4c77643a0e2a60b9dfc5e2c7d81fb0625b8639fdefa252a9f5da5169344e4`.
Map 823 authenticates a reference set of 32 shards. The historical job logs lack their own authenticated shard digests.

The capture ELF
`4ac267c6ef0b7c35c0dd3ea2f2addf8f6d5386fbb9dc94d29db34d63d8a326c6`
is from effective tree `94e8746dadc0b6905f4a54e6a13be617bc02bbb4`.
A868, B869 and C870 have 18 independently reassembled anchor corrections per
arm, at steps 1, 13, 40, 51, 64 and 80. R916 has 240 archived original four-Vec
returns. The fourth Vec is the DUT operator action. The older full-domain
direct weak-form anchors also have a separate first-source identity. Each scope
belongs to the exact job and original archive inspected.

The historical findings remain scoped to their original runs. The four
strict historical requests are BLOCKED for automatic reuse because each
job lacks a pinned shard inventory. Reopen originals for the checks
that do not require that provenance. Jobs 941_0 through 941_2 are eligible
for REUSE solely for the effective restart setting on their exact identities.
A candidate needs RUN only
when its relevant identity or explicitly needed capture changes and fresh
inputs are ready. A clean Git commit change alone triggers no work. Historical
timing must remain separate from a newly built ELF, a heavy-capture run, or
a segmented restart run.

## ASYNC contract

```json
{
  "kind": "external",
  "command": ["{python}", "{root}/scripts/workflow/fsi_external.py", "{work}", "{verdict}",
              "--repo", "{root}", "--spec", "{inputs}/@run@.json", "--assets", "{inputs}"],
  "timeout_s": 600
}
```

The timeout is an example for a small replay. Budget full weak-form/CSR
qualification in the allocation according to a measured first-step rehearsal.
Python needs NumPy, SciPy and h5py for the full profile. Submit the spec and
reference assets through ASYNC's pinned inputs. The verifier reads the attempt
and writes only the fresh verdict. The ASYNC worker reseals/verifies the
original archive before accepting a result.

Every spec has `schema: 1`, `profile`, `config` and an `asset_sha256` map
from asset-root relative filenames to byte SHA-256. Offline profiles also
require an independently pinned `raw_sha256` map. The supported profiles are:

| Profile | Evidence and PASS scope |
|---|---|
| `four_vec` | `config.captures` and `config.rows`. Read real PETSc state, RHS, returned correction and DUT action. Recompute the original residual bound. |
| `weak_form` | `config.capture`, `config.bundle` and pinned asset `config.settings`. Run the existing QUAL-01 full-domain independent weak form with complex-step direction and CSR. |
| `signed_power` | Candidate and reference prefixes, physical `step`, `time`, `dt` and `ranks`. Every original per-rank terms/sums pair is checked. Replay uses exact sums of the stored binary64 products. |
| `svfsi_frozen` | `config.capture_dir` and `config.calls`, for example `[["FS",4]]`. Invoke the QUAL-02 original frozen solver reader. Native status, owner-only residual and fixed component checks stay separate from endpoint eligibility. |
| `pipe` | Fixed-step stage checks described below. Release requires the complete authenticated stage including endpoint and reduced state checks. |

PASS/FAIL/BLOCKED use exit codes 0/1/2 and matching JSON with a `profile`
field. The command above defaults to `pipe`. For an offline replay, supply
`--profile` with the exact diagnostic profile in the spec. Keep the default
invocation for physics-dependent stages.
Malformed or missing originals produce BLOCKED. Measured violations
produce FAIL. Scalar history and successful process returns cannot release
a scientific gate.

The pinned inputs and worker-sealed manifest authenticate the bytes used
by this adapter. The QUAL Python readers are supplied by the audited
`--repo` checkout. The official generator expands `@run@` into the ASYNC case ID.
The full verifier independently assembles the accepted endpoint residual
and checks the stored reduced state including ghosts against the physical
solution and row layout. Historical 862 step 1 exercises the latter check.
Run `python -B docs/research/data/fsi-auto-01-12/replay_reduced.py ARCHIVE862 PART32 MAP823`
with the independently registered partition and row map. A complete
end-to-end production release remains blocked by the inputs listed below.

### Full official stage inputs

- Spec `identity` carries case, source SHA, relevant source tree or SHA-256,
  ELF, YAML, both meshes, partition manifest, dependencies, ranks/threads,
  binding, exact solver options, initial-state identity, output protocol,
  step bounds, dt and protocol. `async_case_id` binds the result to the
  planned ASYNC ID.
- `config.effective_args` is the ordered argument tail after the executable.
  Use `@work@`, `@assets@` and, on resumed stages, `@predecessor@` for
  the actual attempt, asset and prior checkpoint-generation directories.
  `solver_option_indices` identifies positions in this tail corresponding
  to the locked solver options.
- `config.inputs` supplies `yaml`, `partition` (directory),
  `mesh_inputs` keyed by the lock's two mesh names, `dependencies`
  (build/runtime receipt), `official` (root of the original svFSI deck/mesh)
  and `rows_and_mesh` (canonical NPZ containing `free_row`, `xyz`,
  `fluid_tets`, `solid_tets`, `pressure_faces`, `pressure_parent`).
  Pin every original partition shard and the complete official mesh.
- The sealed attempt contains `launch.json`, `run.exit`, `solver.stdout` and
  `audit-index.json`. The index is keyed by step. Each entry points to its
  `lumen`/ `wall` PVTUs, `checkpoint` generation (or v3 pointer directory),
  `snes_state`, `snes_residual`, `power_prefix` and ordered `corrections`.
  Each correction has `capture` and `bundle`. The raw SNES streams for each
  physical step contain the initial state/residual, one record per Newton
  update, and the final accepted state/residual. State and RHS at each
  frozen correction must match the respective SNES record. Every native
  checkpoint shard and all raw VTK pieces are checked.
- Each matching `config.reference_steps` entry points to the original
  EONSim native `lumen` / `wall`, pinned svFSI `svfsi` VTU, reference
  `power_prefix` and pinned per-step `weak_settings`. A continuation
  also pins `config.predecessor` with its PVTUs and checkpoint pointer.
  Register six historical relative L2 benchmarks under
  `cross_max_relative_l2` and a physically justified, pre-registered
  `mass_interval_abs` in native volume units. The mass diagnostic integrates
  ALE-relative P1 flux along the endpoint-interpolated path and compares
  it to the native volume change. The sharp velocity/displacement tie is
  checked directly from the registered interface.

## Minimum next window

A fresh assembled physics Block PC/nodal Schur cold run of one step to
`0.0001` is the least physical workload that exercises the new capture
contract, with the official deck, matched `part32`, 32 ranks, core binding
and one thread. Capture requests signed operands for all accepted steps. The
first-stage wrapper must prepare the canonical zero predecessor, produce
the attempt index, and split multi-step SNES streams by physical step for
later stages. The producer-side normalizer is still missing.

Historical native R865 and svFSI772 can independently reference the new
fields. They cannot serve as a new-build R timed leg. The archived 32-rank
signed operands currently verified for R/A are at steps 13, 51, 64 and 80.
A strict step-1 cross-run power PASS still needs independently verified
R/reference signed operands at step 1 or a separately specified gate with
an authenticated reference scalar. The latter requires an explicit scope
decision, and this adapter currently requires original signed terms on both
sides. The current historical protocol does not establish a numerical
interval-mass limit. Register one from the protocol or qualify the one-step
run as diagnostic until that limit is established.

Do not make the A1 diagnostic a predecessor for the 2–4 step phase.
If new-build path qualification is actually requested, first qualify
the corresponding A1 attempt. A formal matched new-build solver or
performance comparison needs its own same-build controls and receipts.

## Local reproduction

Run `python -B tests/test_async_fsi_external.py` from the repository root. The tests
use local fixtures and need NumPy and h5py.
`replay_qual_originals.py` contains offline entry points `registry`,
`replay`, `power` and `fields`. Use an empty output directory for replay
receipts. The registry generator checks archive custody for the four historical controls only.
Keep that output separate from the merged registry containing the 941 receipts. Historical solver planning
`REUSE` still requires authenticated, explicitly scoped prior acceptance.
Keep original archives and private paths/specifications outside Git.

## Offline receipt review

- 868/869/870 each have six archived DUT action checks marked PASS.
  Their maximum gate ratios are about 0.98217. These receipts cover the
  returned action and original RHS. The handoff separately reports
  independent weak-form anchors.
- Job 752's `verified` receipts give FS1 PASS (0.99958 of the explicit
  limit) and FS4 FAIL (1.14143). The earlier top-level receipts record
  BLOCKED on the capture inventory. Preserve both outcomes and the native
  failure. FS1 is a call-level result.
- The four A/R signed-power receipts at steps 13, 51, 64 and 80 pass
  the mixed gate and the fixed absolute screen. The largest absolute
  difference is `1.02445e-8` at step 51.
- Job 862 step 1 shows a maximum native-field gate ratio of `0.003003`
  against 865 and zero registered interface jumps. The six comparisons to
  772 and signed interval mass defect `-3.50717e-11` are reported as
  diagnostics in that receipt. There is no full-stage verdict.

The historical registry checks the signed summary, its input hashes and matching original files. Cross-code fields and full independent reconstruction remain separate scopes. Private archives are required to regenerate the receipts.

PC-II C/D（2026-12-13）新增路径 A 独立 GAMG 回代与 nodal_upper 的身份核验，要求固定主速度、预登记协议和实际 shell。仅结构检查，站点禁筛，未签发资格。

## FSI-09 - 2026-12-14 - Per-object Krylov totals

Read the PETSc object ID and total iterations in existing rank reports.
Difference totals only within one process lifetime and object ID. A shared
Schur velocity KSP includes its other uses. Do not add totals across ranks
or treat Krylov steps as timings. Verify against four successive solves
with changing numeric values in verify_pc_plan.
