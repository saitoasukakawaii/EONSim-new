# FEM-GEN-11 validation evidence — public summaries

## Source delivery and later archival

PR [#106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) merged the
GEN11 source as `008b580de52b711be246fd3cde7d1e78743e5f8e` at
**2026-12-07 12:12:38 UTC / 20:12:38 Asia/Shanghai**. Its tree is
`77562c0d44d6ae5109869e72a135c3c464631e9c`, identical to validated source head
`4dabe326d902c11a42710c30e3f51e9f3773c862`. Production was uploaded first as
`19b679f44976520397b4040b26775b02dfabd93f`.

The documentation and evidence had been prepared locally but were not included
in PR #106. FEM-GEN-12 archives these public summaries in
[PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107). The original
status remains in `validation.json` as `historical_status`. The original
source-CI evidence remains
[run 47813343767](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47813343767).
Archiving does not rerun or relabel numerical checks. PR #107 separately checks
the website and draft isolation; this directory does not claim that a complete
website build passed for the previously omitted GEN11 documentation. The
knowledge article remains an unpublished draft.

## Public-copy policy and provenance

Original records remain unchanged in the local development archive. This public
copy contains structured numerical and restart results, source identities,
acceptance summaries and a compact audit of the already-public GitHub Actions
run. Full local stdout, command-log bundles and local logs are omitted. Complete
environment inventories and large CI inventories, command projections, JUnit,
dashboard and log documents are also omitted. The original public CI run is
linked above. The public [dependency lock](../../../../environments/petsc-3.23.7-linux-64.lock)
remains the reproducible dependency source; its original SHA256 is retained.

Internal absolute paths are replaced with stable placeholders such as `<REPO>`,
`<BUILD>`, `<BASELINE_REPO>`, `<BASELINE_BUILD>`, `<DEPS>`, `<DEPS_ROOT>`,
`<PACKAGE_CACHE>`, `<WORKSPACE>`, `<USER_HOME>`, `<CI_REPO>` and `<CI_BUILD>`.
They describe path roles and are not literal runnable paths. Host metadata,
redundant command arguments and failure stderr/traceback transcripts are removed.

[public-copy-audit.json](public-copy-audit.json) records every original file's
SHA256, whether it was omitted, the public-copy SHA256 when present, and fields
removed. Numerical values, acceptance/rejection outcomes, exit codes, failure
counts, source commits, binary hashes and original artifact digests retain their
original meanings. Historical digests identify unchanged local originals; the
public-copy audit identifies the published bytes. Historical raw-log names are
provenance references, not downloadable files in this public directory. These
summaries are not presented as byte-identical copies of the original logs.

## Retained evidence groups

- [validation.json](validation.json) separates local attempts, remote source CI,
  later source merge and this archival operation.
- [environment.json](environment.json) retains Release/PETSc qualification,
  source and binary identities, lock digest and runtime result, without a local
  package inventory or host/build details.
- [numeric.json](numeric.json) records the first successful 10-scenario,
  20-command independent GL5/endpoint check. Structured numerical values and all
  command return codes are retained; arguments and stdout remain local.
- [example.json](example.json) records the unchanged mixed-mesh YAML on MPI2.
  [verify-example.py](verify-example.py) is the original auxiliary reader with
  local paths replaced, not a newly executed numerical check.
- [restart-summary.json](restart-summary.json) separates three failed local
  fixture/diagnostic attempts from the successful remainder and actual GEN10
  compatibility probe. The effective local target is 101 distinct records and
  127 conforming commands assembled from a successful prefix plus disjoint
  remainder, not one complete local successful invocation. The individual
  structured attempt records preserve numerical comparisons, original failed
  statuses and all return codes; full command/stdout bundles remain local.
- [restart-fixture-audit.json](restart-fixture-audit.json) records an earlier
  read-only fixture-construction audit, without another solver invocation.
- [selection-audit.json](selection-audit.json) records preservation of the old
  154 catalog entries and 174 rules, the actual 156-test inventory count and all
  selection-unit attempts. The final 38 checks passed; the failed intermediate
  assertion remains recorded.
- [ci-source/review.json](ci-source/review.json) summarizes reconciliation of the
  original source workflow: 106 required CTests actually passed, with 0 reused,
  failed, skipped or timed-out tests, plus 70 Python checks. The new numerical
  gate completed 10 scenarios / 20 commands; the complete restart gate passed
  101 records / 127 commands in one remote invocation. Original artifact sizes
  and digests are retained without republishing the full CI documents.

## Counting and scope

Original local Runner records total 340 commands: 20 numerical, 2 real-example,
296 restart attempts/remainder and 22 cross-version commands. The latter
comprise 14 EONSim calls and 8 h5dump calls, giving 332 EONSim calls overall.
Expected negative exits count as conforming only when the expected diagnostic
and preservation checks pass. Three mismatches remain failed; repeated
successful prefixes are not additional target coverage.

The P1/Q1 mixed example has spatial error relative to the continuous layered
solution. The discrete-FE agreement and continuous error remain separate.
No performance, multi-node, Debug, old-PETSc or local full-suite qualification
is implied. Replay uses the checked-in numerical scripts in the locked
PETSc 3.23.7 Release environment and a fresh empty work directory.
