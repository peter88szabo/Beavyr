# SHARED PROCESS MODULE AND FOCUSED CLIPPY CLEANUP

**Status:** **RESOLVED within the requested maintenance scope; verification complete**.

**Commit:** `5e575fd64bedeba713f6d305e4754ff9c655bc50` (source, report, and evidence; pushed to `origin/master`).

**Baseline:** `8ce3655f783be30d2a48bc1a5102b4850b7090de`

*Report date: 2026-12-25.*

## Problem

Two maintenance items remained from the code review:

1. `src/vibronic/process.rs` was compiled once through `vibronic` and again through a `#[path]` inclusion in `qchem_panel/mrcc_job.rs`, triggering Clippy's `duplicate_mod` lint and creating two module instances of the same process runner.
2. The focused Clippy baseline failed with nine binary errors and eleven test-target errors. These covered `drop_non_drop`, three `possible_missing_else` UI constructs, misplaced or separated doc comments, and the duplicate module. `SymEigen3` and `symmetric_eigen3` also produced two production dead-code warnings.

## Cause

- The process runner had been reused through a file-path module inclusion rather than a single shared module.
- Several egui closures compressed independent `if` statements onto one line, producing ambiguous `}if` constructs and making button behavior difficult to review.
- Some doc comments were separated from their items by blank lines; others described obsolete functions or were attached to the wrong function.
- A test used `drop(frame)` on a closure that does not implement `Drop`.
- The validated symmetric eigensolver is retained as a numerical reference but is not currently called by production code.

## Correction

### Shared process runner

- Moved `src/vibronic/process.rs` to `src/qchem_interfaces/process.rs` without changing its implementation.
- Registered it once as `pub(crate) mod process` in `qchem_interfaces`.
- Re-exported that module inside `vibronic`, preserving all existing `super::process::run` and `super::process::directory` call sites.
- Replaced the MRCC `#[path]` inclusion with `use crate::qchem_interfaces::{mrcc, process}`. Existing MRCC tests receive the same import through their established `use super::*` pattern.

### Focused Clippy cleanup

- Removed the no-op `drop(frame)` from the peptide-builder test; the complete test passed without it.
- Manually formatted the three flagged UI blocks in `polarizability.rs` and `reactivity.rs`, preserving their button behavior while making independent `if` statements explicit.
- Moved the atom-selection documentation to `set_selected_atom`, replaced obsolete scan-wrapper comments with accurate helper documentation, removed an orphaned attach-test comment, joined the input-generation doc paragraph, and removed the blank line before `symmetry_number_window`.
- Retained `SymEigen3` and `symmetric_eigen3` with two narrow `#[allow(dead_code)]` attributes and an explicit rationale: production currently uses `Svd3`, while the symmetric eigensolver and its analytical tests remain an independent numerical reference. No numerical implementation was changed and no module-wide allowance was added.
- Reverted incidental `rustfmt` edits in related plot/render files. Only the requested source files remain modified.

## Resolution and verification

- **Shared-module compile:** `cargo check --all-targets` passed in 22.98 s.
- **Focused Clippy:** the baseline exited 101; the final run exited **0**. The final log contains no `duplicate_mod`, `possible_missing_else`, `drop_non_drop`, `empty_line_after_doc_comments`, targeted `SymEigen3` dead-code warning, or error summary.
- **Targeted runtime tests:** **16 passed, 0 failed**:
  - one MRCC companion-process cancellation test;
  - all 11 `numerics::svd3` tests;
  - all four `optimizer::scan` tests.
- **Complete suite:** **1,924 passed, 0 failed, 63 ignored** out of **1,987 tests**, in 29.29 s—matching the preceding baseline.
- **Independent review:** no concrete high- or medium-severity issue was found. The reviewer explicitly confirmed the shared visibility/imports, MRCC test import path, vibronic re-export, UI behavior preservation, and narrow eigensolver allowances.
- **Whitespace:** `git diff --check` passed.
- **Formatting debt remains open:** global `cargo fmt --all -- --check` changed only from **1,455 hunks / 25,790 lines** before to **1,452 hunks / 25,765 lines** after. This task was not a global formatting cleanup.

All compilation and test commands used CPUs `0-3`, `CPUQuota=400%`, `MemoryMax=8000000000` bytes, `CARGO_BUILD_JOBS=4`, `CARGO_INCREMENTAL=0`, and one test thread. No intentional Behemoth/MarXus job was stopped or modified.

## Evidence

| Evidence | Result |
|---|---|
| [Shared-module cargo check](evidence/maintenance-cargo-check.log) | All targets compiled; only the pre-existing unused-import and eigensolver warnings remained at that stage. |
| [Focused Clippy baseline](evidence/maintenance-clippy-baseline.log) | Original failed baseline, retained for comparison. |
| [Final focused Clippy](evidence/maintenance-clippy-final.log) | Exit 0; all requested focused findings cleared. |
| [Targeted tests](evidence/maintenance-targeted-tests.log) | 16/16 passed. |
| [Complete test suite](evidence/maintenance-full-tests.log) | 1,924 passed, 0 failed, 63 ignored. |
| [Formatting comparison and integrity](evidence/maintenance-format-comparison.log) | Before/after formatting measurements, `git diff --check`, and byte-for-byte evidence `cmp` checks. |
| [Report validation](evidence/maintenance-report-validation.log) | All local Markdown links resolve, required sections are present, and no `.txt` reports exist. |

All five copied log files matched their final run files byte-for-byte.

## Remaining limitations

- Global formatting and strict-Clippy style debt remains open. The final focused-Clippy log still contains the project's pre-existing style warnings; no blanket allowances or CI gate were added.
- Only the three flagged UI blocks were reformatted. Other compressed UI code was outside this task's scope.
- The two eigensolver allowances are intentional and documented. They should be revisited if the reference implementation is removed or adopted by production code.
- Sixty-three designated GPU, legacy, timing, and external-engine tests remain ignored. No native MRCC calculation or new external-engine validation was required for this behavior-preserving maintenance work.
- No scientific algorithm, numerical conversion, or calculation-result parsing was changed.

## Commit

Source commit: `5e575fd64bedeba713f6d305e4754ff9c655bc50` (`Share process runner and clean focused Clippy findings`). It was pushed to `origin/master`; at push verification, local HEAD, `origin/master`, and `git ls-remote origin refs/heads/master` all matched that hash. This Markdown-only follow-up records the resulting hash in this report and [`00_INDEX.md`](00_INDEX.md).
