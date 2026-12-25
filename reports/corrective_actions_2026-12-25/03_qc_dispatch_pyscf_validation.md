# QC DISPATCH AND PYSCF RESULT VALIDATION — FOLLOW-UP

**Status:** **RESOLVED** in the scoped follow-up.

**Commit:** `f6a11a9ec714fe42a24e31178ab9ef818b66eeba`

*Report written retrospectively: 2026-12-25.*

## Problem

Review of the first dispatch fix found remaining ways to accept inconsistent or
stale scientific results: invalid method/backend and DFT/HF combinations across
UI, project restore, direct and local dispatch; ambiguous custom input for
multi-geometry workflows; nonfinite PySCF energies; stale job artifacts; and
Hessian generation after a failed geometry optimization.

## Cause

Validation was distributed across UI and runner paths rather than enforced at all
boundaries. Output freshness and optimization success were not consistently
required before downstream analysis.

## Correction

- Rejected invalid method/backend and DFT/HF combinations at UI, restore, direct,
  and local boundaries.
- Preserved custom input where valid or rejected it explicitly for incompatible
  multi-geometry workflows.
- Required finite PySCF energies and current-job artifacts.
- Invalidated stale outputs and blocked Hessians after failed optimization.
- Added fake-runner, real-engine, and finite-difference regressions.

## Resolution and verification

Full capped all-target suite after the follow-up:
1772 passed, 0 failed, 62 ignored (1834 total), exit 0.
Evidence: [evidence/fix1b-final-suite.log](evidence/fix1b-final-suite.log) and [evidence/fix1b-final-suite2.log](evidence/fix1b-final-suite2.log).
The independent follow-up review subsequently confirmed the remaining findings
closed. The commit was pushed and local/remote heads were verified at the time.

## Remaining limitations

The suite does not run every optional native backend. Successful narrow engine
checks are not universal validation of all method/backend combinations.
