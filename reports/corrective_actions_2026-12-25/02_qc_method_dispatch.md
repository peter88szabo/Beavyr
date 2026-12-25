# QC METHOD DISPATCH

**Status:** **RESOLVED** in the scoped first dispatch correction.

**Commit:** `6090588c718f56aa558dfc04a0600fb62a98a005`

*Report written retrospectively: 2026-12-25.*

## Problem

The general QC panel stored panel.method separately from backend-specific
configuration. Direct xTB, Behemoth, and ordinary PySCF runners could therefore
execute a different method from the one selected and recorded. In the default
PySCF case, the UI could show HF while the config-driven script selected DFT with
the remaining B3LYP functional. Input preview did not necessarily expose the
mismatch because it used the same config-driven path.

## Cause

Method selection updated only part of the configuration, and several dispatch
signatures did not receive QcMethod explicitly. Local geometry searches had some
separate synchronization, so the defect was not generalized to every workflow.

## Correction

- Synchronized general method selections with backend-specific configuration.
- Passed explicit method information through the affected dispatch paths.
- Preserved handwritten inputs and intended DFT functional choices.
- Added direct PySCF correlated-job validation and project restoration checks.
- Added runner, input/script, provenance, and real-engine regression coverage.

## Resolution and verification

The selected method and actual backend configuration were brought into agreement
for the corrected direct paths, and invalid direct correlated jobs were rejected.
The commit was pushed. A separate standalone final log for this first commit was
not preserved; no result is invented here. The immediately following dispatch
hardening commit ran the combined final suite: 1772 passed, 0 failed, 62 ignored
([evidence/fix1b-final-suite2.log](evidence/fix1b-final-suite2.log)). [Report 03](03_qc_dispatch_pyscf_validation.md) records that follow-up and its own
validation in detail.

## Remaining limitations

[Report 03](03_qc_dispatch_pyscf_validation.md) was still required for additional invalid combinations, stale PySCF
artifacts, and failed-optimization Hessian handling. Native-engine coverage is
opt-in and does not prove every backend/method combination.
