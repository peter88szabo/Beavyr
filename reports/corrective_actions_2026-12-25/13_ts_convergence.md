# TS CORE CONVERGENCE AND FINAL-HESSIAN VERIFICATION

**Status:** **RESOLVED** for the core result invariant.

**Commit:** `d83133939c5c37f0ee3f53117ec363832846815b`

*Report written retrospectively: 2026-12-25.*

## Problem

The core transition-state result could report converged=true from stationary
energy/gradient/step criteria without requiring a final Hessian and exactly one
negative mode. A stale pre-step mode count could be used when final_hessian was
false. The main QC panel already independently required a final Hessian and one
negative mode, so this was a core API/invariant defect, not a claim that the main
panel necessarily accepted every bad TS.

## Cause

Stationarity and saddle-order verification were separate optional checks, but the
core converged flag did not require both.

## Correction

- Required opts.final_hessian AND result_negative_modes==Some(1) for raw TS
  converged=true.
- Prevented a pre-step/current count from substituting for final-Hessian
  verification and retained an explicit stationary-but-unverified message.
- Added positive-saddle tests with and without final Hessian and a stationary-
  minimum rejection test.

## Resolution and verification

Final full suite: 1821 passed, 0 failed, 63 ignored (1884 total), including the
new TS semantics regressions. Evidence: [evidence/fix4-full-2.log](evidence/fix4-full-2.log).

## Remaining limitations

Exactly one negative mode at the final Hessian is necessary for the implemented
first-order-saddle check, not a guarantee of chemical reaction-path correctness.
TS guesses and endpoints still require scientific inspection and independent
verification.
