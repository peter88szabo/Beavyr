# CONSTRAINED OPTIMIZER ACCEPTANCE AND CONVERGENCE

**Status:** **RESOLVED** for the reproduced false-convergence path.

**Commit:** `d83133939c5c37f0ee3f53117ec363832846815b`

*Report written retrospectively: 2026-12-25.*

## Problem

Constrained optimization accepted trial steps without an adequate line search and
omitted constraint residuals from general convergence criteria. A recorded
before-fix regression accepted an uphill energy change from 9 to 3969 and returned
converged=true while an angle target remained unmet.

## Cause

Trial acceptance and convergence were based too heavily on optimizer step/energy
behavior; feasibility of the requested constraints was not consistently required.

## Correction

- Added safeguarded trial acceptance/line-search behavior and finite-step checks.
- Included constraint residuals in convergence decisions and reported initial-
  residual stalls as nonconvergence rather than false success.
- Added regressions for uphill acceptance, unmet targets, and constrained paths.

## Resolution and verification

The original divergent case is preserved in [evidence/fix4-constrained-before.log](evidence/fix4-constrained-before.log).
After the correction, all four focused constrained tests passed
([evidence/fix4-constrained-after-2.log](evidence/fix4-constrained-after-2.log)). Final full suite: 1821 passed, 0 failed,
63 ignored (1884 total), [evidence/fix4-full-2.log](evidence/fix4-full-2.log).

## Remaining limitations

An Ok return from the low-level driver does not by itself prove feasibility.
Callers and users must still inspect the returned residual, converged flag, and
message, especially for an initially infeasible or stalled constrained problem.
