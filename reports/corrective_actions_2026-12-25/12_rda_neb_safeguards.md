# RDA/NEB TRIAL, CONVERGENCE, AND EXPORT SAFEGUARDS

**Status:** **RESOLVED** for the identified false-success and invalid-export paths.

**Commit:** `d83133939c5c37f0ee3f53117ec363832846815b`

*Report written retrospectively: 2026-12-25.*

## Problem

RDA/NEB code could select a highest interior image without filtering convergence,
evaluate or accept another step after line-search failure, and return Ok on
maxstep exhaustion in a way that bypassed fallback. Some Objective calls occurred
before geometry safeguards, and nonfinite endpoint/image data could reach export
even when plotting rejected it.

## Cause

Approximate direction-analysis control flow was allowed to resemble converged
optimization, and finite-geometry/output validation occurred too late or not at
all.

## Correction

- Added finite Cartesian trial backtracking and internal-trial validation BEFORE
  Objective evaluation, including per-atom internal-step guards and finite initial
  energy/gradient checks.
- Made maxstep exhaustion an error so existing fallback/retry/error paths run.
- Filtered image selection by convergence and rejected nonfinite energy, q_start,
  q, and reactive values before selection/export.
- Added poisoned-objective, Cartesian/internal maxstep, line-search failure, and
  NaN-endpoint regressions.

## Resolution and verification

Final full suite: 1821 passed, 0 failed, 63 ignored (1884 total), including the
new review regressions. Evidence: [evidence/fix4-full-2.log](evidence/fix4-full-2.log). Independent review
cleared the constrained/NEB indexing and latest TS semantics and prompted the
three RDA corrections above before this run.

## Remaining limitations

Energy-threshold direction-analysis behavior remains an intentional approximate
TS-guess workflow, not proof of a converged saddle. Resulting guesses still
require independent optimization and frequency verification.
