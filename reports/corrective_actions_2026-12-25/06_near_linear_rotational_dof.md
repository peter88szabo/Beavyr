# NEAR-LINEAR ROTATIONAL DEGREE COUNTING

**Status:** **RESOLVED**.

**Commit:** `c9e23cf7a5eb611b17db91730dcf77cacdf2562c`

*Report written retrospectively: 2026-12-25.*

## Problem

The first inertia correction used ZERO_TOL=1e-10 as a molecular-linearity test.
That conflated an eigensolver off-diagonal tolerance with physical rank and
erased a resolved small principal moment. For xyz=[(-1,0,0),(1,0,0),(0,1e-5,0)]
Angstrom with masses [1,1,1], the old result was brot=[0,8.`4288145929`,
8.`4288145926`] and Urot=0.`0009441848676` Eh instead of the nonlinear 1.5RT value
0.`0014162773015` Eh.

## Cause

An absolute numerical zero threshold was used to decide the physical number of
rotational degrees of freedom, so a small but resolved moment could be discarded.

## Correction

- Replaced the absolute molecular-linearity cutoff with a normalized numerical-
  rank bound: 16*3*n_atoms*f64::EPSILON.
- Added rejection of nonfinite inertia scales.
- Added the reviewer geometry, an exactly linear arbitrarily rotated control,
  and integrated thermochemistry DOF regressions.

## Resolution and verification

Focused suite: 37 passed, 0 failed.
Full suite: 1787 passed, 0 failed, 63 ignored (1850 total).
Real one-core ORCA thermochemistry: 1 passed in 1.69 s, remaining within the
established rotational/energy tolerances.
Evidence: [evidence/fix2b-focused.log](evidence/fix2b-focused.log), [evidence/fix2b-full-suite.log](evidence/fix2b-full-suite.log), and
[evidence/fix2b-orca.log](evidence/fix2b-orca.log).

## Remaining limitations

Near-linear rank classification necessarily has a numerical tolerance. The new
bound is scale-aware and tested, but exceptionally borderline structures still
require scientific inspection rather than blind interpretation.
