# RANK-DEFICIENT SVD AND KABSCH SUPERPOSITION

**Status:** **RESOLVED** for the identified rank-deficient orthogonalization defect.

**Commit:** `1ad7dd8f6580577de6700b0b84b42ce7e94da142`

*Report written retrospectively: 2026-12-25.*

## Problem

The old SVD formed A^T A and completed missing singular vectors with fallback
unit axes that were not orthogonalized against all existing columns. Kabsch
consumed those vectors directly. For mobile points +/-L*(1,1,1)/sqrt(3) and
reference points +/-L*e_x, the resulting U was nonorthogonal and aligned RMSD was
L/sqrt(3) instead of zero (apart from rounding). Existing tests covered planar
rank 2 but not this arbitrary rank-1 case.

## Cause

Forming A^T A squared the condition number, and rank completion did not enforce
orthogonality against every previously accepted column.

## Correction

- Replaced the fragile A^T A route with scaled one-sided Jacobi orthogonalization.
- Added two-pass modified Gram-Schmidt completion against all previous columns.
- Added deterministic rank 0/1/2/3, rotation/reflection, scale, arbitrary
  rotation/translation, rank-1 Kabsch, and coincident-point regressions.

## Resolution and verification

Focused runs passed 11 SVD tests and 14 Kabsch tests. The combined full suite for
the same commit passed 1784 tests with 0 failures and 63 ignored.
Evidence: [evidence/fix2-full-suite.log](evidence/fix2-full-suite.log).

## Remaining limitations

A rank-deficient best-fit rotation can be physically nonunique. The correction
provides a deterministic orthogonal numerical result; it does not assign chemical
meaning to an arbitrary degenerate orientation.
