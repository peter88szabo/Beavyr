# JACOBI EIGENSOLVER NUMERICAL VALIDATION

**Status:** **RESOLVED** for unchecked convergence and small-scale erasure.

**Commit:** `790f913648e9656bbe05a07c89b73e3103ab9e86`

*Report written retrospectively: 2026-12-25.*

## Problem

The custom Jacobi solver used fixed tolerance/iteration behavior and could print
a warning then return an unchecked matrix at exhaustion. It had no residual or
orthogonality validation. An absolute floor could also erase small problems; the
reviewer matrix [[1e-12,1e-12],[1e-12,1e-12]] could incorrectly produce identity
instead of eigenvalues [0,2e-12].

## Cause

Convergence was based on iteration count/off-diagonal activity without checking
the answer against the original problem, and absolute and relative scales were
conflated.

## Correction

- Made Jacobi fallible; validated shape, finiteness, and tolerance.
- Checked reconstruction residual against original A and V^T V=I on all paths.
- Returned Err on exhaustion/no progress instead of a warned-but-Ok answer.
- Used solver_tol=tol*min(scale,1), residual limits based on actual scale, and a
  per-element rotation threshold tol/sqrt(pair_count).
- Used total_cmp sorting and propagated errors through LinAlg::eigh.

## Resolution and verification

Focused Jacobi/normal-mode and small-matrix regressions passed, including the
1e-12 reviewer matrix. Final full suite: 1806 passed, 0 failed, 63 ignored.
Evidence: [evidence/fix3-review-fixes-nonincremental.log](evidence/fix3-review-fixes-nonincremental.log) and
[evidence/fix3-full-suite-final.log](evidence/fix3-full-suite-final.log).

## Remaining limitations

This improves correctness checks, not dense-eigensolver scalability. Very large
systems still need an appropriate external numerical backend and performance
assessment.
