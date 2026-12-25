# CONFORMER SINGLE-RESULT AND UNIQUENESS SAFEGUARDS

**Status:** **RESOLVED** for the scoped fallback/wording defects. A separate headless
population-truncation issue remains assigned to report 20.

**Commit:** `d83133939c5c37f0ee3f53117ec363832846815b`

*Report written retrospectively: 2026-12-25.*

## Problem

The single-conformer fallback discarded Relaxation.converged and assigned
population 1.0 even after unsuccessful relaxation. Search termination could say
"only one distinct minimum", implying global uniqueness when the heuristic search
had merely failed to assemble two distinct starting minima.

## Cause

A local-search outcome was treated as proof about the entire conformational
ensemble, and nonconverged relaxation was not propagated as an error.

## Correction

- Made DREIDING and external single-conformer paths reject nonconverged relaxation
  and explicitly assign no population in that case.
- Changed termination wording to "only one distinct minimum found" and documented
  that this describes the completed search, not global uniqueness.
- Preserved the rule that constrained searches must not fall back to unconstrained
  relaxation.
- Added a max_cycles=0 nonconvergence regression.

## Resolution and verification

Final full suite: 1821 passed, 0 failed, 63 ignored (1884 total).
Evidence: [evidence/fix4-full-2.log](evidence/fix4-full-2.log).

## Remaining limitations

Conformer search remains heuristic and energy-only populations omit vibrational
entropy and symmetry/degeneracy contributions. Headless --max still recomputed
populations over only the retained subset; that distinct reporting defect is NOT
claimed fixed here and is tracked in report 20 of the current ordered series.
