# MOLDEN PARSER COMPLETENESS AND NUMERICAL VALIDATION

**Status:** **RESOLVED** for the identified silent-corruption paths.

**Commit:** `790f913648e9656bbe05a07c89b73e3103ab9e86`

*Report written retrospectively: 2026-12-25.*

## Problem

The parser pre-filled MO coefficients with zeros, ignored malformed rows, and
allowed duplicates to overwrite earlier values. Missing coefficients could thus
become plausible zeros. Nonfinite numbers were accepted, GTO scale was read but
not applied, and required MO metadata could be absent without a useful error.

## Cause

Validation checked vector length after zero initialization, which could not detect
missing entries, and contraction/metadata provenance was not tracked explicitly.

## Correction

- Tracked seen coefficient indices and required Ene/Spin/Occup metadata.
- Rejected missing, duplicate, malformed, and out-of-range records; explicit zero
  coefficients count as present, and omitted Sym with consecutive Ene remains
  supported.
- Rejected nonfinite input, invalid atoms/GTO rows, nonpositive exponents, and
  invalid contraction norms.
- Applied GTO scale to raw contraction coefficients before normalization and
  convention detection; validated before and after convention conversion.

## Resolution and verification

The focused post-review run passed 34 Molden-related tests, including removal of
Ene/Spin/Occup and strict scale/completeness cases. Final full suite: 1806 passed,
0 failed, 63 ignored.
Evidence: [evidence/fix3-review-fixes-nonincremental.log](evidence/fix3-review-fixes-nonincremental.log) and
[evidence/fix3-full-suite-final.log](evidence/fix3-full-suite-final.log).

## Remaining limitations

Strict rejection is intentional for incomplete or ambiguous files. New Molden
variants still need representative native fixtures; the correction does not claim
that every producer's extensions are understood.
