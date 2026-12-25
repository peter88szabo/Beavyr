# F64 COORDINATE PRESERVATION AT QC BOUNDARIES

**Status:** **RESOLVED** within the requested QC-boundary scope.

**Commit:** `7e20a3248728d126a89751a34dd55e211d04ec86`

*Report written retrospectively: 2026-12-25.*

## Problem

Scientific f64 coordinates could pass through Bevy Vec3/f32 intermediates before
QC input generation, and the legacy xTB writer emitted only five decimal Angstrom
values. This unnecessarily discarded precision and made dummy-atom/count alignment
at low-level callers important.

## Cause

Display-oriented molecular storage and older text writers were reused at scientific
I/O boundaries instead of preserving the authoritative calculated f64 geometry.

## Correction

- Added validated f64 Angstrom XYZ writing with 12 decimal places and dummy mapping.
- Kept xTB-family and Behemoth refinement input preparation in f64 through
  Angstrom/bohr conversion; removed the Vec3/f32 intermediate.
- Used BOHR_TO_ANGSTROM=0.`529177210903` and finite/length validation.
- Added captured-input precision and dummy-alignment regressions.
- Deliberately did not migrate the whole Bevy editor model.

## Resolution and verification

Full capped suite: 1826 passed, 0 failed, 63 ignored (1889 total).
Evidence: [evidence/fix5-full-2.log](evidence/fix5-full-2.log). Independent review signed off on units,
validation, dummy alignment, and the production call path with no concrete
blockers in the final four-file diff.

## Remaining limitations

Display and existing trajectory storage remain f32 intentionally. Low-level engine
callers must still enforce aligned real-atom inputs; the current input-validation
series addresses dummy rejection explicitly and has its own report (18).
