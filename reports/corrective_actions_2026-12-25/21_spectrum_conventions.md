# SPECTRUM INTENSITY, DENSITY, AND AXIS CONVENTIONS

**Status:** **RESOLVED within the requested labeling, analytical-reference, and fail-closed visualization scope**.

**Commit:** `ec9ed896ef8d4991552cc8bf17aff084684bd3fa` (source, report, and evidence; pushed to `origin/master`).

*Report date: 2026-12-25.*

## Problem

Simulated spectra did not consistently distinguish integrated stick weights, peak-height visualizations, and area-normalized densities. Shared broadening uses raw intensity as peak height, so continuous area changes with width; this was not explicit in the UI or exports. Applying one nm/eV or vibronic Jacobian everywhere would also be wrong because the profiles have incompatible y conventions.

Additionally, nonfinite, empty, degenerate, and extreme axes could reach plotting or SVG code. The default vibronic `Normalise peaks` option rescales displayed y values and destroys integrated-area information without a sufficiently explicit warning.

## Cause

The shared spectrum types and display paths carried `(x, y)` pairs without sufficiently explicit provenance. Export headers did not define the intensity convention, and axis code assumed ordinary finite ranges. Existing tests checked line shapes but did not independently cover analytical area, density-Jacobian round trips, bin probabilities, and extreme-axis behavior.

## Correction

### Peak height, stick weight, and analytical area

- Shared Gaussian, Lorentzian, and pseudo-Voigt broadening is now documented as **raw intensity as peak height**, not area normalization. Their whole-axis analytical area references are:
  - Gaussian: `h * sigma * sqrt(2*pi)`;
  - Lorentzian: `h * gamma * pi`;
  - pseudo-Voigt: the mean of those two component areas.
- A test-only `continuous_area` reference is checked against independent trapezoidal integration over `-2000.0..2000.0` with 200,001 points and relative-error threshold `0.001`.
- Sticks remain unscaled raw intensity weights. Exact exported x **and y** values are tested so a stick-weight Jacobian or y-rescaling regression cannot pass unnoticed.
- IR and UV-Vis exports now carry explicit visualization-only, peak-height/stick-weight, unit, area-reference, and no-implicit-Jacobian headers. Checked sampling rejects nonfinite data, invalid widths, excessive grids, and nonfinite axis spans; the sampling cap is 2,000,001 points.

### nm/eV and vibronic provenance

UV-Vis oscillator strengths are integrated **stick weights**, so their weights intentionally remain equal on nm and eV axes. For a true density, with `EV_NM = 1239.841_984_3`, the documented references are:

```text
D_nm = D_E * E^2 / EV_NM
D_E  = D_nm * wavelength^2 / EV_NM
```

A round-trip test verifies these formulas while asserting that stick weights do not change. For other true densities, the generic relation is `D_u = D_E / |du/dE|`; it is deliberately **not** applied universally in display code.

The vibronic paths now state their actual conventions:

| Profile | x treatment | y convention and area treatment |
|---|---|---|
| Internal thermal spectrum | Stored in eV | Sampled density per eV before backend-specific scaling; `spacing_ev` is valid for area only for a documented per-eV density. |
| Internal optical absorption/fluorescence | Stored in eV | Relative density per eV, normalized to unit rectangle-rule area on the retained positive-energy grid. |
| Internal resonance Raman | x converted from cm^-1 to eV | Lorentzian weights are normalized per cm^-1 **before** x conversion; they are not relabeled as a universal per-eV density. |
| Native ORCA ESD | x converted from cm^-1 to eV | Native y intensities remain unchanged; no area normalization or axis-density Jacobian is inferred. |
| `VibronicBand` | Only bin centers are converted from hartree to eV | y values are bin probabilities summing to one, not a continuous density; `profile_ev()` preserves them exactly. |
| Experimental/display overlays | Axis conversion leaves y unchanged | Source y units may be unknown. Optional peak normalization rescales y and destroys integrated-area information; output is visualization-only. |

Raw vibronic CSV output now warns that density and area conventions are spectrum-specific and points to the per-spectrum notes. UI, displayed-data CSV, and SVG labels state that no universal density Jacobian or display-area normalization is applied and that optional peak normalization destroys integrated-area information.

### Fail-closed axes and interpolation

- UV-Vis plotting rejects nonfinite or nonpositive peak positions and nonfinite/degenerate ranges. Nonfinite `ev_to_nm` input returns NaN rather than silently becoming a physical 0 nm value.
- Shared axis validation requires finite endpoints and a finite, positive span, including for stick drawing.
- Vibronic `displayed` rejects nonfinite input/conversion and empty results. Bounds require finite points, nonempty data, and finite positive x/y spans. SVG generation returns `Result`, and plot/export call sites report errors instead of emitting invalid coordinates.
- Tick interpolation uses endpoint-aware `lo + (hi - lo) * fraction`, with the fraction applied before multiplication, and rejects nonfinite results. This avoids overflow in `(hi - lo) * k / n` for large but finite spans.
- Tests cover empty and all-filtered data, nonfinite points, zero-span large-offset data, infinite spans, direct shared-axis validation, and a finite `-f64::MAX..0` span whose ticks must remain finite.

## Resolution and verification

### Final build and complete suite

- **Normal binary build:** [fix4-conventions-final-build.log](evidence/fix4-conventions-final-build.log) — succeeded in **2m31s**. Only the three established warnings remain: unused `parse_xyz_angstrom` in `xtb_freq.rs`, and dead-code `SymEigen3`/`symmetric_eigen3` in `svd3.rs`. No new spectrum warning was introduced.
- **Final capped all-targets suite:** [fix4-conventions-verified-full.log](evidence/fix4-conventions-verified-full.log) — **1,923 passed, 0 failed, 63 ignored** out of **1,986 tests**, after the last source edit.
- The final log explicitly records passing analytical-area integration, export-header, exact stick/data convention, nm/eV Jacobian round-trip, band-probability preservation, nonfinite/degenerate-axis, and finite-extreme-interpolation tests.

A preliminary full run encountered one transient failure in the pre-existing wall-clock `wireframe_extraction_stays_within_a_frame_budget` test at 107.4 ms. Its isolated rerun passed, and the linked complete rerun passed without any source or threshold change. Development logs are not presented as final proof.

### Resource controls

Builds and tests used CPUs 0-3, `CPUQuota=400%`, `CARGO_BUILD_JOBS=4`, `CARGO_INCREMENTAL=0`, one test thread, and `MemoryMax=8000000000` bytes. No external-engine run was needed for this fix. Intentional Behemoth/MarXus jobs were not stopped or modified.

## Evidence

The two final logs are linked above and stored under [`evidence/`](evidence/). Both evidence copies passed byte-for-byte `cmp` checks against their final run files. Earlier development logs, including the stopped stale run and transient timing retry, are excluded from the final evidence set.

## Remaining limitations

- Broadened IR/UV-Vis curves remain explicitly **visualization-only**. Their analytical references describe whole-axis peak shapes; a finite, rounded export grid is not automatically a quantitative integrated-density product.
- Vibronic provenance remains intentionally heterogeneous. Quantitative density conversion requires the conventions of the particular producer and, where unknown, the native engine documentation; no universal Jacobian was added.
- Optional peak normalization destroys integrated-area information in displayed/exported views. Raw computed profiles are not overwritten by display transformations.
- Finite nonpositive `ev_to_nm` inputs retain the legacy zero sentinel for compatibility, although plot validation rejects it. Nonfinite inputs now return NaN and are likewise rejected by plot validation.
- Sixty-three tests remain ignored, including designated GPU, legacy, timing, and real-engine tests. The three normal-build warnings listed above remain open and were not cleaned up in this scoped fix.

## Commit

Source commit: `ec9ed896ef8d4991552cc8bf17aff084684bd3fa` (`Clarify spectrum density and axis conventions`). It was pushed to `origin/master`; local HEAD, the tracking ref, and `git ls-remote origin refs/heads/master` all matched after the push. This Markdown-only follow-up records the resulting hash in this report and [`00_INDEX.md`](00_INDEX.md).
