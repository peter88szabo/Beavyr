# SCAN PLOT POINT-TO-STRUCTURE SELECTION

**Status:** **RESOLVED within the requested main-viewer interaction scope**.

**Commit:** `db2d6440467b97656fe49d229275e7fd189b11a6` (source, report, and evidence; pushed to `origin/master`).

*Report date: 2026-12-25.*

## Problem

Clicking a point in the scan-energy plot updated the selected point and displayed its energy information, but did not display the molecular structure belonging to that point. The shared plot already invited the user to “Click to display,” while structure loading was available only through the scan-results table and its buttons. This made the plot and the actual scan geometries feel disconnected.

## Cause

The scan-plot callback assigned only `WindowState.selected`. It did not call the existing scan loader. The required atomic symbols and coordinates were already stored in each `ScanPoint`, so no additional calculation or structure generation was needed.

## Correction

- The scan-plot callback now calls the same `load` path used by table-row selection, passing exactly one selected point index.
- The loader uses the selected point's stored `ScanReport.atoms` and `ScanPoint.coordinates`; it does not reoptimize, interpolate, or regenerate the geometry.
- Frame energy metadata is constructed from that same report point, keeping the selected energy and structure associated.
- `actions.loaded` is set so the main viewer follows its established structure-refresh path. Loading one point creates a one-frame, non-playing trajectory state.
- “Load as Trajectory” continues to load every displayed scan point and was not changed.
- The plot window now states: “Click a point to show its stored structure in the main viewer.”
- Changes are limited to `src/qchem_panel/scan_results.rs` and its regression tests. Scan drivers, ORCA/Beavyr calculations, and numerical scan code were not modified.

## Resolution and verification

### Focused interaction test

[Focused test log](evidence/scan-plot-structure-focused.log) — **1 passed, 0 failed**.

The new `clicking_a_scan_plot_point_loads_its_exact_structure` test renders the actual scan windows, locates the plotted circles, and clicks the third point. It verifies:

- the plot click reports a structure load;
- selected index `2` is stored;
- the original helium fixture is replaced by the fixture's two hydrogen atoms;
- the second hydrogen has the exact stored x coordinate `1.2` within display precision;
- exactly one trajectory frame is loaded and playback is stopped.

### Complete suite

[Final all-targets log](evidence/scan-plot-structure-full.log) — **1,924 passed, 0 failed, 63 ignored** out of **1,987 tests**, in **27.30 s**.

The complete run also passed the existing scan-plot ordering test and the scan-results selection/trajectory/reopening test. Thus the new plot behavior did not regress the existing table-selection or whole-scan trajectory paths.

### Resource controls

Tests used CPUs 0-3, `CPUQuota=400%`, `CARGO_BUILD_JOBS=4`, `CARGO_INCREMENTAL=0`, one test thread, and `MemoryMax=8000000000` bytes. No external-engine run was needed for this driver-independent UI change. Intentional Behemoth/MarXus jobs were not stopped or modified.

## Evidence

The focused and complete final logs are linked above and stored under [`evidence/`](evidence/). Both copies passed byte-for-byte `cmp` checks against the final run files. Only final passing logs are included as verification evidence.

## Remaining limitations

- The structure appears in the **main 3D viewer**, not in an embedded preview inside the scan-plot window. Open windows may need to be moved aside to inspect it.
- The viewer retains its existing f32 display representation. Stored scan-report coordinates remain f64; this change adds no new numerical conversion beyond the established loader.
- Verification used the automated egui interaction fixture and the complete Rust suite. No new ORCA or built-in scan calculation was run because the change does not alter scan production or parser code.
- Sixty-three designated GPU, legacy, timing, and external-engine tests remain ignored, as in the preceding suite.

## Commit

Source commit: `db2d6440467b97656fe49d229275e7fd189b11a6` (`Show structures for selected scan plot points`). It was pushed to `origin/master`; local HEAD, the tracking ref, and `git ls-remote origin refs/heads/master` all matched after the push. This Markdown-only follow-up records the resulting hash in this report and [`00_INDEX.md`](00_INDEX.md).
