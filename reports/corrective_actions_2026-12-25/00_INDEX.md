# Beavyr Corrective-Action Report Index

- **Repository:** `/home/peter/DevCode/Beavyr`
- **Report date:** 2026-12-25
- **Format:** Every report in this directory is Markdown (`.md`). Raw evidence is stored separately under `evidence/` as logs, JSON, or screenshots.

## Reporting correction

The earlier work was committed and pushed, but its problem/cause/fix/verification records were left in session notes and `target/` instead of `reports/`. That was a process failure. These reports are therefore explicitly retrospective.

**From the current ordered fix series onward, each issue must have its completed Markdown report in this directory before the corresponding commit is created.**

Each issue report records:

- Problem
- Cause
- Correction
- Resolution and verification
- Commit
- Evidence
- Remaining limitations

A passing test suite is not treated as proof that every scientific use case is correct.

## Completed assessment and earlier work

- [01 — Whole-repository assessment](01_assessment.md): modernity, maintainability, computational-chemistry value, strengths, and limitations at baseline `f12c339`.
- [02 — QC method dispatch](02_qc_method_dispatch.md): **resolved** in `6090588c718f56aa558dfc04a0600fb62a98a005`.
- [03 — QC dispatch and PySCF validation](03_qc_dispatch_pyscf_validation.md): **resolved** in `f6a11a9ec714fe42a24e31178ab9ef818b66eeba`.
- [04 — Rotational inertia and thermochemistry](04_rotational_inertia_thermochemistry.md): **resolved** in `1ad7dd8f6580577de6700b0b84b42ce7e94da142`; near-linear follow-up is separate.
- [05 — Rank-deficient SVD/Kabsch](05_rank_deficient_svd_kabsch.md): **resolved** in `1ad7dd8f6580577de6700b0b84b42ce7e94da142`.
- [06 — Near-linear rotational DOF](06_near_linear_rotational_dof.md): **resolved** in `c9e23cf7a5eb611b17db91730dcf77cacdf2562c`.
- [07 — README feature tour](07_readme_feature_tour.md): **resolved** in `07da1d73f89ede5783cbb23c66a9dd724fbfd007`, `eec68813a6550ce52d33841f49639e883ad57e14`, and `ee0a1df1b0b803eea53d842c3dca079ba30cc388`.
- [08 — External process status](08_external_process_status.md): **resolved** in `790f913648e9656bbe05a07c89b73e3103ab9e86`.
- [09 — Molden parser validation](09_molden_parser_validation.md): **resolved** in `790f913648e9656bbe05a07c89b73e3103ab9e86`.
- [10 — Jacobi eigensolver validation](10_jacobi_eigensolver_validation.md): **resolved** in `790f913648e9656bbe05a07c89b73e3103ab9e86`.
- [11 — Constrained optimizer](11_constrained_optimizer.md): **resolved within scope** in `d83133939c5c37f0ee3f53117ec363832846815b`.
- [12 — RDA/NEB safeguards](12_rda_neb_safeguards.md): **resolved within scope** in `d83133939c5c37f0ee3f53117ec363832846815b`.
- [13 — TS convergence](13_ts_convergence.md): **resolved within scope** in `d83133939c5c37f0ee3f53117ec363832846815b`.
- [14 — Conformer ensemble safeguards](14_conformer_ensemble_safeguards.md): **resolved within scope** in `d83133939c5c37f0ee3f53117ec363832846815b`; the separate headless-population issue remains below.
- [15 — QC-boundary f64 precision](15_qc_boundary_f64.md): **resolved within requested scope** in `7e20a3248728d126a89751a34dd55e211d04ec86`.
- [16 — License and ignore metadata](16_license_and_ignore_metadata.md): **resolved according to explicit user decisions** in `0858ddf72812a03a111504deaeb6e7dedf507f9d`.
- [17 — Final verification and open debt](17_final_verification_and_debt.md): verification completed without a source commit; formatting and strict-Clippy debt remain **open**.

## Current ordered series

These are called fixes 1, 2, 3, and 4 in the latest request.

- [18 — Fail-closed scientific input and calculation handoffs](18_input_validation_fail_closed.md): **RESOLVED within requested scope** in `87c134ba92f79369df76bc20c9d01f935e1aeacc`. Final suite: **1,905 passed, 0 failed, 63 ignored**.
- [19 — Frequency-calculation capability metadata](19_capability_metadata.md): **RESOLVED for the reported Behemoth IR and DREIDING Hessian fields** in `d8d9a5581a1cffbb51a9373c5f2b5b86a88d67ab`. Final suite: **1,906 passed, 0 failed, 63 ignored**; real ORCA thermochemistry comparison passed.
- [20 — Conformer populations and output-limit reporting](20_conformer_population_reporting.md): **RESOLVED within the requested ranked-ensemble scope** in `76b979fc6012da01c77cc374f54b039ebc9c5739`. Final suite: **1,913 passed, 0 failed, 63 ignored**; unlimited, `--max 1`, and `--max 0` CLI controls passed.
- [21 — Spectrum intensity, density, and axis conventions](21_spectrum_conventions.md): **RESOLVED within the requested labeling, analytical-reference, and fail-closed visualization scope** in `ec9ed896ef8d4991552cc8bf17aff084684bd3fa`. Final suite: **1,923 passed, 0 failed, 63 ignored** out of **1,986 tests**; analytical-area, Jacobian, nonfinite/degenerate-axis, and extreme-interpolation tests passed.

No status marked **PENDING** or **IN PROGRESS** may be read as resolved. The index and corresponding Markdown report will be updated before each numbered commit.

## Follow-up scan UI improvement

- [22 — Scan-plot point-to-structure selection](22_scan_plot_structure_loading.md): **RESOLVED within the requested main-viewer interaction scope** in `db2d6440467b97656fe49d229275e7fd189b11a6`. Clicking a plot point now loads its exact stored structure. Final suite: **1,924 passed, 0 failed, 63 ignored** out of **1,987 tests**.

## Release recovery

- [23 — v0.9.0 release and macOS runner recovery](23_v0_9_0_release_recovery.md): **RELEASED AND VERIFIED**. The existing tag was preserved, all four installers were published and checked, and the DMG contains `x86_64` and `arm64`. No source-code commit was required.
- [24 — Safe release resume and future-tag publication](24_release_resume_automation.md): **IMPLEMENTED AND VERIFIED LOCALLY; NOT COMMITTED OR PUSHED**. Adds identified exact-tag recovery, paginated run selection, immutable release provenance, and an explicit 12-file publish manifest. All 32 checks and `actionlint` passed; historical `v0.9.0` correctly requires manual confirmation because its recorded target is `master`.

## Maintenance follow-up

- [25 — Shared process module and focused Clippy cleanup](25_shared_process_and_focused_clippy.md): **RESOLVED within the requested maintenance scope** in `5e575fd64bedeba713f6d305e4754ff9c655bc50`. Consolidates process execution and clears the focused Clippy findings. Targeted tests: **16/16 passed**; full suite: **1,924 passed, 0 failed, 63 ignored** out of **1,987**. Global formatting and strict-Clippy style debt remain open.

## Photochemistry UI follow-up

- [26 — Photochemistry and vibronic panel polish](26_photochemistry_panel_polish.md): **RESOLVED within the requested presentation scope** in `80e8da6d86591facc4e42f3c3bd136eff7f1665f`. Reorganizes Franck–Condon, resonance-Raman, Duschinsky, and optical-spectrum controls; improves tables and plots; preserves export labels; and sets the requested **720-point** default width. Targeted tests: **7/7 passed**, including compact-width and real-window rectangle checks; full suite: **1,931 passed, 0 failed, 63 ignored**. Final independent review found no high/medium issues. The final narrow desktop-capture limitation is documented in the report.

## Evidence and resource controls

Final logs copied from `target/` are under [`evidence/`](evidence/). Current-run logs will be added only after their final result is known. Raw evidence is preserved byte-for-byte; it is not rewritten to satisfy whitespace checks.

Builds/tests used at most four CPU cores, `CARGO_BUILD_JOBS=4`, CPUs 0-3, `CPUQuota=400%`, `MemoryMax=8000000000` bytes, and one test thread. External-engine checks used one core/thread and the same memory cap. Intentional Behemoth jobs were not stopped or modified.

The unrelated modified file `coninue_codex_2026_12_23.txt` is not part of these reports or any staged corrective-action change.
