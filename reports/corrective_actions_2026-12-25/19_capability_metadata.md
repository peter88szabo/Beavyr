# FREQUENCY-CALCULATION CAPABILITY METADATA

**Status:** **RESOLVED for the reported Behemoth IR and DREIDING Hessian-field mismatches**.

**Commit:** `d8d9a5581a1cffbb51a9373c5f2b5b86a88d67ab` (source, report, and evidence; pushed to `origin/master`).

*Report date: 2026-12-25.*

## Problem

Two capability declarations contradicted the calculation routes they describe:

- Behemoth was marked as returning infrared intensities even though its `--hessian` route returns a Hessian without IR intensities.
- DREIDING was marked as having an analytic Hessian even though Beavyr constructs it by central differences of analytic gradients.

These are scientific-interface errors, not just wording issues. The first can suggest that an IR spectrum exists when no dipole-derivative data was produced; the second misstates the numerical method and its error/cost model.

## Cause

`HessianKind` had only `Analytic` and `None`, so a numerical Hessian had no truthful representation. The backend mappings and the frequency panel also duplicated capability knowledge instead of consistently consuming the central metadata. Existing tests checked general availability but did not assert these two backend-specific facts.

## Correction

### Capability model and backend mappings

- Added `HessianKind::FiniteDifference` and a user-facing `label()` for analytic, finite-difference, and unavailable routes.
- Made `is_available()` available to production UI code rather than only to tests.
- Set Behemoth `ir_intensities` to `false`.
- Set DREIDING `hessian` to `FiniteDifference`; its analytic-gradient implementation is unchanged.
- Removed the unsupported claim that an analytic Hessian is simply “fast and exact.”

### Frequency panel

- The program selector now filters on `capabilities(program).hessian.is_available()` instead of maintaining a separate hard-coded exclusion list.
- DREIDING's pre-run explanation uses the corrected Hessian-kind label and explicitly describes central differences of analytic gradients.
- Behemoth's pre-run explanation now states that `--hessian` supplies no IR intensities, so the IR column remains `N/A` and no spectrum is fabricated.
- The result window still determines IR availability from the actual returned data; it was not changed to trust metadata over output.

## Resolution and verification

### Regression tests

- **Intentional pre-fix check:** [fix2-metadata-before.log](evidence/fix2-metadata-before.log) — the new assertions failed against the old mappings: **6 passed, 2 failed**. The failures were exactly `Analytic != FiniteDifference` for DREIDING and Behemoth's incorrect IR claim.
- **Focused final check:** [fix2-metadata-focused.log](evidence/fix2-metadata-focused.log) — **8 passed, 0 failed**.
- **Final full capped suite:** [fix2-metadata-full.log](evidence/fix2-metadata-full.log) — **1,906 passed, 0 failed, 63 ignored** out of **1,969 tests**. This run followed all source edits.

### Real ORCA frequency and thermochemistry comparison

The explicitly enabled ignored test `qchem_interfaces::xtb_freq::tests::real_orca_thermochemistry_matches_printed_output` ran a real water **HF/STO-3G Opt+Freq** job and analyzed ORCA's actual `.hess` through Beavyr. See [the comparison log](evidence/fix2-metadata-orca.log), [native input](evidence/fix2-metadata-orca-input.inp), [native output](evidence/fix2-metadata-orca-output.out), and [native Hessian](evidence/fix2-metadata-orca-hessian.hess).

Settings read from ORCA were **298.15 K**, **1 atm**, singlet multiplicity, rotational symmetry number **2**, frequency scale **1**, and qRRHO reference **100 cm^-1**. ORCA terminated normally.

| Compared quantity | Beavyr | ORCA | Beavyr − ORCA |
|---|---:|---:|---:|
| Zero-point energy (Eh) | 0.024376644 | 0.024376640 | +3.888e-9 |
| Total thermal correction (Eh) | 0.002832835 | 0.002832820 | +1.495e-8 |
| Absolute enthalpy (Eh) | -74.937747526 | -74.937747520 | -6.292e-9 |
| Absolute Gibbs free energy (Eh) | -74.959262826 | -74.959262750 | -7.569e-8 |

Across all printed comparisons, the largest vibrational-frequency difference was **2.49e-4 cm^-1**, the largest absolute rotational-constant difference was **2.175e-5 cm^-1**, and the largest absolute energy or `T*S` difference was **7.569e-8 Eh** (about **0.0000475 kcal/mol**). These are within the test's established guards: **1 cm^-1** per frequency, **5e-6 relative** per rotational constant, and **5e-7 Eh** for printed energy/entropy terms. The test also compared vibrational, rotational, translational, and electronic contributions individually.

The [preservation wrapper](evidence/fix2-metadata-orca-wrapper.sh) retained the native files while the test ran; it did not alter ORCA's input or numerical result. The [geometry](evidence/fix2-metadata-orca-geometry.xyz), [trajectory](evidence/fix2-metadata-orca-trajectory.xyz), [engrad](evidence/fix2-metadata-orca-engrad.engrad), and [empty stderr log](evidence/fix2-metadata-orca-stderr.log) are also preserved. All evidence copies passed byte-for-byte `cmp` checks against the final run files.

### Resource controls

Builds/tests used CPUs 0-3, `CPUQuota=400%`, `CARGO_BUILD_JOBS=4`, one test thread, and `MemoryMax=8000000000` bytes. The ORCA test and engine used one CPU (`taskset -c 0`, `CPUQuota=100%`), `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, ORCA `%pal nprocs 1`, and the same 8,000,000,000-byte outer memory cap. ORCA's own input requested `%maxcore 3000`.

## Evidence

Raw logs and native files are linked above and stored under [`evidence/`](evidence/). The pre-fix log is intentionally red and is retained only to demonstrate that the regressions detect the original contradictions; it is not a final verification result.

## Remaining limitations

- This was a focused correction of the two reported fields, not a method-by-method certification of every backend. `Capabilities` remains program-level and does not encode method-dependent analytic/numerical Hessian or intensity routes; other backend/method combinations still require separate audit before the metadata is treated as exhaustive.
- Pre-run metadata guidance does not replace validation of actual output. The result window correctly continues to use returned intensity data.
- Sixty-three tests remained ignored in the full run, including designated GPU, legacy, and other real-engine tests. The new native engine check covers ORCA only. Intentional Behemoth/MarXus jobs were not stopped or modified.

## Commit

Source commit: `d8d9a5581a1cffbb51a9373c5f2b5b86a88d67ab` (`Correct frequency backend capability metadata`). It was pushed to `origin/master`; local HEAD, the tracking ref, and `git ls-remote origin refs/heads/master` all matched after the push. This Markdown-only follow-up records the resulting hash.
