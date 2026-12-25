# FAIL-CLOSED SCIENTIFIC INPUT AND CALCULATION HANDOFFS

**Status:** **RESOLVED within the requested input/handoff scope**.

**Commit:** `87c134ba92f79369df76bc20c9d01f935e1aeacc` (source, report, and evidence; pushed to `origin/master`).

*Report date: 2026-12-25.*

## Problem

Beavyr could turn invalid or mismatched scientific data into plausible-looking results. Examples included malformed or noncanonical XYZ reaching an engine, unknown elements and invalid masses, dummy/gradient count mismatches, impossible measurements, nonfinite plot values, stale output files, process exit status being treated as geometry convergence, and new Hessians or gradients being paired with older analyzed results or geometries.

These are correctness issues, not cosmetic diagnostics: an unconverged optimization can invalidate a Hessian, and modes from one structure are meaningless beside another structure.

## Cause

Display-oriented and historically forgiving readers were reused at scientific boundaries. Process status, file existence, and earlier log messages were sometimes accepted as proof of success. Geometry, trajectory, raw output, analyzed result, selected mode, and animation state also had independent lifecycles instead of one checked transition.

## Correction

### Geometry and numerical inputs

- Added strict single-frame f64 XYZ handling for counted, headerless, and omitted-comment forms. Empty, truncated, nonfinite, extra-frame, zero-atom, dummy, unknown-element, and atom-slice/XYZ-mismatched inputs fail before scratch I/O or engine launch.
- Canonicalized element symbols case-insensitively and used the validated canonical frame for actual engine input, including the direct `xtbrun` writer. Unknown/metadata-like labels are rejected.
- Preflighted panel submissions, calculation records, external optimization/Hessian entry points, conformer refinement, and caller gradient buffers before allocation, file writes, or process creation.
- Removed silent atomic-mass fallbacks and made orientation, mass, inertia, topology-cache, reservation, and allocation failures explicit. Valid linear and planar structures remain supported.
- Kept custom optional-`f32` project Serde compatibility while rejecting impossible angle/dihedral ranges and displaying invalid measurements as `undefined`.
- Hardened overlay midpoint and tick endpoint arithmetic, including nonfinite views and the exact tick-cap boundary.

### External output and convergence validation

- Added finite/count/geometry checks for ORCA `.engrad` data and geometry-checked gradient reads. Legacy ORCA reads cannot bypass the submitting-geometry check.
- Added explicit geometry-status handling for xTB, Behemoth, DREIDING, Psi4, PySCF, and ORCA. Missing or malformed latest status no longer falls back to an earlier success; Behemoth summary fields also use the latest candidate.
- Required promised optimization trajectories and frequency Hessians. Combined jobs do not expose, adopt, or export a Hessian after explicit nonconvergence.
- Added ORCA and Psi4 stale-artifact cleanup at general and direct launch boundaries. Reused workdirs cannot donate old trajectories, Hessians, gradients, orbitals, or termination output.
- ORCA rejects nonzero exits even with a normal banner, and TS generation checks ORCA error termination before reading an `.engrad`.
- Psi4 generated jobs print geometry and completion markers. Both launcher routes validate native output, stdout, and stderr; reject zero-exit error banners/tracebacks; and accept only route-appropriate completion evidence or an exact Beavyr completion line. Input echoes do not count as completion.

### Result and viewer transactions

- Raw Hessian, multiplicity, and analyzed result now commit together only after successful analysis. Direct Hessian replacement failure preserves the previous consistent state.
- New geometry invalidates old raw frequencies, results, gradients, pending geometry, and selected modes. Successful Hessian replacement stops obsolete animation and applies the restored path or new equilibrium to the visible molecule.
- Gradient loading analyzes the new Hessian+gradient pair before committing raw data, result, and filename. Failed reaction-path projection leaves the previous pair untouched.
- ORCA output-import failure explicitly invalidates old modes and closes Vibrations because that caller replaces the displayed geometry. This prevents old modes being shown beside the new output.

## Resolution and verification

- **Final full capped suite:** [evidence/fix1-full-review8.log](evidence/fix1-full-review8.log) — **1,905 passed, 0 failed, 63 ignored** out of 1,968 tests. This includes the canonical-input, stderr-only Psi4, stale-workdir, zero-atom trajectory, gradient-transaction, and displaced-molecule regressions.
- **Focused gradient transaction:** [evidence/fix1-gradient-transaction.log](evidence/fix1-gradient-transaction.log) — 1 passed, 0 failed.
- **Focused DREIDING tests:** [evidence/fix1-dreiding-focused.log](evidence/fix1-dreiding-focused.log) — 208 passed, 0 failed at that checkpoint.
- **Real xTB 6.7.1:** [converged output](evidence/fix1-xtb-converged.log) printed `GEOMETRY OPTIMIZATION CONVERGED AFTER 17 ITERATIONS`; the [one-cycle control](evidence/fix1-xtb-limited.log) exited zero but printed `FAILED TO CONVERGE GEOMETRY OPTIMIZATION IN 1 ITERATIONS`. Its [xcontrol input](evidence/fix1-xtb-limited-xcontrol.inp) is preserved.
- **Real Psi4 1.11 executable:** [converged input](evidence/fix1-psi4-executable-converged.inp), [native output](evidence/fix1-psi4-executable-converged.out), and [process stream](evidence/fix1-psi4-executable-converged-launch.log) verify the success marker. The [limited input](evidence/fix1-psi4-executable-limited.inp), [native output](evidence/fix1-psi4-executable-limited.out), and [process stream](evidence/fix1-psi4-executable-limited-launch.log) verify `OptimizationConvergenceError` and the native error banner.
- **Real Psi4 1.11 Python route:** [script](evidence/fix1-psi4-python-control.py), [native output](evidence/fix1-psi4-python-control.out), and [process stream](evidence/fix1-psi4-python-control-launch.log) verify successful Python completion ending in `tstop()`, rather than the executable-only banner.
- **Independent review:** focused reviews identified additional edge cases during closure. Every case in those checklists has a correction and regression in the final suite; the displaced-molecule and stderr-only variants were added after the review findings rather than being assumed covered.
- Builds/tests used CPUs 0-3, `CPUQuota=400%`, `CARGO_BUILD_JOBS=4`, one test thread, and `MemoryMax=8000000000` bytes. External-engine controls used one CPU/thread and the same memory cap.

## Evidence

Additional native Psi4 logs are preserved as [converged OptKing log](evidence/fix1-psi4-executable-converged.log) and [limited OptKing log](evidence/fix1-psi4-executable-limited.log). Raw evidence is copied byte-for-byte and is not reformatted; byte comparisons against the final suite and real-engine outputs passed.

## Remaining limitations

- DREIDING's 11 Å Lennard-Jones potential remains **hard-truncated and discontinuous**, not shifted or switched. For the tested carbon parameters the cutoff tail is about `3.95818e-3` of the well depth. Publication workflows should state the approximation and test cutoff sensitivity.
- Neighbor-cache production logic was reviewed, but atomic-ID exhaustion and every partial-rebuild/reservation fault are not exhaustively fault-injected.
- The low-severity rejected-optimization-start bookkeeping issue (`last_program` and old log/history clearing atomicity) was not addressed in this series.
- Display and existing trajectory storage remain f32 outside the strict f64 QC boundary. No global formatting or strict-Clippy cleanup was attempted; the documented pre-existing debt remains.
- Hand-written Psi4 jobs must provide valid route-specific completion evidence. Generated jobs emit Beavyr's markers automatically. Standard element symbols are required at external boundaries; arbitrary labels and drawing dummies are not silently accepted.
- Sixty-three tests remained ignored in the full run, including designated real-engine/GPU/legacy tests. Passing the suite is not proof of every backend, scientific convention, or use case.

## Commit

Source commit: `87c134ba92f79369df76bc20c9d01f935e1aeacc` (`Fail closed on invalid QC inputs and results`). It was pushed to `origin/master`; local HEAD, the tracking ref, and `git ls-remote origin refs/heads/master` all matched after the push. This Markdown-only follow-up records the resulting hash.
