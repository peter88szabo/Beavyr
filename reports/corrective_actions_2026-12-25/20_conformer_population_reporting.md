# CONFORMER POPULATIONS AND OUTPUT-LIMIT REPORTING

**Status:** **RESOLVED within the requested ranked-ensemble and reporting scope**.

**Commit:** `76b979fc6012da01c77cc374f54b039ebc9c5739` (source, report, and evidence; pushed to `origin/master`).

*Report date: 2026-12-25.*

## Problem

The headless conformer writer applied `--max` before recomputing relative energies and Boltzmann populations. A truncated file therefore described a new, renormalized subset rather than the full ranked ensemble found by the search. Its `conformer rank/kept` label also made the retained subset look complete.

Additionally, `--max 0` was rejected instead of producing an explicit empty result, and terms including “only one distinct minimum found,” “unique minima,” and “the best conformer” could imply global uniqueness, a proven global minimum, or exhaustive sampling.

## Cause

Output truncation and statistical normalization were incorrectly coupled. The writer discarded the tail and then called the population function on only the retained energies. Console and XYZ metadata did not retain the full-ensemble denominator or omission statistics. Separately, user-facing text did not consistently distinguish RMSD-distinct structures from globally unique minima or a heuristic result from a complete ensemble.

## Correction

### Full-ensemble populations and omission reporting

- `write_conformers` now uses each ranked conformer's stored `relative_energy_kcal` and `population_fraction`; it no longer recomputes either over the retained subset.
- A structured `WriteReport` records `total`, `written`, `omitted`, `omitted_population`, and `max`.
- The console reports written and omitted counts plus the omitted fraction and percentage. No omissions are reported as positive `0.00000000`, not signed zero.
- XYZ comments use `conformer rank/total` with the full ranked denominator, preserve populations to eight decimal places, and add `omitted=N omitted_pop=F` when the tail is truncated.
- `--max 0` is accepted: the command succeeds, writes a zero-byte XYZ, and reports the entire ranked population as omitted. An empty outcome reports zero omitted conformers and zero population, not 100%.
- The constrained TS-conformer caller uses the same report. TStrail reports omitted guess counts but explicitly states that no Boltzmann population is assigned to TS guesses.

“Full ensemble” here means **all currently ranked conformers found**. Unranked structures and refinement exclusions remain separate and are not silently assigned populations.

### Search-limited wording

- Replaced global/unique implications in CLI help, single-result status, results-window text, and low-level search output.
- Single-result status now says `one distinct minimum found by this search; other minima may exist`.
- Normal termination reasons use their human-readable `Display` text rather than debug variant names.
- “Unique minima” is now “distinct minima” with the RMSD criterion stated. The GUI explains that populations cover ranked conformers found and that the heuristic search proves neither a global minimum nor completeness.

## Resolution and verification

### Automated tests

- **Headless tests:** [fix3-population-headless.log](evidence/fix3-population-headless.log) — **13 passed, 0 failed**. Coverage includes full-ensemble truncation, `--max 0`, unlimited output, argument parsing, and wording.
- **Results-window tests:** [fix3-population-results-window.log](evidence/fix3-population-results-window.log) — **8 passed, 0 failed**, including actual rendering of the population/search-limit note.
- **Final full capped suite:** [fix3-population-full.log](evidence/fix3-population-full.log) — **1,913 passed, 0 failed, 63 ignored** out of **1,976 tests**, after all source edits.
- **Normal binary build:** [fix3-population-build.log](evidence/fix3-population-build.log) — succeeded. Its three warnings are pre-existing and outside this fix: one unused import in `xtb_freq.rs` and two dead-code warnings in `svd3.rs`.

The truncation fixture was chosen so subset normalization differs from the full-ensemble result by more than `0.01`; the test inspects the actual XYZ comments and would reject the old calculation.

### End-to-end headless DREIDING controls

A fixed-seed quick butane search used the preserved [input](evidence/fix3-population-input.xyz), one worker, and one CPU. It found two ranked conformers with full-ensemble populations **0.78703354** and **0.21296646**, summing exactly to **1.0** at the written precision.

| Output limit | Written | Omitted | Omitted population |
|---|---:|---:|---:|
| Unlimited | 2 | 0 of 2 | 0.00000000 (0.0000%) |
| `--max 1` | 1 | 1 of 2 | 0.21296646 (21.2966%) |
| `--max 0` | 0 | 2 of 2 | 1.00000000 (100.0000%) |

Links: [unlimited log](evidence/fix3-population-cli-all.log), [`--max 1` log](evidence/fix3-population-cli-max1.log), [`--max 0` log](evidence/fix3-population-cli-max0.log), [unlimited XYZ](evidence/fix3-population-all.xyz), [truncated XYZ](evidence/fix3-population-max1.xyz), and [zero-limit empty XYZ](evidence/fix3-population-max0.xyz).

The truncated frame retains the unlimited value rather than becoming population 1:

```text
butane conformer 1/2 level=DREIDING E=n/a Eh rel=0.000 kcal/mol pop=0.78703354 omitted=1 omitted_pop=0.21296646
```

An independent parser checked frame counts, population sums, equality with the unlimited control, omission metadata, the zero-byte file, and console values. See [validation output](evidence/fix3-population-cli-validate.log) and the preserved [validation script](evidence/fix3-population-cli-validate.py). Every evidence copy passed a byte-for-byte `cmp` check against its final run file.

### Resource controls

Builds/tests used CPUs 0-3, `CPUQuota=400%`, `CARGO_BUILD_JOBS=4`, one test thread, and `MemoryMax=8000000000` bytes. Each CLI control used a fresh one-CPU scope (`taskset -c 0`, `CPUQuota=100%`), `--ncore 1`, single-thread numerical-library environment variables, and the same 8,000,000,000-byte memory cap.

## Evidence

Raw logs, XYZ files, and the validation script are linked above and stored under [`evidence/`](evidence/). Only final verification artifacts are included; development logs and an accidental zero-test filter invocation are not treated as evidence.

## Remaining limitations

- Populations remain indicative Boltzmann factors at 298.15 K without vibrational entropy or symmetry factors. Covering every ranked conformer found does not make the heuristic search exhaustive or prove a global minimum.
- Unranked/refinement-excluded geometries still have no population on the refined surface. Re-ranking semantics were not changed in this fix.
- A zero-byte XYZ cannot carry comment metadata, so `--max 0` omission details are necessarily reported in the console log rather than inside that empty file.
- TStrail guesses receive omission counts only; no thermodynamic ensemble population is inferred for them.
- Sixty-three tests remained ignored, including designated GPU, legacy, and other real-engine tests. The new end-to-end control used built-in DREIDING; intentional Behemoth/MarXus jobs were not stopped or modified.
- The three normal-build warnings noted above remain open and were not cleaned up as part of this scoped fix.

## Commit

Source commit: `76b979fc6012da01c77cc374f54b039ebc9c5739` (`Preserve full-ensemble conformer populations`). It was pushed to `origin/master`; local HEAD, the tracking ref, and `git ls-remote origin refs/heads/master` all matched after the push. This Markdown-only follow-up records the resulting hash.
