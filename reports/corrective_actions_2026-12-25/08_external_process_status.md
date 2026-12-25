# EXTERNAL PROCESS STATUS AND DIAGNOSTIC HANDLING

**Status:** **RESOLVED** for the identified false-success paths.

**Commit:** `790f913648e9656bbe05a07c89b73e3103ab9e86`

*Report written retrospectively: 2026-12-25.*

## Problem

Sparrow/Psi4 frequency handlers were inside the nonzero-status branch. Successful
runs could fall through to xTB parsing, while failed runs could return Ok when a
Hessian file existed. Behemoth UV-Vis could parse a log and return Ok despite a
nonzero exit; the success path could then delete useful diagnostics.

## Cause

Process exit status and parser success were not treated as independent required
conditions, and some parser branches were nested under the wrong status test.

## Correction

- Made non-ORCA nonzero frequency-process exits fail before Sparrow/Psi4/PySCF
  parsing; placed successful Sparrow/Psi4 handlers after the guard.
- Preserved ORCA check_output and PySCF failure-detail behavior.
- Prevented Behemoth nonzero exits from returning Ok even with parseable output,
  and retained parser diagnostics.
- Added fake Psi4 exit 17/0 and fake Behemoth exit 23/0 regressions, including a
  valid-looking Hessian/spectrum on the failing path.

## Resolution and verification

Focused process tests passed (Psi4 2; UV-Vis 6). Final full suite: 1806 passed,
0 failed, 63 ignored (1869 total). Real one-core ORCA regression also passed.
Evidence: [evidence/fix3-process.log](evidence/fix3-process.log), [evidence/fix3-full-suite-final.log](evidence/fix3-full-suite-final.log), and
[evidence/fix3-orca-final.log](evidence/fix3-orca-final.log).

## Remaining limitations

Failed jobs now produce errors rather than silently accepted partial results.
This does not validate every parser or every backend's output format; native
fixtures and real-engine tests remain necessary for newly encountered formats.
