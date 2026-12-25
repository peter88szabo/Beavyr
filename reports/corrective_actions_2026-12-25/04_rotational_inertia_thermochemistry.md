# ROTATIONAL INERTIA AND THERMOCHEMISTRY

**Status:** **RESOLVED** for the identified tensor/DOF defects; near-linear follow-up in
[report 06](06_near_linear_rotational_dof.md).

**Commit:** `1ad7dd8f6580577de6700b0b84b42ce7e94da142`

*Report written retrospectively: 2026-12-25.*

## Problem

The inertia tensor was accumulated from raw coordinates without centre-of-mass
centering and used positive product terms on off-diagonal entries. The physical
tensor about the COM is sum m*((r.r)*I - r*r^T), so those products must be
negative. Eigenvalue division also lacked adequate zero/finite handling. As a
result, rotational constants, entropy, and Gibbs energy could be origin-dependent
or wrong even for centered structures with nonzero products.

## Cause

Rendering-oriented coordinates were passed directly into the physical tensor,
and atomic/linear/nonlinear rotational limits were not represented explicitly.

## Correction

- Used a reference-shifted, accurately centered COM calculation.
- Implemented physical tensor signs, exact CODATA constants, and normalized
  eigensolution with invalid-input errors and finite missing-axis sentinels.
- Made atomic (0), linear (2), and nonlinear (3) rotational DOF handling explicit.
- Made brot_from_coords fallible and propagated errors through both callers.
- Added translation/rotation, atomic/linear, and real ORCA Opt+Freq regressions.

## Resolution and verification

Full suite: 1784 passed, 0 failed, 63 ignored (1847 total).
Evidence: [evidence/fix2-full-suite.log](evidence/fix2-full-suite.log).

Real one-core ORCA water HF/STO-3G OptimizeThenFrequencies comparison passed in
1.75 s. Maximum rotational-constant difference was 2.175e-5 cm^-1; ZPE difference
+3.888e-9 Eh; total thermal correction difference +1.495e-8 Eh; total T*S
difference +6.940e-8 Eh; absolute Gibbs difference -7.569e-8 Eh.
Evidence: [evidence/fix2-orca-thermo-tight.log](evidence/fix2-orca-thermo-tight.log).

## Remaining limitations

The first numerical-rank threshold still erased a resolved small moment in a
near-linear reviewer case. That separate defect was fixed in [report 06](06_near_linear_rotational_dof.md). The ORCA
comparison is strong narrow evidence for water, not proof for every molecule or
external program's conventions.
