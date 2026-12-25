# WHOLE-REPOSITORY ASSESSMENT

**Baseline:** `f12c339` (Beavyr 0.9.0), inspected before the corrective commits.

*Report written retrospectively: 2026-12-25.*

## Scope

The review covered the repository structure and all major source areas, not every
line of generated data or fixtures. The baseline contained 433 Rust files and
187,762 Rust lines. It used Rust 2021, Bevy 0.19.1, bevy_egui 0.42.0, and egui
0.36.1. Large generated data and UI/driver files were included in the
maintainability assessment.

## Overall assessment

Beavyr was and remains an exceptionally ambitious molecular workbench with a
modern Bevy/egui front end and substantial computational-chemistry domain effort.
It is best characterized as a rapidly evolved research application, not as a
production-certified scientific library.

The initial subjective scores were:
- Modernity: 7.5/10.
- Feature breadth: 9/10.
- Maintainability/code quality: 4/10.
- Scientific reliability for unattended quantitative production: 2.5/10.
- Practical value for interactive/preliminary work: 7-8/10.

The corrective commits close several concrete critical defects, so the old
reliability score must not be quoted as a measurement of the latest tree. No new
numerical score or blanket certification is assigned without a fresh full review.

## Strengths

- Modern Bevy resources, system sets, messages, egui integration, gizmos, and
  asynchronous task pools; cancellable background jobs and isolated scratch dirs.
- Versioned RON projects with validation and restore support.
- Broad builder/viewer, trajectory, orbital, spectrum, normal-mode,
  thermochemistry, vibronic, conformer, PES, and TS-guess functionality.
- Backend-independent f64 optimization objectives with explicit units.
- Useful fixture/unit tests and opt-in native-engine tests, including analytic
  gradient checks and independent numerical references in narrow modules.

## Important problems found at baseline

- Selected QC method and actual backend configuration could disagree.
- Inertia used uncentered coordinates and incorrect off-diagonal signs;
  rank-deficient SVD/Kabsch could return nonorthogonal superpositions.
- External nonzero exits and incomplete/nonfinite Molden data could be accepted.
- Jacobi exhaustion could return an unchecked answer; optimizer/TS/conformer
  convergence safeguards had false-success paths.
- Some QC boundaries lost f64 precision through display-oriented f32 values.
- Capability metadata, spectrum conventions, and truncated conformer populations
  could misrepresent what was computed.
- Formatting/Clippy/CI debt, giant files, orphaned chirality/pKa/SMILES source,
  tracked artifacts, and inconsistent license metadata reduced maintainability
  and release clarity.

## Resolution map and remaining value

Reports 02-17 document the completed corrections and their exact verification.
Reports 18-21 are reserved for the current input-validation, capability-metadata,
conformer-population, and spectrum-convention work; those items are not claimed
as resolved until their own reports exist.

Appropriate use remains interactive molecular building/viewing, preliminary
small-molecule workflows, and QC pre/post-processing with independent checks.
Unattended publication pipelines, global conformer claims, quantitative spectral
densities, and unexamined external-output parsing still require particular care.
DREIDING parameter coverage is limited, conformer search is heuristic, display
coordinates remain f32 by design, and formatting/strict-Clippy debt remains open.
Orphaned chirality/pKa/SMILES source and tracked artifacts were deliberately left
unchanged under the user's explicit decisions; they are not represented as fixed.
