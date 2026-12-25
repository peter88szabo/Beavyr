# LICENSE METADATA AND IGNORE RULES

**Status:** **RESOLVED** according to the user's explicit decisions.

**Commit:** `0858ddf72812a03a111504deaeb6e7dedf507f9d`

*Report written retrospectively: 2026-12-25.*

## Problem

Cargo.toml lacked a license field; PKGBUILD said MPL2; AppStream/NSIS metadata said
GPL-3.0-or-later; and LICENSE/README indicated GPLv3/GPL-3.0. Separately,
.gitignore ignored the whole examples/ directory even though tests use fixtures
there, so new fixtures could be accidentally omitted.

## Cause

Packaging metadata had drifted across targets, and a broad ignore rule conflicted
with the repository's fixture layout.

## Correction

Under the user's explicit choice of GPL-3.0-only:
- Set Cargo.toml license="GPL-3.0-only".
- Aligned PKGBUILD, AppStream, and Windows NSIS metadata and added the actual
  origin homepage.
- Removed the whole-/examples ignore while retaining binary scratch exclusions;
  added Python bytecode-cache patterns.
- Left orphaned chirality/pKa/SMILES source/docs unchanged and made no tracked
  artifact removals, as explicitly requested.

## Resolution and verification

Full suite: 1826 passed, 0 failed, 63 ignored. Cargo metadata locked/offline
reported GPL-3.0-only; PKGBUILD bash -n passed; AppStream xmllint passed and
appstreamcli reported successful pedantic validation with one pedantic item.
Ignore checks confirmed existing binary scratch remains ignored, pyc matches the
new pattern, and prospective examples XYZ is not ignored.
Evidence: [evidence/fix6-full-1.log](evidence/fix6-full-1.log) and [evidence/fix6-cargo-metadata.json](evidence/fix6-cargo-metadata.json).

## Remaining limitations

makensis and makepkg were unavailable; NSIS was a string-only change and PKGBUILD
received shell-syntax validation. Third-party paper redistribution rights were not
assessed. Tracked artifacts and the unrelated session note remain because the user
explicitly prohibited cleanup in this task.
