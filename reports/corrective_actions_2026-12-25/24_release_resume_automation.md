# SAFE RELEASE RESUME AND FUTURE-TAG PUBLICATION

**Status:** **IMPLEMENTED AND VERIFIED LOCALLY; NOT COMMITTED OR PUSHED**.

**Baseline:** `2448612833ad0ed484c265fa4fa1ae1b638143c5`  
*Report date: 2026-12-25.*

## Problem

The release script stopped when `VERSION` already had a local or remote tag. Recovery depended on manual Actions operations, while `--rebuild-macos` only requested an artifact and did not monitor it. A stalled or failed multi-platform release had no repeatable, idempotent command-line recovery path.

The current workflow also required a `push` event for publication, so a manually dispatched full build on an exact tag could compile successfully but skip publication. Independent safety reviews identified additional risks: ambiguous run identity, truncated run inventory, concurrent recovery, generic HTTP 404 handling, duplicate/zero-byte assets, unexpected files uploaded through `dist/*`, and existing releases whose target commit could not be established.

## Cause

- Existing-tag handling exited with manual instructions instead of resuming an identified run.
- The Actions API does not expose the original ref or dispatch inputs directly in the run-list fields previously used.
- `gh workflow run` returns no run ID, so a new run must be identified unambiguously before monitoring.
- The publish guard excluded manual tag recovery, and the release job uploaded unrestricted `dist/*`.
- GitHub releases can record a branch such as `master` as `targetCommitish`; that is not immutable proof of the built commit.
- Hosted macOS runner availability is external to the script and workflow.

## Correction

### `release.sh`

Added `./release.sh --resume-release` with fail-closed behavior:

- Resolves the exact remote tag and peeled commit, rejecting malformed or conflicting `ls-remote` records. Lightweight tags fall back to their tag object ID.
- Verifies an existing release before considering a build. The release must be non-draft, have the exact tag name, and record an immutable `targetCommitish` equal to the current remote peeled commit. Ambiguous targets such as `master` require manual confirmation.
- Requires exactly one non-empty installer for each of `.deb`, `.pkg.tar.zst`, `-setup.exe`, and `-macos.dmg`. All matching names are counted before checking size, so a valid-plus-zero-byte duplicate fails.
- Allows only the eight known icon names in addition to the installers and rejects unexpected assets.
- Accepts only the exact `release not found` error as confirmed absence. Network errors, authentication failures, and generic/ambiguous HTTP 404 responses do not dispatch anything.
- Reads the workflow at the exact remote commit and requires it to be byte-identical to the reviewed local workflow with the `BEAVYR_RECOVERY_V1` identity schema. Older or different tagged workflows are manual-only.
- Paginates the Actions workflow-runs API to exhaustion; any page error aborts recovery rather than using partial inventory.
- Reuses only an unambiguous full-tag run whose title identifies `refs/tags/...`, whose head branch and peeled SHA match, and whose event is valid. Mac-only and same-named branch runs are excluded. Active Mac-only recovery blocks a duplicate full dispatch.
- Examines the whole compatible run set. Mixed active/completed sets, multiple active runs, and tied ambiguous latest runs fail closed.
- Dispatches the exact tag with a unique 32-hex recovery token only when permitted. Registration requires the exact token title, `workflow_dispatch`, tag branch, and peeled SHA.
- Uses an atomic local lock through selection and registration, then releases it before the potentially long watch. Crash-stale locks require explicit manual confirmation before removal.
- Rechecks the remote tag before monitoring and after the run/verification. Tag movement fails closed.
- Never runs `gh release create`, `release edit`, `release delete`, or `run download` from the script.

`RELEASE_POLL_SECONDS` defaults to `15`; `RELEASE_REGISTER_SECONDS` defaults to `5`. Existing four-core affinity, build-thread limits, and strict version checks are preserved.

### Release workflow

- `run-name` records the full `github.ref` and either Mac-only mode or the recovery token. Mac-only mode takes precedence if both inputs are present; push events use the normal release title.
- Manual publication is allowed only for a full `workflow_dispatch` on an exact tag with blank `macos_tag`. Branch dispatches and Mac-only recovery cannot publish. All platform jobs must succeed.
- The publish job compares the tag's current peeled commit through the Commits API with `GITHUB_SHA` before publication.
- The complete `dist` set is validated before creation: four unique non-empty installers and eight exact non-empty icon files. Unexpected, hidden, duplicate, empty, and non-regular files fail validation.
- Only the validated 12-file manifest is passed to `gh release create`; unrestricted `dist/*` is no longer used.
- Creation uses `--verify-tag --target "$GITHUB_SHA"` and never uses `--clobber`, so future releases record an explicit built-SHA target and existing tags/releases are not overwritten.

### Regression coverage

Added `tests/release_resume_test.sh`, using a temporary real Git repository, a local bare remote, and a mocked `gh`. The mock refuses unexpected or mutating GitHub commands. It models run title/SHA/branch/event, multiple pages of inventory, workflow bytes, release provenance, and asset metadata.

## Resolution and verification

- **32/32 checks passed** with `BASH_COMPAT=3.2`, including exact-tag dispatch, active-run reuse, Mac-only/branch exclusion, mixed-run ambiguity, inventory beyond 50 entries, token/event validation, stale registration, local lock contention, old/different workflow refusal, ambiguous 404/target handling, and missing/duplicate/zero-byte/unexpected assets.
- The workflow file-set validator was executed locally: the exact 12-file manifest passed; an extra text file, a hidden file, and a valid-plus-empty duplicate installer were rejected.
- `actionlint` **1.7.12** passed the final workflow. Its downloaded archive matched the published SHA-256 `8aca8db96f1b94770f1b0d72b6dddcb1ebb8123cb3712530b08cc387b349a3d8`.
- Bash syntax, PyYAML parsing, scoped whitespace checks, publish guards, runner labels, tag-move checks, and explicit-manifest creation checks passed.
- Read-only GitHub probes confirmed that annotated tag run `head_branch` is `v0.9.0`, `head_sha` is the peeled commit, the Commits API returns that peeled SHA, and a missing release reports exactly `release not found`.
- The final real read-only check against historical `v0.9.0` **exited 1 as intended**: its release records `targetCommitish: master`, not immutable commit `3c8a50db78671daf60b1ab42c12b8b4f11bb397c`. The script refused automatic provenance certification. The tag stayed at `5e30c461de30632f11fd405c7eebf85c8d81e73f`, the lock was released, and the wrapper recorded only `repo view` and `release view`.
- No Beavyr workflow was dispatched, no build was cancelled, and no tag or release was changed during this task.

All test and validation commands ran with CPUs `0-3`, `CPUQuota=400%`, `MemoryMax=8000000000`, and `CARGO_BUILD_JOBS=4`.

## Commit

**No commit or push was made for this request.** The changes and this report are local at baseline `2448612833ad0ed484c265fa4fa1ae1b638143c5`. The unrelated modified file `coninue_codex_2026_12_23.txt` was not touched or staged. Report 23 remains a separate historical record of the completed `v0.9.0` release.

## Evidence

| Evidence | Result |
|---|---|
| [Verified recovery suite](evidence/release-resume-verified-tests.log) | 32/32 checks passed with Bash 3.2 compatibility mode and the resource cap recorded in the log. |
| [Syntax and workflow validation](evidence/release-resume-verified-syntax-workflow.log) | Bash, YAML, whitespace, identity, publish-guard, and manifest checks passed. |
| [Final actionlint](evidence/release-resume-final-actionlint.log) | Checksum-verified actionlint 1.7.12 passed; the earlier evidence-command formatting error is retained in the raw log. |
| [Read-only GitHub identity probes](evidence/release-resume-github-identity.log) | Annotated-tag SHA/branch behavior, exact missing-release error, and published asset names recorded. |
| [Real historical-target check](evidence/release-resume-verified-real-provenance.log) | Expected fail-closed result for `targetCommitish: master`; tag unchanged, lock released, no mutation. |
| [Release script](../../release.sh) | Recovery, identity, provenance, and asset verification implementation. |
| [Release workflow](../../.github/workflows/release.yml) | Identified manual publication, tag-move guard, and explicit 12-file manifest. |
| [Regression test](../../tests/release_resume_test.sh) | Reproducible local mock and workflow-validator suite. |
| [Report validation](evidence/release-resume-report-validation.log) | Local Markdown links, required sections, and Markdown-only report format checked. |

## Remaining limitations

- No real future-tag manual dispatch was performed. The next intentional release must confirm end-to-end that GitHub records the explicit SHA `targetCommitish` and that the identified manual publish path works as validated locally.
- Historical `v0.9.0` has an ambiguous `master` target, so the new command intentionally refuses to certify it automatically. Its assets were independently verified in report 23; this new provenance check does not invalidate that historical evidence.
- Older or byte-different tagged workflows are manual-only. This is deliberate fail-closed behavior, not a claim that those workflows are malicious or broken.
- The local lock is not distributed. Simultaneous first invocations on different machines can still queue duplicate builds and consume metered runner time. Unique tokens prevent wrong-run attachment, and no-clobber publication protects existing releases, but cross-machine duplicate prevention is not claimed.
- A crash can leave the local lock directory behind. It must be removed only after confirming that no recovery is active.
- Hosted runner capacity and queue time cannot be guaranteed or created by these changes.
- `gh release create` and asset upload are not one atomic transaction. The explicit manifest prevents unexpected files, but a network/upload failure can still leave a partial release requiring manual inspection.
- Exact `release not found` matching is intentionally conservative and may vary across `gh` versions; unmatched wording requires manual confirmation.
- Asset and provenance checks do not replace checksum, package metadata, architecture, signature, installer-launch, or scientific functionality validation.
- The Rust test suite was not rerun because this task changes shell/workflow automation only; no Rust source was modified.
