# V0.9.0 RELEASE AND MACOS RUNNER RECOVERY

**Status:** **RELEASED AND VERIFIED**.

**Commit:** No source-code commit was required for the recovery; this is a release and verification record.

*Report date: 2026-12-25.*

## Problem

`release.sh` contained `VERSION="0.9.0"`, and the annotated `v0.9.0` tag existed both locally and on `origin`, but no GitHub release existed. No Actions run for the tag was visible in the repository history. In addition, macOS jobs could remain queued with no runner assigned, preventing the multi-platform release from completing.

## Cause

The evidence did **not** support an invalid macOS runner label:

- GitHub's current runner-image documentation lists both `macos-26-intel` and the ARM64 `macos-26`/`macos-latest` images.
- An Intel recovery job successfully acquired `macos-26-intel` and began compiling.
- The full tag job eventually acquired `macos-latest`, which the log identifies as **`macos-26-arm64`**, and completed both architectures successfully.

The immediate release blocker was therefore hosted-runner queueing, not a demonstrated YAML or macOS 26 incompatibility. The original reason that no Actions run existed for the already-pushed tag cannot be determined from the available history.

The workflow stored at `v0.9.0` is identical to the workflow used by the successful `v0.8.0` release; only the version in `release.sh` changed between those tags. This rules out a tag-specific workflow edit as the cause.

## Correction and recovery

- Kept the existing annotated tag unchanged; it was not deleted, forced, or repointed.
- Did not change runner labels or workflow source without evidence of a defect.
- Dispatched the workflow stored at the exact tag:

```bash
gh workflow run release.yml --repo peter88szabo/Beavyr --ref v0.9.0
```

- The resulting [Actions run 51799570410](https://github.com/peter88szabo/Beavyr/actions/runs/51799570410) used tag commit `3c8a50db78671daf60b1ab42c12b8b4f11bb397c`. All jobs, including macOS and **Publish the release**, completed successfully.
- Redundant recovery builds were cancelled to avoid unnecessary runner consumption. They are not used as verification evidence.

## Resolution and verification

The published release is **[Beavyr v0.9.0](https://github.com/peter88szabo/Beavyr/releases/tag/v0.9.0)**, published at `2026-12-25T15:21:51Z` and not marked draft or prerelease.

| Installer | Size (bytes) | SHA-256 |
|---|---:|---|
| `beavyr_0.9.0_amd64.deb` | 27,684,908 | `29db7bf6ba17e57bc061229eaa68a0522aba87f52e39667f5c33ec0c5e6846cb` |
| `beavyr-0.9.0-1-x86_64.pkg.tar.zst` | 37,012,307 | `109384a25f66037632676b5b24e82f270499030a84f3fd18715b7d5c7b443f58` |
| `beavyr-0.9.0-setup.exe` | 40,388,937 | `2b130debf8542ec5389bba78b02dd070ba07b1414b5b697f38964f77abdc5f34` |
| `beavyr-0.9.0-macos.dmg` | 96,306,067 | `ea6587008e60838624ce1516f658d0b039a7d33274b31b87295927d9d80002bd` |

Verification performed:

- [Published-asset comparison](evidence/release-v090-published-verification.log): all four downloaded release assets are byte-identical to their build artifacts (`cmp` passed), and the hashes above were recomputed.
- [Package metadata](evidence/release-v090-artifact-checks.log): Debian reports version `0.9.0`/`amd64`; Arch reports `0.9.0-1`/`x86_64`; Windows is a Nullsoft PE installer.
- [macOS job log](evidence/release-v090-full-macos.log): the image is `macos-26-arm64`, and `lipo` reports `Architectures in the fat file: stage/beavyr are: x86_64 arm64`.
- [Independent DMG inspection](evidence/release-v090-dmg-verification.log): extraction from the **published** DMG identifies a Mach-O universal binary with two architectures, `x86_64` and `arm64`. `CFBundleShortVersionString` and `CFBundleVersion` are both `0.9.0`.
- [Run summary](evidence/release-v090-run.json), [job summaries](evidence/release-v090-jobs.json), and [release/asset metadata](evidence/release-v090-release.json) record the successful run and published assets.

Local artifact extraction and checks used at most four CPU cores and an 8,000,000,000-byte memory scope.

## Remaining limitations

- Hosted macOS capacity can queue again. The current recovery fallback starts after failure or cancellation, not merely because a job has waited in a queue for a long time. A future queue-timeout/alternative-pool policy can be evaluated separately; it was not needed for this successful release.
- The original missing Actions run cannot be explained retrospectively from the available evidence.
- The app uses an ad-hoc signature, not Apple notarization. Gatekeeper warnings can still appear.
- Package structure, versions, hashes, and Mach-O architectures were verified on Linux. Actual launch smoke tests on physical Intel and Apple Silicon Macs, and installer testing on Windows, remain separate release checks.
- The existing workflow publishes its icon artifacts alongside the four installers; that behavior was left unchanged.

## Commit

No source-code commit was required for this recovery. This Markdown report and its evidence are saved locally; no source-hash follow-up applies.
