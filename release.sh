#!/usr/bin/env bash
# Edit this version, then run ./release.sh (Git, Python 3, and gh for recovery).
VERSION="0.9.0"
REMOTE="origin"
RELEASE_POLL_SECONDS="${RELEASE_POLL_SECONDS:-15}"
RELEASE_REGISTER_SECONDS="${RELEASE_REGISTER_SECONDS:-5}"

# The existing .github/workflows/release.yml chooses the operating systems:
# Ubuntu .deb, Arch .pkg.tar.zst, Windows setup.exe, and universal macOS .dmg.
# This script commits changes and pushes a tag; GitHub builds the installers.
# ./release.sh --dry-run previews without changes; --resume-release safely
# monitors or recovers an existing tag without deleting, moving, or overwriting it.
set -euo pipefail

fail() { printf 'Error: %s\n' "$*" >&2; exit 1; }
case "${1:-}" in
    '') [[ $# == 0 ]] || fail 'Unexpected arguments.'; dry_run=false ;;
    --dry-run) [[ $# == 1 ]] || fail 'Unexpected arguments.'; dry_run=true ;;
    --resume-release|--rebuild-macos) [[ $# == 1 ]] || fail 'Unexpected arguments.' ;;
    --help|-h)
        printf '%s\n' 'Edit VERSION at the top, then run ./release.sh.' \
            'Use ./release.sh --dry-run to preview without writing or pushing.' \
            'Use ./release.sh --resume-release to monitor or recover the existing tag (requires gh).' \
            'Recovery reuses an active run, verifies all four installers, and never overwrites a release.' \
            'Use ./release.sh --rebuild-macos to build only the Mac installer from the existing tag (requires gh). This does not publish.' \
            'Includes tracked changes and new source, tests, packaging, CI files, and Images/.' \
            'Other new files must be staged with git add before running this script.' \
            "Monitoring interval: RELEASE_POLL_SECONDS=${RELEASE_POLL_SECONDS} seconds."
        exit 0 ;;
    *) fail 'Usage: ./release.sh [--dry-run|--resume-release|--rebuild-macos|--help]' ;;
esac
command -v git >/dev/null || fail 'Install Git first.'
command -v python3 >/dev/null || fail 'Install Python 3 first.'

# Restrict this shell and its children to at most four available Linux cores.
python3 - <<'PY'
import os
if hasattr(os, 'sched_setaffinity'):
    pid = os.getppid()
    os.sched_setaffinity(pid, sorted(os.sched_getaffinity(pid))[:4])
PY
export CARGO_BUILD_JOBS=4 RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
# Git's compression and index workers also respect the four-thread limit.
git() { command git -c pack.threads=4 -c index.threads=4 "$@"; }
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
[[ -f Cargo.toml && -f Cargo.lock && -f .github/workflows/release.yml ]] ||
    fail 'Keep release.sh in the Beavyr repository root.'
[[ "$(git rev-parse --show-toplevel)" == "$PWD" ]] || fail 'Not at the repository root.'
branch=$(git symbolic-ref --quiet --short HEAD) || fail 'Check out a branch first.'
tag="v$VERSION"
git check-ref-format "refs/tags/$tag" >/dev/null || fail 'Invalid version tag.'
git remote get-url "$REMOTE" >/dev/null || fail "Remote $REMOTE is missing."
[[ -z "$(git ls-files --unmerged)" ]] || fail 'Resolve merge conflicts first.'
for state in MERGE_HEAD CHERRY_PICK_HEAD REVERT_HEAD rebase-merge rebase-apply; do
    [[ ! -e "$(git rev-parse --git-path "$state")" ]] || fail 'Finish the current Git operation first.'
done

# Validate both files before changing either. Update only the root package's
# version in Cargo.lock; dependency versions and checksums stay untouched.
update_versions() {
    python3 - "$VERSION" "$1" <<'PY'
import pathlib
import re
import sys

version, mode = sys.argv[1:]
if not re.fullmatch(r'(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)', version):
    sys.exit('VERSION must have three numbers, for example 0.2.1.')
if any(int(part) > 65535 for part in version.split('.')):
    sys.exit('Each VERSION component must be <= 65535 for the Windows installer.')
manifest = pathlib.Path('Cargo.toml')
lock = pathlib.Path('Cargo.lock')
manifest_text, lock_text = manifest.read_text(), lock.read_text()
package = re.search(r'(?ms)^\[package\]\s*\n(.*?)(?=^\[|\Z)', manifest_text)
if package is None:
    sys.exit('Cargo.toml has no [package] section.')
name = re.search(r'(?m)^name\s*=\s*"([^"]+)"', package[1])
if name is None:
    sys.exit('Cannot find the package name.')
pattern = r'(?m)^(version\s*=\s*")[^"]+("[^\n]*)$'
new_package, count = re.subn(pattern, lambda m: m[1] + version + m[2], package[1])
if count != 1:
    sys.exit('Expected exactly one package version in Cargo.toml.')
entries = list(re.finditer(r'(?ms)^\[\[package\]\]\s*\n(.*?)(?=^\[\[package\]\]|\Z)', lock_text))
roots = [m for m in entries if re.search(r'(?m)^name = "' + re.escape(name[1]) + r'"$', m[1])
         and not re.search(r'(?m)^source\s*=', m[1])]
if len(roots) != 1:
    sys.exit('Expected exactly one local root package in Cargo.lock.')
root = roots[0]
new_root, count = re.subn(pattern, lambda m: m[1] + version + m[2], root[1])
if count != 1:
    sys.exit('Expected exactly one root package version in Cargo.lock.')
if mode == 'write':
    manifest.write_text(manifest_text[:package.start(1)] + new_package + manifest_text[package.end(1):])
    lock.write_text(lock_text[:root.start(1)] + new_root + lock_text[root.end(1):])
PY
}
update_versions check

# Verify tag provenance and one non-empty asset of each required type; print the URL.
# This function consumes release JSON including tagName and targetCommitish on stdin.
verify_release() {
    python3 -c '
import json
import sys

tag, commit = sys.argv[1:3]
data = json.load(sys.stdin)
errors = []
if data.get("isDraft", False):
    errors.append("release is still a draft")
if data.get("tagName") != tag:
    errors.append("release tag name does not match " + tag)
target = data.get("targetCommitish", "")
if target != commit:
    errors.append(
        "release target " + (target or "<missing>") +
        " does not match immutable tag commit " + commit
    )
assets = data.get("assets", [])
suffixes = (".deb", ".pkg.tar.zst", "-setup.exe", "-macos.dmg")
icon_assets = {"16.png", "32.png", "64.png", "128.png", "256.png", "512.png", "1024.png", "beavyr.ico"}
for suffix in suffixes:
    # Count every matching name first, so a valid file plus a zero-byte
    # duplicate cannot pass.
    matches = [
        asset for asset in assets
        if asset.get("name", "").endswith(suffix)
    ]
    if len(matches) != 1:
        errors.append(
            "expected one asset ending in " + suffix +
            ", found " + str(len(matches))
        )
    elif matches[0].get("size", 0) <= 0:
        errors.append("expected a non-empty asset ending in " + suffix)
unexpected = [
    asset.get("name", "") for asset in assets
    if asset.get("name", "") not in icon_assets
    and not any(asset.get("name", "").endswith(suffix) for suffix in suffixes)
]
if unexpected:
    errors.append("unexpected release assets: " + ", ".join(sorted(unexpected)))
if errors:
    sys.exit("Release " + tag + " is incomplete or has unverified provenance: " + "; ".join(errors))
print(data["url"])
' "$tag" "$remote_commit"
}

# Print the remote tag's peeled commit (or the tag ID for a lightweight tag).
remote_tag_commit() {
    local refs oid ref tag_id="" peeled=""
    refs=$(git ls-remote --exit-code "$REMOTE" "refs/tags/$tag" "refs/tags/$tag^{}") || return 1
    while read -r oid ref; do
        [[ "$oid" =~ ^[0-9a-fA-F]{40}([0-9a-fA-F]{24})?$ ]] || return 1
        case "$ref" in
            "refs/tags/$tag")
                [[ -z "$tag_id" || "$tag_id" == "$oid" ]] || return 1
                tag_id="$oid"
                ;;
            "refs/tags/$tag^{}")
                [[ -z "$peeled" || "$peeled" == "$oid" ]] || return 1
                peeled="$oid"
                ;;
        esac
    done <<< "$refs"
    [[ -n "$tag_id" ]] || return 1
    printf '%s\n' "${peeled:-$tag_id}"
}

# The Actions API does not expose the original ref or dispatch inputs. The
# BEAVYR_RECOVERY_V1 workflow therefore puts both in its run display title.
run_inventory() {
    gh api --paginate "repos/$repo/actions/workflows/release.yml/runs?per_page=100" \
        --jq '.workflow_runs[] | {databaseId: .id, displayTitle: .display_title, event: .event, headBranch: .head_branch, headSha: .head_sha, status: .status, conclusion: .conclusion, createdAt: .created_at, url: .html_url} | tojson' |
        python3 -c '
import json
import sys

runs = [json.loads(line) for line in sys.stdin if line.strip()]
print(json.dumps(runs))
'
}

# Select an unambiguous run from run_inventory JSON. Output is id/status/conclusion.
# Exit 3 means no match; exit 4 means that automatic selection is ambiguous.
select_run() {
    local mode="$1" token="${2:-}"
    python3 -c '
import json
import re
import sys

mode, tag, commit, token = sys.argv[1:5]
runs = json.load(sys.stdin)
normal = "Beavyr release refs/tags/" + tag
recovery_prefix = "Beavyr recovery refs/tags/" + tag + " "
active_states = {"queued", "in_progress", "waiting", "pending", "requested", "action_required"}

def compatible(run):
    if run.get("headBranch") != tag or run.get("headSha") != commit:
        return False
    title = run.get("displayTitle", "")
    event = run.get("event", "")
    if title == normal:
        return event in ("push", "workflow_dispatch")
    if title.startswith(recovery_prefix):
        suffix = title[len(recovery_prefix):]
        return event == "workflow_dispatch" and re.fullmatch(r"[0-9a-f]{32}", suffix) is not None
    return False

if mode == "auto":
    selected = [run for run in runs if compatible(run)]
    active = [run for run in selected if run.get("status") in active_states]
    if active:
        # One active run is reusable only when it is the whole compatible set.
        # An older active run plus any newer completed run is ambiguous.
        if len(selected) == 1:
            selected = active
    else:
        selected.sort(key=lambda run: run.get("createdAt", ""), reverse=True)
        if selected:
            newest = selected[0].get("createdAt", "")
            selected = [run for run in selected if run.get("createdAt", "") == newest]
elif mode == "macos-active":
    selected = [
        run for run in runs
        if run.get("status") in active_states
        and run.get("event") == "workflow_dispatch"
        and run.get("displayTitle", "").startswith("Beavyr macOS ")
        and run.get("displayTitle", "").endswith(" " + tag)
    ]
elif mode == "token":
    expected = recovery_prefix + token
    selected = [
        run for run in runs
        if compatible(run) and run.get("displayTitle") == expected
    ]
else:
    print("Unknown run selector: " + mode, file=sys.stderr)
    sys.exit(2)

if len(selected) > 1:
    print("Ambiguous " + mode + " runs for " + tag, file=sys.stderr)
    sys.exit(4)
if not selected:
    sys.exit(3)
run = selected[0]
print("\t".join((str(run["databaseId"]), run.get("status", ""), run.get("conclusion") or "")))
' "$mode" "$tag" "$remote_commit" "$token"
}

# Read the workflow at the exact remote commit, not from the moving branch.
workflow_supports_recovery() {
    gh api "repos/$repo/contents/.github/workflows/release.yml?ref=$remote_commit" --jq .content |
        python3 -c '
import base64
import sys

remote = base64.b64decode(sys.stdin.read())
with open(".github/workflows/release.yml", "rb") as handle:
    local = handle.read()
if remote != local:
    sys.exit("Tagged workflow differs from the reviewed local workflow")
text = remote.decode("utf-8")
required = (
    "BEAVYR_RECOVERY_V1", "recovery_token:", "run-name:", "github.ref",
    "inputs.macos_tag &&", "inputs.recovery_token &&", "Beavyr recovery ",
)
missing = [item for item in required if item not in text]
if missing:
    sys.exit("Tagged workflow lacks safe recovery identity: " + ", ".join(missing))
'
}

RESUME_LOCK_DIR=""
cleanup_resume_lock() {
    if [[ -n "$RESUME_LOCK_DIR" ]]; then
        rmdir "$RESUME_LOCK_DIR" 2>/dev/null || true
        RESUME_LOCK_DIR=""
    fi
}

acquire_resume_lock() {
    local common_dir lock_dir
    common_dir=$(git rev-parse --git-common-dir)
    lock_dir="$common_dir/beavyr-resume-$tag.lock"
    if ! mkdir "$lock_dir" 2>/dev/null; then
        fail "Another release recovery may be active for $tag. Retry after it finishes; remove stale lock $lock_dir only if no recovery is running."
    fi
    RESUME_LOCK_DIR="$lock_dir"
    trap cleanup_resume_lock EXIT
}

release_resume_lock() {
    cleanup_resume_lock
    trap - EXIT
}

# Return 0 and print JSON for an existing release, 3 for a confirmed missing
# release, or the gh error status. Never mistake a network/auth failure for absence.
release_view() {
    local error_file status
    error_file=$(mktemp) || return 1
    if gh release view "$tag" --repo "$repo" --json url,assets,isDraft,tagName,targetCommitish 2>"$error_file"; then
        rm -f "$error_file"
        return 0
    else
        status=$?
        if grep -Eqi '^release not found[[:space:]]*$' "$error_file"; then
            rm -f "$error_file"
            return 3
        fi
        cat "$error_file" >&2
        rm -f "$error_file"
        return "$status"
    fi
}

resume_release() {
    command -v gh >/dev/null || fail 'Install the GitHub CLI (gh) for release recovery.'
    [[ "$RELEASE_POLL_SECONDS" =~ ^[1-9][0-9]*$ ]] ||
        fail 'RELEASE_POLL_SECONDS must be a positive integer.'
    [[ "$RELEASE_REGISTER_SECONDS" =~ ^[0-9]+$ ]] ||
        fail 'RELEASE_REGISTER_SECONDS must be a non-negative integer.'
    remote_commit=$(remote_tag_commit) ||
        fail "Cannot confirm the remote tag and commit for $tag. Check the version and your connection."
    repo=$(gh repo view "$(git remote get-url "$REMOTE")" --json nameWithOwner -q .nameWithOwner)
    [[ -n "$repo" ]] || fail 'Cannot determine the GitHub repository.'

    local release_json release_status snapshot selector_status inventory
    local previous_run="" latest_status="" latest_conclusion=""
    local run_id="" candidate candidate_id attempt token macos_run macos_status macos_conclusion current_commit
    acquire_resume_lock

    # An existing release is never overwritten or used as a reason to rebuild.
    if release_json=$(release_view); then
        printf 'Release %s already exists; verifying it without starting another run.\n' "$tag"
        printf '%s' "$release_json" | verify_release
        current_commit=$(remote_tag_commit) || fail 'Cannot recheck the remote tag after release verification.'
        [[ "$current_commit" == "$remote_commit" ]] ||
            fail "The tag $tag moved during release verification; refusing to certify it."
        return 0
    else
        release_status=$?
        [[ "$release_status" -eq 3 ]] ||
            fail 'Cannot verify whether the release exists; no workflow run was requested.'
    fi

    if ! workflow_supports_recovery; then
        fail "The workflow at $tag differs from the reviewed local workflow, lacks BEAVYR_RECOVERY_V1 identity, or cannot be read. No run was requested; use Actions manually for this older or different tag."
    fi
    inventory=$(run_inventory)

    # A tag-targeted or branch-dispatched Mac-only build is not a full release
    # run. Do not start a second macOS build while one is already active.
    if snapshot=$(printf '%s' "$inventory" | select_run macos-active); then
        IFS=$'\t' read -r macos_run macos_status macos_conclusion <<< "$snapshot"
        fail "Mac-only recovery run $macos_run is already active for $tag; no full run was requested. Wait for it or inspect it in Actions."
    else
        selector_status=$?
        [[ "$selector_status" -eq 3 ]] || fail 'Mac-only run selection was ambiguous or failed; no workflow run was requested.'
    fi

    if snapshot=$(printf '%s' "$inventory" | select_run auto); then
        IFS=$'\t' read -r previous_run latest_status latest_conclusion <<< "$snapshot"
        case "$latest_status" in
            queued|in_progress|waiting|pending|requested|action_required)
                run_id="$previous_run"
                printf 'Reusing identified active Release run %s for %s; no duplicate was requested.\n' "$run_id" "$tag"
                ;;
            *)
                case "$latest_conclusion" in
                    success)
                        fail "The latest identified run for $tag succeeded but its release is missing. Inspect the Publish the release job; refusing to start a duplicate."
                        ;;
                    failure|cancelled)
                        ;;
                    '')
                        fail "The latest identified run for $tag has status $latest_status but no conclusion; refusing an automatic retry."
                        ;;
                    *)
                        fail "The latest identified run for $tag concluded as $latest_conclusion; refusing an automatic retry."
                        ;;
                esac
                ;;
        esac
    else
        selector_status=$?
        [[ "$selector_status" -eq 3 ]] || fail 'Run selection was ambiguous or failed; no workflow run was requested.'
    fi

    if [[ -z "$run_id" ]]; then
        token=$(python3 -c 'import uuid; print(uuid.uuid4().hex)')
        [[ "$token" =~ ^[0-9a-f]{32}$ ]] || fail 'Could not generate a recovery token.'
        printf 'Requesting an identified Release run for the exact tag %s.\n' "$tag"
        gh workflow run release.yml --repo "$repo" --ref "$tag" -f "recovery_token=$token"
        # workflow_dispatch returns no run id. The unique title, exact commit,
        # branch, and event together identify the new run without guessing.
        for attempt in {1..12}; do
            sleep "$RELEASE_REGISTER_SECONDS"
            inventory=$(run_inventory)
            if candidate=$(printf '%s' "$inventory" | select_run token "$token"); then
                candidate_id=${candidate%%$'\t'*}
                if [[ -n "$candidate_id" && "$candidate_id" != "$previous_run" ]]; then
                    run_id="$candidate_id"
                    break
                fi
                fail 'The recovery token matched an unexpected previous run; refusing to monitor it.'
            else
                selector_status=$?
                [[ "$selector_status" -eq 3 ]] || fail 'New run identification was ambiguous or failed; inspect Actions before retrying.'
            fi
        done
        [[ -n "$run_id" ]] ||
            fail "GitHub accepted the request but its token $token did not appear for $tag. Open https://github.com/$repo/actions; a later resume can reuse the identified active run."
    fi

    current_commit=$(remote_tag_commit) || fail 'Cannot recheck the remote tag before monitoring.'
    [[ "$current_commit" == "$remote_commit" ]] ||
        fail "The tag $tag moved during recovery; refusing to monitor or publish an unidentified build."

    # Serialize selection/registration only. Other local invocations can now
    # find and watch the identified active run without dispatching another.
    release_resume_lock
    printf 'Monitoring https://github.com/%s/actions/runs/%s\n' "$repo" "$run_id"
    printf 'If it remains queued, wait or press Ctrl-C; rerunning this command reuses the identified active run.\n'
    if ! gh run watch "$run_id" --repo "$repo" --exit-status --interval "$RELEASE_POLL_SECONDS"; then
        printf 'Error: Release run %s did not succeed; no release was published by this command.\n' "$run_id" >&2
        printf 'Inspect it with: gh run view %s --repo %s --log-failed\n' "$run_id" "$repo" >&2
        return 1
    fi
    current_commit=$(remote_tag_commit) || fail 'Cannot recheck the remote tag after the run.'
    [[ "$current_commit" == "$remote_commit" ]] ||
        fail "The tag $tag moved during the run; inspect the release and tag manually before any further recovery."
    if release_json=$(release_view); then
        printf '%s' "$release_json" | verify_release
        current_commit=$(remote_tag_commit) || fail 'Cannot recheck the remote tag after release verification.'
        [[ "$current_commit" == "$remote_commit" ]] ||
            fail "The tag $tag moved during release verification; refusing to certify it."
        return 0
    else
        release_status=$?
        if [[ "$release_status" -eq 3 ]]; then
            fail "The run succeeded but $tag has no GitHub release. Inspect its Publish the release job; this script will not create or overwrite a release outside the workflow."
        fi
        fail "The run succeeded but its release could not be verified; refusing to retry or overwrite it."
    fi
}

if [[ "${1:-}" == --resume-release ]]; then
    resume_release
    exit 0
fi

if [[ "${1:-}" == --rebuild-macos ]]; then
    command -v gh >/dev/null || fail 'Install the GitHub CLI (gh) for a Mac rebuild.'
    git ls-remote --exit-code --refs "$REMOTE" "refs/tags/$tag" >/dev/null ||
        fail "Cannot find $tag on $REMOTE. Check the version and your connection."
    repo=$(gh repo view "$(git remote get-url "$REMOTE")" --json nameWithOwner -q .nameWithOwner)
    gh workflow run release.yml --repo "$repo" --ref "$branch" -f "macos_tag=$tag"
    printf 'Requested a universal Mac installer for %s. Download beavyr-macos from the Release workflow in Actions.\n' "$tag"
    exit 0
fi

existing_tag() {
    printf 'The tag %s already exists %s.\n' "$tag" "$1" >&2
    printf '%s\n' \
        'If the push failed, use the atomic push command printed on failure.' \
        'Use ./release.sh --resume-release to monitor or recover this exact tag (requires gh).' \
        'Recovery reuses an active run and never deletes, moves, or overwrites the tag or release.' \
        'Use ./release.sh --rebuild-macos for a Mac-only build with the current workflow.' \
        'To include code or workflow changes, choose a new VERSION.' >&2
    exit 1
}
if git show-ref --verify --quiet "refs/tags/$tag"; then
    existing_tag locally
fi
printf 'Release %s from branch %s via %s\n' "$tag" "$branch" "$REMOTE"
printf '%s\n' 'Installers: Ubuntu, Arch Linux, Windows, macOS (Intel + Apple Silicon).' \
    'Will update Cargo.toml/Cargo.lock, commit tracked edits and new project files, and push branch + tag.'
# Do not automatically add unrelated untracked research data or machine-local scripts.
paths=(src tests packaging .github .cargo Images release.sh)
git status --short --untracked-files=normal
if "$dry_run"; then
    printf '%s\n' 'Dry run complete. No files, commits, tags, or remote refs were changed.'
    exit 0
fi

git var GIT_AUTHOR_IDENT >/dev/null || fail 'Configure your Git name and email first.'
git var GIT_COMMITTER_IDENT >/dev/null || fail 'Configure your Git name and email first.'
# Check credentials, remote tags, and branch ancestry before editing or committing.
remote_refs=$(git ls-remote "$REMOTE" "refs/heads/$branch" "refs/tags/$tag") ||
    fail 'Cannot read the remote. Check your GitHub connection and credentials.'
if [[ "$remote_refs" == *$'\t'"refs/tags/$tag"* ]]; then
    existing_tag "on $REMOTE"
fi
if [[ "$remote_refs" == *$'\t'"refs/heads/$branch"* ]]; then
    git fetch --no-tags "$REMOTE" "refs/heads/$branch"
    git merge-base --is-ancestor FETCH_HEAD HEAD ||
        fail 'The remote branch has changes you do not have. Integrate them before releasing.'
fi
update_versions write
git add -u -- .
for path in "${paths[@]}"; do
    [[ ! -e "$path" ]] || git add -A -- "$path"
done
if ! git diff --cached --quiet; then
    git commit -m "Release $tag"
fi
git tag -a "$tag" -m "Beavyr $VERSION"
# Atomic push prevents publishing only the branch or only the tag. Never force.
if ! git push --atomic "$REMOTE" "HEAD:refs/heads/$branch" "refs/tags/$tag:refs/tags/$tag"; then
    printf '\nThe local release commit/tag were kept. After fixing the push error, retry:\n' >&2
    printf '  git push --atomic %q %q %q\n' "$REMOTE" "HEAD:refs/heads/$branch" "refs/tags/$tag:refs/tags/$tag" >&2
    exit 1
fi
printf '\nPushed %s. Follow the Release workflow in the GitHub Actions tab.\n' "$tag"
printf '%s\n' 'When all builds succeed, the installers appear on the GitHub Releases page.' \
    'If the run stalls or fails, use ./release.sh --resume-release to monitor or recover this exact tag.'
