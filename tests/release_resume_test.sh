#!/usr/bin/env bash
# Exercise release.sh --resume-release against a local Git remote and a mock gh.
# No real GitHub workflow, release, artifact, or tag is accessed or changed.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
MOCK_BIN="$TMP/bin"
STATE="$TMP/state"
LOG="$TMP/gh.log"
REPO="$TMP/repo"
ORIGIN="$TMP/origin.git"
mkdir -p "$MOCK_BIN" "$STATE"
export MOCK_GH_STATE="$STATE" MOCK_GH_LOG="$LOG"
export MOCK_DEFAULT_RELEASE="$TMP/default-release.json"
export PATH="$MOCK_BIN:/usr/bin:/bin"

cat > "$MOCK_DEFAULT_RELEASE" <<'JSON'
{
  "url": "https://example.invalid/releases/v0.9.0",
  "isDraft": false,
  "assets": [
    {"name": "beavyr_0.9.0_amd64.deb", "size": 100},
    {"name": "beavyr-0.9.0-1-x86_64.pkg.tar.zst", "size": 100},
    {"name": "beavyr-0.9.0-setup.exe", "size": 100},
    {"name": "beavyr-0.9.0-macos.dmg", "size": 100}
  ]
}
JSON

cat > "$MOCK_BIN/gh" <<'PY'
#!/usr/bin/python3
import base64
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import sys

args = sys.argv[1:]
state = Path(os.environ["MOCK_GH_STATE"])
log = Path(os.environ["MOCK_GH_LOG"])
with log.open("a") as handle:
    handle.write("gh " + shlex.join(args) + "\n")

def read(name, default=""):
    path = state / name
    return path.read_text().strip() if path.exists() else default

def write(name, value):
    (state / name).write_text(str(value))

def increment(name):
    write(name, int(read(name, "0") or "0") + 1)

def legacy_run():
    run_id = read("run_id")
    return {
        "databaseId": int(run_id),
        "displayTitle": read("display_title", "Beavyr release refs/tags/v0.9.0"),
        "event": read("event", "workflow_dispatch"),
        "headBranch": read("head_branch", "v0.9.0"),
        "headSha": read("head_sha", os.environ["MOCK_COMMIT"]),
        "status": read("status", "queued"),
        "conclusion": read("conclusion") or None,
        "createdAt": read("created_at", "2026-12-25T00:00:00Z"),
        "url": "https://example.invalid/runs/" + run_id,
    }

def inventory():
    path = state / "runs.json"
    if path.exists():
        return json.loads(path.read_text())
    return [legacy_run()] if read("run_id") else []

def save_inventory(runs):
    write("runs.json", json.dumps(runs))

def input_value(name):
    prefix = name + "="
    for arg in args:
        if arg.startswith(prefix):
            return arg[len(prefix):]
    return ""

def new_run(token):
    run_id = read("next_run_id", "4242")
    return {
        "databaseId": int(run_id),
        "displayTitle": read("new_display_title", "Beavyr recovery refs/tags/v0.9.0 " + token),
        "event": read("new_event", "workflow_dispatch"),
        "headBranch": read("new_head_branch", "v0.9.0"),
        "headSha": read("new_head_sha", os.environ["MOCK_COMMIT"]),
        "status": "queued",
        "conclusion": None,
        "createdAt": read("new_created_at", "2026-12-25T00:00:01Z"),
        "url": "https://example.invalid/runs/" + run_id,
    }

if not args:
    sys.exit(90)

if args[0] == "repo" and args[1:2] == ["view"]:
    print("example/Beavyr")
    sys.exit(0)

if args[0] == "api":
    endpoint = next((arg for arg in args[1:] if arg.startswith("repos/")), "")
    if endpoint == "repos/example/Beavyr/actions/workflows/release.yml/runs?per_page=100":
        if "--paginate" not in args:
            print("mock refusal: run inventory is not paginated", file=sys.stderr)
            sys.exit(90)
        for run in inventory():
            print(json.dumps(run))
        sys.exit(0)
    expected = "repos/example/Beavyr/contents/.github/workflows/release.yml?ref=" + os.environ["MOCK_COMMIT"]
    if endpoint != expected:
        print("mock refusal: unexpected API endpoint or non-exact workflow commit", file=sys.stderr)
        sys.exit(90)
    custom_workflow = state / "workflow_text"
    if custom_workflow.exists():
        text = custom_workflow.read_text()
    elif read("workflow_supported", "1") == "0":
        text = "name: Release\non: workflow_dispatch\n"
    else:
        text = Path(os.environ["MOCK_WORKFLOW"]).read_text()
    print(base64.b64encode(text.encode()).decode())
    sys.exit(0)

if args[0] == "workflow" and args[1:2] == ["run"]:
    token = input_value("recovery_token")
    if "--ref" not in args or args[args.index("--ref") + 1] != "v0.9.0":
        print("mock refusal: recovery must dispatch the exact v0.9.0 tag", file=sys.stderr)
        sys.exit(90)
    if re.fullmatch(r"[0-9a-f]{32}", token) is None or input_value("macos_tag"):
        print("mock refusal: full recovery needs a unique token and no macos_tag", file=sys.stderr)
        sys.exit(90)
    increment("dispatch_count")
    write("last_token", token)
    if read("skip_dispatch_run", "0") != "1":
        runs = inventory()
        runs.append(new_run(token))
        save_inventory(runs)
        write("run_id", read("next_run_id", "4242"))
    sys.exit(0)

if args[0] == "run" and args[1:2] == ["watch"]:
    run_id = args[2]
    runs = inventory()
    matches = [run for run in runs if str(run["databaseId"]) == run_id]
    if len(matches) != 1:
        print("mock refusal: watched an unexpected or ambiguous run", file=sys.stderr)
        sys.exit(90)
    increment("watch_count")
    watch_exit = int(read("watch_exit", "0") or "0")
    matches[0]["status"] = "completed"
    matches[0]["conclusion"] = "failure" if watch_exit else "success"
    save_inventory(runs)
    if watch_exit:
        sys.exit(watch_exit)
    if read("watch_publishes", "1") == "1":
        source = state / "published-release.json"
        if not source.exists():
            source = Path(os.environ["MOCK_DEFAULT_RELEASE"])
        shutil.copyfile(source, state / "release.json")
    sys.exit(0)

if args[0] == "release" and args[1:2] == ["view"]:
    error = read("release_error")
    if error:
        print(error, file=sys.stderr)
        sys.exit(1)
    release = state / "release.json"
    if not release.exists():
        print("release not found", file=sys.stderr)
        sys.exit(1)
    data = json.loads(release.read_text())
    data.setdefault("tagName", "v0.9.0")
    data.setdefault("targetCommitish", os.environ["MOCK_COMMIT"])
    sys.stdout.write(json.dumps(data))
    sys.exit(0)

# In particular, refuse release create/edit/delete and run download. Recovery
# must leave publication to the workflow and must not overwrite existing assets.
print("mock refusal: unexpected or mutating gh command: " + shlex.join(args), file=sys.stderr)
sys.exit(97)
PY
chmod +x "$MOCK_BIN/gh"

mkdir -p "$REPO/.github/workflows"
cp "$ROOT/release.sh" "$REPO/release.sh"
cp "$ROOT/.github/workflows/release.yml" "$REPO/.github/workflows/release.yml"
cat > "$REPO/Cargo.toml" <<'EOF'
[package]
name = "beavyr"
version = "0.9.0"
edition = "2021"

[dependencies]
EOF
cat > "$REPO/Cargo.lock" <<'EOF'
version = 3

[[package]]
name = "beavyr"
version = "0.9.0"
EOF
git init -q -b master "$REPO"
git -C "$REPO" config user.name 'Release Test'
git -C "$REPO" config user.email 'release-test@example.invalid'
git -C "$REPO" add Cargo.toml Cargo.lock release.sh .github/workflows/release.yml
git -C "$REPO" commit -qm 'Release test fixture'
git -C "$REPO" tag -a v0.9.0 -m 'Beavyr 0.9.0'
MOCK_COMMIT=$(git -C "$REPO" rev-parse 'v0.9.0^{commit}')
MOCK_WORKFLOW="$REPO/.github/workflows/release.yml"
export MOCK_COMMIT MOCK_WORKFLOW
git init -q --bare "$ORIGIN"
git -C "$REPO" remote add origin "$ORIGIN"
git -C "$REPO" push -q origin master v0.9.0

fail() {
    printf 'not ok - %s\n' "$*" >&2
    printf '%s\n' '--- command output ---' "$OUTPUT" '--- mock gh log ---' >&2
    [[ ! -f "$LOG" ]] || cat "$LOG" >&2
    exit 1
}

reset_state() {
    rm -rf "$STATE"
    mkdir -p "$STATE"
    : > "$LOG"
    OUTPUT=""
    STATUS=0
}

write_many_runs() {
    python3 - "$STATE/runs.json" "$MOCK_COMMIT" "$1" <<'PY'
import json
from pathlib import Path
import sys
path, commit, mode = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
runs = []
for index in range(60):
    run_id = 1000 + index
    runs.append({
        "databaseId": run_id,
        "displayTitle": "Beavyr release refs/heads/other",
        "event": "workflow_dispatch",
        "headBranch": "other",
        "headSha": commit,
        "status": "completed",
        "conclusion": "success",
        "createdAt": f"2026-12-25T00:00:{index:02d}Z",
        "url": f"https://example.invalid/runs/{run_id}",
    })
if mode == "active-last":
    runs.append({
        "databaseId": 4242,
        "displayTitle": "Beavyr release refs/tags/v0.9.0",
        "event": "workflow_dispatch",
        "headBranch": "v0.9.0",
        "headSha": commit,
        "status": "in_progress",
        "conclusion": None,
        "createdAt": "2026-12-25T00:00:00Z",
        "url": "https://example.invalid/runs/4242",
    })
elif mode != "none":
    raise SystemExit("unknown many-run mode: " + mode)
path.write_text(json.dumps(runs))
PY
}

run_resume() {
    set +e
    OUTPUT=$(cd "$REPO" && RELEASE_POLL_SECONDS=1 RELEASE_REGISTER_SECONDS=0 \
        bash ./release.sh --resume-release 2>&1)
    STATUS=$?
    set -e
}

count() {
    if [[ -f "$STATE/$1" ]]; then
        cat "$STATE/$1"
    else
        printf '0\n'
    fi
}

expect_status() {
    [[ "$STATUS" -eq "$1" ]] || fail "expected status $1, got $STATUS"
}

expect_output() {
    [[ "$OUTPUT" == *"$1"* ]] || fail "output does not contain: $1"
}

expect_count() {
    local actual
    actual=$(count "$1")
    [[ "$actual" == "$2" ]] || fail "expected $1=$2, got $actual"
}

expect_no_mutation() {
    if grep -Eq 'gh (release (create|edit|delete)|run download)' "$LOG"; then
        fail 'recovery attempted a mutating release or artifact command'
    fi
}

expect_lock_released() {
    [[ ! -d "$REPO/.git/beavyr-resume-v0.9.0.lock" ]] || fail 'recovery lock was not released'
}

passed=0
pass() {
    passed=$((passed + 1))
    printf 'ok %d - %s\n' "$passed" "$1"
}

reset_state
run_resume
expect_status 0
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'Monitoring https://github.com/example/Beavyr/actions/runs/4242'
expect_output 'https://example.invalid/releases/v0.9.0'
grep -q -- '--ref v0.9.0' "$LOG" || fail 'new dispatch did not use the exact tag'
expect_no_mutation
expect_lock_released
pass 'new tag dispatch is monitored and verified'

reset_state
printf '4242\n' > "$STATE/run_id"
printf 'in_progress\n' > "$STATE/status"
run_resume
expect_status 0
expect_count dispatch_count 0
expect_count watch_count 1
expect_output 'Reusing identified active Release run 4242'
expect_no_mutation
expect_lock_released
pass 'active run is reused without a duplicate dispatch'

reset_state
printf '4242\n' > "$STATE/run_id"
printf 'in_progress\n' > "$STATE/status"
printf 'Beavyr macOS refs/tags/v0.9.0 v0.9.0\n' > "$STATE/display_title"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'Mac-only recovery run 4242'
expect_no_mutation
expect_lock_released
pass 'active Mac-only run blocks a duplicate full dispatch'

reset_state
printf '4100\n' > "$STATE/run_id"
printf 'in_progress\n' > "$STATE/status"
printf 'Beavyr release refs/heads/v0.9.0\n' > "$STATE/display_title"
printf '4242\n' > "$STATE/next_run_id"
run_resume
expect_status 0
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'actions/runs/4242'
[[ "$OUTPUT" != *'actions/runs/4100'* ]] || fail 'same-named branch run was reused'
expect_no_mutation
expect_lock_released
pass 'same-named branch run is not mistaken for a tag run'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/release.json"
run_resume
expect_status 0
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'already exists; verifying it without starting another run'
expect_no_mutation
expect_lock_released
pass 'existing immutable-target release is idempotent and is not overwritten'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/release.json"
python3 - "$STATE/release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
data["targetCommitish"] = "master"
path.write_text(json.dumps(data))
PY
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'unverified provenance'
expect_output 'does not match immutable tag commit'
expect_no_mutation
expect_lock_released
pass 'ambiguous existing-release target requires manual confirmation'

reset_state
mkdir "$REPO/.git/beavyr-resume-v0.9.0.lock"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'Another release recovery may be active'
[[ -d "$REPO/.git/beavyr-resume-v0.9.0.lock" ]] || fail 'another owner lock was removed'
rmdir "$REPO/.git/beavyr-resume-v0.9.0.lock"
expect_no_mutation
expect_lock_released
pass 'local lock contention refuses a concurrent dispatch'

reset_state
printf 'socket timeout while reading release\n' > "$STATE/release_error"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'socket timeout while reading release'
expect_output 'Cannot verify whether the release exists'
expect_no_mutation
expect_lock_released
pass 'release lookup errors never trigger a dispatch'

reset_state
printf 'HTTP 404: Not Found\n' > "$STATE/release_error"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'HTTP 404: Not Found'
expect_output 'Cannot verify whether the release exists'
expect_no_mutation
expect_lock_released
pass 'ambiguous HTTP 404 never authorizes a dispatch'

reset_state
printf '0\n' > "$STATE/workflow_supported"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'BEAVYR_RECOVERY_V1'
expect_output 'No run was requested'
expect_no_mutation
expect_lock_released
pass 'older tagged workflow is manual-only'

reset_state
cp "$MOCK_WORKFLOW" "$STATE/workflow_text"
printf '# byte difference despite the marker\n' >> "$STATE/workflow_text"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'differs from the reviewed local workflow'
expect_no_mutation
expect_lock_released
pass 'marked but byte-different tagged workflow is manual-only'

reset_state
printf '1\n' > "$STATE/watch_exit"
run_resume
expect_status 1
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'did not succeed'
expect_output '--log-failed'
[[ ! -e "$STATE/release.json" ]] || fail 'failed watch unexpectedly published'
expect_no_mutation
expect_lock_released
pass 'failed run returns nonzero and gives log guidance'

reset_state
printf '0\n' > "$STATE/watch_publishes"
run_resume
expect_status 1
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'no GitHub release'
expect_no_mutation
expect_lock_released
pass 'successful build without publication fails closed'

reset_state
printf '4100\n' > "$STATE/run_id"
printf 'completed\n' > "$STATE/status"
printf 'success\n' > "$STATE/conclusion"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'refusing to start a duplicate'
expect_no_mutation
expect_lock_released
pass 'completed successful run is not duplicated when release is missing'

reset_state
printf '4100\n' > "$STATE/run_id"
printf 'completed\n' > "$STATE/status"
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'no conclusion'
expect_output 'refusing an automatic retry'
expect_no_mutation
expect_lock_released
pass 'unknown completed-run state never triggers a retry'

reset_state
python3 - "$STATE/runs.json" "$MOCK_COMMIT" <<'PY'
import json
from pathlib import Path
import sys
path, commit = Path(sys.argv[1]), sys.argv[2]
base = {
    "displayTitle": "Beavyr release refs/tags/v0.9.0",
    "event": "workflow_dispatch",
    "headBranch": "v0.9.0",
    "headSha": commit,
    "url": "https://example.invalid/runs/identity",
}
runs = [
    dict(base, databaseId=4100, status="in_progress", conclusion=None,
         createdAt="2026-12-25T00:00:00Z"),
    dict(base, databaseId=4200, status="completed", conclusion="failure",
         createdAt="2026-12-25T00:00:01Z"),
]
path.write_text(json.dumps(runs))
PY
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'Run selection was ambiguous'
expect_no_mutation
expect_lock_released
pass 'mixed active and completed compatible runs are ambiguous'

reset_state
write_many_runs active-last
run_resume
expect_status 0
expect_count dispatch_count 0
expect_count watch_count 1
expect_output 'Reusing identified active Release run 4242'
expect_no_mutation
expect_lock_released
pass 'active run beyond the first 50 inventory entries is reused'

reset_state
write_many_runs none
run_resume
expect_status 0
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'actions/runs/4242'
expect_no_mutation
expect_lock_released
pass 'new token is found beyond the first 50 inventory entries'

reset_state
printf '4100\n' > "$STATE/run_id"
printf 'completed\n' > "$STATE/status"
printf 'failure\n' > "$STATE/conclusion"
printf '4242\n' > "$STATE/next_run_id"
run_resume
expect_status 0
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'actions/runs/4242'
grep -q -- '--ref v0.9.0' "$LOG" || fail 'retry did not use the exact tag'
expect_no_mutation
expect_lock_released
pass 'failed run can be retried as a new exact-tag run'

reset_state
printf '4100\n' > "$STATE/run_id"
printf 'completed\n' > "$STATE/status"
printf 'failure\n' > "$STATE/conclusion"
printf '1\n' > "$STATE/skip_dispatch_run"
run_resume
expect_status 1
expect_count dispatch_count 1
expect_count watch_count 0
expect_output 'did not appear'
expect_no_mutation
expect_lock_released
pass 'stale run registration is never watched as a new build'

reset_state
printf 'push\n' > "$STATE/new_event"
run_resume
expect_status 1
expect_count dispatch_count 1
expect_count watch_count 0
expect_output 'did not appear'
expect_no_mutation
expect_lock_released
pass 'registration rejects the right token with the wrong event'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/release.json"
python3 - "$STATE/release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
data["assets"] = [a for a in data["assets"] if not a["name"].endswith("-macos.dmg")]
path.write_text(json.dumps(data))
PY
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'incomplete'
expect_output '-macos.dmg'
expect_no_mutation
expect_lock_released
pass 'existing release with a missing installer is rejected'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/release.json"
python3 - "$STATE/release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
data["isDraft"] = True
path.write_text(json.dumps(data))
PY
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'release is still a draft'
expect_no_mutation
expect_lock_released
pass 'draft release is not accepted as published'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/published-release.json"
python3 - "$STATE/published-release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
data["assets"].append({"name": "duplicate.deb", "size": 100})
path.write_text(json.dumps(data))
PY
run_resume
expect_status 1
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'expected one asset ending in .deb, found 2'
expect_no_mutation
expect_lock_released
pass 'duplicate installer asset is rejected after a run'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/release.json"
python3 - "$STATE/release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
data["assets"].append({"name": "zero-duplicate.deb", "size": 0})
path.write_text(json.dumps(data))
PY
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'expected one asset ending in .deb, found 2'
expect_no_mutation
expect_lock_released
pass 'valid plus zero-byte duplicate installer is rejected'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/published-release.json"
python3 - "$STATE/published-release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
for asset in data["assets"]:
    if asset["name"].endswith("-macos.dmg"):
        asset["size"] = 0
path.write_text(json.dumps(data))
PY
run_resume
expect_status 1
expect_count dispatch_count 1
expect_count watch_count 1
expect_output 'expected a non-empty asset ending in -macos.dmg'
expect_no_mutation
expect_lock_released
pass 'zero-byte installer is rejected after a run'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/release.json"
python3 - "$STATE/release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
data["assets"].append({"name": "unexpected.txt", "size": 100})
path.write_text(json.dumps(data))
PY
run_resume
expect_status 1
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'unexpected release assets: unexpected.txt'
expect_no_mutation
expect_lock_released
pass 'unexpected non-icon release asset is rejected'

reset_state
cp "$MOCK_DEFAULT_RELEASE" "$STATE/release.json"
python3 - "$STATE/release.json" <<'PY'
import json
from pathlib import Path
import sys
path = Path(sys.argv[1])
data = json.loads(path.read_text())
for name in ("16.png", "32.png", "64.png", "128.png", "256.png", "512.png", "1024.png", "beavyr.ico"):
    data["assets"].append({"name": name, "size": 100})
path.write_text(json.dumps(data))
PY
run_resume
expect_status 0
expect_count dispatch_count 0
expect_count watch_count 0
expect_output 'https://example.invalid/releases/v0.9.0'
expect_no_mutation
expect_lock_released
pass 'explicitly allowlisted icon assets remain valid'

reset_state
set +e
OUTPUT=$(cd "$REPO" && bash ./release.sh --dry-run 2>&1)
STATUS=$?
set -e
expect_status 1
expect_output './release.sh --resume-release'
expect_count dispatch_count 0
expect_no_mutation
expect_lock_released
pass 'existing-tag guidance points to safe recovery'

python3 - "$ROOT/.github/workflows/release.yml" <<'PY'
from pathlib import Path
import sys
text = Path(sys.argv[1]).read_text()
release = text.split("  release:\n", 1)[1].split("    steps:", 1)[0]
required = (
    "startsWith(github.ref, 'refs/tags/')",
    "github.event_name == 'push'",
    "github.event_name == 'workflow_dispatch'",
    "inputs.macos_tag == ''",
    "needs.linux.result == 'success'",
    "needs.arch.result == 'success'",
    "needs.windows.result == 'success'",
)
missing = [item for item in required if item not in release]
if missing:
    sys.exit("Release publish guard is missing: " + ", ".join(missing))
identity = (
    "BEAVYR_RECOVERY_V1",
    "recovery_token:",
    "run-name:",
    "inputs.macos_tag &&",
    "inputs.recovery_token &&",
    "format('Beavyr macOS {0} {1}', github.ref, inputs.macos_tag)",
    "format('Beavyr recovery {0} {1}', github.ref, inputs.recovery_token)",
    "Verify the tag still identifies the built commit",
    "repos/$GITHUB_REPOSITORY/commits/$GITHUB_REF_NAME",
)
missing = [item for item in identity if item not in text]
if missing:
    sys.exit("Recovery identity is missing: " + ", ".join(missing))
if text.index("inputs.macos_tag &&") > text.index("inputs.recovery_token &&"):
    sys.exit("Mac-only mode must take precedence in run-name")
if "--clobber" in text:
    sys.exit("Release creation must not clobber an existing release")
create = text.split("      - name: Create the release\n", 1)[1]
for required in ("mapfile -t release_files", "--verify-tag", "--target \"$GITHUB_SHA\"", "\"${release_files[@]}\""):
    if required not in create:
        sys.exit("Release creation is missing: " + required)
if "dist/*" in create:
    sys.exit("Release creation must use the validated manifest, not dist/*")
PY
pass 'workflow publication and recovery identity guards are present'

python3 - "$ROOT/.github/workflows/release.yml" <<'PY'
from pathlib import Path
import subprocess
import sys
import tempfile
import textwrap

text = Path(sys.argv[1]).read_text()
marker = "      - name: Validate the complete release file set\n        run: |\n"
script = textwrap.dedent(text.split(marker, 1)[1].split("\n      - name:", 1)[0])
icons = ("16.png", "32.png", "64.png", "128.png", "256.png", "512.png", "1024.png", "beavyr.ico")
installers = ("packet.deb", "packet.pkg.tar.zst", "packet-setup.exe", "packet-macos.dmg")
with tempfile.TemporaryDirectory() as temporary:
    root = Path(temporary)
    dist = root / "dist"
    dist.mkdir()
    for name in icons + installers:
        (dist / name).write_bytes(b"x")

    def validate():
        return subprocess.run(
            ["bash", "-e", "-o", "pipefail", "-c", script],
            cwd=root, text=True, capture_output=True,
        )

    result = validate()
    if result.returncode:
        sys.exit("Exact file set failed:\n" + result.stdout + result.stderr)
    manifest = root / "release-files.txt"
    lines = manifest.read_text().splitlines()
    expected = {"dist/" + name for name in icons + installers}
    if len(lines) != 12 or set(lines) != expected:
        sys.exit("Validated manifest does not match the exact 12-file set")

    for name in ("unexpected.txt", ".hidden"):
        if manifest.exists():
            manifest.unlink()
        (dist / name).write_bytes(b"x")
        result = validate()
        if result.returncode == 0:
            sys.exit("Validator accepted unexpected file: " + name)
        (dist / name).unlink()

    if manifest.exists():
        manifest.unlink()
    (dist / "zero.deb").write_bytes(b"")
    result = validate()
    if result.returncode == 0:
        sys.exit("Validator accepted a valid-plus-empty duplicate installer")
    print("Validated exact 12-file manifest and rejected 3 invalid file sets")
PY
pass 'workflow file-set validator accepts only the explicit release manifest'

bash -n "$ROOT/release.sh"
pass 'release.sh passes bash syntax validation'

printf '1..%d\n' "$passed"
printf 'All release recovery tests passed; GitHub was mocked.\n'
