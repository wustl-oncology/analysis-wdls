#!/usr/bin/env bash
# Run a command with more memory for Docker Desktop (macOS), then lower it again.
#
#   tests/scripts/with_docker_memory.sh python -m pytest -m tier1 tests
#
# DOCKER_TEST_GB (default 8) applies during the command and DOCKER_IDLE_GB (default 4) after it.
#
# Docker Desktop only reads its memory limit when it starts, so each change restarts it. That would
# kill running containers and image builds, so if there are any the script stops before the
# command, or leaves the memory raised after it. The exit status is the command's own.

set -u

TEST_GB=${DOCKER_TEST_GB:-8}
IDLE_GB=${DOCKER_IDLE_GB:-4}
SETTINGS=${DOCKER_SETTINGS:-"$HOME/Library/Group Containers/group.com.docker/settings-store.json"}

say() { echo "with_docker_memory: $*" >&2; }
die() { say "$*"; exit 1; }

[ $# -gt 0 ] || die "usage: $0 COMMAND [ARG...]"
for gb in "$TEST_GB" "$IDLE_GB"; do
    case $gb in ''|0*|*[!0-9]*) die "memory must be a whole number of GB, got '$gb'" ;; esac
done
[ -f "$SETTINGS" ] || die "no Docker Desktop settings at $SETTINGS (this only works on macOS)"
docker desktop version >/dev/null 2>&1 || die "this needs the 'docker desktop' command (Docker Desktop 4.37 or later)"

current_mib() {
    python3 -c 'import json, sys; print(json.load(open(sys.argv[1])).get("MemoryMiB", 0))' "$SETTINGS"
}

is_running() { docker info >/dev/null 2>&1; }

# Print the builder's name if it is building. An open buildctl connection doesn't mean that it is.
building() {
    local history
    if ! history=$(docker buildx history ls --builder "$1" --format json 2>/dev/null); then
        echo "builder $1 (can't tell whether it is building)"
    elif echo "$history" | grep -q '"status":"Running"'; then
        echo "builder $1 (building)"
    fi
}

# What a restart would interrupt: containers and image builds. An idle buildx builder container
# doesn't count, because it restarts with Docker.
busy_work() {
    local name names
    names=$(docker ps --format '{{.Names}}') || return 1
    building "$(docker context show)"  # Docker's own builder, which has no container
    for name in $names; do
        case $name in
            buildx_buildkit_*) name=${name#buildx_buildkit_}; building "${name%[0-9]}" ;;
            *) echo "container $name" ;;
        esac
    done
}

# set_memory GB: change the limit and (re)start Docker. Returns 2 if something is running.
set_memory() {
    local mib=$(($1 * 1024)) busy
    if is_running; then
        [ "$(current_mib)" = "$mib" ] && return 0
        busy=$(busy_work) || return 1
        if [ -n "$busy" ]; then
            say "not restarting Docker, because these are running:"
            echo "$busy" | sed 's/^/    /' >&2
            return 2
        fi
        say "restarting Docker with $1 GB"
        docker desktop stop --timeout 180 >&2 || return 1
    else
        say "starting Docker with $1 GB"
    fi
    # Edit only while Docker is stopped, since it rewrites this file itself.
    python3 - "$SETTINGS" "$mib" <<'PY' || return 1
import json, os, shutil, sys
path, mib = sys.argv[1], int(sys.argv[2])
with open(path) as fh:
    settings = json.load(fh)
settings["MemoryMiB"] = mib
tmp = path + ".tmp"
shutil.copy2(path, tmp)  # keeps the permissions
with open(tmp, "w") as fh:
    json.dump(settings, fh, indent=2)
os.replace(tmp, path)
PY
    docker desktop start --timeout 300 >&2 || return 1
    local i
    for i in $(seq 1 60); do
        is_running && break
        sleep 2
    done
    is_running || return 1
    [ "$(current_mib)" = "$mib" ] || { say "Docker started, but did not keep the new limit"; return 1; }
}

restore() {
    local status=$?
    trap '' INT TERM HUP  # don't leave Docker half restarted
    trap - EXIT
    if ! set_memory "$IDLE_GB"; then
        say "Docker's memory was NOT lowered to $IDLE_GB GB. To do it later, run:"
        say "    DOCKER_TEST_GB=$IDLE_GB DOCKER_IDLE_GB=$IDLE_GB $0 true"
    fi
    exit "$status"
}

trap restore EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP

# Keep a limit that is already higher.
if is_running && [ "$(current_mib)" -ge $((TEST_GB * 1024)) ]; then
    :
else
    set_memory "$TEST_GB"
fi
case $? in
    0) ;;
    2) trap - EXIT; die "stop them, then try again" ;;
    *) die "could not set Docker's memory to $TEST_GB GB" ;;
esac

"$@"
