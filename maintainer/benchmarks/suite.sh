#!/usr/bin/env bash
#
# Copyright (C) 2018-2026 The ESPResSo project
#
# This file is part of ESPResSo.
#
# ESPResSo is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# ESPResSo is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

# Usage function
usage() {
    echo "Usage: $0 -p <prefix> [-n <test_names>] [--commit <ref>]" \
         "[--eessi-module <script>] [--espresso-bin <binary>]" \
         "[-l] [--debug] [--dry-run] [--rebuild-latest]"
    echo "  -p PREFIX       : Installation prefix for ReFrame benchmarks. Each run"
    echo "                    writes to its own <PREFIX>_dd_mm_yyyy_<n> directory"
    echo "                    (n counts the runs of that day); the timeline plot"
    echo "                    is assembled from all of them"
    echo "                    <PREFIX>_latest/ links to the newest run and holds"
    echo "                    benchmark_history.html with the results of all runs"
    echo "  -n TESTS        : Optional ReFrame test-name filter; repeatable (selects the union)"
    echo "  -l              : List available test cases (overrides -r/--dry-run);"
    echo "                    writes no files, so -p is not required"
    echo "  --commit REF    : Benchmark a specific ESPResSo commit, tag or branch"
    echo "                    instead of the newest commit of the default branch."
    echo "  --eessi-module SCRIPT :"
    echo "                    Source this EESSI init script and load the newest"
    echo "                    version of each build dependency of ESPResSo"
    echo "                    (see find_newest_modules.py) in all jobs. Default"
    echo "                    on the ant cluster: ${DEFAULT_EESSI_SCRIPT}"
    echo "  --espresso-bin BIN: Benchmark this pre-built ESPResSo interpreter"
    echo "                    (pypresso) instead of building one."
    echo "  --debug         : On the ant cluster, run on the debug partition"
    echo "                    instead of the production compute nodes"
    echo "  --dry-run       : Optional flag to perform a dry run"
    echo "  --rebuild-latest: Recreate <PREFIX>_latest/ from the existing run"
    echo "                    directories without running any benchmark. Pass the"
    echo "                    -p, --debug, --commit and --espresso-bin flags of the"
    echo "                    runs; --commit and --espresso-bin only select their"
    echo "                    history, their values are not checked"
    exit 1
}

# Defaults
DRY_RUN=false
LIST_MODE=false
USE_DEBUG_PARTITION=false
REBUILD_LATEST=false
# Optional git ref (commit/tag/branch) to benchmark, empty = default branch.
COMMIT_REF=""
# EESSI init script sourced on the ant cluster unless --eessi-module is given.
DEFAULT_EESSI_SCRIPT="/cvmfs/software.eessi.io/versions/2025.06/init/bash"
# EESSI init script for all jobs, empty = system compilers (local only).
EESSI_SCRIPT=""
# Optional pre-built ESPResSo interpreter, empty = build ESPResSo.
ESPRESSO_BIN=""
# Set below for reframe_config.py/reframe_benchmarks.py, never inherited.
unset ESPRESSO_EESSI_SCRIPT ESPRESSO_EESSI_MODULES ESPRESSO_BINARY

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# ReFrame -n filters; repeatable, selects the union.
N_OPTS=()

# Parse command-line arguments
while [[ $# -gt 0 ]]; do
    case "$1" in
        -p)
            # "shift 2" does nothing when only one token is left, which would
            # spin this loop forever, so check before consuming a value.
            [ $# -ge 2 ] || { echo "Error: -p requires a value" >&2; usage; }
            PREFIX="$2"
            shift 2
            ;;
        -n)
            [ $# -ge 2 ] || { echo "Error: -n requires a value" >&2; usage; }
            N_OPTS+=(-n "$2")
            shift 2
            ;;
        --commit)
            [ $# -ge 2 ] || { echo "Error: --commit requires a value" >&2; usage; }
            COMMIT_REF="$2"
            if [ -z "$COMMIT_REF" ]; then
                echo "Error: --commit value is empty" >&2
                exit 1
            fi
            shift 2
            ;;
        --eessi-module)
            [ $# -ge 2 ] || {
                echo "Error: --eessi-module requires a value" >&2; usage; }
            EESSI_SCRIPT="$2"
            if [ -z "$EESSI_SCRIPT" ]; then
                echo "Error: --eessi-module value is empty" >&2
                exit 1
            fi
            shift 2
            ;;
        --espresso-bin)
            [ $# -ge 2 ] || {
                echo "Error: --espresso-bin requires a value" >&2; usage; }
            ESPRESSO_BIN="$2"
            if [ -z "$ESPRESSO_BIN" ]; then
                echo "Error: --espresso-bin value is empty" >&2
                exit 1
            fi
            shift 2
            ;;
        -l)
            LIST_MODE=true
            shift
            ;;
        --debug)
            USE_DEBUG_PARTITION=true
            shift
            ;;
        --dry-run)
            DRY_RUN=true
            shift
            ;;
        --rebuild-latest)
            REBUILD_LATEST=true
            shift
            ;;
        *)
            echo "Unknown option: $1"
            usage
            ;;
    esac
done

# Check required arguments (listing writes nothing, so it needs no prefix)
if [ -z "$PREFIX" ] && [ "$LIST_MODE" = false ]; then
    usage
fi

# The prefix is a naming stem, not a directory: a trailing slash would put the
# run directory *inside* it and desynchronise it from the pattern derived below.
if [ -n "$PREFIX" ]; then
    while [ "${PREFIX%/}" != "$PREFIX" ]; do
        PREFIX="${PREFIX%/}"
    done
    if [ -z "$PREFIX" ]; then
        echo "Error: -p must be a path, not '/'" >&2
        exit 1
    fi
fi

# Only -r runs have a _latest directory, and nothing is run to filter
if [ "$REBUILD_LATEST" = true ] &&
   { [ "$LIST_MODE" = true ] || [ "$DRY_RUN" = true ] ||
     [ "${#N_OPTS[@]}" -gt 0 ]; }; then
    echo "Error: --rebuild-latest cannot be combined with -l, --dry-run or -n" >&2
    exit 1
fi

if [ -n "$ESPRESSO_BIN" ] && [ -n "$COMMIT_REF" ]; then
    echo "Error: --commit selects a source revision to build, which is" \
         "meaningless with a pre-built ESPResSo; use one or the other." >&2
    exit 1
fi

# Catch mistyped refs now (pointless without a build)
if [ -n "$COMMIT_REF" ] && [ "$REBUILD_LATEST" = false ]; then
    if git -C "$SCRIPT_DIR" rev-parse --verify --quiet \
            "${COMMIT_REF}^{commit}" >/dev/null 2>&1; then
        : # known to this clone
    elif git ls-remote --exit-code \
            https://github.com/espressomd/espresso.git \
            "$COMMIT_REF" >/dev/null 2>&1; then
        : # a branch or tag of the upstream repository
    elif [[ "$COMMIT_REF" =~ ^[0-9a-fA-F]{7,40}$ ]]; then
        echo "Note: cannot verify commit ${COMMIT_REF} before the build;" \
             "the checkout in the build job will resolve it." >&2
    else
        echo "Error: '${COMMIT_REF}' is not a commit, tag or branch of" \
             "espressomd/espresso." >&2
        exit 1
    fi
fi

# The ant cluster provides its toolchain only through EESSI. Match the
# "hostnames" of the ant_cluster system in reframe_config.py.
if [ -z "$EESSI_SCRIPT" ] && [[ "$(hostname)" =~ ^ant ]]; then
    EESSI_SCRIPT="$DEFAULT_EESSI_SCRIPT"
fi

# Run "$@" in the environment of the benchmark jobs: with EESSI, source the
# init script and load ESPRESSO_EESSI_MODULES (one name per line) first.
in_job_env() {
    if [ -z "$EESSI_SCRIPT" ]; then
        "$@"
        return
    fi
    bash -c 'source "$1" || exit 1
        mapfile -t modules <<< "$2"
        module load "${modules[@]}" || exit 1
        shift 2
        "$@"' _ "$EESSI_SCRIPT" "$ESPRESSO_EESSI_MODULES" "$@"
}

# Pick the EESSI modules now, so all jobs of a run load the same versions.
if [ -n "$EESSI_SCRIPT" ] && [ "$REBUILD_LATEST" = false ]; then
    if ! ESPRESSO_EESSI_MODULES="$(python3 "${SCRIPT_DIR}/find_newest_modules.py" \
            "$EESSI_SCRIPT")"; then
        echo "Error: cannot select the EESSI modules from '${EESSI_SCRIPT}'" \
             "(see above)" >&2
        exit 1
    fi
    echo "Using EESSI from ${EESSI_SCRIPT} with modules:" \
         $ESPRESSO_EESSI_MODULES

    # Newest versions of different modules may need conflicting toolchains.
    if ! in_job_env true >/dev/null 2>&1; then
        echo "Error: could not load the EESSI modules after sourcing" \
             "'${EESSI_SCRIPT}':" >&2
        in_job_env true >&2
        exit 1
    fi
fi

# Test the pre-built ESPResSo in the environment of the jobs
if [ -n "$ESPRESSO_BIN" ] && [ "$REBUILD_LATEST" = false ]; then
    if [[ "$ESPRESSO_BIN" == */* ]]; then
        # The jobs run in their stage directory, so a relative path breaks.
        if ! [ -f "$ESPRESSO_BIN" ] || ! [ -x "$ESPRESSO_BIN" ]; then
            echo "Error: --espresso-bin '${ESPRESSO_BIN}' is not an" \
                 "executable file" >&2
            exit 1
        fi
        ESPRESSO_BIN="$(realpath "$ESPRESSO_BIN")"
    elif ! in_job_env command -v "$ESPRESSO_BIN" >/dev/null 2>&1; then
        echo "Error: --espresso-bin '${ESPRESSO_BIN}' is not found on PATH" \
             "in the environment of the jobs" >&2
        exit 1
    fi

    ESPRESSO_ID="$(in_job_env "$ESPRESSO_BIN" -c "import espressomd.version as v
print(v.git_commit() or (v.friendly() + '-prebuilt'))" 2>/dev/null | tail -n 1)"

    if [ -z "$ESPRESSO_ID" ]; then
        # The binary runs but this node cannot import espressomd
        echo "Warning: could not query the ESPResSo version from" \
             "'${ESPRESSO_BIN}'; recording the binary name instead." >&2
        ESPRESSO_ID="prebuilt-$(basename "$ESPRESSO_BIN")"
    fi
fi

# Determine final ReFrame action (-l is handled separately below)
if [ "$DRY_RUN" = true ]; then
    RUN_OPTION="--dry-run"
else
    RUN_OPTION="-r"
fi

# Ensure ReFrame is available (e.g. the virtual environment is activated)
if [ "$REBUILD_LATEST" = false ] && ! command -v reframe >/dev/null 2>&1; then
    echo "Error: 'reframe' not found. Activate the ReFrame virtual environment" \
         "before running this script." >&2
    exit 1
fi

S_OPTS=(-S "use_debug_partition=${USE_DEBUG_PARTITION}")
if [ -n "$COMMIT_REF" ]; then
    S_OPTS+=(-S "espresso_ref=${COMMIT_REF}")
fi
if [ -n "$EESSI_SCRIPT" ]; then
    export ESPRESSO_EESSI_SCRIPT="$EESSI_SCRIPT"
    export ESPRESSO_EESSI_MODULES
    export RFM_RESOLVE_MODULE_CONFLICTS=0
fi
if [ -n "$ESPRESSO_BIN" ]; then
    export ESPRESSO_BINARY="$ESPRESSO_BIN"
    S_OPTS+=(-S "espresso_commit=${ESPRESSO_ID}")
    S_OPTS+=(-S "espresso_ref=${ESPRESSO_BIN}")
fi

# Listing runs nothing, so it needs no run directory, results database or log
# file (reframe_config.py drops its file log handler without RFM_PREFIX).
if [ "$LIST_MODE" = true ]; then
    unset RFM_PREFIX
    reframe -C "${SCRIPT_DIR}/reframe_config.py" \
            -c "${SCRIPT_DIR}/reframe_benchmarks.py" \
            "${N_OPTS[@]}" \
            "${S_OPTS[@]}" \
            -l
    exit $?
fi

# Construct unique benchmark directory name
TODAY="$(date +%d_%m_%Y)"
RUN_SUFFIX=""
if [ "$USE_DEBUG_PARTITION" = true ]; then
    RUN_SUFFIX="${RUN_SUFFIX}_DEBUG"
fi
if [ "$DRY_RUN" = true ]; then
    RUN_SUFFIX="${RUN_SUFFIX}_DRYRUN"
fi
if [ -n "$COMMIT_REF" ]; then
    RUN_SUFFIX="${RUN_SUFFIX}_COMMIT"
fi
if [ -n "$ESPRESSO_BIN" ]; then
    RUN_SUFFIX="${RUN_SUFFIX}_PREBUILT"
fi

# Plot the history of all runs sharing PREFIX and RUN_SUFFIX and point
# <PREFIX>_latest<RUN_SUFFIX> to the run in RUN_DIR.
update_latest() {
    shopt -s nullglob
    perflogs=("${RUN_DIR}"/perflogs/*/*/EspressoBenchmark.log)
    shopt -u nullglob

    NO_PERFLOG=false
    if [ "${#perflogs[@]}" -eq 0 ]; then
        echo "Warning: no perflog found under ${RUN_DIR}/perflogs;" \
             "plotting the history of the earlier runs only" >&2
        NO_PERFLOG=true
        PLOT_DIR="$RUN_DIR"
    else
        # A run directory holds a single log, written by its run.
        PLOT_DIR="$(dirname "${perflogs[0]}")"
        echo "Generating benchmark timeline from ${perflogs[0]}"
    fi

    # Plot the whole history of past runs with shared prefix
    PREFIX_BASE_RE="$(python3 -c 'import re, sys; print(re.escape(sys.argv[1]))' \
                      "$(basename "$PREFIX")")"
    PLOT_PREFIX="$(dirname "$PREFIX")/${PREFIX_BASE_RE}_[0-9]{2}_[0-9]{2}_[0-9]{4}_[0-9]+${RUN_SUFFIX}"

    python3 "${SCRIPT_DIR}/plot_benchmarks.py" \
        --prefix "$PLOT_PREFIX" \
        -o "${PLOT_DIR}/EspressoBenchmark.json" \
        || { echo "Error: benchmark timeline plot failed" >&2; exit 1; }

    # <PREFIX>_latest contains links to the newest run, its
    # perflog and plots and the history page of all runs.
    LATEST_DIR="${PREFIX}_latest${RUN_SUFFIX}"
    mkdir -p "$LATEST_DIR" || exit 1
    # Drop the previous run's links (symlinks only; the page is a regular file)
    find "$LATEST_DIR" -maxdepth 1 -type l -delete
    RUN_NAME="$(basename "$RUN_DIR")"
    ln -s "../${RUN_NAME}" "${LATEST_DIR}/run"
    # Without a perflog the figures lie in the run directory itself.
    if [ "$PLOT_DIR" = "$RUN_DIR" ]; then
        REL_PLOT_DIR="../${RUN_NAME}"
    else
        REL_PLOT_DIR="../${RUN_NAME}/${PLOT_DIR#"${RUN_DIR}/"}"
    fi
    if [ "$NO_PERFLOG" = false ]; then
        ln -s "${REL_PLOT_DIR}/EspressoBenchmark.log" "${LATEST_DIR}/"
    fi
    # A failed run still shows the history of the earlier runs.
    shopt -s nullglob
    for fig in "$PLOT_DIR"/EspressoBenchmark*.json; do
        ln -s "${REL_PLOT_DIR}/$(basename "$fig")" "${LATEST_DIR}/"
    done
    shopt -u nullglob

    # Embed the timeline figures linked above
    python3 "${SCRIPT_DIR}/benchmark_history.py" \
        --prefix "$PLOT_PREFIX" \
        -o "${LATEST_DIR}/benchmark_history.html" \
        --plot-dir "$LATEST_DIR" \
        || echo "Warning: benchmark history page failed" >&2

    if [ "$NO_PERFLOG" = true ]; then
        echo "Error: this run produced no benchmark results" >&2
        exit 1
    fi
}

if [ "$REBUILD_LATEST" = true ]; then
    RUN_DIR=""
    newest_key=""
    shopt -s nullglob
    for dir in "${PREFIX}"_*/; do
        dir="${dir%/}"
        [[ "${dir#"${PREFIX}_"}" =~ ^([0-9]{2})_([0-9]{2})_([0-9]{4})_([0-9]+)${RUN_SUFFIX}$ ]] \
            || continue
        key="${BASH_REMATCH[3]}${BASH_REMATCH[2]}${BASH_REMATCH[1]}$(printf '%010d' "$((10#${BASH_REMATCH[4]}))")"
        if [[ -z "$newest_key" || "$key" > "$newest_key" ]]; then
            newest_key="$key"
            RUN_DIR="$dir"
        fi
    done
    shopt -u nullglob
    if [ -z "$RUN_DIR" ]; then
        echo "Error: no ${PREFIX}_dd_mm_yyyy_<n>${RUN_SUFFIX} directory" \
             "found" >&2
        exit 1
    fi
    echo "Rebuilding ${PREFIX}_latest${RUN_SUFFIX} for ${RUN_DIR}"
    update_latest
    exit 0
fi

mkdir -p "$(dirname "$PREFIX")" || exit 1

# Increment run counter if directory already exists
RUN_INDEX=1
while true; do
    RUN_DIR="${PREFIX}_${TODAY}_${RUN_INDEX}${RUN_SUFFIX}"
    if mkdir "$RUN_DIR" 2>/dev/null; then
        break
    fi
    if [ ! -d "$RUN_DIR" ]; then
        echo "Error: cannot create ${RUN_DIR}" >&2
        exit 1
    fi
    RUN_INDEX=$((RUN_INDEX + 1))
done
echo "Writing benchmark artefacts to ${RUN_DIR}"

# Enable the results database and save it to the run directory
export RFM_ENABLE_RESULTS_STORAGE=1
export RFM_SQLITE_DB_FILE="${RUN_DIR}/results.db"
export RFM_PREFIX="$RUN_DIR"

# Run ReFrame
reframe -C "${SCRIPT_DIR}/reframe_config.py" \
        -c "${SCRIPT_DIR}/reframe_benchmarks.py" \
        --prefix "$RUN_DIR" \
        "${N_OPTS[@]}" \
        "${S_OPTS[@]}" \
        --performance-report \
        $RUN_OPTION

reframe_status=$?

# Remove leftover espresso builds in stage dir. Execute only when 
# reframe fully finished with exit codes 0 (all passed) or 1 (some failed).
if [ "$reframe_status" -le 1 ]; then
    CLEAN_OPTS=(--delete --no-activity-check)
else
    CLEAN_OPTS=()
fi
python3 "${SCRIPT_DIR}/clean_stage.py" "${CLEAN_OPTS[@]}" "$RUN_DIR" \
    || echo "Warning: stage cleanup reported problems (see above)" >&2

# Status 1 means some tests failed while the perflog of the others is complete.
if [ "$reframe_status" -gt 1 ]; then
    echo "ReFrame exited with status ${reframe_status}; skipping plot generation." >&2
    exit "$reframe_status"
fi

if [ "$RUN_OPTION" = "-r" ]; then
    update_latest
fi

if [ "$reframe_status" -ne 0 ]; then
    echo "Error: some ReFrame tests failed (see above)" >&2
    exit "$reframe_status"
fi
