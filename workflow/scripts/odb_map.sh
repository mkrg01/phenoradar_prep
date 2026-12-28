#!/usr/bin/env bash
# One local ODB job, invoked inside a resource allocation by run_odb_chunk.py.
set -Eeuo pipefail
ulimit -S -s "$(ulimit -H -s)"
command=$1
manifest=$2
label=$3
node=$4
version=$5
data=$6
work=$7
jobs=$8
batch=$9
export ODBMAPPER_WORK_BASE="$work/odbmapper"
export ODBMAPPER_WORK="$ODBMAPPER_WORK_BASE"
directory=$ODBAPI_URL_VERSION
project="$ODBMAPPER_WORK/$directory/pipeline"
mkdir -p "$work/tmp"
export TMPDIR="$work/tmp"

if [[ ! -e $ODBMAPPER_WORK/$directory/data && ! -L $ODBMAPPER_WORK/$directory/data ]]; then
    "$command" SETUP
fi
if [[ -L $ODBMAPPER_WORK/$directory/data ]]; then
    [[ $(readlink -f "$ODBMAPPER_WORK/$directory/data") == "$data" ]]
else
    # SETUP in 3.9 also creates an empty directory named after the database.
    if [[ -d "$ODBMAPPER_WORK/$directory/data/$directory" ]]; then
        rmdir "$ODBMAPPER_WORK/$directory/data/$directory"
    fi
    rmdir "$ODBMAPPER_WORK/$directory/data/tarfiles"
    rmdir "$ODBMAPPER_WORK/$directory/data"
    ln -s "$data" "$ODBMAPPER_WORK/$directory/data"
fi
"$command" SETUP
[[ $("$command" CONFIG project) == "$project" ]]
api_version=$("$command" CONFIG apiver)
if [[ "$directory" == "$version" ]]; then
    [[ "$api_version" == "$version" || "$api_version" == "$version".* || "$api_version" == "$version"-* ]]
else
    [[ "${api_version/./-}" == "${version%%.*}-${directory##*v}" ]]
fi
config="$project/orthologer_conf.sh"
# Rewrite once. Values derived from paths must remain literal shell strings.
python - "$config" "$batch" "$jobs" "$work/tmp" <<'END_CONFIG'
import shlex
import sys
from pathlib import Path

path, batch, jobs, tmp = sys.argv[1:]
values = dict(SCHEDULER_LABEL="NONE", OP_NJOBMAX_BATCH=batch, OP_NJOBMAX_LOCAL=jobs,
              OP_SAVE_JOBLOG="1", SKIP_REMAKE_CHECK="0", STEP_SLEEP="0", TMP_DIR_BASE=shlex.quote(tmp))
for step in "PREPROC MASKER SELECT STATS FORMATDB ALIGNMENT MAKEBRH MAKEINPAR MAKEINPARSEL".split():
    values[f"OP_STEP_NPARALLEL[{step}]"] = jobs
config = Path(path)
lines = config.read_text().splitlines(keepends=True)
for i, line in enumerate(lines):
    key, equal, _ = line.partition("=")
    if equal and key in values:
        lines[i] = f"{key}={values.pop(key)}\n"
if values:
    raise SystemExit("Missing Orthologer settings: " + ", ".join(values))
config.write_text("".join(lines))
END_CONFIG
"$command" MAP "$label" "$manifest" "$node"
"$command" REPORT "$label" > "$work/report.txt"
"$command" CONFIG > "$work/odbmapper_config.txt"
