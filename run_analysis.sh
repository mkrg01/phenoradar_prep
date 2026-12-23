#!/usr/bin/env bash
# Run from any directory. Heavy work is submitted only by the explicit submit command.
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$root"
workflow_python=${WORKFLOW_PYTHON:-${DATASET_PYTHON:-python}}
if [[ "${1:-}" == submit ]]; then
    check_runtime=true
    for arg in "$@"; do
        case "$arg" in --dry-run|-h|--help) check_runtime=false ;; esac
    done
    if "$check_runtime"; then
        PATH=$("$workflow_python" "$root/workflow/scripts/container_runtime.py" --path)
        export PATH
    fi
fi
exec "$workflow_python" "$root/workflow/scripts/analysis.py" "$@"
