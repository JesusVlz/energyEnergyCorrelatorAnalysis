#!/bin/bash
set -euo pipefail
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)
cd "$repo"
exec bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/run.py "$@"
