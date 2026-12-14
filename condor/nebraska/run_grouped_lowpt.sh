#!/bin/bash
set -Eeuo pipefail
exec python3 grouped_lowpt_worker.py "$@"
