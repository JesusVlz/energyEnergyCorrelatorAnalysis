#!/bin/bash
# Matches the existing Run-3 studies and installed RooUnfold 3.0.5 dictionary.
set -eo pipefail
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)
# Official, unmodified 3.0.5 template omitted by this exact LCG installation.
export ROOT_INCLUDE_PATH="$repo/plotting/roounfold_compat:${ROOT_INCLUDE_PATH:-}"
exec "$@"
