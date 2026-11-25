#!/bin/bash
# Run from the existing checkout. Every submission remains gated and bounded.
set -euo pipefail
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4/campaign.sh status
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_pairs_v5/campaign.sh status
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4/campaign.sh submit-ready
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_pairs_v5/campaign.sh submit-ready
# Once complete coverage exists, choose a fresh merge name:
# python3 condor/prepareRun3MCMerges.py --production-root /afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4 --name complete_v6_02
# After checking current state, regenerate this read-only evidence index:
python3 validation/preapproval/writeReviewIndex.py
