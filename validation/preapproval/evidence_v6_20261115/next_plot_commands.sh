#!/bin/bash
set -euo pipefail
# Status and bounded continuation; user-authorized production remains gated by receipts.
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_ppNoID_20261115_v2/campaign.sh status
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4/campaign.sh status
# Prefer the remaining response/G0 shards for closure; controller enforces native cap.
# Check total active work across all campaigns stays <=12 before refilling.
condor_q -constraint 'EECRun3Campaign =!= undefined' -af ClusterId JobStatus EECV6LogicalJob
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_ppNoID_20261115_v2/campaign.sh production-submit --configs ppRef_MC_inclusive_Response_RecoGen_truthGuard5_noJetID --max-submit 2
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_ppNoID_20261115_v2/campaign.sh production-submit --configs ppRef_MC_inclusive_EEC_GenGen_noJetID --max-submit 2
# A complete-campaign merge must wait for every frozen shard's accepted receipt.
# Histogram-only repro commands are frozen in closure_review/run_closure.sh and
# the AFS screenshot_closure_01/closure_payload.tar.gz. Use fresh output folders.
python3 validation/preapproval/writeReviewIndex.py --plots-only
python3 validation/preapproval/validateReviewGallery.py
