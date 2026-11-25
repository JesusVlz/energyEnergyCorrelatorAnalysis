# OO R4 matched jet response supplement

These two cards supplement the existing jet QA. They change only MatchJets from
0 to 1 relative to the frozen original production, enabling jetPtClosure.

- Integrated: CentralityBinEdges -1 100.
- Split: CentralityBinEdges -1 0 30 50 90 100.

Both use R4 WTA, native jet pT 40–5020 GeV, reporting 40–160 GeV, FilledHistograms
67, original JetID/JEC/veto, and no mixing. The analyzer requires matched reco/gen
pT within a factor of two. Existing unselected QA cards retain their purpose.

Prepare with condor/prepareOOJetResponse.py. The separate catalog records exact
checksums and settings; this supplement is not part of the original catalog.
The worker explicitly validates nonempty smoke response, centrality edges,
and equal selected-jet/response entries. Full-file processing success alone does
not establish closure. Original Run-3 generator weights remain unity.
