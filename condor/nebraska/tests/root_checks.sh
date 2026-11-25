#!/bin/bash
# Only generated local fixtures; never opens any remote forest.
set -Eeuo pipefail
[[ $# == 1 ]] || { echo 'Usage: root_checks.sh PREPARED_CAMPAIGN'; exit 64; }
work=$(mktemp -d /tmp/eec-nebraska-root-tests.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
tar -xzf "$1/payload.tar.gz" -C "$work"
cd "$work"
export EEC_WORKDIR=$PWD
sha256sum -c SHA256SUMS >/dev/null
# Correction ROOT payloads must survive packaging, without any forest or secret.
[[ $(find trackCorrectionTables jetVetoMaps -type f -name '*.root' | wc -l) == 3 ]]
if find . -type f | grep -Ei 'HiForest.*\.root|x509|proxy|token|credential|\.git/'; then exit 1; fi
cat > make_fixture.C <<'MACRO'
#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
void make_fixture() {
  TFile f("histograms.partial.root","RECREATE");
  TH1D h("empty_histogram","empty is structurally valid",10,0,1); h.Write();
  f.mkdir("JCard"); f.cd("JCard"); TNamed card("fixture","local test only"); card.Write();
  f.Close();
}
MACRO
timeout -k 10 60 bash runtime.sh root -l -b -q make_fixture.C > make.log 2>&1
timeout -k 10 60 bash runtime.sh root -l -b -q 'probe_forest.C(true)' > output.log 2>&1 || { cat output.log; exit 1; }
grep -q OUTPUT_STRUCTURALLY_READABLE output.log
printf 'PASS local empty-histogram output is structurally readable\n'
printf '%s\n' "$PWD/histograms.partial.root" > inputs.txt
code=0
timeout -k 10 60 bash runtime.sh root -l -b -q 'probe_forest.C(false)' > missing-tree.log 2>&1 || code=$?
[[ $code == 73 ]]
grep -q MISSING_OR_EMPTY_TREE missing-tree.log
printf 'PASS missing forest tree fails explicitly\n'
printf 'not a ROOT file\n' > histograms.partial.root
code=0
timeout -k 10 60 bash runtime.sh root -l -b -q 'probe_forest.C(true)' > corrupt.log 2>&1 || code=$?
[[ $code == 74 ]]
printf 'PASS corrupt output is rejected\nPASS correction ROOT inclusion and forest/credential exclusion\n'
