#!/bin/sh
/cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/bin/python3 validation/run3Unfolding/run3_study.py scan --manifest channels.json --output scan_results --drawing-library runtime/standardManager.so
