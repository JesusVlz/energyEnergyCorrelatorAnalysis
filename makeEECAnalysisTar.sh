#!/bin/bash

# Read the optional arguments
while getopts ":s" opt; do
case $opt in
s) SMEARING=true
;;
\?) echo "Invalid option -$OPTARG" >&2
exit 1
;;
esac
done

# Check which operating system we are using
# The sed command takes different arguments for Mac and Linux, so we need to adjust that accordingly
OS=$(uname)

# Set the default value if optional argument is not given
SMEARING=${SMEARING:-false}

# Find the git hash of the current commit
GITHASH=`git rev-parse HEAD`

# Define the name for the output tar ball
OUTPUTTAR="eec5TeV.tar.gz"

# If the tar ball already exists, remove it
if [ -f $OUTPUTTAR ]; then 
rm $OUTPUTTAR 
fi

# Replace the placeholder string in the main analysis file by git hash
if [ "$OS" == "Darwin" ]; then
  # For Mac, we specify that no backup file is needed with the argument ''
  sed -i '' 's/GITHASHHERE/'${GITHASH}'/' eecAnalysis.cxx
else
  # For Linux, '' is not a valid argument, so it needs to be removed from command
  sed -i 's/GITHASHHERE/'${GITHASH}'/' eecAnalysis.cxx
fi


# Make sure there are no object files going to the tar
make clean

# Verify required Run-3 calibration and pair payloads before packaging
REQUIRED_PAYLOADS=(
  "jetEnergyCorrections/OO2025/Prompt25HIOO_V1_MC_L2Relative_AK4PF.txt"
  "jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt"
  "jetEnergyCorrections/pp2024/Prompt24HIpp_V1_DATA_L2Residual_AK4PF.txt"
  "jetVetoMaps/OO2025/Summer24Prompt25_RunCDEFG.root"
  "jetVetoMaps/pp2024/Summer24Prompt24_RunBCDEFGHI.root"
  "trackCorrectionTables/OO2025/pair/trackPairEfficiencyCorrection_OO_Nominal.root"
  "trackCorrectionTables/pp2024/pair/trackPairEfficiencyCorrection_pp_Nominal.root"
)
for payload in "${REQUIRED_PAYLOADS[@]}"; do
  if [ ! -f "$payload" ]; then
    echo "ERROR: Missing required worker payload: $payload" >&2
    exit 1
  fi
done

# Create the new tar ball
if $SMEARING; then
  tar -cvzf $OUTPUTTAR Makefile eecAnalysis.cxx buildMixingLookupTable.cxx jetEnergyCorrections jetVetoMaps src trackCorrectionTables smearingFiles mixingFileList
else
  tar -cvzf $OUTPUTTAR Makefile eecAnalysis.cxx buildMixingLookupTable.cxx jetEnergyCorrections jetVetoMaps src trackCorrectionTables mixingFileList
fi

# Put placeholder string back to the main analysis file
if [ "$OS" == "Darwin" ]; then
  # For Mac, we specify that no backup file is needed with the argument ''
  sed -i '' 's/'${GITHASH}'/GITHASHHERE/' eecAnalysis.cxx
else
  # For Linux, '' is not a valid argument, so it needs to be removed from command
  sed -i 's/'${GITHASH}'/GITHASHHERE/' eecAnalysis.cxx
fi
