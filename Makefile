PROGRAM       = eecAnalysis

version       = development
CXX           = g++
CXXFLAGS      = -g -Wall -D$(version)
LDFLAGS       = -O2
#############################################
# -bind_at_load helps to remove linker error
############################################
CXXFLAGS += $(shell root-config --cflags)
LDFLAGS  += $(shell root-config --libs)

# Put to hdrsdict header files from all classes that inherit TObject
# HDRSDICT = 
        
# Use the following form if you have classes inherint TObject
# HDRS += $(HDRSDICT) src/Class.h ... nanoDict.h       
HDRS += src/ForestReader.h src/HighForestReader.h src/GeneratorLevelForestReader.h src/UnfoldingForestReader.h src/EECHistograms.h src/EECAnalyzer.h src/ConfigurationCard.h src/JetCorrector.h src/JetUncertainty.h src/trackingEfficiency2018PbPb.h src/trackingEfficiency2017pp.h src/trackingEfficiency2016pPb.h src/trackingEfficiency2024pp.h src/trackingEfficiency2025OO.h src/TrackingEfficiencyInterface.h src/BinningCard.h src/TrackPairEfficiencyCorrector.h src/SmearingProvider.h src/JetMetScalingFactorManager.h src/CovarianceHelper.h src/MixingLookupTable.h

LOOKUP_PROGRAM = buildMixingLookupTable

SRCS = $(HDRS:.h=.cxx)
OBJS = $(HDRS:.h=.o)

all:            $(PROGRAM) $(if $(wildcard $(LOOKUP_PROGRAM).cxx),$(LOOKUP_PROGRAM))

src/EECAnalyzer.o: src/OOMixingPilot.h src/OOEventIdentity.h src/Run3JetGeometry.h src/Run3JetSelection.h src/Run3JetSelectionInputs.h src/MixingLookupTable.h src/Run3QuarkGluonWeight.h
src/MixingLookupTable.o: src/MixingLookupTable.h src/OOEventIdentity.h
src/Run3JetSelection.o: src/Run3JetSelectionInputs.h
src/ForestReader.o src/HighForestReader.o src/UnfoldingForestReader.o src/GeneratorLevelForestReader.o: src/ForestReader.h src/Run3JetSelectionInputs.h

OBJS += src/Run3JetSelection.o
src/HighForestReader.o src/GeneratorLevelForestReader.o: src/Run3JetBranchValidation.h

$(PROGRAM):     $(OBJS) $(PROGRAM).cxx
		@echo "Linking $(PROGRAM) ..."
		$(CXX) -lEG -L$(PWD) $(PROGRAM).cxx $(CXXFLAGS) $(OBJS) $(LDFLAGS) -o $(PROGRAM)
		@echo "done"

$(LOOKUP_PROGRAM): $(OBJS) $(LOOKUP_PROGRAM).cxx
		@echo "Linking $(LOOKUP_PROGRAM) ..."
		$(CXX) -lEG -L$(PWD) $(LOOKUP_PROGRAM).cxx $(CXXFLAGS) $(OBJS) $(LDFLAGS) -o $(LOOKUP_PROGRAM)
		@echo "done"

%.cxx:

%: %.cxx
#  commands to execute (built-in):
	$(LINK.cc) $^ $(CXXFLAGS) $(LOADLIBES) $(LDLIBS) -o $@

%.o: %.cxx %.h
#  commands to execute (built-in):
	$(COMPILE.cc) $(OUTPUT_OPTION) $<

# If dictionaries built, need to clean also them: *Dict*
clean:
		rm -rf $(OBJS) $(PROGRAM).o $(LOOKUP_PROGRAM).o *.dSYM $(PROGRAM) $(LOOKUP_PROGRAM)

cl:  clean $(PROGRAM)

# Dictionary is needed for all classes inheriting TObject from root
# nanoDict.cc: $(HDRSDICT)
#		@echo "Generating dictionary ..."
#		@rm -f nanoDict.cc nanoDict.hh nanoDict.h
#		@rootcling nanoDict.cc -c -D$(version) $(HDRSDICT)

# Run-3 tracking changes must invalidate dependent objects in incremental builds.
src/EECAnalyzer.o: src/Run3TrackSelection.h
src/HighForestReader.o: src/Run3TrackCharge.h
src/trackingEfficiency2025OO.o src/trackingEfficiency2024pp.o: src/TrackingTableValidation.h
src/EECHistograms.o src/EECAnalyzer.o: src/Run3JetQA.h
src/EECAnalyzer.o src/HighForestReader.o src/UnfoldingForestReader.o: src/Run3JetL1Inputs.h

src/EECAnalyzer.o: src/Run3PairVariation.h
src/TrackPairEfficiencyCorrector.o: src/Run3PairTableSanitizer.h
