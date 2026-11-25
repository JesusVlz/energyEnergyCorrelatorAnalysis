// Reuse the existing JDrawer response diagnostics. Preload the matching library.
#include "../../plotting/Run3ResponsePlotTools.h"
void plotResponseInputs(const char* input,const char* output,double low,double high){
  try{gROOT->SetBatch(true);gStyle->SetOptStat(0);Run3ResponsePlot::UnfoldingPlots(input,output,low,high,2.);}
  catch(const std::exception& e){std::cerr<<"RESPONSE_INPUT_PLOT_BLOCKED "<<e.what()<<'\n';gSystem->Exit(1);}
}
