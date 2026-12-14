#include "../../plotting/EECCard.h"
#include "../../plotting/EECUnfoldConfiguration.h"
#include <TFile.h>
#include <stdexcept>
#include <iostream>
R__LOAD_LIBRARY(plotting/DrawingClasses.so)
void test_configuration_gates(const char* data="/tmp/eec-preliminary-prep/OO-pilot-projected.root"){
 TFile f(data);EECCard card(&f);int cases=0;
 for(int systematic:{1,2,3,4,5}){
  bool rejected=false;
  try{EECUnfoldConfiguration config(&card,0,systematic,1,"projected/OOMC/exported_preliminary/all/n1_processed.root",1);}
  catch(const std::invalid_argument& e){std::string message=e.what();rejected=message.find(systematic<3?"DEFERRED_BY_OWNER":"NOT_EVALUATED_MISSING_INPUT")!=std::string::npos;}
  if(!rejected)throw std::runtime_error("Unsupported JER/JES/prior accepted");++cases;
 }
 std::cout<<"PASS "<<cases<<" explicit-response JER/JES/prior missing-input gates\n";
}
