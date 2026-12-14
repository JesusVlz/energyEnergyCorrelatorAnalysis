#include "src/EECAnalyzer.h"
#include "src/ConfigurationCard.h"
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <iostream>
int main(){
 const auto path=std::filesystem::temp_directory_path()/"eec-nuisance-input-test.input";
 std::ifstream in("cards/R4/preliminary/OO_Data_R04_preliminary.input");std::ofstream out(path);std::string line;
 while(std::getline(in,line)){if(line.rfind("TrackEfficiencyVariation ",0)==0)out<<"TrackEfficiencyVariation 0.1\n";else out<<line<<'\n';}out.close();
 ConfigurationCard card(path.c_str());bool rejected=false;
 try{EECAnalyzer analyzer({},&card,1,1,0);}catch(const std::invalid_argument& e){rejected=std::string(e.what()).find("NOT_EVALUATED_MISSING_INPUT")!=std::string::npos;}
 std::filesystem::remove(path);if(!rejected)throw std::runtime_error("Nonzero Run-3 nuisance accepted without input provenance");std::cout<<"PASS missing numerical tracking/pair input is rejected by the actual analyzer\n";
}
