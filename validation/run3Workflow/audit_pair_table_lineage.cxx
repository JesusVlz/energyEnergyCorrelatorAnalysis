#include "PairTableLineage.h"
#include <iostream>
int main(int argc,char** argv){
 try{if(argc!=4)throw std::invalid_argument("Usage: audit_pair_table_lineage INSTALLED_ROOT ORIGINAL_ROOT NEW_CSV");TH1::AddDirectory(false);TFile installed(argv[1]),original(argv[2]);std::ofstream csv(argv[3]);if(!csv)throw std::runtime_error("Cannot create lineage report");int count=EECPairLineage::CompareTables(installed,original,csv);std::cout<<"PASS "<<count<<" pair map/count/support objects preserve physical intervals, angular edges, contents and errors; no closure certification\n";}
 catch(const std::exception& error){std::cerr<<error.what()<<'\n';return 1;}
}
