#ifndef EEC_RUN3_BACKGROUND_FACTORS_H
#define EEC_RUN3_BACKGROUND_FACTORS_H
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
// Additional multiplier AFTER the established unfolded/raw yield rescaling.
// Values must come from an evaluated Run-3 data-driven transfer, checked in MC.
class Run3BackgroundFactors {
 public:
  struct Row {double cl,ch,jl,jh,track,nominal,down,up;};
  void Load(const std::string& path,const std::string& system,int power){
    std::ifstream in(path); if(!in) throw std::runtime_error("NOT_EVALUATED_MISSING_INPUT: background factor file "+path);
    std::string magic; std::getline(in,magic);
    if(magic!="EEC_RUN3_BACKGROUND_V1") throw std::invalid_argument("Unknown Run-3 background payload format");
    std::string line,gotSystem,convention,status,provenance;int gotPower=0;std::vector<Row> rows;
    while(std::getline(in,line)){
      std::istringstream s(line.substr(0,line.find('#')));std::string key;if(!(s>>key))continue;
      if(key=="system")s>>gotSystem;
      else if(key=="power")s>>gotPower;
      else if(key=="convention")s>>convention;
      else if(key=="status")s>>status;
      else if(key=="provenance")std::getline(s,provenance);
      else if(key=="channel"){
        Row r;if(!(s>>r.cl>>r.ch>>r.jl>>r.jh>>r.track>>r.nominal>>r.down>>r.up))throw std::invalid_argument("Malformed background channel");
        for(double v:{r.cl,r.ch,r.jl,r.jh,r.track,r.nominal,r.down,r.up})if(!std::isfinite(v))throw std::invalid_argument("Nonfinite background factor");
        if(r.cl>=r.ch || r.jl>=r.jh || r.track<=0 || r.down<=0 || r.nominal<=0 || r.up<=0 || r.down>r.nominal || r.up<r.nominal)
          throw std::invalid_argument("Invalid background factor support/envelope");
        for(const auto& old:rows)if(Equal(old.cl,r.cl)&&Equal(old.ch,r.ch)&&Equal(old.jl,r.jl)&&Equal(old.jh,r.jh)&&Equal(old.track,r.track))throw std::invalid_argument("Duplicate background channel");
        rows.push_back(r);
      } else throw std::invalid_argument("Unknown background payload field: "+key);
    }
    if(gotSystem!=system || gotPower!=power || convention!="multiply_after_unfolded_over_raw" || status!="EVALUATED_DATA" || provenance.find_first_not_of(" \t")==std::string::npos || rows.empty())
      throw std::invalid_argument("Background payload system/power/convention/status/provenance mismatch");
    fRows=rows;fProvenance=provenance;fLoaded=true;
  }
  double Get(std::pair<double,double> c,std::pair<double,double> j,double t,int systematic=0) const {
    if(!fLoaded)throw std::runtime_error("NOT_EVALUATED_MISSING_INPUT: evaluated Run-3 post-unfolding background transfer required");
    if(systematic!=0 && systematic!=3 && systematic!=4)throw std::invalid_argument("Unsupported Run-3 background systematic; no inherited PbPb numbers");
    for(const auto& r:fRows)if(Equal(r.cl,c.first)&&Equal(r.ch,c.second)&&Equal(r.jl,j.first)&&Equal(r.jh,j.second)&&Equal(r.track,t))
      // Legacy index 3 = lower S/B -> MORE background; 4 = higher S/B -> LESS.
      return systematic==3?r.up:systematic==4?r.down:r.nominal;
    throw std::out_of_range("NOT_EVALUATED_MISSING_INPUT: unsupported background factor channel");
  }
  const char* Status() const {return fLoaded?"EVALUATED_DATA":"NOT_EVALUATED_MISSING_INPUT";}
  const std::string& Provenance() const{return fProvenance;}
 private:
  static bool Equal(double a,double b){return std::abs(a-b)<1e-5;}
  bool fLoaded=false;std::string fProvenance;std::vector<Row> fRows;
};
#endif
