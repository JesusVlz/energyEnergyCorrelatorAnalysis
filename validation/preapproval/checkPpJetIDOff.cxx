#include "../../src/EECAnalyzer.h"
#include "../../src/Run3JetSelection.h"
#include <TFile.h>
#include <TH3D.h>
#include <TNamed.h>
#include <iostream>
#include <stdexcept>
void need(bool ok,const char* text){if(!ok)throw std::runtime_error(text);}
int main(int argc,char** argv){try{
  need(argc==3,"Usage: checkPpJetIDOff pp-noID-card output-root");
  ConfigurationCard card(argv[1]);EECAnalyzer analyzer({},&card,1,-1);
  need(!analyzer.fRun3JetID && analyzer.fApplyJetVeto && analyzer.fFillRun3JetQA,"pp no-ID setup or retained veto/QA failed");
  EECJetSelection::JetInputs jet{};jet.eta=1;jet.phi=1;jet.rawPt=20;jet.storedPt=25;
  jet.neutralHadronFraction=.1;jet.neutralEmFraction=.1;jet.chargedHadronFraction=.5;jet.chargedEmFraction=.1;jet.muonFraction=.05;
  jet.multiplicitiesAreLowerBounds=true;jet.chargedMultiplicity=1;jet.numberOfConstituents=1;
  using EECJetSelection::JetIDPrescription;
  bool failed=false;try{EECJetSelection::IsEligibleVetoJet(jet,25,JetIDPrescription::MiniPOGpp);}catch(const std::runtime_error&){failed=true;}
  need(failed,"Fixture must expose missing full multiplicity with ID enabled");
  need(EECJetSelection::IsEligibleVetoJet(jet,25,JetIDPrescription::MiniPOGpp,false),"Disabled ID must not need full multiplicities");
  need(!EECJetSelection::IsEligibleVetoJet(jet,15,JetIDPrescription::MiniPOGpp,false),"Veto pT condition changed");
  jet.neutralEmFraction=.8;need(!EECJetSelection::IsEligibleVetoJet(jet,25,JetIDPrescription::MiniPOGpp,false),"Veto EM-sum condition changed");
  Run3JetQA qa(&card);qa.Fill(15,12,3,-.5,2,true,false,true,{12,15},.25,.4);
  qa.Fill(15,12,3,-.5,7,false,false,true,{12,15},.25,.4);
  {TFile f(argv[2],"RECREATE");qa.Write();}
  {TFile f(argv[2],"READ");auto* h=dynamic_cast<TH3D*>(f.Get("run3JetQA/selectionPtWeighted"));need(h,"Missing selection histogram");
   for(int stage:{2,3,4})need(h->Integral(0,h->GetNbinsX()+1,stage+1,stage+1,0,h->GetNbinsZ()+1)==0,"Inactive ID stage was filled");
   need(h->Integral(0,h->GetNbinsX()+1,6,6,0,h->GetNbinsZ()+1)==2,"TrackMax/veto final selection changed");
   auto* eta=dynamic_cast<TH3D*>(f.Get("run3JetQA/selectedJetEtaWeighted"));need(eta && eta->Integral()==2,"Final QA incorrectly required disabled ID");
   auto* state=dynamic_cast<TNamed*>(f.Get("run3JetQA/JetIDState"));need(state && std::string(state->GetTitle()).find("DISABLED")==0,"Missing disabled-ID metadata");}
  std::cout<<"PASS pp explicit Jet ID off: missing totals, retained veto pT/EM conditions, TrackMax and inactive QA stage labels\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
