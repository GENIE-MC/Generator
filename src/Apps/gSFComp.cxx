//____________________________________________________________________________
/*!

\program gsfcomp

\brief   Structure function comparison tool

\syntax  gsfcomp --structure-func sf_set [-o output]

         --structure-func :
          Specifies a comma separated list of GENIE structure function models.
          The full algorithm name and configuration should be provided for
          each GENIE model as in `genie::model_name/model_config'.
          (unique color and line styles are defined for up to 4 sets)

         -o :
          Specifies a name to be used in the output files.
          Default: sf_comp

\example gsfcomp --structure-func genie::Blah/Default,genie::Blah/Tweaked

\author  Costas Andreopoulos <c.andreopoulos \at cern.ch>
 University of Liverpool

\created Feb 10, 2016

\cpright Copyright (c) 2003-2026, The GENIE Collaboration
         For the full text of the license visit http://copyright.genie-mc.org
         
*/
//____________________________________________________________________________

#include <vector>
#include <string>

#include <TFile.h>
#include <TMath.h>
#include <TPostScript.h>
#include <TPavesText.h>
#include <TText.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TPaletteAxis.h>

#include "Framework/Algorithm/AlgFactory.h"
#include "Framework/Messenger/Messenger.h"
#include "Physics/DeepInelastic/XSection/DISStructureFunc.h"
#include "Physics/DeepInelastic/XSection/DISStructureFuncModelI.h"
#include "Physics/NuclearState/NuclearModelI.h"
#include "Framework/Interaction/Interaction.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/Utils/CmdLnArgParser.h"
#include "Framework/Utils/StringUtils.h"
#include "Framework/Utils/Style.h"

using namespace genie;
using namespace genie::utils;
using namespace genie::constants;

// globals
std::string        gOptSF      = "";         // --structure-func argument
std::string        gOptOutFile = "sf_comp";  // -o argument
std::pair<double, double> Q2range = {1e-1, 1e2};
std::pair<double, double> xRange = {1e-5, 1};
unsigned int nx = 50;
std::vector<std::string> vsfset;
std::vector<const DISStructureFuncModelI *> gSFAlgList;
const NuclearModelI *FermiMom;
int target = kPdgProton; // hydrogen
int probe = kPdgNuMu;

int n = 100;
double e = 1.;
std::string interaction = "CC";
std::string fermiMotion = "";

double fSin48w = TMath::Power(TMath::Sin(0.501716712132),4);
// function prototypes
void GetCommandLineArgs (int argc, char ** argv);
void GetAlgorithms      (void);
void MakePlots          (void);
double XSec (const DISStructureFuncModelI * sf);

//___________________________________________________________________
int main(int argc, char ** argv)
{
  utils::style::SetDefaultStyle();

  GetCommandLineArgs (argc,argv);   // Get command line arguments
  GetAlgorithms();                  // Get requested SF algorithms
  MakePlots();

  return 0;
}

void MakePlots(void){
  const double Q2min = Q2range.first; // GeV^2
  const double Q2max = Q2range.second; // GeV^2
  const double log10Q2min = TMath::Log10(Q2min);
  const double log10Q2max = TMath::Log10(Q2max);
  const double dlog10Q2 = (log10Q2max-log10Q2min)/(n-1);
  double Q2_arr [n];
  for(unsigned int iq2 = 0; iq2 < n; iq2++) {
     double Q2 = TMath::Power(10, log10Q2min + iq2*dlog10Q2);
     Q2_arr[iq2] = Q2;
  }
  double eps = n > 1 ? 1.0 / n : 0.1;
  double x_arr[n];
  const double log10Xmin = TMath::Log10(xRange.first);
  const double log10Xmax = TMath::Log10(xRange.second);
  const double dlog10X = (log10Xmax-log10Xmin)/(n-1);
  for (int i = 0; i < n; ++i) {
      x_arr[i] = TMath::Power(10, log10Xmin + i*dlog10X);
  }
  std::vector<int> freeTarget = 
     (target > 1000010010) ? {2212, 2112} :
     (target == 1000010010) ? {2212} :
    ((target == 1000000010) ? {2112} : {} );
  for(unsigned int im=0; im < gSFAlgList.size(); im++) {
    DISStructureFunc *sf;
    sf->SetModel(gSFAlgList[im]);
    for (int nx = 0; nx < n; nx ++){
      double = x_arr[i];
      for (int nq = 0; nq < n; nq ++){
        double Q2 = Q2_arr[nq];
        Interaction * interaction = nullptr;
        if (interac == "CC") {
          interaction = Interaction::DISCC(freeT, target, probe);
        } else if (interac == "NC") { 
          interaction = Interaction::DISNC(freeT, target, probe);
        } else if (interac == "EM") {
          interac
      }
      interaction->KinePtr()->Setx(x);
      interaction->KinePtr()->SetQ2(Q2);
      double y, W;
      kinematics::XQ2toWY(
            double Ev, double interaction->InitState().Tgt().HitNucMass(), double & W, double Q2, double x, double & y)

      interaction->KinePtr()->SetW(W);
      interaction->KinePtr()->Sety(y);
      
    }
  }
}


double XSec (const Interaction *interaction, KinePhaseSpace_t kps, const DISStructureFuncModelI * fDISSF){
  const Kinematics &kinematics = interaction->Kine();
  const InitialState &init_state = interaction->InitState();
  const ProcessInfo &proc_info = interaction->ProcInfo();

  double E = init_state.ProbeE(kRfHitNucRest);
  double ml = interaction->FSPrimLepton()->Mass();
  double Mnuc = init_state.Tgt().HitNucMass();
  double x = kinematics.x();
  double y = kinematics.y();

  double E2 = E * E;
  double ml2 = ml * ml;
  double ml4 = ml2 * ml2;
  double Mnuc2 = Mnuc * Mnuc;
  bool is_nubar_cc =
      pdg::IsAntiNeutrino(init_state.ProbePdg()) && proc_info.IsWeakCC();
  int sign = (is_nubar_cc) ? -1 : 1;
  double Q2 = utils::kinematics::XYtoQ2(E, Mnuc, x, y);
  double Q4 = Q2 * Q2;
  // NC as the standard case
  double g2 = kGF2 * kMz2 * kMz2 / TMath::Power((Q2 + kMz2), 2);
  if (proc_info.IsEM()) {
    g2 = kAem2 * kPi2 / (2.0 * fSin48w * Q4);
  } else if (proc_info.IsWeakCC()) {
    g2 = kGF2 * kMw2 * kMw2 / TMath::Power((Q2 + kMw2), 2);
  } else if (proc_info.IsWeakNC()) {
    g2 = kGF2 * kMz2 * kMz2 / TMath::Power((Q2 + kMz2), 2);
  }
  double front_factor = (g2 * Mnuc * E) / kPi;

  // Build all dxsec/dxdy terms
  double term1 = y * (x * y + ml2 / (2 * E * Mnuc));
  double term2 = 1 - y - Mnuc * x * y / (2 * E) - ml2 / (4 * E2);
  double term3 = sign * (x * y * (1 - y / 2) - y * ml2 / (4 * Mnuc * E));
  double term4 = x * y * ml2 / (2 * Mnuc * E) + ml4 / (4 * Mnuc2 * E2);
  double term5 = -1. * ml2 / (Mnuc * E);

  term1 *= fDISSF->F1();
  term2 *= fDISSF->F2();
  term3 *= fDISSF->F3();
  term4 *= fDISSF->F4();
  term5 *= fDISSF->F5();

  double xsec = front_factor * (term1 + term2 + term3 + term4 + term5);
  const Target &target = init_state.Tgt();
  int nucpdgc = target.HitNucPdg();
  int NNucl = (pdg::IsProton(nucpdgc)) ? target.Z() : target.N();
  xsec *= NNucl;
  return xsec;
}

void GetCommandLineArgs(int argc, char ** argv) {
  CmdLnArgParser parser(argc,argv);
  if( parser.OptionExists('e') ) {
    e = parser.ArgAsDouble('e');
  }
  if (parser.OptionExists('p')){
    probe = parser.ArgAsInt('p');
  }
  if (parser.OptionExists('t')){
    target = parser.ArgAsInt('t');
  }
  if (parser.OptionExists('i')){
    interaction = parser.ArgAsString('i');
    assert(interaction == "CC" || interaction == "NC" || interaction == "EM");
  }
  if (parser.OptionExists('o')){
    gOptOutFile = parser.ArgAsString('o');
  }
  if (parser.OptionExists('n')){
    n = parser.ArgAsInt('n');
  }
  if( parser.OptionExists('t') ) {
    target = parser.ArgAsInt('t');
    if ((target < 1000000010)){
      LOG("gsfcomp", pFATAL) << "-t has to be a nuclear pdgid, got " << target;
      gAbortingInErr = true;
      exit(1);
    } 
  }
  if(parser.OptionExists("nuclear-model")){
    fermiMotion = parser.Arg("nuclear-model");
  }  

  if(parser.OptionExists("structure-function")){
    gOptSF = parser.Arg("structure-function");
    LOG("gsfcomp", pNOTICE) << "Input structure functions: " << gOptSF; 
  } else {
    LOG("gsfcomp", pFATAL) 
       << "Please specify structure function models sets "
       << "using the --structure-function argument";
    gAbortingInErr = true;
    exit(1);
  }
  if( parser.OptionExists('x') ) {
    LOG("gsfcomp", pINFO) << "Reading x range";
    std::string tmp = parser.ArgAsString('x');
    std::vector<std::string> range = utils::str::Split(tmp, ",");
    if (range.size() != 2 ){
      LOG("gsfcomp", pFATAL)
      << "Could not read x range";
      gAbortingInErr = true;
      exit(1);    
    }
    xRange = {atof(range[0].c_str()),atof(range[1].c_str())};
  }
 if( parser.OptionExists("Q2") ) {
    LOG("gsfcomp", pINFO) << "Reading Q2 range";
    std::string tmp = parser.ArgAsString("Q2");
    std::vector<std::string> range = utils::str::Split(tmp, ",");
    if (range.size() != 2 ){
      LOG("gsfcomp", pFATAL)
      << "Could not read Q2 range";
      gAbortingInErr = true;
      exit(1);    
    }
    Q2range = {atof(range[0].c_str()),atof(range[1].c_str())};

  }
}


//_________________________________________________________________________________
void GetAlgorithms(void)
{
  vsfset = str::Split(gOptSF, ",");
  LOG("gsfcomp", pNOTICE) 
      << "Number of input structure functions: " << vsfset.size();
  if(vsfset.size() == 0) {
     LOG("gsfcomp", pFATAL) << "Need at least 1 structure function!";
     gAbortingInErr = true;
     exit(1);
  }
  std::vector<std::string>::iterator vsfset_iter = vsfset.begin();
  for( ; vsfset_iter != vsfset.end(); ++vsfset_iter) {
     std::vector<std::string> vsf = str::Split(*vsfset_iter, "/"); 
     if(vsf.size() != 2) {
        LOG("gsfcomp", pFATAL) 
           << "Need to specify both a structire function algorithm name and configuration "
           << "as in BY00StrucFunc/Default";
        gAbortingInErr = true;
        exit(1);
     } 
     std::string sf_alg_name = "genie::" + vsf[0];
     std::string sf_alg_conf = vsf[1];

     AlgFactory * algf = AlgFactory::Instance();
     const DISStructureFuncModelI * sf_alg = 
         dynamic_cast<const DISStructureFuncModelI *> (
                algf->GetAlgorithm(sf_alg_name, sf_alg_conf));

     if(!sf_alg) {
        LOG("gsfcomp", pFATAL) 
          << "Couldn't instantiate " << sf_alg_name << "/" << sf_alg_conf;
        gAbortingInErr = true;
        exit(1);
     } 
     LOG("gsfcomp", pNOTICE) 
       << "\n Instantiated: " << sf_alg->Id()
       << " with the following configuration: " 
       << sf_alg->GetConfig();

     gSFAlgList.push_back(sf_alg);
 }
 assert (vsfset.size() == gSFAlgList.size());
 if (fermiMotion != ""){
     std::vector<std::string> vsf = str::Split(fermiMotion, "/"); 
     if(vsf.size() != 2) {
        LOG("gsfcomp", pFATAL) 
           << "Need to specify both an algorithm name and configuration "
           << "as in BY00StrucFunc/Default";
        gAbortingInErr = true;
        exit(1);
     } 
     std::string alg_name ="genie::" + vsf[0];
     std::string alg_conf = vsf[1];
     AlgFactory * algf = AlgFactory::Instance();
     FermiMom = 
      dynamic_cast<const NuclearModelI *> (
             algf->GetAlgorithm(alg_name, alg_conf));
     if(!FermiMom) {
        LOG("gsfcomp", pFATAL) 
          << "Couldn't instantiate " << alg_name << "/" << alg_conf;
        gAbortingInErr = true;
        exit(1);
     } 
    LOG("gsfcomp", pNOTICE) 
       << "\n Instantiated: " << FermiMom->Id()
       << " with the following configuration: " 
       << FermiMom->GetConfig();

 }
}
//_________________________________________________________________________________

