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

#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TPaletteAxis.h>
#include <TPavesText.h>
#include <TPostScript.h>
#include <TStyle.h>
#include <TText.h>

#include "Framework/Algorithm/AlgFactory.h"
#include "Framework/Conventions/Constants.h"
#include "Framework/Conventions/Units.h"
#include "Framework/Interaction/Interaction.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/ParticleData/PDGLibrary.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Framework/Utils/CmdLnArgParser.h"
#include "Framework/Utils/KineUtils.h"
#include "Framework/Utils/StringUtils.h"
#include "Framework/Utils/Style.h"
#include "Physics/DeepInelastic/XSection/DISStructureFunc.h"
#include "Physics/DeepInelastic/XSection/DISStructureFuncModelI.h"
#include "Physics/Hadronization/AGKYLowW2019.h"
#include "Framework/Numerical/RandomGen.h"
#include "Physics/NuclearState/NuclearModelI.h"

using namespace genie;
using namespace genie::utils;
using namespace genie::constants;

// globals
std::string gOptSF = "";                  // --structure-func argument
std::string gOptOutFile = "sf_comp.root"; // -o argument
std::pair<double, double> Q2range = {1e-1, 1};
std::pair<double, double> xRange = {1e-5, 1};
std::vector<std::string> vsfset;
std::vector<const DISStructureFuncModelI *> gSFAlgList;
std::string hadModel = "AGKYLowW2019/Default";
const AGKYLowW2019 *fHadronizationModel;
const NuclearModelI *FermiMom;
int target = kPdgTgtDeuterium;
int probe = kPdgNuMu;
bool includeHadSup = true;
unsigned int n = 100;
double e = 0.;
std::string interac = "CC";
//std::string fermiMotion = "LocalFGM/Default";
//int nFermiSamples = 100;
double fR0 = 1.4;
double fSin48w = TMath::Power(TMath::Sin(0.501716712132), 4);
// function prototypes
void GetCommandLineArgs(int argc, char **argv);
void GetAlgorithms(void);
void MakePlots(void);
double XSec(const Interaction *interaction, const DISStructureFunc *fDISSF);

//___________________________________________________________________
int main(int argc, char **argv) {
  style::SetDefaultStyle();

  GetCommandLineArgs(argc, argv); // Get command line arguments
  GetAlgorithms();                // Get requested SF algorithms
  MakePlots();

  return 0;
}

void MakePlots(void) {

  const double Q2min = Q2range.first; // GeV^2
  const double Q2max = Q2range.second;
  const double log10Q2min = TMath::Log10(Q2min);
  const double log10Q2max = TMath::Log10(Q2max);
  const double dlog10Q2 = (log10Q2max - log10Q2min) / n;

  double Q2_arr[n + 1];
  for (unsigned int iq2 = 0; iq2 <= n; iq2++) {
    Q2_arr[iq2] = TMath::Power(10, log10Q2min + iq2 * dlog10Q2);
  }

  double x_arr[n + 1];
  const double log10Xmin = TMath::Log10(xRange.first);
  const double log10Xmax = TMath::Log10(xRange.second);
  const double dlog10X = (log10Xmax - log10Xmin) / n;

  for (unsigned int i = 0; i <= n; ++i) {
    x_arr[i] = TMath::Power(10, log10Xmin + i * dlog10X);
  }

  std::vector<unsigned int> freeTarget =
      (target > kPdgTgtFreeP)
          ? std::vector<unsigned int>{kPdgProton, kPdgNeutron}
      : (target == kPdgTgtFreeP) ? std::vector<unsigned int>{kPdgProton}
      : (target == kPdgTgtFreeN) ? std::vector<unsigned int>{kPdgNeutron}
                                 : std::vector<unsigned int>{};
  if (freeTarget.empty()) {
    LOG("gsfcomp", pFATAL) << "No free nucleons available for target "
                           << target;
    return;
  }
  TFile *fout = TFile::Open(gOptOutFile.c_str(), "UPDATE");

  if (!fout || fout->IsZombie()) {
    LOG("gsfcomp", pFATAL) << "Cannot open output file " << gOptOutFile;
    return;
  }
  for (unsigned int im = 0; im < gSFAlgList.size(); im++) {
    DISStructureFunc sf;
    sf.SetModel(gSFAlgList[im]);
    TDirectory *modelDir = fout->GetDirectory(vsfset[im].c_str());
    if (!modelDir)
      modelDir = fout->mkdir(vsfset[im].c_str());

    for (unsigned int t : freeTarget) {
      double MN   = PDGLibrary::Instance()->Find(t)->Mass();
      double MNuc = PDGLibrary::Instance()->Find(target)->Mass();
      TDirectory *targetDir = modelDir->GetDirectory(Form("%d", t));

      if (!targetDir)
        targetDir = modelDir->mkdir(Form("%d", t));

      TH2D *hF1 = new TH2D("F1", "F1;x;Q^{2} [GeV^{2}]", n, x_arr, n, Q2_arr);
      TH2D *hF2 = new TH2D("F2", "F2;x;Q^{2} [GeV^{2}]", n, x_arr, n, Q2_arr);
      TH2D *hF3 = new TH2D("F3", "F3;x;Q^{2} [GeV^{2}]", n, x_arr, n, Q2_arr);
      TH2D *hF4 = new TH2D("F4", "F4;x;Q^{2} [GeV^{2}]", n, x_arr, n, Q2_arr);
      TH2D *hF5 = new TH2D("F5", "F5;x;Q^{2} [GeV^{2}]", n, x_arr, n, Q2_arr);

      TH2D *hXSec =
          new TH2D("dsigma", "d^2#sigma/dxdQ2;x;Q^{2} [cm^{2}GeV^{2}]",
                   n, x_arr, n, Q2_arr);

      TH1D *hdsdx =
          new TH1D("dsigmadx",
                   "Differential cross section;x; d#sigma/dx [cm^{2}]",
                   n, x_arr);
//      TH1D *hdsdxWFM =
//          new TH1D("dsigmadxWFermi",
//                   "Differential cross section with Fermi;x; d#sigma/dx [cm^{2}]",
//                   n, x_arr);
      for (unsigned int nx = 0; nx < n; nx++) {

        const double x = (x_arr[nx] + x_arr[nx + 1]) / 2;
        double dsdx = 0;
        double dsdxwFM = 0;
        for (unsigned int nq = 0; nq < n; nq++) {

          const double Q2 = (Q2_arr[nq] + Q2_arr[nq + 1]) / 2;

          Interaction *interaction = nullptr;
          if (interac == "CC") {
            interaction = Interaction::DISCC(target, t, probe, e);
          } else if (interac == "NC") {
            interaction = Interaction::DISNC(target, t, probe, e);
          } else if (interac == "EM") {
            interaction = Interaction::DISEM(target, t, probe, e);
          } else {
            LOG("gsfcomp", pFATAL)
                << "Invalid interaction requested: " << interac
                << ". Expected EM, CC or NC.";
            continue;
          }

          interaction->KinePtr()->Setx(x);
          interaction->KinePtr()->SetQ2(Q2);

          double y = 0.0, W = 0.0;

          kinematics::XQ2toWY(e, interaction->InitState().Tgt().HitNucMass(), W,
                              Q2, x, y);
          interaction->KinePtr()->SetW(W);
          interaction->KinePtr()->Sety(y);
          if ((!std::isfinite(y) || !std::isfinite(W) || y <= 0. || y >= 1. ||
              W < kNeutronMass + kPionMass) && (0 < e )) {
              delete interaction;
            continue;
          }
          sf.Calculate(interaction);
          const double F1 = sf.F1();
          const double F2 = sf.F2();
          const double F3 = sf.F3();
          const double F4 = sf.F4();
          const double F5 = sf.F5();

          hF1->Fill(x, Q2, F1);
          hF2->Fill(x, Q2, F2);
          hF3->Fill(x, Q2, F3);
          hF4->Fill(x, Q2, F4);
          hF5->Fill(x, Q2, F5);
          if (!e > 0)
            continue;
          double R = 1;
          if (includeHadSup) {
            TH1D *mprob = fHadronizationModel->MultiplicityProb(
                interaction, "+LowMultSuppr");
            R = mprob ? mprob->Integral("width") : 0;
            delete mprob;
          }
          const double xs = XSec(interaction, &sf);
          hXSec->Fill(x, Q2, xs * R);
          dsdx += xs * R * (Q2_arr[nq + 1] - Q2_arr[nq]);
 //         double xs_wFermi = 0;
//          Target *tgt = interaction->InitStatePtr()->TgtPtr();
//          TLorentzVector * p4 = tgt->HitNucP4Ptr();
//          int nAccepted = 0;
//          for (int i = 0 ; i < nFermiSamples && !(!FermiMom); i++) {
//            if(!FermiMom->GenerateNucleon(*tgt, RandomGen::Instance()->RndFsi().Rndm() * fR0 * TMath::Power(pdg::IonPdgCodeToA (target), 1./3.))){continue;}
//            TVector3 p3 = FermiMom->Momentum3();
//            bool is_p  = pdg::IsProton(t);
//            int Z = (is_p) ? pdg::IonPdgCodeToZ (target) -1: pdg::IonPdgCodeToZ (target);
//            int A = pdg::IonPdgCodeToA (target) - 1;
//            int ipdgc = pdg::IonPdgCode(A, Z);
//            double Mf  = PDGLibrary::Instance()->Find(ipdgc) -> Mass(); // remnant nucleus mass
//            double Mi  = PDGLibrary::Instance()->Find(target)  -> Mass(); // initial nucleus mass
//            double EN = Mi - TMath::Sqrt(p3.Mag2() + Mf*Mf);
//            p4->SetPx( p3.Px() );
//            p4->SetPy( p3.Py() );
//            p4->SetPz( p3.Pz() );
//            p4->SetE ( EN      );
//            kinematics::UpdateWYFromXQ2(interaction);
//            if (!std::isfinite(interaction->KinePtr()->y()) 
//            || !std::isfinite(interaction->KinePtr()->W()) 
//            || interaction->KinePtr()->y() <= 0. || interaction->KinePtr()->y() >= 1. ||
//                interaction->KinePtr()->W() < kNeutronMass + kPionMass) {
//              continue;
//            }
//            sf.Calculate(interaction);
//            xs_wFermi += XSec(interaction, &sf);
//            nAccepted++;
//          }
//          dsdxwFM += xs_wFermi / nAccepted * R * (Q2_arr[nq + 1] - Q2_arr[nq]);
          delete interaction;
        }
        hdsdx->Fill(x, dsdx);
//        hdsdxWFM->Fill(x, dsdxwFM);
      }

      targetDir->cd();

      hF1->Write();
      hF2->Write();
      hF3->Write();
      hF4->Write();
      hF5->Write();
      if (0 < e){
        hXSec->Write();
        hdsdx->Write();
//        hdsdxWFM->Write();
      }
      delete hF1;
      delete hF2;
      delete hF3;
      delete hF4;
      delete hF5;
      if (0 < e){
        delete hXSec;
        delete hdsdx;
//        delete hdsdxWFM;
      }
    }
  }

  fout->cd();
  fout->Write();
}
double XSec(const Interaction *interaction, const DISStructureFunc *fDISSF) {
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
  double Q2 = kinematics::XYtoQ2(E, Mnuc, x, y);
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

  double xsec = front_factor * (term1 + term2 + term3 + term4 + term5) *
                kinematics::Jacobian(interaction, kPSxyfE, kPSxQ2fE)
                / units::cm2;
  const Target &targ = init_state.Tgt();
  int nucpdgc = targ.HitNucPdg();
  int NNucl = (pdg::IsProton(nucpdgc)) ? targ.Z() : targ.N();
  xsec *= NNucl;
  return std::max(0., xsec);
}

void GetCommandLineArgs(int argc, char **argv) {
  CmdLnArgParser parser(argc, argv);
  if (parser.OptionExists('e')) {
    e = parser.ArgAsDouble('e');
  }
  if (parser.OptionExists('p')) {
    probe = parser.ArgAsInt('p');
  }
  if (parser.OptionExists('t')) {
    target = parser.ArgAsInt('t');
  }
  if (parser.OptionExists('i')) {
    interac = parser.ArgAsString('i');
    assert(interac == "CC" || interac == "NC" || interac == "EM");
  }
  if (parser.OptionExists('o')) {
    gOptOutFile = parser.ArgAsString('o');
  }
  if (parser.OptionExists('n')) {
    n = parser.ArgAsInt('n');
  }
//  if (parser.OptionExists('m')) {
//    nFermiSamples = parser.ArgAsInt('m');
//  }
  if (parser.OptionExists('t')) {
    target = parser.ArgAsInt('t');
    if ((target < kPdgTgtFreeN)) {
      LOG("gsfcomp", pFATAL) << "-t has to be a nuclear pdgid, got " << target;
      gAbortingInErr = true;
      exit(1);
    }
  }
//  if (parser.OptionExists("nuclear-model")) {
//    fermiMotion = parser.Arg("nuclear-model");
//  }
//
  if (parser.OptionExists("structure-function")) {
    gOptSF = parser.Arg("structure-function");
    LOG("gsfcomp", pNOTICE) << "Input structure functions: " << gOptSF;
  } else {
    LOG("gsfcomp", pFATAL) << "Please specify structure function models sets "
                           << "using the --structure-function argument. For example --structure-function BY21StrucFunc/Default";
    gAbortingInErr = true;
    exit(1);
  }
  if (parser.OptionExists('x')) {
    LOG("gsfcomp", pINFO) << "Reading x range";
    std::string tmp = parser.ArgAsString('x');
    std::vector<std::string> range = str::Split(tmp, ",");
    if (range.size() != 2) {
      LOG("gsfcomp", pFATAL) << "Could not read x range";
      gAbortingInErr = true;
      exit(1);
    }
    xRange = {atof(range[0].c_str()), atof(range[1].c_str())};
  }
  if (parser.OptionExists("Q2")) {
    LOG("gsfcomp", pINFO) << "Reading Q2 range";
    std::string tmp = parser.ArgAsString("Q2");
    std::vector<std::string> range = str::Split(tmp, ",");
    if (range.size() != 2) {
      LOG("gsfcomp", pFATAL) << "Could not read Q2 range";
      gAbortingInErr = true;
      exit(1);
    }
    Q2range = {atof(range[0].c_str()), atof(range[1].c_str())};
  }
  if (!parser.OptionExists("Q2") && !parser.OptionExists('x') &&
      parser.OptionExists('e')) {
    Interaction *interaction = nullptr;
    if (interac == "CC") {
      interaction = Interaction::DISCC(target, kPdgProton, probe, e);
    } else if (interac == "NC") {
      interaction = Interaction::DISNC(target, kPdgProton, probe, e);
    } else if (interac == "EM") {
      interaction = Interaction::DISEM(target, kPdgProton, probe, e);
    }
    const KPhaseSpace & kps = interaction->PhaseSpace();
    Range1D_t WLim  = kps.WLim();
    Range1D_t Q2Lim = kps.Q2Lim();
    Q2range = {Q2Lim.min, Q2Lim.max};
    xRange = {
        std::max(Q2Lim.min / (WLim.max * WLim.max -
                                kNucleonMass * kNucleonMass + Q2Lim.min),
                       controls::kAVerySmallNum),
        std::min(Q2Lim.max / (WLim.min * WLim.min -
                                kNucleonMass * kNucleonMass + Q2Lim.max),
                 1 - controls::kAVerySmallNum)
                };
    LOG("gsfcomp", pNOTICE)
        << "Q2 was not set and x was not set. I will calculate the "
           "structure functions for the whole kinematic phasespace: x = ("
        << xRange.first << ", " << xRange.second << "), Q2 = (" << Q2range.first
        << ", " << Q2range.second << "), W = (" << WLim.min << ", " << WLim.max << ")";
  }
  if (!parser.OptionExists("Q2") && !parser.OptionExists('x') &&
      !parser.OptionExists('e')){
        LOG("gsfcomp", pFATAL) << "Either --Q2 and -x have to be provided to extract the structure functions or -e to extract the structure functions and differential cross sections.";
        gAbortingInErr = true;
        exit(1);
  }
}

//_________________________________________________________________________________
void GetAlgorithms(void) {
  vsfset = str::Split(gOptSF, ",");
  LOG("gsfcomp", pINFO) << "Number of input structure functions: "
                        << vsfset.size();
  if (vsfset.size() == 0) {
    LOG("gsfcomp", pFATAL) << "Need at least 1 structure function!";
    gAbortingInErr = true;
    exit(1);
  }
  std::vector<std::string>::iterator vsfset_iter = vsfset.begin();
  for (; vsfset_iter != vsfset.end(); ++vsfset_iter) {
    std::vector<std::string> vsf = str::Split(*vsfset_iter, "/");
    if (vsf.size() != 2) {
      LOG("gsfcomp", pFATAL) << "Need to specify both a structire function "
                                "algorithm name and configuration "
                             << "as in BY00StrucFunc/Default";
      gAbortingInErr = true;
      exit(1);
    }
    std::string sf_alg_name = "genie::" + vsf[0];
    std::string sf_alg_conf = vsf[1];

    AlgFactory *algf = AlgFactory::Instance();
    const DISStructureFuncModelI *sf_alg =
        dynamic_cast<const DISStructureFuncModelI *>(
            algf->GetAlgorithm(sf_alg_name, sf_alg_conf));

    if (!sf_alg) {
      LOG("gsfcomp", pFATAL)
          << "Couldn't instantiate " << sf_alg_name << "/" << sf_alg_conf;
      gAbortingInErr = true;
      exit(1);
    }
    LOG("gsfcomp", pINFO) << "\n Instantiated: " << sf_alg->Id()
                          << " with the following configuration: "
                          << sf_alg->GetConfig();

    gSFAlgList.push_back(sf_alg);
  }
  assert(vsfset.size() == gSFAlgList.size());
//  if (fermiMotion != "") {
//    std::vector<std::string> vsf = str::Split(fermiMotion, "/");
//    if (vsf.size() != 2) {
//      LOG("gsfcomp", pFATAL)
//          << "Need to specify both an algorithm name and configuration "
//          << "as in BY00StrucFunc/Default";
//      gAbortingInErr = true;
//      exit(1);
//    }
//    std::string alg_name = "genie::" + vsf[0];
//    std::string alg_conf = vsf[1];
//    AlgFactory *algf = AlgFactory::Instance();
//    FermiMom = dynamic_cast<const NuclearModelI *>(
//        algf->GetAlgorithm(alg_name, alg_conf));
//    if (!FermiMom) {
//      LOG("gsfcomp", pFATAL)
//          << "Couldn't instantiate " << alg_name << "/" << alg_conf;
//      gAbortingInErr = true;
//      exit(1);
//    }
//    LOG("gsfcomp", pINFO) << "\n Instantiated: " << FermiMom->Id()
//                          << " with the following configuration: "
//                          << FermiMom->GetConfig();
//  }
    std::vector<std::string> vsf = str::Split(hadModel, "/");
    if (vsf.size() != 2) {
      LOG("gsfcomp", pFATAL)
          << "Need to specify both an algorithm name and configuration "
          << "as in BY00StrucFunc/Default";
      gAbortingInErr = true;
      exit(1);
    }
    std::string alg_name = "genie::" + vsf[0];
    std::string alg_conf = vsf[1];
    AlgFactory *algf = AlgFactory::Instance();
    fHadronizationModel = dynamic_cast<const AGKYLowW2019 *>(
        algf->GetAlgorithm(alg_name, alg_conf));
    if (!fHadronizationModel) {
      LOG("gsfcomp", pFATAL)
          << "Couldn't instantiate " << alg_name << "/" << alg_conf;
      gAbortingInErr = true;
      exit(1);
    }
    LOG("gsfcomp", pINFO) << "\n Instantiated: " << fHadronizationModel->Id()
                          << " with the following configuration: "
                          << fHadronizationModel->GetConfig();
}
//_________________________________________________________________________________
