//____________________________________________________________________________
/*
 Copyright (c) 2003-2026, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 Liang Liu, (liangliu@fnal.gov)
*/
//____________________________________________________________________________

#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

#include <cstdlib>
#include <regex>

#include <TDatabasePDG.h>
#include <TLorentzVector.h>
#include <TParticlePDG.h>

// INCL++
#include "G4INCLEventInfo.hh"

// GENIE
#include "Framework/Conventions/Units.h"
#include "Framework/GHEP/GHepRecord.h"
#include "Framework/GHEP/GHepStatus.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/ParticleData/PDGLibrary.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Physics/NuclearState/INCLUtils.h"

using namespace genie;

//____________________________________________________________________________
int genie::utils::incl::GHepPdgCode(int pdg, int A, int Z, int S)
{
  // Convert the INCL pdg id to GHep pdg id
  TDatabasePDG * fDatabasePDG = TDatabasePDG::Instance();
  TParticlePDG * p = fDatabasePDG->GetParticle(pdg);
  // pdg code is not in the data base
  if(!p){
    // It is a nucleus, using A, Z, S to construct the nucleus ID.
    if(A != 0){
      int ion_pdg =  genie::pdg::IonPdgCode( A , Z, std::abs(S), 0 );
      TParticlePDG *ion = fDatabasePDG->GetParticle(ion_pdg);
      // the hyper-nuclei is not in the database, add a temp one
      if(S != 0 && !ion){
        PDGLibrary *pdg_library = PDGLibrary::Instance();
        pdg_library->AddHypernucleus(ion_pdg);
      }
      return ion_pdg;
    }
    else{
      LOG("INCLUtils", pERROR) << "Particle is not identified: pdg = " << pdg << "; A, Z, S => "
        << A << " " << Z << " " << S;
      exit(1);
    }
  }
  else{ // find the pdg code in database, return it.
    return pdg;
  }
}
//____________________________________________________________________________
void genie::utils::incl::AddParticle(int i, const G4INCL::EventInfo & info,
    GHepRecord * evrec, int first_mother, int second_mother)
{
  double EKin  = info.EKin[i];
  double px  = info.px[i];
  double py  = info.py[i];
  double pz  = info.pz[i];
  int pdg = info.PDGCode[i];
  double mass = ((px*px + py*py + pz*pz) - EKin * EKin) / (2.0 * EKin);
  double E = EKin + mass;

  TLorentzVector p4(px* units::MeV / units::GeV,
      py * units::MeV / units::GeV,
      pz * units::MeV / units::GeV,
      E * units::MeV / units::GeV);
  TLorentzVector x4(0,0,0,0);
  if(pdg > 1000){
    if(pdg != 2212 && pdg != 2112 && pdg != 3122){
      int S = pdg / 1000000;
      int pdg_no_s = pdg % 1000000;
      int A = pdg_no_s % 1000;
      int Z = pdg_no_s / 1000;
      pdg = genie::pdg::IonPdgCode( A , Z, S, 0);
      pdg = genie::utils::incl::GHepPdgCode(pdg, A, Z, S);
    }
  }
  evrec->AddParticle(pdg, kIStStableFinalState, first_mother, second_mother, -1, -1, p4, x4);
}
//____________________________________________________________________________
std::string genie::utils::incl::ExpandEnvironmentPath(const std::string & path)
{
  std::regex env_var_pattern(R"(\$\{([^}]+)\})"); // Regex to match ${VAR_NAME}
  std::smatch match;

  std::string expanded_path = path;

  while (std::regex_search(expanded_path, match, env_var_pattern)) {
    std::string env_var = match[1].str(); // Extract variable name
    const char* env_value = std::getenv(env_var.c_str());

    if (env_value) {
      expanded_path.replace(match.position(0), match.length(0), env_value);
    } else {
      LOG("INCLUtils", pERROR) << "Warning: Environment variable " << env_var << " is not set!";
      expanded_path.replace(match.position(0), match.length(0), ""); // Remove unresolved variables
    }
  }

  return expanded_path;
}
//____________________________________________________________________________

#endif // __GENIE_INCL_ENABLED__
