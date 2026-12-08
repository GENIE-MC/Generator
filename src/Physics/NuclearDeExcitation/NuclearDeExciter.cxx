//____________________________________________________________________________
/*
 Copyright (c) 2003-2026, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 Liang Liu, (liangliu@fnal.gov)
*/
//____________________________________________________________________________

#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

#include <TLorentzVector.h>
#include <TObjArray.h>
#include <TParticlePDG.h>

// INCL++
#include "G4INCLConfig.hh"
#include "G4INCLEventInfo.hh"
#include "G4INCLNucleus.hh"

// GENIE
#include "Framework/Conventions/GMode.h"
#include "Framework/Conventions/Units.h"
#include "Framework/GHEP/GHepParticle.h"
#include "Framework/GHEP/GHepRecord.h"
#include "Framework/GHEP/GHepStatus.h"
#include "Framework/Interaction/Interaction.h"
#include "Framework/Interaction/Target.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/ParticleData/PDGLibrary.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Physics/NuclearDeExcitation/NuclearDeExciter.h"
#include "Physics/NuclearState/INCLNucleus.h"
#include "Physics/NuclearState/INCLUtils.h"

using namespace genie;

//___________________________________________________________________________
NuclearDeExciter::NuclearDeExciter() :
EventRecordVisitorI("genie::NuclearDeExciter"),
fModel(inclxxdeex::Model::None)
{

}
//___________________________________________________________________________
NuclearDeExciter::NuclearDeExciter(string config) :
EventRecordVisitorI("genie::NuclearDeExciter", config),
fModel(inclxxdeex::Model::None)
{

}
//___________________________________________________________________________
NuclearDeExciter::~NuclearDeExciter()
{

}
//___________________________________________________________________________
void NuclearDeExciter::ProcessEventRecord(GHepRecord * evrec) const
{
  // The cascade leaves its result in INCLNucleus. No result: the cascade did not run on this
  // event, or it left the target untouched, and there is nothing to de-excite.
  INCLNucleus * incl_nucleus = INCLNucleus::Instance();
  if(!incl_nucleus->hasCascadeResult()) {
    LOG("NuclearDeExciter", pINFO) << "No remnant from the cascade in this event: nothing to de-excite";
    return;
  }
  INCLNucleus::CascadeResult & cascade = incl_nucleus->getCascadeResult();

  const GEvGenMode_t mode = evrec->EventGenerationMode();
  const bool hadron_mode = (mode == kGMdHadronNucleus || mode == kGMdPhotonNucleus);

  // remnantIndex < 0: the cascade itself broke the remnant up completely
  if(cascade.remnantIndex >= 0) {
    GHepParticle * remnant = evrec->Particle(cascade.remnantIndex);
    if(!remnant || remnant->Status() != kIStPreDeExNuclearRemnant) {
      LOG("NuclearDeExciter", pFATAL)
        << "Entry " << cascade.remnantIndex << " of the event record is not the remnant the cascade left";
      exit(1);
    }

    // particles before first_product come from the cascade and are in the record already
    const int first_product = cascade.info.nParticles;
    this->DeExcite(cascade.info);
    LOG("NuclearDeExciter", pINFO)
      << inclxxdeex::modelName(fModel) << ": " << cascade.info.nParticles - first_product
      << " particle(s) from the de-excitation of the remnant at entry " << cascade.remnantIndex;

    if(hadron_mode) {
      this->AddProductsHadronMode(evrec, cascade.info, first_product, cascade.remnantIndex, cascade.minRemnantSize);
    } else {
      this->AddProducts(evrec, cascade.info, first_product, cascade.remnantIndex, cascade.minRemnantSize);
    }
  }
  incl_nucleus->clearCascadeResult();

  if(!hadron_mode) {
    // check the baryon number conservation
    // FIXME: we don't consider any beyond SM in INCL FSI
    bool is_conservation = this->BaryonNumberConservation(evrec);
    if(!is_conservation){
      exit(1);
    }
  }
}
//___________________________________________________________________________
void NuclearDeExciter::DeExcite(G4INCL::EventInfo & info) const
{
  // One object per event: the codes read the target from the configuration of INCL++ when
  // they are built.
  inclxxdeex::DeExcitation theDeExcitation(fModel, *INCLNucleus::Instance()->getConfig(), fSettings);
  theDeExcitation.deExcite(&info);
}
//___________________________________________________________________________
void NuclearDeExciter::AddProducts(GHepRecord * evrec, const G4INCL::EventInfo & theEventInfo,
    int n_outgoing, int remnant_id, int minRemnantSize) const
{
  // particle from de-excitation
  if(theEventInfo.nParticles > n_outgoing){
    for(int i = n_outgoing; i < theEventInfo.nParticles; i++){
      LOG("NuclearDeExciter", pDEBUG) << "Final State Particles INCL PDG: " << theEventInfo.PDGCode[i];
      int depdg = utils::incl::GHepPdgCode(theEventInfo.PDGCode[i], theEventInfo.A[i], theEventInfo.Z[i], theEventInfo.S[i]);
      LOG("NuclearDeExciter", pDEBUG) << "Final State Particles GENIE PDG: " << depdg;
      TParticlePDG * p = PDGLibrary::Instance()->Find(depdg);

      double p2 = theEventInfo.px[i]*theEventInfo.px[i]
        + theEventInfo.py[i]*theEventInfo.py[i]
        + theEventInfo.pz[i]*theEventInfo.pz[i];
      double EKin = theEventInfo.EKin[i];
      double mass = (p2 - EKin*EKin) / (2.0 * EKin);

      double M = p->Mass();
      if(std::fabs(mass * units::MeV / units::GeV - M) > 0.05){
        LOG("NuclearDeExciter", pERROR) << " particle from de-excitation is unphysical for (" << depdg << "), mass = " << mass/1000. << "(" << M <<")";
      }
      double E = (EKin + mass) * units::MeV / units::GeV;
      TLorentzVector p4de(theEventInfo.px[i] * units::MeV / units::GeV,
          theEventInfo.py[i] * units::MeV / units::GeV,
          theEventInfo.pz[i] * units::MeV / units::GeV,
          E);

      EGHepStatus ptype;
      if(theEventInfo.A[i] > minRemnantSize){
        ptype = kIStFinalStateNuclearRemnant;
      } else {
        ptype = kIStStableFinalState;
      }
      evrec->AddParticle(depdg, ptype, remnant_id, -1, -1, -1, p4de, TLorentzVector(0,0,0,0));
    }
  }
  else{
    // nothing came back: the remnant stays as it is, in its ground state
    G4INCL::Nucleus * incl_target = INCLNucleus::Instance()->getNuclues();
    double Rem_p2 = theEventInfo.pxRem[0]*theEventInfo.pxRem[0]
      + theEventInfo.pyRem[0]*theEventInfo.pyRem[0]
      + theEventInfo.pzRem[0]*theEventInfo.pzRem[0];
    double Rem_px = theEventInfo.pxRem[0] * units::MeV / units::GeV;
    double Rem_py = theEventInfo.pyRem[0] * units::MeV / units::GeV;
    double Rem_pz = theEventInfo.pzRem[0] * units::MeV / units::GeV;
    int rem_pdg = genie::pdg::IonPdgCode( incl_target->getA(),
        incl_target->getZ(),
        std::abs(incl_target->getS()),
        0 );
    TParticlePDG * p = PDGLibrary::Instance()->Find(rem_pdg);
    double M = p->Mass();
    double Rem_E = sqrt(Rem_p2/1000000. + M*M);
    TLorentzVector p4rem(Rem_px, Rem_py, Rem_pz, Rem_E);
    evrec->AddParticle(rem_pdg, kIStFinalStateNuclearRemnant, remnant_id, -1, -1, -1, p4rem, TLorentzVector(0,0,0,0));
  }
}
//___________________________________________________________________________
void NuclearDeExciter::AddProductsHadronMode(GHepRecord * evrec, const G4INCL::EventInfo & result,
    int n_outgoing, int remnant_id, int minRemnantSize) const
{
  // add final states from de-excitation to GHEP Event Record
  for(int i=n_outgoing; i<result.nParticles; ++i) {
    utils::incl::AddParticle(i, result, evrec, remnant_id);
    if(result.A[i] > minRemnantSize){
      evrec->Particle(evrec->GetEntries() - 1)->SetStatus(kIStFinalStateNuclearRemnant);
    }
  }
}
//___________________________________________________________________________
bool NuclearDeExciter::BaryonNumberConservation(GHepRecord *evrec) const
{
  int final_C = 0, final_A = 0;
  Target *tgt = evrec->Summary()->InitStatePtr()->TgtPtr();
  // GHepParticle::Charge() is in |e|/3 (TParticlePDG convention), Target::Charge() in +e
  int inital_C = evrec->Probe()->Charge()/3. + tgt->Charge();
  int target_A = tgt->A();
  LOG("NuclearDeExciter", pINFO) << "Inital states charge and A: " << inital_C << " " << target_A;
  TObjArrayIter piter(evrec);
  GHepParticle * p = nullptr;
  while ( (p = (GHepParticle *) piter.Next() ) ) {
    // the code of the particles in primary neutrino interaction
    std::string particle_class = std::string(PDGLibrary::Instance()->Find(p->Pdg())->ParticleClass());
    if(p->Status() == kIStStableFinalState || p->Status() == kIStFinalStateNuclearRemnant){
      if(genie::pdg::IsNeutronOrProton(p->Pdg())){
        final_A++;
      }
      else if(genie::pdg::IsBaryonResonance(p->Pdg())){
        final_A++;
      }
      else if(particle_class.find("Baryon") != std::string::npos){
        if(p->Pdg() < 0){
          final_A--;
        }
        else{
          final_A++;
        }
      }
      else if(genie::pdg::IsIon(p->Pdg())){
        final_A+=p->A();
      }
      final_C += p->Charge()/3;
      LOG("NuclearDeExciter", pINFO) << "PDG and Charge: " << p->Pdg() << "  " << p->Charge() << "  " << p->A() << "  " << final_A << "  " << final_C;
    }
  }
  LOG("NuclearDeExciter", pINFO) << "Final states charge and A: " << final_C << " " << final_A;
  if(inital_C != final_C || target_A != final_A){
    evrec->Print(std::cout);
    LOG("NuclearDeExciter", pFATAL) << "Violating charge number and baryon number!";
    LOG("NuclearDeExciter", pFATAL) << "Inital states charge and A: " << inital_C << " " << target_A;
    LOG("NuclearDeExciter", pFATAL) << "Final states charge and A: " << final_C << " " << final_A;
    exit(1);
    return false;
  }
  return true;
}
//___________________________________________________________________________
void NuclearDeExciter::Configure(const Registry & config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//___________________________________________________________________________
void NuclearDeExciter::Configure(string config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//___________________________________________________________________________
void NuclearDeExciter::LoadConfig(void)
{
  // which code
  std::string name;
  this->GetParam("Model", name);
  try {
    fModel = inclxxdeex::modelFromName(name);
  }
  catch(const std::invalid_argument & e){
    LOG("NuclearDeExciter", pFATAL) << e.what();
    exit(1);
  }
  if(fModel == inclxxdeex::Model::None){
    LOG("NuclearDeExciter", pFATAL)
      << "No de-excitation code is set (Model = " << name << "). To leave the remnant excited,"
      << " take genie::NuclearDeExciter out of the event generation thread instead";
    exit(1);
  }
  if(!inclxxdeex::isAvailable(fModel)){
    LOG("NuclearDeExciter", pFATAL)
      << "The de-excitation code " << name << " was not built into the INCLXXDeEx library in use";
    exit(1);
  }

  // where the tables are. Everything not set here keeps the default of the codes (ABLA++
  // parameters, Fermi break-up limits).
  std::string ablaxxpath, abla07path, geminixxpath;
  this->GetParamDef("ABLAXX-DataDir",   ablaxxpath,   std::string(""));
  this->GetParamDef("ABLA07-DataDir",   abla07path,   std::string(""));
  this->GetParamDef("GEMINIXX-DataDir", geminixxpath, std::string(""));
  fSettings = inclxxdeex::Settings();
  fSettings.ablaxxDataFilePath   = utils::incl::ExpandEnvironmentPath(ablaxxpath);
  fSettings.abla07DataFilePath   = utils::incl::ExpandEnvironmentPath(abla07path);
  fSettings.geminixxDataFilePath = utils::incl::ExpandEnvironmentPath(geminixxpath);

  LOG("NuclearDeExciter", pNOTICE)
    << "De-excitation of the nuclear remnant with " << inclxxdeex::modelName(fModel)
    << ", through INCLXXDeEx " << inclxxdeex::version()
    << " (INCL++ source: " << inclxxdeex::inclxxSourceId() << ")";
}
//___________________________________________________________________________

#endif // __GENIE_INCL_ENABLED__
