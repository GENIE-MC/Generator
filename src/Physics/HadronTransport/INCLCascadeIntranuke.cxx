#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

//---------------------
#include <iostream>
#include <iomanip>
#include <string>
#include <sstream>

// GENIE
#include "Physics/HadronTransport/INCLCascadeIntranuke.h"
#include "Physics/HadronTransport/G4INCLGENIECascadeAction.h"
#include "Framework/ParticleData/BaryonResUtils.h"
#include "Framework/Algorithm/AlgConfigPool.h"

// INCL++
#include "G4INCLConfig.hh"
#include "G4INCLCascade.hh"
#include "G4INCLConfigEnums.hh"
#include "G4INCLParticle.hh"


#include "G4INCLPauliBlocking.hh"
#include "G4INCLCrossSections.hh"
#include "G4INCLDecayAvatar.hh"
#include "G4INCLPhaseSpaceGenerator.hh"
#include "G4INCLLogger.hh"
#include "G4INCLGlobals.hh"
#include "G4INCLNuclearDensityFactory.hh"
#include "G4INCLINuclearPotential.hh"
#include "G4INCLCoulombDistortion.hh"
#include "G4INCLClustering.hh"
#include "G4INCLIntersection.hh"
#include "G4INCLBinaryCollisionAvatar.hh"
#include "G4INCLCascadeAction.hh"
#include "G4INCLAvatarDumpAction.hh"
#include "G4INCLClusterDecay.hh"
#include "Framework/GHEP/GHepParticle.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/ParticleData/PDGLibrary.h"
#include "Physics/NuclearState/NucleusGenI.h"
#include "Physics/NuclearState/INCLUtils.h"

// --------------------------------------Include for GENIE---------------------
// GENIE

#include "Framework/GHEP/GHepRecord.h"
#include "Framework/GHEP/GHepParticle.h"
#include "Framework/Utils/StringUtils.h"
#include "Framework/Utils/SystemUtils.h"
#include "Framework/Conventions/Units.h"
#include "Framework/EventGen/EVGThreadException.h"
#include "Framework/GHEP/GHepFlags.h"
#include "Physics/NuclearState/INCLNucleus.h"
#include "Physics/HadronTransport/G4INCLGENIEAvatar.h"
#include "Physics/HadronTransport/G4INCLGENIEParticleRecord.h"

using namespace genie;
using namespace genie::utils;
using namespace G4INCL;
using namespace std;

INCLCascadeIntranuke::INCLCascadeIntranuke() :
  EventRecordVisitorI("genie::INCLCascadeIntranuke"),
  theINCLConfig(0), theINCLModel(0), minRemnantSize(4), fRemnantFullyDecayed(false),
  cascadeAction(std::make_unique<G4INCL::GENIECascadeAction>())
{
  LOG("INCLCascadeIntranuke", pDEBUG)
    << "default ctor";
}

//______________________________________________________________________________
INCLCascadeIntranuke::INCLCascadeIntranuke(string config) :
  EventRecordVisitorI("genie::INCLCascadeIntranuke", config),
  theINCLConfig(0), theINCLModel(0), minRemnantSize(4), fRemnantFullyDecayed(false),
  cascadeAction(std::make_unique<G4INCL::GENIECascadeAction>())
{
  LOG("INCLCascadeIntranuke", pDEBUG)
    << "ctor from config " << config;
}

//______________________________________________________________________________
INCLCascadeIntranuke::~INCLCascadeIntranuke()
{

  // Config is owned by model once handed over
  if ( theINCLConfig   ) { theINCLConfig=0;   }
  if ( theINCLModel    ) { delete theINCLModel;    theINCLModel=0;    }

}

//______________________________________________________________________________
void INCLCascadeIntranuke::LoadConfig(void)
{
  fResonanceDecayer = nullptr;
  fResonanceDecayer = dynamic_cast<const EventRecordVisitorI *> (this->SubAlg("Decayer"));
  assert(fResonanceDecayer);

  INCLNucleus *incl_nucleus = INCLNucleus::Instance();
  theConfig = incl_nucleus->getConfig();
  // if the inclxx data file path is not setup, then initialize the genie::NucleusGenINCL
  if(theConfig->getINCLXXDataFilePath().size() == 0){ 
    AlgFactory * algf = AlgFactory::Instance();
    // initialize INCL configuration for hadron model, will never use it.
    auto incl = dynamic_cast<const NucleusGenI*> (algf->GetAlgorithm("genie::NucleusGenINCL", "Default")); 
    assert(incl);
  }
}

//______________________________________________________________________________
int INCLCascadeIntranuke::doCascade(GHepRecord * evrec) const {

  // do hadron nucleus cascade 
  // re-implement the interface from inclxx/main/src/INCLCascade.cc
  int tpos = evrec->TargetNucleusPosition();
  GHepParticle * target = evrec->Particle(tpos);
  GHepParticle * pprobe = evrec->Probe();
  G4INCL::ParticleType theType = this->PDG_to_INCLType(pprobe->Pdg());
  G4INCL::ParticleSpecies  theSpecies(theType);
  INCLNucleus *incl_nucleus = INCLNucleus::Instance();
  // setup INCL config 
  theConfig = incl_nucleus->getConfig();
  theConfig->setProjectileSpecies(theSpecies);
  theConfig->setProjectileKineticEnergy((pprobe->E() - pprobe->Mass()) * units::GeV / units::MeV);
  theConfig->setTargetA(target->A());
  theConfig->setTargetZ(target->Z());
  theConfig->setTargetS(0);


  // initialize INCL model
  if(!theINCLModel){
    theINCLModel = new G4INCL::INCL(theConfig);
    // the INCL constructor initialises INCL++ from the Config again
    incl_nucleus->applyDirectSettings();
    LOG("INCLCascadeIntranuke", pNOTICE) << "INCL++ options in use: " << incl_nucleus->settingsSummary();
  }
  G4INCL::EventInfo result;
  // process INCL event
  result = theINCLModel->processEvent();
  if( result.transparent ) {
    evrec->AddParticle(pprobe->Pdg(), kIStStableFinalState, 0, -1, -1, -1, *pprobe->P4(),*pprobe->X4());
    evrec->AddParticle(target->Pdg(), kIStFinalStateNuclearRemnant, 1, -1, -1, -1, *target->P4(),*target->X4());
  }
  else{

    // with a strangeness bias (key "bias" of NucleusGenINCL.xml) the cascade comes with a weight
    if(result.eventBias != 1.) evrec->SetWeight(evrec->Weight() * result.eventBias);

    int n_outgoing = 0;
    // add INCL final states from cascade to GHEP Event Record
    for(int i=0; i<result.nParticles; ++i) {
      utils::incl::AddParticle(i, result, evrec, 0, 1);
      n_outgoing++;
    }

    // add nuclear remnant from cascade to GHEP Event Record
    // do we always have only one remnant?
    double Rem_px = result.pxRem[0]* units::MeV / units::GeV;
    double Rem_py = result.pyRem[0]* units::MeV / units::GeV;
    double Rem_pz = result.pzRem[0]* units::MeV / units::GeV;
    double Rem_Kin = result.EKinRem[0]* units::MeV / units::GeV;
    double Rem_EStar = result.EStarRem[0]* units::MeV / units::GeV;
    int A = result.ARem[0];
    int Z = result.ZRem[0];
    int S = result.SRem[0];
    int pdg = genie::pdg::IonPdgCode( A , Z, S, 0 );
    TParticlePDG * prem = PDGLibrary::Instance()->Find(pdg);
    int PreDeExPDG = pdg;
    double Rem_E = 0;
    if(!prem){ 
      PreDeExPDG = kPdgHadronicBlob; 
      double Rem_p2 = std::sqrt(Rem_px*Rem_px + Rem_py*Rem_py + Rem_pz*Rem_pz);
      double Rem_mass = (Rem_p2*Rem_p2 - Rem_Kin*Rem_Kin) / ( 2.0 * Rem_Kin);
      Rem_E = Rem_Kin + Rem_mass;
    }
    else{
      double Rem_MStar = Rem_EStar + prem->Mass();
      Rem_E  = std::sqrt(Rem_px*Rem_px + Rem_py*Rem_py + Rem_pz*Rem_pz + Rem_MStar*Rem_MStar);
    }
    TLorentzVector p4mom(Rem_px, Rem_py, Rem_pz, Rem_E);
    TLorentzVector p4posi(0,0,0,0);
    evrec->AddParticle(PreDeExPDG, kIStPreDeExNuclearRemnant, 1, -1, -1, -1, p4mom, p4posi);

    // The cascade ends here. The remnant is de-excited by the next step of the event,
    // genie::NuclearDeExciter, which gets the event block of INCL++ through INCLNucleus.
    incl_nucleus->setCascadeResult(result, n_outgoing + 2, minRemnantSize);
  }
  return 0;
}


void INCLCascadeIntranuke::ProcessEventRecord(GHepRecord * evrec)  const {
  LOG("INCLCascadeIntranuke", pINFO) << "Start with this event";

  // The cascade hands its result to genie::NuclearDeExciter, which de-excites the remnant
  // and clears the result. One that is still there was never used.
  INCLNucleus * handover = INCLNucleus::Instance();
  if(handover->hasCascadeResult()){
    static bool warned = false;
    if(!warned){
      LOG("INCLCascadeIntranuke", pWARN)
        << "The nuclear remnant of the previous event was left excited: no genie::NuclearDeExciter"
        << " step followed the cascade. Put it right after genie::HadronTransporter in the event"
        << " generation thread. (This message is printed once.)";
      warned = true;
    }
    handover->clearCascadeResult();
  }

  fGMode = evrec->EventGenerationMode();
  if(fGMode == kGMdHadronNucleus || fGMode == kGMdPhotonNucleus){
    this->doCascade(evrec);
    return;
  }

  this->PreparePrimaryVertex(evrec);

  INCLNucleus *incl_nucleus = INCLNucleus::Instance();
  theConfig = incl_nucleus->getConfig();
  incl_target = incl_nucleus->getNuclues();
  propagationModel =  incl_nucleus->getPropagationModel();
  incl_target->setParticleNucleusCollision();
  fRemnantFullyDecayed = false;
  std::unique_ptr<G4INCL::FinalState> finalState(new FinalState);

  // passing the GHepRecord to cascadeAction
  cascadeAction->setGHepRecord(evrec);
  cascadeAction->beforeRunUserAction(theConfig);
  prob = evrec->Probe();

  // Set the minimum remnant size
  int theA = incl_target->getA();
  minRemnantSize = std::min(theA - 1, 4);

  const bool canRunCascade = this->preCascade();
  if(!canRunCascade){
    LOG("INCLCascadeIntranuke", pNOTICE) << "Never happened!";
    exit(0);
  }


  // TODO: stopping time: 
  // INCL don't have the stopping time for neutrino.
  // We can calculate the longest stopping time for all the daughters from primary interaction.
  // We need to tune this maximumTime.
  double maximumTime = 29.8 * std::pow(incl_target->getA(), 0.16);
  propagationModel->setStoppingTime(maximumTime);
  propagationModel->setNucleus(incl_target);
  propagationModel->generateAllAvatars();

  // before neutrino cascade action
  cascadeAction->beforeCascadeUserAction(propagationModel);
  std::shared_ptr<G4INCL::IAvatar> npv_avatar = this->fillFinalState(evrec, finalState.get(), cascadeAction->getEventRecord());
  cascadeAction->afterNPVAvatarUserAction(npv_avatar.get(), incl_target, finalState.get());

  // The initial state of the reaction, as StandardPropagationModel::shootParticle() sets it for a
  // hadron projectile. The energy and the momentum brought into the nucleus are those of the
  // probe less those of the primary lepton and of any final-state particle the vertex leaves
  // outside INCL (e.g. a lepton from a decay in the hadronizer). The lepton has its final
  // momentum only now: the energy balance of the vertex can rescale it
  // (GENIEAvatar::enforceEnergyConservation()).
  fMomentumTransfer = G4INCL::ThreeVector();
  double energyTransfer = 0.;
  for(const G4INCL::GENIEParticleRecord & p : *cascadeAction->getEventRecord()){
    double sign = 0.;
    if(p.RecordCode() == G4INCL::kProbe) sign = 1.;
    else if(p.RecordCode() == G4INCL::kFinalStateLepton) sign = -1.;
    else if(p.RecordCode() == G4INCL::kUnknown && p.Status() == kIStStableFinalState) sign = -1.;
    else continue;
    fMomentumTransfer += p.P3() * sign;
    energyTransfer    += sign * std::sqrt(p.P3().mag2() + p.Mass()*p.Mass());
  }
  incl_target->setInitialEnergy(energyTransfer
      + G4INCL::ParticleTable::getTableMass(theEventInfo.At, theEventInfo.Zt, theEventInfo.St));

  // The angular momentum is r_v x q, the counterpart of b x p of a hadron projectile. The spin of
  // the remnant is what the outgoing particles leave of it (Nucleus::computeRecoilKinematics()).
  // r_v is the place of the hit nucleon in the event record, where the channels put the INCL
  // nucleon, or the centre of the hit NN cluster.
  G4INCL::ThreeVector vertex;
  if(evrec->Summary()->ProcInfo().IsMEC()){
    vertex = incl_nucleus->getHitNNCluster()->getPosition();
  }
  else{
    const TLorentzVector & x4 = *evrec->HitNucleon()->X4();
    vertex = G4INCL::ThreeVector(x4.X(), x4.Y(), x4.Z());
  }
  incl_target->setIncomingAngularMomentum(vertex.vector(fMomentumTransfer));

  incl_target->applyFinalState(finalState.get());

  //    incl_target->getStore()->getBook().incrementCascading();   // FIXME
  incl_target->getStore()->getBook().incrementAcceptedCollisions();
  unsigned long loopCounter = 0;
  const unsigned long maxLoopCounter = 10000000;
  while(loopCounter < maxLoopCounter && continueCascade()){
    // Run book keeping actions that should take place before propagation:
    cascadeAction->beforePropagationUserAction(propagationModel);

    // Get the avatar with the smallest time and propagate particles
    // to that point in time.
    IAvatar *avatar = propagationModel->propagate(finalState.get());

    finalState->reset();

    // Run book keeping actions that should take place after propagation:
    cascadeAction->afterPropagationUserAction(propagationModel, avatar);

    if(avatar == 0) break; // No more avatars in the avatar list.

    cascadeAction->beforeAvatarUserAction(avatar, incl_target);

    avatar->fillFinalState(finalState.get());
    // Must fill event record before incl nucleus applyFinalState
    // applyFinalState will delete destroyed particles.

    cascadeAction->afterAvatarUserAction(avatar, incl_target, finalState.get());

    incl_target->applyFinalState(finalState.get());

    LOG("INCLCascadeIntranuke", pNOTICE) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
    delete avatar;
    loopCounter++;
  }
  LOG("INCLCascadeIntranuke", pDEBUG) << "cascade loops: " << loopCounter;
  cascadeAction->afterCascadeUserAction(incl_target);


  // put the nuclear remnant in the event record
  LOG("INCLCascadeIntranuke", pDEBUG) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
  this->postCascade(finalState.get());

  // with a strangeness bias (key "bias" of NucleusGenINCL.xml) the cascade comes with a weight
  if(theEventInfo.eventBias != 1.) evrec->SetWeight(evrec->Weight() * theEventInfo.eventBias);

  TObjArrayIter piter(evrec);
  GHepParticle * fsp = nullptr;
  int stable_finalstate = 0;
  while ( (fsp = (GHepParticle *) piter.Next() ) ) {
    if(fsp->Status() == kIStStableFinalState){
      stable_finalstate++;
    }
  }
  const int n_outgoing = theEventInfo.nParticles;
  LOG("INCLCascadeIntranuke", pDEBUG) << "number of stable final state from cascade in INCL and GENIE record: stable_finalstate and n_outgoing: " << stable_finalstate << "  " << n_outgoing;
  

  if(fRemnantFullyDecayed){
    // decayMe() phase-space decayed the target remnant (Z==0 or N==0): the pre-de-excitation
    // entry and every nucleon are already in the record; nothing is left to de-excite.
    LOG("INCLCascadeIntranuke", pINFO) << "Target remnant fully decayed by decayMe(); skipping the remnant/de-excitation block";
    incl_nucleus->setCascadeResult(theEventInfo, -1, minRemnantSize);
  }
  else{
  // Get the 4-momentum of excited remnant
  double Rem_p2 = theEventInfo.pxRem[0]*theEventInfo.pxRem[0]
    + theEventInfo.pyRem[0]*theEventInfo.pyRem[0]
    + theEventInfo.pzRem[0]*theEventInfo.pzRem[0];
  double Rem_Kin = theEventInfo.EKinRem[0];
  double Rem_M = (Rem_p2 - Rem_Kin*Rem_Kin) / ( 2.0 * Rem_Kin);
  double Rem_px = theEventInfo.pxRem[0] * units::MeV / units::GeV;
  double Rem_py = theEventInfo.pyRem[0] * units::MeV / units::GeV;
  double Rem_pz = theEventInfo.pzRem[0] * units::MeV / units::GeV;
  double Rem_E =  std::sqrt(Rem_p2 + Rem_M*Rem_M) * units::MeV / units::GeV;


  // 4 momentum of excited remnant 
  TLorentzVector p4ex(Rem_px, Rem_py, Rem_pz, Rem_E);


  int pdg = genie::pdg::IonPdgCode( incl_target->getA() ,
      incl_target->getZ(),
      incl_target->getS(), 0);
  LOG("INCLCascadeIntranuke", pDEBUG) << "remnant pdg: " <<  pdg;

  int PreDeExPDG = pdg;
  TParticlePDG * prem = PDGLibrary::Instance()->Find(pdg);
  if(!prem){ PreDeExPDG = kPdgHadronicBlob; }
  int rem_mom_id = (evrec->Particle(3)->FirstDaughter() == -1) ? 3 : evrec->Particle(3)->FirstDaughter();

  // position of nucleus at origin
  TLorentzVector p4posi(0,0,0,0);
  evrec->AddParticle(PreDeExPDG, kIStPreDeExNuclearRemnant, rem_mom_id, -1, -1, -1, p4ex, p4posi);


  // The cascade ends here. The remnant is de-excited by the next step of the event,
  // genie::NuclearDeExciter, which gets the event block of INCL++ through INCLNucleus.
  incl_nucleus->setCascadeResult(theEventInfo, evrec->GetEntries() - 1, minRemnantSize);
  } // end if(!fRemnantFullyDecayed)

  LOG("INCLCascadeIntranuke", pINFO) << "Done with this event";
}


//______________________________________________________________________________
void INCLCascadeIntranuke::Configure(const Registry & config) {

  LOG("INCLCascadeIntranuke", pDEBUG)
    << "Configure from Registry: '" << config.Name() << "'\n"
    << config;

  Algorithm::Configure(config);
  this->LoadConfig();

}

//___________________________________________________________________________
void INCLCascadeIntranuke::Configure(string param_set) {

  LOG("INCLCascadeIntranuke", pDEBUG)
    << "Configure from param_set name: " << param_set;

  Algorithm::Configure(param_set);
  this->LoadConfig();

}

bool INCLCascadeIntranuke::continueCascade() const{

  bool continueCascade_ = true;

  if(propagationModel->getCurrentTime() > propagationModel->getStoppingTime()){
    continueCascade_ = false;
    LOG("INCLCascadeIntranuke", pWARN) << "stop time : " << propagationModel->getCurrentTime() << " : " << propagationModel->getStoppingTime();

  }
  if(incl_target->getStore()->getBook().getCascading()==0 &&
      incl_target->getStore()->getIncomingParticles().empty()){
    continueCascade_ = false;
    LOG("INCLCascadeIntranuke", pWARN) << "stop cascading ";
  }
  if(incl_target->getA() <= minRemnantSize) {
    continueCascade_ = false;
    LOG("INCLCascadeIntranuke", pWARN) << "stop min size ";
  }

  if(incl_target->getTryCompoundNucleus()) {
    continueCascade_ = false;
    LOG("INCLCascadeIntranuke", pWARN) << "stop Compound ";
  }

  return continueCascade_;

}

void INCLCascadeIntranuke::postCascade(G4INCL::FinalState * finalState) const {
  // Fill in the event information
  theEventInfo.stoppingTime = propagationModel->getCurrentTime();

  // The event bias
  theEventInfo.eventBias = (Double_t) Particle::getTotalBias();

  // Check if the nucleus contains strange particles
  theEventInfo.sigmasInside = incl_target->containsSigma();
  theEventInfo.antikaonsInside = incl_target->containsAntiKaon();
  theEventInfo.lambdasInside = incl_target->containsLambda();
  theEventInfo.kaonsInside = incl_target->containsKaon();

  LOG("INCLCascadeIntranuke", pNOTICE) << "n Sigma and anti-Kaon " << incl_target->containsSigma() << "  " << incl_target->containsAntiKaon() << "  " << incl_target->containsLambda() << "  " << incl_target->containsKaon();

  // FIXME: It seems the INCL will transfer Sigma and anti-Kaon
  // into Lambda via interacting with the first nucleon in Store
  // list
  // - However, de-excitation
  // Capture antiKaons and Sigmas and produce Lambda instead
  theEventInfo.absorbedStrangeParticle = this->decayInsideStrangeParticles(finalState);
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();

  // Emit strange particles still inside the nucleus
  this->emitInsideStrangeParticles(finalState);
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
  theEventInfo.emitKaon = this->emitInsideKaon(finalState);
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
  theEventInfo.emitLambda = this->emitInsideLambda(finalState);
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();

  // Check if the nucleus contains deltas
  theEventInfo.deltasInside = incl_target->containsDeltas();

  // Take care of any remaining deltas

  //if(theEventInfo.deltasInside){
  //  G4INCL::ParticleList const &inside = incl_target->getStore()->getOutgoingParticles();
  //}
  //theEventInfo.forcedDeltasOutside = incl_target->decayOutgoingDeltas();   //FIXME: leave resonances to pythia
  theEventInfo.forcedDeltasInside = this->decayInsideDeltas(finalState);
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();

  // Take care of any remaining etas, omegas, neutral Sigmas and/or neutral kaons
  double timeThreshold=theConfig->getDecayTimeThreshold();
  theEventInfo.forcedPionResonancesOutside = this->decayOutgoingPionResonances(timeThreshold, finalState);  //FIXME: leave resonances to pythia
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
  this->decayOutgoingSigmaZero(timeThreshold, finalState); //FIXME: leave resonances to pythia
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
  this->decayOutgoingNeutralKaon(finalState); //FIXME: leave resonances to pythia
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();

  //this->emitInsidePions(evrec, finalState); // FIXME: is it valid?

  // Apply Coulomb distortion, if appropriate
  // Note that this will apply Coulomb distortion also on pions emitted by
  // unphysical remnants (see decayInsideDeltas). This is at variance with
  // what INCL4.6 does, but these events are (should be!) so rare that
  // whatever we do doesn't (shouldn't!) make any noticeable difference.
  // CoulombDistortion::distortOut(incl_target->getStore()->getOutgoingParticles(), incl_target);

  // If the normal cascade predicted complete fusion, use the tabulated
  // masses to compute the excitation energy, the recoil, etc.
  //if(incl_target->getStore()->getOutgoingParticles().size()==0
  //    && (!incl_target->getProjectileRemnant()
  //	|| incl_target->getProjectileRemnant()->getParticles().size()==0)) {
  if( false && (!incl_target->getProjectileRemnant()
        || incl_target->getProjectileRemnant()->getParticles().size()==0)) {

    LOG("INCLCascadeIntranuke", pINFO) << "Cascade resulted in complete fusion, using realistic fusion kinematics";

    incl_target->useFusionKinematics();

    if(incl_target->getExcitationEnergy()<0.) {
      // Complete fusion is energetically impossible, return a transparent
      LOG("INCLCascadeIntranuke", pINFO) << "Complete-fusion kinematics yields negative excitation energy, returning a transparent!";
      theEventInfo.transparent = true;
      return;
    }

  }
  else {

    // Set the excitation energy
    incl_target->setExcitationEnergy(incl_target->computeExcitationEnergy());

    // Make a projectile pre-fragment out of the geometrical and dynamical
    // spectators
    //theEventInfo.nUnmergedSpectators = makeProjectileRemnant();

    // Compute recoil momentum, energy and spin of the nucleus
    if(incl_target->getA()==1 && minRemnantSize>1) {
      LOG("INCLCascadeIntranuke", pINFO) << "Computing one-nucleon recoil kinematics. We should never be here nowadays, cascade should stop earlier than this.";
    }
    // The balance needs the momentum transfer as the incoming momentum: it also enters the spin,
    // through the orbital motion of the remnant. It is taken back afterwards, because
    // rescaleOutgoingForRecoil() adds the momentum transfer itself.
    incl_target->setIncomingMomentum(fMomentumTransfer);
    incl_target->computeRecoilKinematics();
    incl_target->setIncomingMomentum(G4INCL::ThreeVector());

    // Make room for the remnant recoil by rescaling the energies of the
    // outgoing particles.
    if(incl_target->hasRemnant()) {
      this->rescaleOutgoingForRecoil();
      // the hadrons are in the event record since they left the nucleus
      cascadeAction->updateOutgoingMomenta(incl_target);
    }
  }

  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
  theEventInfo.clusterDecay = this->decayOutgoingClusters(finalState) || this->decayMe(finalState); 
  LOG("INCLCascadeIntranuke", pWARN) << "A and Z: " << incl_target->getA() << "  " << incl_target->getZ();
  incl_target->fillEventInfo(&theEventInfo);

}

bool INCLCascadeIntranuke::preCascade() const {
  // Reset theEventInfo
  theEventInfo.reset();
  EventInfo::eventNumber++;

  // Fill in the event information
  // neutrino projectile
  // theEventInfo.projectileType
  // Projectile/target bookkeeping (no annihilation logic)
  // FIXME: don't have the type of projectile yet
  theEventInfo.Ep = prob->P4()->E() * units::GeV / units::MeV;
  theEventInfo.Ap = 0;
  theEventInfo.Zp = 0;
  theEventInfo.Sp = 0;
  theEventInfo.At = incl_target->getA();
  theEventInfo.Zt = incl_target->getZ();
  theEventInfo.St = incl_target->getS();

  // have no impact parameter for neutrino interaction
  // randomly sampling a hit nucleon
  theEventInfo.impactParameter = 0.;
  theEventInfo.effectiveImpactParameter = 0.;

  // transparent always false since the primary vertex success
  // return true for cascade
  theEventInfo.transparent = false;
  return true;
}

void INCLCascadeIntranuke::rescaleOutgoingForRecoil() const {
  RecoilCMFunctor theRecoilFunctor(incl_target, theEventInfo, fMomentumTransfer);

  // Apply the root-finding algorithm
  const G4INCL::RootFinder::Solution theSolution = G4INCL::RootFinder::solve(&theRecoilFunctor, 1.0);
  if(theSolution.success) {
    theRecoilFunctor(theSolution.x); // Apply the solution
  } else {
    LOG("INCLCascadeIntranuke", pINFO) << "Couldn't accommodate remnant recoil while satisfying energy conservation, root-finding algorithm failed.";
  }
}




std::shared_ptr<G4INCL::IAvatar> INCLCascadeIntranuke::fillFinalState(GHepRecord * evrec, G4INCL::FinalState * finalState, std::vector<G4INCL::GENIEParticleRecord> *eventRecord) const{

  // neutrino interaction info
  const ProcessInfo & proc_info = evrec->Summary()->ProcInfo();
  INCLNucleus *incl_nucleus = INCLNucleus::Instance();

  // get the nuclear model for neutrino primary vertex
  // GENIE model (if we use GENIE nuclear for the n.p.v., it is a hybrid model)
  //   - kNucmFermiGas
  //   - kNucmLocalFermiGas
  //   - kNucmSpectralFunc
  //   - kNucmEffSpectralFunc
  // INCL model
  //   - kNucmINCL
  NuclearModel_t nucl_model = incl_nucleus->getHybridModel();
  LOG("INCLCascadeIntranuke", pWARN) << "Nuclear model " << NuclearModel::AsString(nucl_model);
  bool isHybridModel = true;
  switch(nucl_model){
    case kNucmINCL: isHybridModel = false; break;
    case kNucmUndefined: 
        LOG("INCLCascadeIntranuke", pERROR) << "Nuclear model is not setup correctly!";
        exit(1);
    default: break;
  }


  std::shared_ptr<G4INCL::IAvatar> avatar;
  if(proc_info.IsMEC()){ // MEC 2p2h channel
    avatar = std::make_shared<G4INCL::GENIEAvatar>(0, (incl_nucleus->getHitNNCluster()).get(), incl_nucleus->getNuclues(), eventRecord, isHybridModel);
    avatar->fillFinalState(finalState);
  }
  else{ // QE, RES, DIS channel, one hit nucleon
    avatar = std::make_shared<G4INCL::GENIEAvatar>(0, incl_nucleus->getHitParticle(), incl_nucleus->getNuclues(), eventRecord, isHybridModel);
    avatar->fillFinalState(finalState);
  }

  if(finalState->getValidity() != G4INCL::ValidFS){
    LOG("INCLCascadeIntranuke", pWARN)
      << "Enforcing energy conservation: failed! ";
    evrec->EventFlags()->SetBitNumber(kKineGenErr, true);
    genie::exceptions::EVGThreadException exception;
    exception.SetReason("Couldn't select kinematics");
    exception.SwitchOnFastForward();
    throw exception;
  }
  return avatar;
}

G4INCL::ParticleType INCLCascadeIntranuke::PDG_to_INCLType(int pdg) const {
  switch(pdg){
    case 2212: return G4INCL::Proton;
    case 2112: return G4INCL::Neutron;
    case 211: return G4INCL::PiPlus;
    case -211: return G4INCL::PiMinus;
    case 111: return G4INCL::PiZero;
    case 2224: return G4INCL::DeltaPlusPlus;
    case 2214: return G4INCL::DeltaPlus;
    case 2114: return G4INCL::DeltaZero;
    case 1114: return G4INCL::DeltaMinus;
    case 221: return G4INCL::Eta;
    case 223: return G4INCL::Omega;
    case 331: return G4INCL::EtaPrime;
    case 22: return G4INCL::Photon;
    case 3122: return G4INCL::Lambda;
    case 3222: return G4INCL::SigmaPlus;
    case 3212: return G4INCL::SigmaZero;
    case 3112: return G4INCL::SigmaMinus;
    case -2212: return G4INCL::antiProton;
    case 3312: return G4INCL::XiMinus;
    case 3322: return G4INCL::XiZero;
    case -2112: return G4INCL::antiNeutron;
    case -3122: return G4INCL::antiLambda;
    case -3222: return G4INCL::antiSigmaPlus;
    case -3212: return G4INCL::antiSigmaZero;
    case -3112: return G4INCL::antiSigmaMinus;
    case -3312: return G4INCL::antiXiMinus;
    case -3322: return G4INCL::antiXiZero;
    case 321: return G4INCL::KPlus;
    case 311: return G4INCL::KZero;
    case -311: return G4INCL::KZeroBar;
    case -321: return G4INCL::KMinus;
    case 310: return G4INCL::KShort;
    case 130: return G4INCL::KLong;
    default:
              return G4INCL::UnknownParticle;
  }

}

void INCLCascadeIntranuke::PreparePrimaryVertex(GHepRecord * event_rec) const{
  // 1. for CCQE
  int inucl = -1;
  inucl = event_rec->RemnantNucleusPosition();
  GHepParticle * nucl = event_rec->Particle(inucl);
  nucl->SetStatus(kIStIntermediateState);

  // INCL has INCL::prepareReaction
  // Prepare the target nucleus and reaction parameters 
  // before simulating a projectile (proton, neutron, 
  // antiproton, antineutron, antideuteron, etc.) interacting 
  // with a nucleus of mass number A, atomic number Z, and 
  // strangeness S. 
  //
  // For genie simulation, we only simulate neutrino with transparent falese
  //
  // don't have impact parameter
  //
  // minRemnantSize = std::min(theA-1, 4);
}

void INCLCascadeIntranuke::DecayResonance(GHepRecord *evrec) const{
  if(evrec->Summary()->ProcInfo().IsResonant()){
    bool decay_flag = true;
    while(decay_flag){
      TObjArrayIter piter(evrec);
      GHepParticle * p = nullptr;
      decay_flag = false;
      while ( (p = (GHepParticle *) piter.Next() ) ) {
        if(p->Status() == kIStPreDecayResonantState && p->FirstDaughter() == -1 && PDG_to_INCLType(p->Pdg()) == G4INCL::UnknownParticle){
          decay_flag = true;
        }
      }
      if(decay_flag){
        fResonanceDecayer->ProcessEventRecord(evrec);
      }
    }
  }
}


#include "INCLPostCascade.icc"

#endif // __GENIE_INCL_ENABLED__
