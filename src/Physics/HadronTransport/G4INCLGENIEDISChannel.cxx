#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

#include "G4INCLGENIEDISChannel.h"
#include "G4INCLRandom.hh"
#include "G4INCLKinematicsUtils.hh"
#include "G4INCLParticleTable.hh"
#include "G4INCLCrossSections.hh"
#include "G4INCLGlobals.hh"
#include "Framework/ParticleData/PDGCodes.h"

namespace G4INCL {

  GENIEDISChannel::GENIEDISChannel(Particle *p, Nucleus *n, std::vector<GENIEParticleRecord> *eventRecord)
    :hitParticle(p), theNucleus(n),
    genie_evtrec(eventRecord)
  {
  }

  GENIEDISChannel::~GENIEDISChannel()
  {
  }

  void GENIEDISChannel::fillFinalState(FinalState *fs)
  {
    // One baryon of the hadronic system is the hit nucleon after the interaction: a nucleon or,
    // when the interaction changes the nature of the nucleon, a hyperon (Lambda, Sigma, Xi) or any
    // other baryon. That baryon takes over the hit nucleon, which is retyped (a modified particle):
    // the hit nucleon leaves the Fermi sea and the nucleus keeps its baryon number. Every other
    // hadron is created: the mesons, and the baryons and antibaryons of a pair made in the
    // fragmentation.
    // The hit nucleon becomes the first nucleon of the system or, without a nucleon, its first
    // baryon.
    std::vector<GENIEParticleRecord>::iterator ip;
    std::vector<GENIEParticleRecord>::iterator ihit = genie_evtrec->end();
    for(ip = genie_evtrec->begin(); ip != genie_evtrec->end(); ip++){
      if(ip->Status() != genie::kIStHadronInTheNucleus) continue;
      if(ip->Pdg() == genie::kPdgNeutron || ip->Pdg() == genie::kPdgProton){
        ihit = ip;
        break;
      }
      if(ihit == genie_evtrec->end() && ParticleTable::getMassNumber(ip->Type()) == 1) ihit = ip;
    }
    // No nucleon and no other baryon INCL knows: a baryon INCL has no type for (a charm baryon)
    // takes over the hit nucleon. It is emitted directly (GENIEAvatar::postInteractionHybridModel).
    if(ihit == genie_evtrec->end()){
      for(ip = genie_evtrec->begin(); ip != genie_evtrec->end(); ip++){
        if(ip->Status() != genie::kIStHadronInTheNucleus || ip->Type() != UnknownParticle) continue;
        const int apdg = std::abs(ip->Pdg());
        if(ip->Pdg() > 0 && apdg > 1000 && apdg < 10000 && (apdg/10)%10 != 0){
          ihit = ip;
          break;
        }
      }
    }

    for(ip = genie_evtrec->begin(); ip != genie_evtrec->end(); ip++){
      if(ip->Status() == genie::kIStHadronInTheNucleus){
        if(ip == ihit){
          ip->setID(int(hitParticle->getID()));
          hitParticle->setType(ip->Type());
          // setType() gives the particle its INCL mass, except for a resonance
          if(hitParticle->isResonance() || ip->Type() == UnknownParticle) hitParticle->setMass(ip->Mass());
          hitParticle->setMomentum(ip->P3());
          hitParticle->setPosition(ip->X3());
          hitParticle->adjustEnergyFromMomentum();
          fs->addModifiedParticle(hitParticle);
        }
        else{
          Particle *ihadron = new Particle(ip->Type(), ip->P3(), ip->X3());
          ip->setID(int(ihadron->getID()));
          ihadron->setMass(ip->Mass());
          ihadron->adjustEnergyFromMomentum();
          fs->addCreatedParticle(ihadron);
        }
      }
    }
  }
}

#endif // __GENIE_INCL_ENABLED__
