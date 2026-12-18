//____________________________________________________________________________
/*
 Copyright (c) 2003-2025, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 J. Tena Vidal <julia.tena-vidal@ific.uv.es>
 Universitat de Valencia
*/
//____________________________________________________________________________

#include <cassert>

#include "Physics/DeepInelastic/EventGen/FormationZoneI.h"
#include "Physics/DeepInelastic/EventGen/PreHadronXSecModelI.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/Numerical/RandomGen.h"

using namespace genie;

//____________________________________________________________________________
FormationZoneI::FormationZoneI() :
Algorithm()
{

}
//____________________________________________________________________________
FormationZoneI::FormationZoneI(string name) :
Algorithm(name)
{

}
//____________________________________________________________________________
FormationZoneI::FormationZoneI(string name, string config) :
Algorithm(name, config)
{

}
//____________________________________________________________________________
double FormationZoneI::FormationZone( const GHepRecord * event, const GHepParticle * hadron) const
{
  double fz = this->MeanFormationZone(event, hadron);

  // A negative formation zone would move the hadron backwards along its
  // direction of flight (e.g. the Lund string model for z_h ~> 1)
  if( fz < 0. ) {
    LOG("FormationZone", pINFO)
      << "Negative formation zone for " << hadron->Name() << " (" << fz
      << " fm) - Setting it to 0";
    fz = 0.;
  }

  if( fSampleExponential && fz > 0. ) {
    RandomGen * rnd = RandomGen::Instance();
    fz = rnd->RndHadro().Exp(fz);
  }

  LOG("FormationZone", pINFO)
    << "Formation zone for " << hadron->Name() << " = " << fz << " fm";

  return fz;
}
//____________________________________________________________________________
double FormationZoneI::PreHadronXSecScale (const GHepRecord * event, const GHepParticle * hadron) const {
  double fz = hadron->FormationZone() ;
  double scale = 1.;
  double dist = (hadron->X4()->Vect() - event->Probe()->X4()->Vect()).Mag();
  if( dist < fz ) scale = fPreHadXSecModel->XSecScale(event, hadron, dist/fz) ;
  LOG("PreHadron", pINFO) << "[check] " << hadron->Name() << " dist=" << dist << " fz=" << fz << " -> scale=" << scale;
  return scale;
}
//____________________________________________________________________________
void FormationZoneI::Configure(const Registry & config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//____________________________________________________________________________
void FormationZoneI::Configure(string config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//____________________________________________________________________________
void FormationZoneI::LoadConfig(void)
{
  GetParamDef( "SampleExponential", fSampleExponential, false ) ;

  fPreHadXSecModel =
     dynamic_cast<const PreHadronXSecModelI *> (this->SubAlg("PreHadronXSecModel"));
  assert(fPreHadXSecModel);
}
//____________________________________________________________________________
