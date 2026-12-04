//____________________________________________________________________________
/*
 Copyright (c) 2003-2026, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 Costas Andreopoulos <c.andreopoulos \at cern.ch>
 University of Liverpool
*/
//____________________________________________________________________________

#include <cstdlib>
#include <cstdint>

#include <TSystem.h>

#include "Framework/Conventions/Controls.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/Numerical/RandomGen.h"

#ifdef __GENIE_PYTHIA6_ENABLED__
#include <TPythia6.h>
#endif
#ifdef __GENIE_PYTHIA8_ENABLED__
#include "Framework/Utils/Pythia8Singleton.h"
#endif
#ifdef __GENIE_GEANT4_INTERFACE_ENABLED__
#include "Geant4/Randomize.hh"
#endif

using namespace genie::controls;

namespace genie {

//____________________________________________________________________________
RandomGen * RandomGen::fInstance = 0;
bool RandomGen::fInitialized = false;
//____________________________________________________________________________
RandomGen::RandomGen() : fCurrSeed(kDefaultRandSeed)
{
  LOG("Rndm", pINFO) << "RandomGen late initialization";

  fInitialized = false;
  fInstance = 0;

  if ( gSystem->Getenv("GSEED") ) {
    LOG("Rndm", pFATAL)
      << "\n\n"
      << "************************************************************************************** \n"
      << "The random number seed is no longer set via the $GSEED variable.\n"
      << "Please use the --seed option implemented in all GENIE apps or, if you access RandomGen \n"
      << "directly in your user code, use RandomGen::SetSeed(long int seed).\n"
      << "Unset $GSEED to continue running GENIE. \n"
      << "************************************************************************************** \n";
    gAbortingInErr = true;
    exit(1);
  }

  this->InitRandomGenerators(fCurrSeed);

  fInitialized = true;
}
//____________________________________________________________________________
RandomGen::RandomGen(long int seed) : fCurrSeed(seed)
{
  LOG("Rndm", pINFO) << "RandomGen late initialization";

  fInitialized = false;
  fInstance = 0;

  if ( gSystem->Getenv("GSEED") ) {
    LOG("Rndm", pFATAL)
      << "\n\n"
      << "************************************************************************************** \n"
      << "The random number seed is no longer set via the $GSEED variable.\n"
      << "Please use the --seed option implemented in all GENIE apps or, if you access RandomGen \n"
      << "directly in your user code, use RandomGen::SetSeed(long int seed).\n"
      << "Unset $GSEED to continue running GENIE. \n"
      << "************************************************************************************** \n";
    gAbortingInErr = true;
    exit(1);
  }

  this->InitRandomGenerators(fCurrSeed);

  fInitialized = true;
}
//____________________________________________________________________________
void RandomGen::InitRandomGenerators(long int seed)
{
  fRandom3 = new TRandom3();
  fCurrSeed = seed;
  this->SetSeed(seed);
}
//____________________________________________________________________________
RandomGen::~RandomGen()
{
  fInstance = 0;
  if(fRandom3) delete fRandom3;
}
//____________________________________________________________________________
RandomGen * RandomGen::Instance()
{
  if(fInstance == 0) {
    static RandomGen::Cleaner cleaner;
    cleaner.DummyMethodAndSilentCompiler();

    fInstance = new RandomGen();
  }
  return fInstance;

}
//____________________________________________________________________________
RandomGen * RandomGen::Instance(long int seed)
{
  if(fInstance == 0) {
    static RandomGen::Cleaner cleaner;
    cleaner.DummyMethodAndSilentCompiler();

    fInstance = new RandomGen(seed);
  }
  return fInstance;

}
//____________________________________________________________________________
bool RandomGen::IsInitialized()
{
  return fInitialized;
}
//____________________________________________________________________________
void RandomGen::SetSeed(long int seed)
{
  // GENIE-MC/Generator/#580 notes large seeds > 9e8 behave weirdly with Pythia8.
  // This is probably HepJames related..?
  // We probably want to fold all large seeds down... Doing that.
  long int maxseed = static_cast<long int>(9e8);
  if (seed < 0) {
    LOG("Rndm", pWARN)
      << "Multiplying negative input seed: " << seed << " by -1 to enforce positivity."
      << " You might want to check your seeding.";
    seed *= -1;
  }
  long int pseed = (seed > maxseed) ? 1 + (seed - 1) % maxseed : seed;
  if( pseed != seed ) {
    LOG("Rndm", pWARN)
      << "Folding large random number seed: " << seed << " down to: " << pseed;
    seed = pseed;
  }
  if(seed == 0) { // CLHEP random doesn't like this. Make a unique seed
    TRandom3 trndm(0); seed = 1 + trndm.Integer(maxseed-1);
  }

  LOG("Rndm", pNOTICE)
     << "Setting random number seed: " << seed;

  // Set the seed number for all internal GENIE random number generators
  fCurrSeed = seed;
  this->RndKine ().SetSeed(seed);
  this->RndHadro().SetSeed(seed);
  this->RndDec  ().SetSeed(seed);
  this->RndFsi  ().SetSeed(seed);
  this->RndLep  ().SetSeed(seed);
  this->RndISel ().SetSeed(seed);
  this->RndGeom ().SetSeed(seed);
  this->RndFlux ().SetSeed(seed);
  this->RndEvg  ().SetSeed(seed);
  this->RndNum  ().SetSeed(seed);
  this->RndGen  ().SetSeed(seed);

  // Set the seed number for ROOT's gRandom
  gRandom ->SetSeed (seed);

#ifdef __GENIE_PYTHIA6_ENABLED__
  // Set the PYTHIA6 seed number
  TPythia6 * pythia6 = TPythia6::Instance();
  pythia6->SetMRPY(1, seed);
#endif
#ifdef __GENIE_PYTHIA8_ENABLED__
  Pythia8::Pythia* gPythia = Pythia8Singleton::Instance()->Pythia8();
  gPythia->readString("ProcessLevel:all = off");
  gPythia->readString("Print:quiet = on");
  gPythia->readString("Random:setSeed = on");
  gPythia->settings.mode("Random:seed",seed);
  gPythia->init();
#endif
#ifdef __GENIE_GEANT4_INTERFACE_ENABLED__
  G4Random::setTheSeed(seed);
#endif

  /*
  LOG("Rndm", pINFO) << "RndKine  seed = " << this->RndKine ().GetSeed();
  LOG("Rndm", pINFO) << "RndHadro seed = " << this->RndHadro().GetSeed();
  LOG("Rndm", pINFO) << "RndDec   seed = " << this->RndDec  ().GetSeed();
  LOG("Rndm", pINFO) << "RndFsi   seed = " << this->RndFsi  ().GetSeed();
  LOG("Rndm", pINFO) << "RndLep   seed = " << this->RndLep  ().GetSeed();
  LOG("Rndm", pINFO) << "RndISel  seed = " << this->RndISel ().GetSeed();
  LOG("Rndm", pINFO) << "RndGeom  seed = " << this->RndGeom ().GetSeed();
  LOG("Rndm", pINFO) << "RndFlux  seed = " << this->RndFlux ().GetSeed();
  LOG("Rndm", pINFO) << "RndEvg   seed = " << this->RndEvg  ().GetSeed();
  LOG("Rndm", pINFO) << "RndNum   seed = " << this->RndNum  ().GetSeed();
  LOG("Rndm", pINFO) << "RndGen   seed = " << this->RndGen  ().GetSeed();
  LOG("Rndm", pINFO) << "gRandom  seed = " << gRandom->GetSeed();
  */
  LOG("Rndm", pINFO) << "GENIE RndGen, RndKine,... seed = " << fCurrSeed;
#ifdef __GENIE_PYTHIA6_ENABLED__
  LOG("Rndm", pINFO) << "PYTHIA6  seed = " << pythia6->GetMRPY(1);
#endif
#ifdef __GENIE_PYTHIA8_ENABLED__
  LOG("Rndm", pINFO) << "PYTHIA8 seed = " << gPythia->settings.mode("Random:seed");
#endif
#ifdef __GENIE_GEANT4_INTERFACE_ENABLED__
  LOG("Rndm", pINFO) << "G4Random seed = " << G4Random::getTheSeed();
#endif
}
//____________________________________________________________________________
} // genie namespace
