//____________________________________________________________________________
/*!

  \class    genie::INCLNucleus

  \brief    INCLXX nuclear model. Implements the NuclearModelI 
  interface.

  \ref      

  \author   Liang Liu, (liangliu@fnal.gov)

  \created  Oct. 2024

  \cpright  Copyright (c) 2003-2026, The GENIE Collaboration
  For the full text of the license visit http://copyright.genie-mc.org

*/
//____________________________________________________________________________


#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

#ifndef _INCL_NUCLEUS_H_
#define _INCL_NUCLEUS_H_

// ROOT
#include "TVector3.h"


// INCL++
// For configuration
#include "G4INCLConfig.hh"
#include "G4INCLNucleus.hh"
// GENIE
#include "Framework/GHEP/GHepRecord.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Framework/Interaction/Target.h"
#include "Physics/NuclearState/NuclearModel.h"
#include "G4INCLParticle.hh"
#include "G4INCLNucleus.hh"
#include "G4INCLIPropagationModel.hh"
#include "G4INCLStandardPropagationModel.hh"
#include "G4INCLCascadeAction.hh"
#include "G4INCLEventInfo.hh"
#include "G4INCLGlobalInfo.hh"
#include "G4INCLLogger.hh"
#include "G4INCLConfig.hh"
#include "G4INCLRootFinder.hh"
#include "G4INCLParticleTable.hh"


namespace genie {

  class INCLNucleus {

    public: 
      static INCLNucleus * Instance (void);
      void reset(const Target * tgt);
      void configure();

      // TODO: these function is related to single nucleon, might need to refactor it
      TVector3 getHitNucleonPosition();
      TVector3 getHitNucleonMomentum();
      double   getHitNucleonEnergy();
      double   getHitNucleonMass();
      double   getMass();
      double   getRemovalEnergy();


      //============================================================
      G4INCL::Config *getConfig(){return theConfig_;}
      G4INCL::StandardPropagationModel * getPropagationModel();
      G4INCL::Nucleus * getNuclues();
      G4INCL::Particle *getHitParticle();
      std::shared_ptr<G4INCL::Cluster>  getHitNNCluster();
      double getMaxUniverseRadius() {return maxUniverseRadius_;}

      //============================================================
      // Hand-over from the cascade (genie::INCLCascadeIntranuke) to the de-excitation of the
      // remnant (genie::NuclearDeExciter), which is the next step of the event. The event
      // record cannot carry all a de-excitation code needs (the spin of the remnant, its
      // excitation energy as INCL++ computed it, A, Z and S of a nucleus GENIE has no particle
      // for), so the cascade leaves the event block of INCL++ here.
      struct CascadeResult {
        G4INCL::EventInfo info;   ///< event block of INCL++ at the end of the cascade
        int remnantIndex;         ///< record index of the remnant before de-excitation; -1: nothing to de-excite
        int minRemnantSize;       ///< de-excitation products with more nucleons are nuclear remnants
      };
      /// Called by the cascade at the end of an event it has processed.
      void setCascadeResult(const G4INCL::EventInfo & info, int remnantIndex, int minRemnantSize);
      /// Called by the de-excitation module when it has used the result, and by the cascade
      /// at the start of an event.
      void clearCascadeResult() { hasCascadeResult_ = false; }
      bool hasCascadeResult() const { return hasCascadeResult_; }
      CascadeResult & getCascadeResult() { return cascadeResult_; }


      // void setHitParticle(const int pdg, TVector3 &posi);
      void setHitNNCluster(const int pdg1, const int pdg2, TVector3 &posi);

      // set INCL configurations
      void setINCLXXDataFilePath(std::string str){ INCLXXDataFilePath_ = str; }
      // Geant4's Config has no setter for the Pauli type nor for the CDPP switch: install the
      // blockers asked for in the GENIE configuration directly (to be called after every
      // G4INCL::Pauli::initialize).
      void installPauliBlocker();
      void setPotentialType(G4INCL::PotentialType type) { potentialType_ = type; }
      void setPauliType(G4INCL::PauliType type) { pauliType_ = type; }
      void setCDPP(bool on) { cdpp_ = on; }

      // More INCL++ options (keys of NucleusGenINCL.xml, named after INCL++'s own options).
      // The defaults are those of G4INCL::Config.
      struct ExtraSettings {
        bool   pionPotential        = true;
        int    clusterMaxMass       = 8;
        bool   backToSpectator      = true;
        bool   useRealMasses        = true;
        G4INCL::FermiMomentumType fermiMomentumType = G4INCL::ConstantFermiMomentum;
        double fermiMomentum        = -1.;     // MeV/c; not positive: INCL++'s own value
        double rpCorrelationProton  = 0.5;
        double rpCorrelationNeutron = 0.73;
        double neutronSkin          = 0.;      // fm
        double neutronHalo          = 0.;      // fm
        bool   refraction           = false;
        G4INCL::PhaseSpaceGeneratorType phaseSpaceGeneratorType = G4INCL::RauboldLynchType;
        G4INCL::CrossSectionsType crossSectionsType = G4INCL::AntiparticlesCrossSections;
        int    maxNumberMultipions  = -1;
        double decayTimeThreshold   = 1.e-20;  // s
        double pbarAtRestThreshold  = 200.;    // MeV
        double nbarAtRestThreshold  = 14.;     // MeV
        // Geant4's Config has no setter for the next three: see applyDirectSettings()
        G4INCL::SeparationEnergyType separationEnergyType = G4INCL::INCLSeparationEnergy;
        double cutNN                = 1910.;   // MeV
        double bias                 = 1.;
      };
      void setExtraSettings(const ExtraSettings & s) { extra_ = s; }
      // What Geant4's Config cannot be told is set in INCL++ directly: the two blockers
      // (installPauliBlocker), the separation energies, cutNN and the strangeness bias. To be
      // called after INCL++ has been initialised from the Config, so also after every
      // `new G4INCL::INCL`, whose constructor initialises it again.
      void applyDirectSettings();
      // The INCL++ options as INCL++ itself holds them, for the log
      std::string settingsSummary() const;

      void setLocalEnergyBBType(G4INCL::LocalEnergyType type) {localEnergyTypeBB_ = type;}
      void setLocalEnergyPiType(G4INCL::LocalEnergyType type) {localEnergyTypePi_ = type;}
      void setHadronizationTime(const double t) { hadronizationTime_=t; }
      void setClusterAlgorithmType(const G4INCL::ClusterAlgorithmType c){
        clusterAlgorithmType_ = c;
      }
      void setClusterAlgorithmString(const std::string str){
        clusterAlgorithmString_ = str;
      }


      bool isRPValid(double r, double p);

      void ResamplingHitNucleon();
      TVector3 ResamplingVertex(const int pdg);

      void setHybridModel(NuclearModel_t model){
        model_type_ = model;
      }

      NuclearModel_t getHybridModel(){
        return model_type_;
      }

    private:
      INCLNucleus();
      ~INCLNucleus();
      void initialize(const Target * tgt);
      void initUniverseRadius(const int A, const int Z);
      void initGeant4();   // particle tables and random numbers Geant4's INCL++ relies on
      G4INCL::Particle* getNucleon(const int pdg);
      std::shared_ptr<G4INCL::Cluster> getNNCluster(const int pdg1, const int pdg2);
      static INCLNucleus *fInstance;

      G4INCL::Config *theConfig_;
      G4INCL::Nucleus *nucleus_;
      G4INCL::Particle *hitNucleon_;
      // NN cluster for MEC channel
      std::shared_ptr<G4INCL::Cluster>  clusterNN_;

      // index of nucleon inside nucleus
      // 1p1h, 2p2h, might need NpNh
      int nucleon_index_;
      int cluster_index1_;
      int cluster_index2_;


      G4INCL::StandardPropagationModel *propagationModel_;
      // TODO: Using official GENIE action
      // G4INCL::CascadeAction *cascadeAction_;
      const G4INCL::NuclearDensity *theDensity;
      const G4INCL::NuclearPotential::INuclearPotential *thePotential;

      double maxUniverseRadius_;
      double minRemnantSize_;
      double hadronizationTime_;

      std::string INCLXXDataFilePath_;

      CascadeResult cascadeResult_;
      bool hasCascadeResult_ = false;

      G4INCL::PotentialType potentialType_;
      G4INCL::PauliType pauliType_;

      G4INCL::LocalEnergyType localEnergyTypeBB_;
      G4INCL::LocalEnergyType localEnergyTypePi_;
      std::string clusterAlgorithmString_;
      G4INCL::ClusterAlgorithmType clusterAlgorithmType_;

      NuclearModel_t model_type_;

      bool cdpp_ = true;   // CDPP blocking, see installPauliBlocker()
      ExtraSettings extra_;
  };

}         // genie namespace
#endif    // _INCL_NUCLEUS_H_
#endif // __GENIE_INCL_ENABLED__
