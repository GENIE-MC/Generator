 //____________________________________________________________________________
/*
 Copyright (c) 2003-2026, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org


 J. Tena Vidal <julia.tena-vidal@ific.uv>
 Universitat de Valencia

 For the class documentation see the corresponding header file.

*/
//____________________________________________________________________________

#include "Physics/DeepInelastic/NuclearModel/JGDISNuclearModel.h"

using std::ostringstream;
using namespace genie;

//____________________________________________________________________________

JGDISNuclearModel::JGDISNuclearModel() :
  DISNuclearModelI("genie::JGDISNuclearModel"){}

//____________________________________________________________________________

JGDISNuclearModel::JGDISNuclearModel(string config) :
  DISNuclearModelI("genie::JGDISNuclearModel"){}

//____________________________________________________________________________

double JGDISNuclearModel::DISACorrection (const Interaction * interaction) const {
  if ( !interaction ) return 0;
  double f = 1.;

  // Nuclear modification to Fi
  // The scaling variable can be overwritten to include corrections

  if( interaction->TestBit(kIAssumeFreeNucleon)   ) return f;
  if( interaction->TestBit(kINoNuclearCorrection) ) return f;

  const Target & tgt  = interaction->InitState().Tgt();
  const Kinematics & kinematics = interaction->Kine();
  double x = kinematics.x();
  int    A = tgt.A();
  if (A < 2){ return 1;};

  double DCorr = fDSpline->Evaluate( 
    TMath::Min(
      fDSpline->XMax(), 
      TMath::Max(
        fDSpline->XMin(), 
        x
      )
    )
  );
  
  if (A == 2){
    return DCorr;
  }
  if ( A > 2 ) {
    double xv     = TMath::Min(fMax, TMath::Max(fMin, x));
    double xv2    = xv  * xv;
    double xv3    = xv2 * xv;
    double xv4    = xv3 * xv;
    double xv5    = xv4 * xv;
    double xv6    = xv5 * xv;
    double xv7    = xv6 * xv;
    double xv8    = xv7 * xv;
    double alpha = fAa0 + fAa1 * xv + fAa2 * xv2 + fAa3 * xv3 + fAa4 * xv4 + fAa5 * xv5 + fAa6 * xv6 + fAa7 * xv7 + fAa8 * xv8;
    double lnC   = fAc0 + fAc1 * TMath::Log(xv) + fAc2 * pow( TMath::Log(xv),2 );
    double C = TMath::Exp( lnC ) ;
    f *= C * pow( A, alpha ) ;
  }

#ifdef __GENIE_LOW_LEVEL_MESG_ENABLED__
  LOG("DISSF", pDEBUG) << "J. Gomez et. al. Nuclear factor for x of " << x << "  = " << f;
#endif

  return f / DCorr;

}

//____________________________________________________________________________

void JGDISNuclearModel::Configure(const Registry & config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}

//____________________________________________________________________________

void JGDISNuclearModel::Configure(string config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}

//____________________________________________________________________________

void JGDISNuclearModel::LoadConfig(void)
{
  GetParam( "JG-NuclModel-c0", fAc0 ) ;
  GetParam( "JG-NuclModel-c1", fAc1 ) ;
  GetParam( "JG-NuclModel-c2", fAc2 ) ;

  GetParam( "JG-NuclModel-a0", fAa0 ) ;
  GetParam( "JG-NuclModel-a1", fAa1 ) ;
  GetParam( "JG-NuclModel-a2", fAa2 ) ;
  GetParam( "JG-NuclModel-a3", fAa3 ) ;
  GetParam( "JG-NuclModel-a4", fAa4 ) ;
  GetParam( "JG-NuclModel-a5", fAa5 ) ;
  GetParam( "JG-NuclModel-a6", fAa6 ) ;
  GetParam( "JG-NuclModel-a7", fAa7 ) ;
  GetParam( "JG-NuclModel-a8", fAa8 ) ;
  GetParam( "JG-NuclModel-Min", fMin ) ;
  GetParam( "JG-NuclModel-Max", fMax ) ;
  double x[] = {0.089, 0.130, 0.140, 0.22, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8};
  double correction[] = {1., 1.012, 1.014, 1.001, 1.001, 0.990, 0.979, 0.969, 0.962, 0.986};
  this->fDSpline = new Spline(10, x, correction);
}
