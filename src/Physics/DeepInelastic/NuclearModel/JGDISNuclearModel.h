//____________________________________________________________________________
/*!

\class    genie::BYDISNuclearModel

\brief    Uses DIS Nuclear Model Correction from J.Gomez et. al.
          Reference: journals.aps.org/prd/pdf/10.1103/PhysRevD.49.4348

\author   J. Tena Vidal <julia.tena-vidal@ific.uv.es>
          Universitat de Valencia

\created  February, 2026

\cpright  Copyright (c) 2003-2026, The GENIE Collaboration
          For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#ifndef _JG_DIS_NUCLEAR_MODEL_H_
#define _JG_DIS_NUCLEAR_MODEL_H_

#include <string>
#include "Framework/Numerical/Spline.h"
#include "Physics/DeepInelastic/NuclearModel/DISNuclearModelI.h"

namespace genie {

class JGDISNuclearModel : public DISNuclearModelI {
  // journals.aps.org/prd/pdf/10.1103/PhysRevD.49.4348

public:
  JGDISNuclearModel();
  JGDISNuclearModel(string config);
  virtual ~JGDISNuclearModel() {};

  double DISACorrection (const Interaction * interaction) const ;
  void Configure (const Registry & config);
  void Configure (string config);

private:
  void LoadConfig (void);

  double fAc0; //> JG-NuclModel-c0
  double fAc1; //> JG-NuclModel-c1
  double fAc2; //> JG-NuclModel-c2

  double fAa0; //> JG-NuclModel-a0
  double fAa1; //> JG-NuclModel-a1
  double fAa2; //> JG-NuclModel-a2
  double fAa3; //> JG-NuclModel-a3
  double fAa4; //> JG-NuclModel-a4
  double fAa5; //> JG-NuclModel-a5
  double fAa6; //> JG-NuclModel-a6
  double fAa7; //> JG-NuclModel-a7
  double fAa8; //> JG-NuclModel-a8


  double fMin; //> JG-NuclModel-Min 
  double fMax; //> JG-NuclModel-Max
  double fMinD; //> JG-NuclModel-Min 
  double fMaxD; //> JG-NuclModel-Max 


  double fDa;
  double fDb;
  double fDc;
  double fDd;
  double fDe;

  // double x[] = {0.089, 0.130, 0.140, 0.22, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8};
  // double correction[] = {1., 1.012, 1.014, 1.001, 1.001, 0.990, 0.979, 0.969, 0.962, 0.986};
  // double errors [] = {0.013,0.006,0.015,0.004,0.004,0.004,0.004,0.003,0.003,0.006};
  // Data taken from journals.aps.org/prd/pdf/10.1103/PhysRevD.49.4348 Table X
  // a point at (0, 0.98) with error 0.02 was injected and the data fited to parametrize it:
  // resulting values
  //   popt = [ 0.99132097 -0.1588479   1.97112204 -4.43692877  2.69745547]
  //   cov = [
  //   [ 3.63837346e-04, -1.09090029e-02,  3.56581917e-02, -4.23352901e-02,   1.73876823e-02],
  //   [-1.09090029e-02,  4.50606364e-01, -1.63142683e+00,  2.09756971e+00,  -9.18369841e-01],
  //   [ 3.56581917e-02, -1.63142683e+00,  6.08258411e+00, -7.99560988e+00,   3.56214723e+00],
  //   [-4.23352901e-02,  2.09756971e+00, -7.99560988e+00,  1.06878341e+01,  -4.82525630e+00],
  //   [ 1.73876823e-02, -9.18369841e-01,  3.56214723e+00, -4.82525630e+00,   2.20184123e+00],
  //  ]
  // chi2/ndf = 7.88/10
  // F. Andersen


};

}         // genie namespace
#endif    // _JG_DIS_NUCLEAR_MODEL_H_
