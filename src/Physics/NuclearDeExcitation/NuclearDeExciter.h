//____________________________________________________________________________
/*!

\class    genie::NuclearDeExciter

\brief    De-excites the nuclear remnant that the intranuclear cascade leaves.

          The INCL++ cascade (genie::INCLCascadeIntranuke) ends with an excited
          remnant in the event record. This module, the next step of the event,
          hands that remnant to a de-excitation code and adds the products to
          the record. The codes are the ones of the INCLXXDeEx external
          (ABLA++, ABLA07, GEMINI++, SMM, with Fermi break-up for light
          remnants); which one runs is chosen in the configuration.

\author   Liang Liu, (liangliu@fnal.gov)

\created  December 2026

\cpright  Copyright (c) 2003-2026, The GENIE Collaboration
          For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

#ifndef _NUCLEAR_DEEXCITER_H_
#define _NUCLEAR_DEEXCITER_H_

#include "Framework/EventGen/EventRecordVisitorI.h"

// The de-excitation codes
#include "INCLXXDeEx/DeExcitation.hh"

namespace G4INCL {
  struct EventInfo;
}

namespace genie {

class NuclearDeExciter : public EventRecordVisitorI {

public :
  NuclearDeExciter();
  NuclearDeExciter(string config);
 ~NuclearDeExciter();

  void Configure( const Registry& config ) override;
  void Configure( std::string config ) override;

  //-- implement the EventRecordVisitorI interface
  void ProcessEventRecord (GHepRecord * evrec) const override;

private:
  void LoadConfig (void);

  /// Run the chosen code on the remnant(s) of an INCL++ event block; the products are
  /// appended to its particle list.
  void DeExcite (G4INCL::EventInfo & info) const;

  /// Add the particles the de-excitation appended (from first_product on) to the record, as
  /// daughters of the remnant. One function per event generation mode: each writes them as
  /// the cascade module did for that mode.
  void AddProducts           (GHepRecord * evrec, const G4INCL::EventInfo & info,
                              int first_product, int remnant_id, int min_remnant_size) const;
  void AddProductsHadronMode (GHepRecord * evrec, const G4INCL::EventInfo & info,
                              int first_product, int remnant_id, int min_remnant_size) const;

  bool BaryonNumberConservation (GHepRecord * evrec) const;

  inclxxdeex::Model    fModel;     ///< the code to run
  inclxxdeex::Settings fSettings;  ///< where its tables are; everything else at the defaults of the codes
};

}      // genie namespace
#endif // _NUCLEAR_DEEXCITER_H_
#endif // __GENIE_INCL_ENABLED__
