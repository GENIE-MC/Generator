//____________________________________________________________________________
/*!

  \namespace genie::utils::incl

  \brief    Helpers shared by the modules that exchange particles with INCL++:
            the cascade (genie::INCLCascadeIntranuke) and the de-excitation of
            the remnant it leaves (genie::NuclearDeExciter).

  \author   Liang Liu, (liangliu@fnal.gov)

  \created  Dec. 2026

  \cpright  Copyright (c) 2003-2026, The GENIE Collaboration
  For the full text of the license visit http://copyright.genie-mc.org

*/
//____________________________________________________________________________

#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

#ifndef _INCL_UTILS_H_
#define _INCL_UTILS_H_

#include <string>

namespace G4INCL {
  struct EventInfo;
}

namespace genie {

  class GHepRecord;

  namespace utils {
    namespace incl {

      /// GENIE particle code of an INCL++ particle. A code the particle database knows is
      /// returned as it is. Any other code is taken to be a nucleus and built from A, Z and S;
      /// a hypernucleus that is not yet in the database is added to it.
      int GHepPdgCode(int incl_pdg, int A, int Z, int S);

      /// Add particle i of an INCL++ event block to the event record as a final-state
      /// particle. INCL++ gives momenta and kinetic energy in MeV; the mass is the one these
      /// two imply.
      void AddParticle(int i, const G4INCL::EventInfo & info, GHepRecord * evrec,
                       int first_mother = -1, int second_mother = -1);

      /// Replace every ${NAME} in a path by the value of the environment variable NAME
      /// (by nothing, with an error message, if it is not set).
      std::string ExpandEnvironmentPath(const std::string & path);

    } // incl namespace
  }   // utils namespace
}     // genie namespace

#endif // _INCL_UTILS_H_
#endif // __GENIE_INCL_ENABLED__
