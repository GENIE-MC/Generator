#
# Makefile for GENIE Neutrino Generator
#
# Costas Andreopoulos <c.andreopoulos \at cern.ch>
#

SHELL    = /bin/sh
NAME     = all
MAKEFILE = Makefile

# Include machine specific flags and locations (inc. files & libs)
#
include $(GENIE)/src/make/Make.include

PACKAGE           = Framework/Numerical
PACKAGE_ABBREV    = FwNum
DICTIONARY        = _ROOT_DICT_$(PACKAGE_ABBREV)
LIBNAME           = libG$(PACKAGE_ABBREV)
EXTRA_EXT_LIBS    = $(XML_LIBRARIES) $(ROOT_LIBRARIES) -L$(GENIE_LIB_PATH) -lGFwMsg

all     : rootcint lib lib-link
install : install-inc install-lib

# Include standard package makefile targets
#
include $(GENIE)/src/make/Make.std-package-targets

ifeq ($(strip $(GOPT_ENABLE_PYTHIA8)),YES)
  CPP_INCLUDES           += $(PYTHIA8_INCLUDES)
  ROOT_DICT_GEN_INCLUDES += $(PYTHIA8_INCLUDES)
  EXTRA_EXT_LIBS         += $(PYTHIA8_LIBRARIES)
else
  $(info $(PACKAGE) not built against Pythia8 )
endif

ifeq ($(strip $(GOPT_ENABLE_GEANT4_INTERFACE)),YES)
  CXXFLAGS               += $(GEANT4_FLAGS)
  CPP_INCLUDES           += $(GEANT4_INCLUDES)
  ROOT_DICT_GEN_INCLUDES += $(GEANT4_INCLUDES)
  EXTRA_EXT_LIBS         += $(GEANT4_LIBRARIES)
else
  $(info $(PACKAGE) not built against Geant4 )
endif

FORCE:
