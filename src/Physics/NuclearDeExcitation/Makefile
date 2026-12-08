#
# Makefile for GENIE Neutrino Generator
#
# Costas Andreopoulos <c.andreopoulos \at cern.ch>
#

SHELL     = /bin/sh
NAME     = all
MAKEFILE = Makefile

# Include machine specific flags and locations (inc. files & libs)
#
include $(GENIE)/src/make/Make.include

PACKAGE           = Physics/NuclearDeExcitation
PACKAGE_ABBREV    = PhDeEx
DICTIONARY        = _ROOT_DICT_$(PACKAGE_ABBREV)
LIBNAME           = libG$(PACKAGE_ABBREV)
EXTRA_EXT_LIBS    =

all     : rootcint lib lib-link
install : install-inc install-lib

# Include standard package makefile targets
#
include $(GENIE)/src/make/Make.std-package-targets

# genie::NuclearDeExciter de-excites the remnant of the INCL++ cascade with the codes of the
# INCLXXDeEx external; the cascade hands the remnant over through libGPhNuclSt.
ifeq ($(strip $(GOPT_ENABLE_INCL)),YES)
  # extra flags, include paths, and libraries to link to
  CXXFLAGS               += $(INCL_DFLAGS)
  CPP_INCLUDES           += $(INCL_INCLUDES) $(INCLXXDEEX_INCLUDES)
  ROOT_DICT_GEN_INCLUDES += $(INCL_INCLUDES) $(INCLXXDEEX_INCLUDES) $(INCL_DFLAGS)
  EXTRA_EXT_LIBS         += -L$(GENIE_LIB_PATH) -lGPhNuclSt $(INCLXXDEEX_LIBRARIES) $(INCL_LIBRARIES)
else
  $(info $(PACKAGE) not built against INCL++)
endif

FORCE:
