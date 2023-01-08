#ifdef __CINT__

#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;

#pragma link C++ namespace genie;

#pragma link C++ class genie::NtpMCTreeHeader+;
#pragma link C++ class genie::NtpMCTreeMultiHeader+;
#pragma link C++ class genie::NtpMCDTime;
#pragma link C++ class genie::NtpMCJobEnv;
#pragma link C++ class genie::NtpMCJobConfig;
#pragma link C++ class genie::NtpMCRecHeader;
#pragma link C++ class genie::NtpMCRecordI;
#pragma link C++ class genie::NtpMCEventRecord-;
#pragma link C++ class genie::NtpWriterI;
#pragma link C++ class genie::NtpWriter;

#ifdef __GENIE_HEPMC3_INTERFACE_ENABLED__
#pragma link C++ class genie::HepMC3NtpWriter;
#endif

#endif
