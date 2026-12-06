# INCL26_09a — INCL26_07a with the Nieves (Z-expansion, no RPA) CC QE model

Created 2026-09-11 as a copy of `INCL26_07a`; the only difference is the CC QE
cross-section model in `ModelConfiguration.xml` (`XSecModel@genie::EventGenerator/QEL-CC`
= `genie::NievesQELCCPXSec/ZExpNoRPA`, as in the SBN `AR25_20i` tune, instead of
`genie::HybridXSecAlgorithm/Unified-CC-INCL`). Runnable as tune id `INCL26_09a_00_000`.
It needs its own cross-section splines (the INCL2607a spline set is keyed by the
Unified-CC-INCL algorithm). The rest of this README is inherited from INCL26_07a.

`INCL26_07a` itself is described below (history kept for reference; `AR23_20i` is the
common ancestor).

## Physics content

 - **1p1h QE (CC), INCL26_09a:** `genie::NievesQELCCPXSec/ZExpNoRPA` (Valencia model,
   Z-expansion axial form factor, RPA off). The QEL-CC event-generation thread is unchanged
   (`genie::QELEventGeneratorINCL/Hybrid`, see below).
 - **1p1h QE (CC), INCL26_07a (for reference):** `genie::HybridXSecAlgorithm/Unified-CC`, which delegates
   complex nuclei to the SF-Unified impulse-approximation model
   `genie::UnifiedQELPXSec/ZExp_lqcd` (LQCD Z-expansion axial form factor,
   `LwlynSmithFFCC/ZExp_lqcd`) and free nucleons to `LwlynSmithQELCCPXSec/Dipole`.
   Uses the standard `NewQELXSec` integrator — not the INCL-specific QE integrator.
 - **Ground state:** the 2024 Ankowski–Benhar–Sakuda spectral function for C12,
   `genie::SpectralFunc/pke12_2024` (data: `data/evgen/nucl/spectral_functions/pke12_2024.table`).
   Non-C12 targets fall back to the global `genie::LocalFGM/Default`.
 - **2p2h:** SuSAv2 MEC, retained unchanged from AR23_20i.
 - **FSI:** INCL intranuclear cascade, `genie::INCLCascadeIntranuke/Default`
   (`DeltaTransp-Enable` = true). Requires the INCL data environment from the
   `genie_inclxx` installation's `setup_env.sh`.
 - Pion-production parameters inherited from AR23_20i (originally G18_10a_02_11b).
 - **GENIE nuclear de-excitation photons OFF** — `genie::NucDeExcitationSim` is removed from every
   event-generation thread and its config file dropped from the tune (2026-08-25; on 2026-08-24 it was
   first disabled via `DoCarbon` = `DoArgon` = false, but stock GENIE always de-excites O16, so removal
   is the complete fix). Nuclear de-excitation after the cascade is left entirely to ABLA++
   (`ABLAXX`), run by `genie::NuclearDeExciter/Default`: the INCL cascade ends with the excited
   remnant, and that module, the step right after `genie::HadronTransporter/Default` in every
   thread, de-excites it. The code is chosen in `config/NuclearDeExciter.xml`.

## Files changed relative to AR23_20i

 - `ModelConfiguration.xml` — NuclearModel (C12 → SpectralFunc/pke12_2024),
   QEL-CC XSecModel (→ HybridXSecAlgorithm/Unified-CC), HadronTransp-Model
   (→ INCLCascadeIntranuke/Default) + DeltaTransp-Enable.
 - `EventGenerator.xml` — added (copied from SF26_22b). Overrides the QEL-CC
   thread to `genie::QELEventGeneratorINCL/Hybrid`, which prepares the QE vertex
   (struck nucleon positioned via the global `NucleusGenHybridStruck`) for hand-off
   to the INCL cascade. This is required by the INCL FSI choice — the master default
   `QELEventGeneratorSM/Default` does not feed the INCL cascade. `QELEventGeneratorINCL`
   and `NucleusGenHybridStruck` resolve from the global `$GENIE/config` (SF26_22b's
   local copies are byte-identical), so only `EventGenerator.xml` is needed locally.
   **2026-08-24:** the `QEL-CC-LAMBDA` thread (nubar CC quasi-elastic hyperon
   production, Lambda/Sigma0/Sigma-) now uses `genie::NucleusGenerator/Default`
   (= `NucleusGenHybridStruck`: INCL vertex + `INCLNucleus::reset` + `FermiMover/Default`,
   the same initial-state module as QEL-NC/RES/DIS) instead of the stock
   `VertexGenerator/Default` + `FermiMover/Default`. The stock pair never re-initialises
   the INCL nucleus, so every hyperon event ran the cascade on the previous event's stale
   nucleus and killed the job (`BaryonNumberConservation` exit(1), or a segfault on the
   dangling hit-nucleon pointer) — ~7.5e-4 per rockbox spill.
   **2026-12-02 (INCL26_09a only):** the two charm threads `QEL-CC-CHARM` and `DIS-CC-CHARM`
   use `genie::NucleusGenerator/Default` as well, for the same reason (they had the stock
   `VertexGenerator/Default` + `FermiMover/Default` pair; module count 8 -> 7 and 9 -> 8).
 - `TuneGeneratorList.xml` — INCL26_07a dropped the two charm threads (`DIS-CC-CHARM`,
   `QEL-CC-CHARM`); `NGenerators` 18 -> 16, generators renumbered contiguously.
   **2026-12-02 (INCL26_09a only):** both charm threads are back in the `Default` list
   (`NGenerators` 18, same order as AR23_20i). INCL has no particle type for a charm hadron
   (D0, D+, Ds+, Lambda_c+, Sigma_c and antiparticles) and GENIE does not decay them, so the
   INCL interface emits them directly at the neutrino vertex: they leave with the momentum
   GENIE gave them and appear in the final state with their own PDG code; the rest of the
   hadronic system goes through the cascade as usual.
   A spline file made for the 16-generator list has no charm splines: GENIE then stops using
   splines for the whole job (`GEVGDriver::UseSplines`). Add them with
   `gmkspl --event-generator-list Charm` and `gspladd`, or regenerate the set.
 - `NucDeExcitationSim.xml` — removed from the tune (2026-08-25), together with all
   `genie::NucDeExcitationSim/Default` modules in `EventGenerator.xml` (NModules decremented,
   modules renumbered).
 - `CommonParam.xml`, `MECInteractionListGenerator.xml` — inherited from AR23_20i, unchanged.
 - `CommonDecay.xml` — added 2026-12-02 (INCL26_09a only) as a copy of the global
   `config/CommonDecay.xml` with twelve decay flags changed to `false`: Sigma+, Sigma0, Sigma-,
   Xi0, Xi- and their antiparticles (not listed in the global file), eta and eta' (`true` there).
   These hadrons outlive a nuclear crossing. The decayer and the hadronizer share one Pythia, so
   `false` stops Pythia from decaying them at the neutrino vertex and they are handed to the INCL
   cascade; it also means GENIE does not decay them after FSI, so eta and eta' that leave the
   nucleus stay in the final state. K0S and omega are deliberately left as in the global file:
   the INCL interface maps K0S and K0L both to K0 (a phi -> K0S K0L then leaves a nucleus with
   two units of strangeness), and it does not record the daughters of an omega it decays after
   emission as final-state particles.

## Naming note

FSI is INCL by explicit design (the `INCL26_` prefix). The `a` suffix here does
**not** follow the SF26_/LFG26_ series letter convention (where `a` = hA2018,
`b` = INCL FSI).
