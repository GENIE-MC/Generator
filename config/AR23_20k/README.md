# Liquid Argon Experiment tune with the INCL++ cascade

AR23_20k is AR23_20i with the hadron transport done by INCL++ (`genie::INCLCascadeIntranuke`)
instead of hA 2018. The cross-section models and all model parameters are those of AR23_20i:
`CommonParam.xml`, `MECInteractionListGenerator.xml` and `TuneGeneratorList.xml` are copies, and
`ModelConfiguration.xml` differs only in the two lines listed below.
See `config/AR23_20i/README.md` for the physics content of the primary interaction.

## What differs from AR23_20i

 - `ModelConfiguration.xml`: `HadronTransp-Model` is `genie::INCLCascadeIntranuke/Default` and
   `DeltaTransp-Enable` is `true` (a Delta(1232) made at the vertex is handed to the cascade
   instead of being decayed first).
 - `EventGenerator.xml`, the same file as in G24_20k, G18_10c and G18_02c: the threads set up the
   INCL nucleus (`NucleusGenerator`, `QELEventGeneratorINCL`, `MECGeneratorINCL` in place of
   `VertexGenerator` + `FermiMover`, `QELEventGenerator`, `MECGenerator`) and de-excite the
   remnant with `NuclearDeExciter`. `NucDeExcitationSim` is in no thread, so the tune has no
   `NucDeExcitationSim.xml`.
 - The decay flags are the global ones (`config/CommonDecay.xml`), as in AR23_20i. The other INCL
   tunes carry their own `CommonDecay.xml`, which keeps Sigma, Xi, eta and eta' undecayed for the
   cascade; that file also changes what the hadronizer returns and leaves eta in the final state,
   so it is not used here.

## Where the primary vertex is not that of AR23_20i

 - The vertex position is the one of `VertexGenerator`, as in AR23_20i (`INCL-vertex` is `false`
   in `config/NucleusGenHybridStruck.xml`), and the INCL nucleon that takes part in the cascade
   is moved there. GENIE's nuclear density reaches further out than the INCL nucleus: about one
   vertex in 700 on argon lies beyond it, and what is made there enters the nucleus or leaves
   directly, depending on its direction. With `INCL-vertex` `true` the vertex is the position of
   a nucleon of the INCL nucleus instead; that nucleus is more compact, and with the local Fermi
   gas the struck nucleon is then faster on average.
 - INCL rejects part of the 2p2h vertices; those events are generated again.
 - In the event record, the hadrons handed to the cascade carry their momenta inside the INCL
   potential.

## Sub-tunes

The z-expansion axial form factor sets of AR23_20i are available under the same numbers:

  |-----------------------|------|---------|--------------|----------------|--------------------------|
  | Tune: AR23_20k_X0_000 | Kmax | FA0     | T0 (GeV/c)^2 | Tcut (GeV/c)^2 |       A1,A2...           |
  |-----------------------|------|---------|--------------|----------------|--------------------------|
  |  Def: AR23_20k_00_000 |    4 | -1.2670 |        -0.28 |       0.1764   |      2.30,-0.6,-3.8,2.3  |
  |-----------------------|------|---------|--------------|----------------|--------------------------|
  |  Mnv: AR23_20k_01_000 |    2 | -1.2754 |        -0.5  |       0.161604 |              1.65,-0.94  |
  |-----------------------|------|---------|--------------|----------------|--------------------------|
  |  Mnv: AR23_20k_01_001 |    4 | -1.2723 |        -0.75 |       0.1764   |      1.50,-1.2,-0.1,0.2  |
  |-----------------------|------|---------|--------------|----------------|--------------------------|
  | LQCD: AR23_20k_01_002 |    2 | -1.2754 |        -0.5  |       0.161604 |            1.701,-0.263  |
  |-----------------------|------|---------|--------------|----------------|--------------------------|

## Cross-section splines

The cross sections are those of AR23_20i. A spline file is tied to the tune name in its
`<genie_tune name="...">` line, so a file made for AR23_20i has to carry the AR23_20k name before
this tune accepts it.
