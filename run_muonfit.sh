#!/bin/bash

# Beam composition (muon fraction) fits. See docs/BeamlineMuonComposition.md.
# Inputs: RecoClassify3Cat.cc (MC templates), DataClassify.cc (data), GeneratorCov.cc (per-universe pion templates).

mkdir -p figs/Systematics/BeamlineMuFit figs/Systematics/BeamlineMuFitHo figs/Systematics/BeamlineMuFitGenUnivs

root -l -b -q BeamlineMuFitHo.C        # main fit: C_pi, C_mu, C_e and the muon fraction r
root -l -b -q BeamlineMuFit.cc         # cross-check: vertex-z fit
root -l -b -q BeamlineMuFitGenUnivs.C  # uncertainty on r from the generator universes
