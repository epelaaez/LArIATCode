# Beam muon composition

How the muon content of the negative 60A beam is set in this analysis, and what it does to the results.

## Summary

- The MC sample has a muon fraction **r = N_μ / (N_π + N_μ) = 0.312** after the through-going-track and small-track cuts.
- A template fit to our own data gives **r = 0.136 +0.017 −0.024**.
- The MC is re-weighted to the fitted value, keeping N_π + N_μ fixed: muons × 0.44, pions × 1.26.
- The beamline-muon systematic varies r between 0.112 and 0.153.
- Before this change the systematic was ±26% around the MC value. That number came from the π⁻–Ar total cross-section paper ([arXiv:2108.00040](https://arxiv.org/abs/2108.00040)), whose muon fraction was 6%, not 31%.

## The fit

**Main fit** (`BeamlineMuFitHo.C`). It follows J. Ho's thesis ([FERMILAB-THESIS-2020-30](https://inspirehep.net/literature/1832726), Sec. 5.1.2):
- **Observables:** the length of the WC-matched track, in two histograms with 1 cm bins. "Interacting length" is for tracks that end inside the fiducial volume, "non-interacting length" for tracks that leave it.
- **Stage:** right after the WC/TPC match, before electron rejection.
- **Fit:** a binned Poisson likelihood for the fractions C_π, C_μ and C_e, with MC templates per true primary.

| | Ho thesis, −60A | This analysis |
|---|---|---|
| C_π | 0.777 | 0.771 |
| Muon fraction after the fit (all sources) | 0.108 | 0.115 ± 0.006 |
| r after the small-track cut | n/a | **0.136 ± 0.006 (stat)** |

The fit describes the data well (χ² = 188 for 180 bins, including MC statistics). The MC composition is disfavoured by Δ(−2 ln L) = 374.

| Interacting length, MC composition | Interacting length, fit |
|---|---|
| ![](../figs/Systematics/BeamlineMuFitHo/Interacting_MC.png) | ![](../figs/Systematics/BeamlineMuFitHo/Interacting_Fit.png) |
| **Non-interacting length, MC composition** | **Non-interacting length, fit** |
| ![](../figs/Systematics/BeamlineMuFitHo/NonInteracting_MC.png) | ![](../figs/Systematics/BeamlineMuFitHo/NonInteracting_Fit.png) |

**Cross-check** (`BeamlineMuFit.cc`). A fit to the z of the primary vertex or track end, after the small-track cut, gives r = 0.102 +0.036 −0.052. It is consistent with the main fit.

**Uncertainty** (`BeamlineMuFitGenUnivs.C`). The fit is degenerate with the pion interaction rate: fewer muons and more pion interactions both reduce the number of through-going tracks. We propagate this with the 100 Geant4-reweighting universes of the generator systematic:
- `GeneratorCov.cc` fills the pion templates once per universe.
- Both fits are redone in every universe.
- The 68% range of r is 0.114–0.153 for the main fit.

![](../figs/Systematics/BeamlineMuFitGenUnivs/MuonFractionGeneratorUniverses.png)

## Effect on the results

Full analysis chain with the MC composition (r = 0.312 ± 26%) and with the data-driven composition:

| Scattering | Abs 0p |
|---|---|
| ![](figs/XS_Scatter.png) | ![](figs/XS_Abs0p.png) |

- **Cross sections drop by 25–40%.** In the MC, muons were half of the reconstructed incident flux, so the pion flux was underestimated.
- **The beamline-muon uncertainty shrinks.** For scattering at 100–200 MeV it goes from 23% to 10%.
- **The sum of our channels agrees better with the inclusive π⁻–Ar measurement.** The expected sum is the inclusive value × the Geant4 fraction of the total cross section covered by our three channels (about 0.93).

![](figs/SumVsInclusive.png)

| KE [MeV] | Expected from inclusive [b] | MC composition [b] | Data-driven composition [b] |
|---|---|---|---|
| 100–200 | 1.37 ± 0.07 | 1.85 ± 0.36 | 1.13 ± 0.20 |
| 200–300 | 1.26 ± 0.09 | 1.65 ± 0.27 | 1.15 ± 0.18 |

All numbers, including every uncertainty source, are in [BeamlineMuonComposition_tables.md](BeamlineMuonComposition_tables.md).

## Where it lives in the code

| What | Where |
|---|---|
| Muon fraction: MC value, central value and ±1σ | `MUON_FRAC_MC`, `MUON_FRAC_CV`, `MUON_FRAC_LO`, `MUON_FRAC_HI` in `Helpers.h` |
| Event weight that moves the MC to the central value | `CompositionCVWeight()` in `Helpers.h`, applied in `RecoClassify3Cat.cc`, all `*Cov.cc` macros and `FakeData.cc` |
| Systematic (two universes at ±1σ, N_π + N_μ fixed) | `BeamlineMuCov.cc` |
| Fit inputs | `RecoClassify3Cat.cc` (MC), `DataClassify.cc` (data), `GeneratorCov.cc` (per-universe pion templates) |
| Fits | `BeamlineMuFitHo.C`, `BeamlineMuFit.cc`, `BeamlineMuFitGenUnivs.C`; run all three with `run_muonfit.sh` |

**Notes:**
- **Fit templates** are always filled with the MC composition, so the fits do not depend on the current central value.
- **Front-face KE weights** depend on the composition. After changing `MUON_FRAC_CV`, rerun `run_reweigh.sh` and then `RecoClassify3Cat.cc` again.
- **Overrides without editing code:** set `MUON_CV_R` for the central value, and `MUON_CV_R_LO` / `MUON_CV_R_HI` for the universes. `MUON_CV_R=0.312074` gives back the MC composition.
- **Correlation with the generator systematic:** the uncertainty on r comes from the generator universes, so the two are correlated. They are currently treated as independent, which is slightly conservative.
