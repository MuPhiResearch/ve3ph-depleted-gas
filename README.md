# Three-phase vertical equilibrium (VE) model for CO2 migration in depleted gas fields

Code and data for:

> Telvari, S., Ramachandran, H., Wang, G., Doster, F. (2026). A vertical equilibrium model for CO2 migration in depleted gas fields. *Geoenergy Science and Engineering*. https://doi.org/10.1016/j.geoen.2026.214990

Archived version: https://doi.org/10.5281/zenodo.19555247

The scripts solve the three-phase (brine / CO2 / methane) sharp-interface VE equations of the paper with MRST automatic differentiation and reproduce the paper's VE results and figures. The compositional reference solutions are loaded from the saved snapshots in `results/`.

## Requirements

- MATLAB (tested with R2025b) with the **Curve Fitting Toolbox** (`fit(..., 'fourier8')` in `shared/computeRhoMu.m`) and the **Symbolic Math Toolbox** (`shared/computeDerivatives.m`)
- [MRST](https://www.sintef.no/projectweb/mrst/) (tested with MRST 2024b) with the modules `ad-core ad-props co2lab-common compositional jutul mrst-gui`
- Case 3 only: the CO2 Storage Atlas datasets `co2atlas`, `co2atlasnorwegiansea` and `co2atlasbarentssea`. `getAtlasGrid` searches all three. Download each with `getDatasetPath(name, 'download', true)`.

## Quick start

```matlab
run('/path/to/mrst/startup.m')
mrstModule add ad-core ad-props co2lab-common compositional jutul mrst-gui

run('/path/to/ve3ph-depleted-gas/Case1/case1_ve.m')   % figures go to Case1/figures/
```

Each script locates its own folder, so it can be run from any working directory.

## Scripts and paper figures

| Script | Reproduces | Run time |
|--------|------------|----------|
| `Case1/case1_ve.m` | Fig. 2 (flat layered benchmark) | ~40 s |
| `Case2/case2_ve.m` | Figs. 3–4 (dual-anticline benchmark) | ~40 s |
| `Case3/case3_ve.m` | Figs. 5–8 (Hugin Formation East) | ~3 min |
| `appendix/check_taylor_column.m` | Appendix A figure: error of the column-integrated density (Eq. 34) | ~10 s |
| `shared/computeRhoMu.m` | Appendix A density and viscosity correlations: `computeRhoMu()` with default arguments (0.01–320 bar, 60 °C) fits them and plots them against the EoS data (MATLAB figure 505) | called by all scripts |

Fig. 4 is plotted from the stored mass results `Case2/results/anticline_mass.mat` and `spatial_mass.mat`. Their VE masses were computed with a pre-release version of the code, which evaluated Eq. 34 with a Taylor expansion about the column-bottom pressure instead of the pressure at the base of each phase column. The shipped code gives the same total CO2 and CH4 masses to within 0.6% (largest local difference about 4%, at the plume edge after 2050 years).

## Layout

```
Case1/, Case2/, Case3/
  caseN_ve.m                 Main script for each case study
  results/comp_snapshots.mat Compositional reference (snapshots used in the figures)
  results/caseN_jutul.mat    JutulDarcy input for rerunning the compositional reference (Cases 1 and 2)
  results/*_mass.mat         Case 2: stored compositional and VE CO2/CH4 masses per anticline and along the domain (Fig. 4)
  results/init_huginE_fine.mat  Case 3: hydrostatically equilibrated initial state
shared/
  computeRhoMu.m             Fit rho(p), mu(p) of CO2 and CH4 to Peng-Robinson/LBC data (Appendix A)
  computeDerivatives.m       First and second derivatives of rho(p)
  computeUpRho.m             Column-integrated (upscaled) density, Eq. 34
  getMethaneCO2Mixture.m     CO2-CH4 mixture for the compositional reference
  height2fineSat3ph.m        Map VE heights to fine-grid saturations
  anticlinePeaks.m, synclineTroughs.m   Case 2 geometry helpers
appendix/
  check_taylor_column.m      Appendix A: error of the column-integrated density
```

## Model summary

Primary unknowns per VE column: `Pc` (CO2 pressure at the column bottom), `hb` (brine thickness) and `hm` (methane thickness); `hc = H - hb - hm`. Subscripts follow the paper: `b` brine, `c` CO2, `m` methane.

| Code | Paper |
|------|-------|
| `Rc`, `Rm` | upscaled densities R_c, R_m (Eq. 34) |
| `Pbc`, `Pmc` | phase-pressure differences P_bc, P_mc (Eqs. 24–25) |
| `mobb`, `mobc`, `mobm` | sharp-interface mobilities (Eq. 31) |
| `Fb`, `Fc`, `Fm` | phase mass fluxes (Eq. 32) |
| `eq_b`, `eq_c`, `eq_m` | residuals of the mass balance (Eq. 35) |

## Compositional reference

The compositional reference was computed with [JutulDarcy.jl](https://github.com/sintefmath/JutulDarcy.jl). By default (`run_compositional = false`) the scripts load `results/comp_snapshots.mat`. To recompute it:

1. Case 3 only: set `run_compositional = true` and run `Case3/case3_ve.m` once. This writes the JutulDarcy input `Case3/results/case3_jutul.mat` and prints the Julia command. The inputs for Cases 1 and 2 are already in `results/`.
2. In Julia, with JutulDarcy installed: `using JutulDarcy; simulate_mrst_case(raw"<path>/CaseN/results/caseN_jutul.mat", write_mrst = true)`. This writes `CaseN/results/caseN_jutul_output_mrst/` (hours to days).
3. Set `run_compositional = false` and rerun the MATLAB script. It now loads the full output folder instead of the snapshots.

## License

GPL-3.0, see `LICENSE`. If you use this code, please cite the paper above.
