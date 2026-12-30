# Three-phase vertical equilibrium (VE) model for CO2 migration in depleted gas fields

Code and data for:

> Telvari, S., Ramachandran, H., Wang, G., Doster, F. (2026). A vertical equilibrium model for CO2 migration in depleted gas fields. *Geoenergy Science and Engineering*. https://doi.org/10.1016/j.geoen.2026.214990

Archived version (v1.0): https://doi.org/10.5281/zenodo.19555247

The scripts solve the three-phase (brine / CO2 / methane) sharp-interface VE equations of the paper with MRST automatic differentiation and reproduce the paper's VE results and figures. The compositional reference solutions are loaded from the saved snapshots in `results/`.

## Requirements

- MATLAB (tested with R2025b) with the **Curve Fitting Toolbox** (`fit(..., 'fourier8')` in `shared/computeRhoMu.m`) and the **Symbolic Math Toolbox** (`shared/computeDerivatives.m`)
- [MRST](https://www.sintef.no/projectweb/mrst/) (tested with an MRST 2024 release) with the modules `ad-core ad-props co2lab-common compositional jutul mrst-gui`
- Case 3 only: the CO2 Storage Atlas dataset (`co2atlas`) used by `getAtlasGrid`. MRST downloads it with `getDatasetPath('co2atlas', 'download', true)`.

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
| `shared/computeRhoMu.m` | Appendix A figure and tables: fitted density and viscosity correlations | called by all scripts |

## Layout

```
Case1/, Case2/, Case3/
  caseN_ve.m                 Main script for each case study
  results/comp_snapshots.mat Compositional reference (snapshots used in the figures)
  results/caseN_jutul.mat    JutulDarcy input for rerunning the compositional reference (Cases 1-2)
  results/*_mass.mat         Case 2: compositional CO2/CH4 mass per anticline and along the domain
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

Set `run_compositional = true` at the top of a case script to rerun the compositional reference with [JutulDarcy.jl](https://github.com/sintefmath/JutulDarcy.jl) through MRST's `jutul` module (hours to days). With the default `false`, the scripts load `results/comp_snapshots.mat`.

## License

GPL-3.0, see `LICENSE`. If you use this code, please cite the paper above.
