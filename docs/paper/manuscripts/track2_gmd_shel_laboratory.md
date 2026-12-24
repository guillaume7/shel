# SHEL: A Zero-Install, Browser-Native Rust/WebAssembly & WebGPU Laboratory for 2D/3D Baroclinic, Planetary GFD, EnKF, and Exact Discrete Adjoint Modeling

**Target Journal:** *Geoscientific Model Development (GMD)* — Model Description Paper  
**Status:** Draft Skeleton (populated with verified benchmark data from `docs/paper/data/track2_verification_ladder.csv`)

---

## Abstract

Operational ocean and atmospheric circulation models (e.g., ROMS, MITgcm, NEMO, MOM6, MOHID) deliver research-grade fidelity but impose substantial installation, HPC compilation, and workflow barriers for rapid numerical experimentation, method intercomparison, and geophysical fluid dynamics (GFD) education. We present **SHEL (Shallow-Water & Hydrostatic Equations Laboratory)**, an open-source, zero-install numerical laboratory compiled from a single Rust core to WebAssembly (WASM) with an optional WebGPU compute backend, running interactively inside any modern web browser. SHEL unifies: (i) 2D Arakawa C-grid and shock-capturing Finite-Volume HLL shallow-water solvers; (ii) a 3D hydrostatic/non-hydrostatic baroclinic ocean core (`hydro3d`) supporting terrain-following ($\sigma$), stretched lopped geopotential ($z$-level, MITgcm `hFacMin = 0.25`), and MOHID-style hybrid (`sigma_top`) vertical coordinates, nonlinear UNESCO-1983 / TEOS-10 equations of state, GOTM $k\text{–}\varepsilon$ turbulence, Shchepetkin & McWilliams (2003) 4th-order cubic-spline pressure gradients, and exact `f64` Winters (1995) RPE/APE diapycnal mixing diagnostics; (iii) a spherical cubed-sphere ($C_N \times 6$) planetary GFD and 3D thermohaline OGCM/GCM engine with NOAA ETOPO1 relief and Natural Earth 110m coastlines; and (iv) online Ensemble Kalman Filter (EnKF) data assimilation with Gaspari–Cohn localization alongside a hand-coded exact discrete adjoint ($\mathcal{M}^T$) verified to $\sim 10^{-14}$. We verify SHEL quantitatively across 14 canonical benchmarks and demonstrate reproducible lock-step A/B numerical experiments ("Twin-Diff") with 1-click CSV/JSON publication export.

---

## 1. Introduction

- **Motivation:** The gap between classroom toy scripts (1D/2D Python notebooks) and production Fortran/MPI ocean models (ROMS, MITgcm, MOM6, MOHID).
- **Why Rust/WASM + WebGPU:** Near-native numerical throughput, strict memory safety, deterministic cross-platform reproducibility, zero-install URL-based experiment sharing, and optional GPU acceleration via WebGPU WGSL compute shaders.
- **Contributions of SHEL:**
  1. Unified 2D SWE, 3D baroclinic/non-hydrostatic ocean, and spherical cubed-sphere planetary GCM in one verified Rust/WASM engine.
  2. Built-in quantitative verification & lock-step A/B Twin-Diff engine (`L₂`, `L∞`, `ΔRPE`, `M_num`, `ms/step`).
  3. Live coastal coupling to real regional bathymetry tiles (Tagus Estuary, Strait of Gibraltar, Nazaré Submarine Canyon) and zero-key Open-Meteo marine/wind forcing.

---

## 2. Model Architecture & Governing Equations

### 2.1 Regional 2D Shallow-Water & 3D Baroclinic Core (`hydro3d`)
- Arakawa C-grid horizontal staggering with leapfrog-Asselin, RK2, semi-implicit ADI, and MUSCL-HLL finite-volume barotropic solvers.
- Column-first Compressed Sparse Row (CSR) active-water 3D packing (`src/wasm-engine/src/csr3d.rs`) eliminating land columns and below-seabed rock layers.
- Precision boundary trait (`BulkFloat`): bulk 3D arrays (`u, v, w, T, S, rho'`) monomorphized over `f32` (`mixed_f64_f32`) or `f64` (`strict_f64`), while vertical layer thicknesses $\Delta z_k$, implicit Thomas vertical sweeps, UNESCO-1983 EOS, and global RPE/APE integrals remain strictly `f64`.
- Beckers Vandermonde 1st/2nd/3rd/5th-order (Upwind, MC-TVD, Koren, MP5) 3D tracer/momentum advection with unsplit Shu–Osher SSP-RK3.

### 2.2 Spherical Cubed-Sphere Planetary Engine (`C_N × 6`)
- Equiangular gnomonic cubed-sphere with Christoffel-free covariant vector-invariant momentum equations and exact 12-edge pairwise flux matching for machine-precision global mass conservation ($\Delta M / M_0 \sim 10^{-15}$).
- 3D Boussinesq Thermohaline OGCM (`OceanBoussinesq`) with semi-implicit free-surface Helmholtz PCG ($\theta = 0.60$), prognostic $(\theta, S)$, UNESCO-1983 EOS, Brunt–Väisälä $N^2$, Jerlov solar penetration, $(E - P)$ virtual salt flux, and NOAA ETOPO1 relief.
- 3D $\sigma$-coordinate Atmospheric GCM (`AtmosphereSigma`) with Held–Suarez (1994) forcing, Clausius–Clapeyron moisture, and Budyko–Sellers sea-ice albedo hysteresis.

### 2.3 Data Assimilation (EnKF) & Exact Discrete Adjoint ($\mathcal{M}^T$)
- Stochastic EnKF (Evensen 1994; Burgers et al. 1998) with Gaspari–Cohn (1999) localization and multiplicative inflation.
- Exact reverse-mode discrete transpose $\mathcal{M}^T$ verified via the dot-product identity $\langle \mathcal{M}\delta \mathbf{x}, \mathbf{y}\rangle = \langle \delta \mathbf{x}, \mathcal{M}^T\mathbf{y}\rangle$ to $\sim 10^{-14}$ for backward coastal pollutant source inversion.

---

## 3. Canonical Verification Ladder

All results below are auto-generated headlessly via `cd src/web-lab && npm run benchmark:paper` (see `docs/paper/data/track2_verification_ladder.csv` and `docs/paper/tables/paper_tables.md`):

| Benchmark | Grid | Steps | Primary Verification Metric | Status |
|---|---|---:|---|---|
| Williamson #2 (Tilted $\alpha = 45^\circ$ Geostrophic) | $C_{24} \times 6$ | 100 | $L_2(\eta) = 1.680 \times 10^{-5}$ | PASS |
| Williamson #6 (Rossby–Haurwitz $m=4$) | $C_{24} \times 6$ | 100 | $\Delta M / M_0 = 4.636 \times 10^{-15}$ | PASS |
| Galewsky (2004) Barotropic Jet | $C_{28} \times 6$ | 100 | $\Delta M / M_0 = 4.014 \times 10^{-15}$ | PASS |
| Held & Suarez (1994) 3D Atm GCM | $C_{24} \times 6 \times 6$ | 60 | $\Delta M / M_0 = 6.691 \times 10^{-15}$ | PASS |
| Earth 3D Thermohaline OGCM (ETOPO1 + UNESCO-1983) | $C_{24} \times 6 \times 6$ | 60 | $\Delta M / M_0 < 10^{-12}$ | PASS |
| Ilıcak (2012) Lock-Exchange (U1 → U3) | $48 \times 12 \times 10$ | 100 | $\Delta\mathrm{RPE}$ reduced $11\times$ ($1.02\times 10^7 \to 9.30\times 10^5\text{ J}$) | PASS |
| Mixed Precision (`f64/f32`) vs. `strict_f64` Oracle | $48 \times 12 \times 10$ | 120 | $L_{2,\text{rel}}(S) = 5.060 \times 10^{-8}$ | PASS |

*(See Figure 1: `docs/paper/figures/fig1_ilicak_mixing_advection.svg` and Figure 3: `docs/paper/figures/fig3_precision_f32_vs_f64.svg`.)*

---

## 4. Reproducibility, Twin-Diff & Hardware WebGPU Benchmarking

- Every interactive Twin-Diff duel exports a self-contained **Paper CSV** time series + **JSON metadata bundle** (`shel-paper-export/v1`).
- *(To be populated from company GPU laptop)*: WebGPU WGSL vs. Rust WASM `f64` throughput scaling table (`128²`, `256²`, `512²`, `1024²`) exported directly via the embedded **CPU vs. WebGPU Duel** panel.

---

## 5. Conclusions & Code Availability

SHEL is open-source (GPL-3.0) at `https://github.com/guillaume7/shel`. All verification datasets and figures in this manuscript are reproduced in under 60 seconds via `cd src/web-lab && npm run benchmark:paper && node ../../docs/paper/scripts/generate_figures.mjs`.

---

## References
- Burgers, G., van Leeuwen, P. J., & Evensen, G. (1998). *Mon. Wea. Rev.*, 126(6), 1719–1724.
- Evensen, G. (1994). *J. Geophys. Res.*, 99(C5), 10143–10162.
- Galewsky, J., Scott, R. K., & Polvani, L. M. (2004). *Tellus A*, 56(5), 429–440.
- Haney, R. L. (1991). *J. Phys. Oceanogr.*, 21(4), 610–619.
- Held, I. M., & Suarez, M. J. (1994). *Bull. Amer. Meteor. Soc.*, 75(10), 1825–1830.
- Ilıcak, M., Adcroft, A. J., Griffies, S. M., & Hallberg, R. W. (2012). *Ocean Modelling*, 45–46, 37–58.
- Martins, F., Leitão, P., Silva, A., & Neves, R. (2001). *Oceanologica Acta*, 24, S51–S62.
- Shchepetkin, A. F., & McWilliams, J. C. (2003). *J. Geophys. Res.*, 108(C3), 3090.
- Williamson, D. L., et al. (1992). *J. Comput. Phys.*, 102(1), 211–224.
- Winters, K. B., Lombard, P. N., Riley, J. J., & D'Asaro, E. A. (1995). *J. Fluid Mech.*, 289, 115–128.
