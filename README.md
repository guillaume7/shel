# SHEL — Shallow-Water & Hydrostatic Equations Laboratory (`v6.8.0`)

[![License: GPL v2+](https://img.shields.io/badge/License-GPLv2+-blue.svg)](COPYING)
[![Zenodo DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.25645140-0369a1.svg)](https://doi.org/10.5281/zenodo.25645140)
[![Live Lab](https://img.shields.io/badge/Live%20Lab-Zero%20Install-0ea5e9.svg)](https://guillaume7.github.io/shel/)
[![Scientific Docs](https://img.shields.io/badge/Scientific%20Docs-v6.8.0%20%7C%20v6.3.0%20%7C%20Legacy-0284c7.svg)](https://guillaume7.github.io/shel/docs/v6.8.0/)

> **A zero-install, browser-native Geophysical Fluid Dynamics & Ocean Modeling Laboratory compiled from Rust to WebAssembly + WebGPU (WGSL):** unifying **1D water columns**, **2D barotropic shallow water**, **2.5D multi-isopycnal layers**, **3D hydrostatic & non-hydrostatic baroclinic oceans**, **2D & 3D planetary cubed-sphere climates**, **EnKF / exact discrete adjoints**, and **model-agnostic Experiment Setup Sheets** for cross-model reproducibility (ROMS, MOHID, NEMO, MITgcm, GOTM).
>
> *Looking for the historical 2010 MATLAB reference implementation and legacy Python port notes? See **[README-matlab.md](README-matlab.md)**.*

<div align="center">
  <img src="docs/images/mode-3d-planetary-ogcm.png" alt="SHEL 3D Global Baroclinic Ocean OGCM with NOAA ETOPO1 bathymetry and coastlines" width="820"/>
  <p><em>SHEL v6.3.0 Live Laboratory — 3D Global Baroclinic Ocean OGCM on an equiangular gnomonic cubed-sphere (<code>6 × 24 × 24 × 6</code>) with real NOAA ETOPO1 bathymetry, Natural Earth coastlines, semi-implicit barotropic Helmholtz PCG, and wind-driven gyres &amp; Antarctic Circumpolar Current at Day 14.5.</em></p>
</div>

---

## Launch SHEL Instantly (Zero Install)

- **GitHub Pages (Production Mirror, VPN-friendly):** https://guillaume7.github.io/shel/
- **Official Scientific Documentation (Versioned HTML + LaTeX + Stencil Atlas):** [v6.8.0 (Latest)](https://guillaume7.github.io/shel/docs/v6.8.0/) · [v6.3.0](https://guillaume7.github.io/shel/docs/v6.3.0/) · [Legacy (2010–2026)](https://guillaume7.github.io/shel/docs/legacy/) · [Cloudflare Mirror](https://shel-wasm-lab.guillaume-riflet.workers.dev/docs/v6.8.0/)
- **Cloudflare Workers (Production):** https://shel-wasm-lab.guillaume-riflet.workers.dev
- **Cloudflare Workers (Preview / `develop`):** https://shel-wasm-lab-preview.guillaume-riflet.workers.dev
- **Guides & Specs:** [User Guide](docs/USER_GUIDE.md) · [EnKF & Discrete Adjoint Guide](docs/ENKF_ADJOINT_GUIDE.md) · [Planetary v5 Spec](docs/wasm-lab/PLANETARY_V5_SPEC.md) · [Legacy Markdown Report](docs/markdown/README.md) · [Legacy MATLAB & Python README](README-matlab.md)

---

## Six Canonical Modeling Modes — Live Simulation Gallery

Every SHEL experiment belongs univocally to one of **six canonical physical modes**, all executed natively in the browser via deterministic Rust/WASM (`f64` / mixed `f64–f32`) with optional WebGPU (`WGSL f32`) acceleration:

### 1. `1d_column` — 1D Vertical Water Column (GOTM $k$–$\varepsilon$ / MY2.5) · [Docs Ch. 3](https://guillaume7.github.io/shel/docs/v6.8.0/ch03-1d-column/)
Unconditionally stable implicit Thomas vertical diffusion, UNESCO-1983 / TEOS-10 EOS, Jerlov shortwave penetration, COARE air–sea heat fluxes, and GOTM $k$–$\varepsilon$ turbulence closure.

<div align="center">
  <img src="docs/images/mode-1d-ows-papa.png" alt="SHEL 1D OWS Papa vertical mixing and mixed-layer deepening" width="760"/>
  <p><em><strong>1D Column — OWS Papa (50°N, 145°W):</strong> 50 σ-layers deepening the seasonal mixed layer under 14 m/s autumn storm winds and surface cooling (Day 6.8).</em></p>
</div>

### 2. `2d_barotropic` — 2D Barotropic Shallow Water (Arakawa C-Grid & Godunov FV) · [Docs Ch. 4](https://guillaume7.github.io/shel/docs/v6.8.0/ch04-2d-barotropic/)
Leapfrog–Asselin, RK2/Heun, Semi-Implicit ADI, and hydrostatic well-balanced Finite-Volume (`HLL` / `Rusanov` + MUSCL) solvers with 4-sided Flather/Radiative/Sponge OBCs, wetting & drying, Peregrine Boussinesq dispersion, MP5/TVD tracers, and RK4 drifters.

<div align="center">
  <img src="docs/images/mode-2d-von-karman.png" alt="SHEL 2D Barotropic Von Karman vortex street with MP5 dye wake" width="760"/>
  <p><em><strong>2D Barotropic — Sustained Von Kármán Vortex Street:</strong> alternating wake shedding past a coastal island with no-slip wall shear and 5th-order MP5 passive dye advection.</em></p>
</div>

### 3. `2.5d_isopycnal` — 2.5D Multi-Isopycnal Layers (Reduced-Gravity Baroclinic) · [Docs Ch. 5](https://guillaume7.github.io/shel/docs/v6.8.0/ch05-2.5d-isopycnal/)
Stacked isopycnal shallow-water layers $(\rho_k, h_k, \mathbf{u}_k)$ resolving first-mode internal Rossby adjustment, coastally trapped internal Kelvin waves, and Phillips baroclinic shear instability via Beckers 5th-order `U5/MP5` + `SSP-RK3`.

<div align="center">
  <img src="docs/images/mode-2.5d-baroclinic-shear.png" alt="SHEL 2.5D Baroclinic Shear Jet mesoscale eddies" width="760"/>
  <p><em><strong>2.5D Multi-Isopycnal — Baroclinic Shear Jet:</strong> vertically sheared zonal jet releasing Available Potential Energy (APE) into crisp mesoscale meanders and eddies (11.4 hr).</em></p>
</div>

### 4. `3d_baroclinic` — 3D Baroclinic Ocean (Hydrostatic CSR & Non-Hydrostatic Line-PCG) · [Docs Ch. 6](https://guillaume7.github.io/shel/docs/v6.8.0/ch06-3d-baroclinic/)
Full 3D Boussinesq ocean core with $\sigma$, lopped Cartesian $z$, and MOHID hybrid $\sigma$-top coordinates, CSR active-water packing, Shchepetkin & McWilliams (2003) 4th-order cubic-spline Density-Jacobian PG, **Track 3** `f32` precision cure (vertical background splitting + Knuth TwoSum PCG32 stochastic rounding), **Track 4** 4th-order skew-symmetric Kronecker Coriolis + Beckers Vandermonde advection, rigid-lid vs. free-surface toggle, Winters (1995) RPE/APE energetics, and full 2DV/3D non-hydrostatic Poisson projection.

<div align="center">
  <img src="docs/images/mode-3d-lock-exchange-kh.png" alt="SHEL 3D/2DV Non-Hydrostatic Lock-Exchange Kelvin-Helmholtz billows" width="760"/>
  <p><em><strong>3D / 2DV Non-Hydrostatic Baroclinic — Lock-Exchange Kelvin–Helmholtz Billows (288 × 88):</strong> fractional-step Line-PCG non-hydrostatic Poisson solver capturing overturning shear billows and velocity vectors along the density interface.</em></p>
</div>

### 5. `2d_planetary` — 2D Planetary Shallow Water (Gnomonic Cubed-Sphere) · [Docs Ch. 7](https://guillaume7.github.io/shel/docs/v6.8.0/ch07-2d-planetary/)
Zero-polar-singularity equiangular gnomonic cubed-sphere (`6 × N_c × N_c`) with 6-face vector halo exchange, 4th-order hyperdiffusion, Williamson #2/#5/#6 benchmarks, Galewsky mid-latitude jet instability, Jupiter banded jets, and astronomical $M_2$ lunar tides.

<div align="center">
  <img src="docs/images/mode-2d-planetary-rh4.png" alt="SHEL 2D Planetary Williamson #6 Rossby-Haurwitz wavenumber-4 wave" width="760"/>
  <p><em><strong>2D Planetary — Williamson #6 Rossby–Haurwitz Wave (m = 4):</strong> spherical planetary vorticity wave propagating eastward across the 6-panel cubed-sphere mesh (Day 4.6).</em></p>
</div>

### 6. `3d_planetary` — 3D Planetary Baroclinic GCM / OGCM (`6 × N_c × N_c × N_z`) · [Docs Ch. 8](https://guillaume7.github.io/shel/docs/v6.8.0/ch08-3d-planetary/)
Full 3D spherical primitive equations supporting both **$\sigma$-coordinate atmospheric GCMs** (Held–Suarez 1994, Showman–Polvani tidally locked exoplanet, Clausius–Clapeyron moist ITCZ, Budyko–Sellers Snowball Earth ice–albedo hysteresis) and **3D Boussinesq global ocean OGCMs** (NOAA ETOPO1 seabed, semi-implicit barotropic Helmholtz solver, global wind stress curl & MOC — shown in the hero banner above).

---

## Model-Agnostic Experiment Setup Sheets (`v6.2.0`)

Every experiment in SHEL projects deterministically into a frozen **`shel-experiment-contract/v1`** setup contract with a unique canonical fingerprint (`shel-exp-<hash>`), **ROMS / MOHID / NEMO** equivalence crosswalk, and derived physical scales ($c_0, c_1, R_d, \mathrm{CFL}_0$):

- **Baseline Sheet**: Full univocal specification of every parameter for the mode.
- **Simplified Sheet**: Compact delta table listing only the **non-default parameters** relative to the mode's published baseline defaults.
- **Export Formats**: **Markdown (`.md`)**, print-ready **HTML (`.html`)**, publication-grade **LaTeX (`booktabs`/`longtable`, `.tex`)**, and **PDF** (browser Print-to-PDF or local `pdflatex` batch CLI for Zenodo DOI artefacts).

<div align="center">
  <img src="docs/images/experiment-setup-sheet.png" alt="SHEL Experiment Setup Sheet exporter modal" width="760"/>
  <p><em>Interactive Experiment Setup Sheet modal available from Experiment Atlas, Model Builder, and Live Laboratory — switch between Simplified, Baseline, and Mode Defaults across HTML, Markdown, LaTeX, and PDF.</em></p>
</div>

---

## Additional Interactive Studios & Scientific Tools

- **WebGPU Compute Accelerator & Twin-Engine A/B Diff**: Run lock-step CPU (`f64`/`f32`) vs. WebGPU (`WGSL f32`) duels (including Track 3 3D baroclinic WGSL with delta-form BG-split + TwoSum stochastic rounding) and export paper-ready CSV/JSON telemetry.
- **Inverse GFD Studio (`Tools → DA / Adjoint`)**: Live **Serial Stochastic EnKF** (Gaspari–Cohn localization, multiplicative inflation, mooring vs. satellite swath OSSEs) and **Exact Discrete Adjoints ($\mathcal{M}^T$)** verified to machine precision ($\sim 10^{-14}$).
- **Arakawa C-Grid Stencil Lab & Embedded KaTeX Lexicon**: Inspect all 484 discrete C-grid stencils (walls, OBCs, wet/dry interfaces) and 54+ interactive KaTeX GFD entries.
- **MOHID Water Bidirectional Bridge**: Import & export runnable MOHID Water `.zip` projects directly from the browser.
- **Client-Side BYOK AI Tutor & Second Brain**: Optional Gemini / OpenAI / Anthropic / GitHub Models / Ollama copilot operating live `window.__SHEL_LAB__` handles with an IndexedDB scientific notebook.

---

## Quickstart: Running SHEL Locally & Exporting Zenodo Setup Sheets

Requirements: **Node.js 20+**, **Rust stable** (`rustup target add wasm32-unknown-unknown`), and **`wasm-pack`** (plus `pdflatex` for CLI PDF compilation).

```bash
# 1. Build & test the Rust WebAssembly engine
cd src/wasm-engine
cargo test --release
wasm-pack build --target web --release --out-dir ../web-lab/src/wasm-pkg

# 2. Launch the interactive SHEL Web Lab locally
cd ../web-lab
npm install
npm run dev
# -> Open http://localhost:5173/

# 3. Run typecheck, unit tests & compiled-WASM physics audit
npm run typecheck && npm run test

# 4. Batch-export model-agnostic Experiment Setup Sheets (Markdown, HTML, LaTeX & PDF)
npm run export:sheets -- \
  --baselines \
  --experiment all \
  --variant both \
  --format markdown,html,latex,pdf \
  --out ../../output/experiment-sheets
```

---

## Peer-Reviewed Research Tracks & Archival Snapshots

To guarantee exact bit-for-bit reproducibility for manuscripts under review while SHEL continues to evolve on `develop` and `master`, each research track is immutably pinned on its own protected branch and Git tag:

| Track | Focus | Protected Branch & Tag | Archival Reference |
|-------|-------|------------------------|--------------------|
| **Track 1 (Ocean Modelling)** | 3D baroclinic vertical-coordinate HPGE intercomparison ($\sigma$, lopped $z$, MOHID hybrid $\sigma$-top) & 14-regime mixed-precision $Q_{\mathrm{RPE}}$ threshold | `v5.4.1` (`8871710`, shared with `protected/track2-gmd`) | Zenodo DOI [`10.5281/zenodo.25645140`](https://doi.org/10.5281/zenodo.25645140) · `npm run benchmark:paper` & `npm run benchmark:rpe-precision` |
| **Track 2 (GMD)** | SHEL v5.4 browser-native Rust/WASM + WebGPU GFD architecture & multi-coordinate ocean core | `protected/track2-gmd` · `v5.4.1-track2-gmd` (`8871710`) | Zenodo DOI [`10.5281/zenodo.25645140`](https://doi.org/10.5281/zenodo.25645140) |
| **Track 3 (CPC)** | Pure-`f32` precision cure (1D vertical BG-split + Knuth TwoSum PCG32 SR) & 3D WebGPU WGSL core | `protected/track3-comphy` · `v6.0.0-track3-comphy` (`ff02c35`) | Reproducible via `npm run benchmark:track3-cure` |
| **Track 4 (JCP)** | 4th-order skew-symmetric Kronecker Coriolis + Beckers Vandermonde advection & anisotropy benchmarks | `protected/track4-jcp` · `v6.1.0-track4-jcp` (`1c87e3c`) | Reproducible via `cargo test --test track4_coriolis4_tests` |

---

## Repository Layout

| Directory | Contents |
|-----------|----------|
| [`src/wasm-engine/`](src/wasm-engine/) | Rust `f64`/mixed-precision 1D/2D/2.5D/3D/Planetary/EnKF/Adjoint core compiled to WebAssembly |
| [`src/web-lab/`](src/web-lab/) | React 19 + TypeScript + Vite 6 + Tailwind v4 interactive browser lab (WebGL2, WebGPU, Three.js, uPlot, KaTeX) |
| [`src/web-lab/src/features/experiment-sheets/`](src/web-lab/src/features/experiment-sheets/) | Model-agnostic `shel-experiment-contract/v1` engine, mode defaults, and MD/HTML/LaTeX/PDF renderers |
| [`src/python/`](src/python/) | Calibrated Python reference port & FastAPI dashboard (see [README-matlab.md](README-matlab.md)) |
| [`src/matlab/`](src/matlab/) | Original 2010 MATLAB SHEL reference implementation (see [README-matlab.md](README-matlab.md)) |
| [`docs/`](docs/) | User Guide, EnKF/Adjoint Guide, Scientific Report, and captured mode gallery (`docs/images/`) |
| [`tools/shel-lab-cli/`](tools/shel-lab-cli/) | Headless Node.js CLI running compiled Rust/WASM for batch sweeps and `#scenario=` generation |

---

## Citation & License

SHEL is released under the **GNU General Public License v2.0 or later** ([COPYING](COPYING)). If you use SHEL in research or teaching, please cite [CITATION.cff](CITATION.cff):

```bibtex
@software{riflet_2026_shel,
  author       = {Riflet, Guillaume},
  title        = {{SHEL: Shallow-Water and Hydrostatic Equations Laboratory (Rust/WASM + WebGPU)}},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {5.4.1},
  doi          = {10.5281/zenodo.25645140},
  url          = {https://doi.org/10.5281/zenodo.25645140}
}
```
