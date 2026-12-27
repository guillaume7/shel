# SHEL — Geophysical Fluid Dynamics & Inverse Data Assimilation Laboratory (`v5.1`)

> **From regional C-grid shallow water to full 3D planetary cubed-sphere climates and inverse data assimilation:** an interactive **Rust/WebAssembly + WebGL2/Three.js browser laboratory**, a **machine-precision calibrated Python solver**, and the **original 2010 MATLAB reference implementation**.

<div align="center">
  <img src="docs/markdown/figs/bump-4.svg" alt="Water level simulation from original MATLAB SHEL" width="600"/>
  <p><em>Classic SHEL benchmark: gravity-wave radiation and geostrophic adjustment of a Gaussian surface elevation on an Arakawa C-grid (original MATLAB reference footage).</em></p>
</div>

---

## Live Interactive Numerical Laboratory (Zero Install)

Run SHEL directly in any modern browser — compiled from **Rust to WebAssembly (`~210 KB` gzipped)** inside a dedicated Web Worker, running **450+ steps/s** on a `128 × 128` grid with real-time **WebGL2 2D colormaps**, **Three.js 3D displaced surface/seabed**, **uPlot 60 FPS diagnostics**, an interactive **Arakawa C-Grid Stencil Inspector**, **Twin-Engine A/B Diff**, **von Neumann Dispersion Lab**, **Finite-Volume HLL/Rusanov Shock Capturing**, **Live RHS Force-Balance**, **Real Bathymetry Import**, **Live Perturbations & RK4 Drifters**, **Two-Layer Baroclinic Mode**, and an embedded **KaTeX Mathematical Lexicon**:

- **Production (Cloudflare Workers):** https://shel-wasm-lab.guillaume-riflet.workers.dev
- **GitHub Pages Mirror (corporate-VPN friendly):** https://guillaume7.github.io/shel/
- **Preview (`develop` branch):** https://shel-wasm-lab-preview.guillaume-riflet.workers.dev
- **Start Learning:** Read the **[SHEL User Guide](docs/USER_GUIDE.md)**, the **[EnKF & Discrete Adjoint Beginner's Guide](docs/ENKF_ADJOINT_GUIDE.md)**, the **[Planetary Cubed-Sphere v5.0 Spec](docs/wasm-lab/PLANETARY_V5_SPEC.md)**, or the **[Scientific Documentation](docs/markdown/README.md)**.

---

## What Makes SHEL Special?

**SHEL** (*SHallow-water equations modEL*) is an open-source educational and research laboratory for exploring **2D barotropic shallow-water dynamics** — gravity waves, Rossby geostrophic adjustment, Coriolis vorticity, open-boundary radiation (Sommerfeld/GWE & Flather), wetting-and-drying coastal run-up, passive tracer advection, and numerical dispersion/diffusion.

Unlike black-box ocean models, SHEL exposes every term and stencil transparently:

1. **Experiment Atlas & Model Builder Kit (`56` Presets)** — Browse 56 calibrated physical regimes spanning 2D barotropic shallow water, 3D hydrostatic/non-hydrostatic baroclinic oceans, planetary cubed-sphere atmospheres/oceans, and inverse GFD — paired with an interactive **Bathymetry & Mask Sculptor**, live **CFL Stability Guard**, **Vaschy–Buckingham $\Pi$-Theorem GFD Scales**, and a **4-Edge Open-Boundary Compass** (Closed / Free-Slip / GWE / Flather / Active Tidal / Cosine Sponge).
2. **Live Lab (Dual-Colormap 2D WebGL2 + 3D Three.js + 60 FPS Telemetry)** — Inspect **two independent colormaps simultaneously** (e.g., 2D Relative Vorticity $\zeta$ with velocity quivers/streamlines alongside 3D displaced Water Surface $\eta$ over exposed seabed bathymetry), slice 1D cross-sections, drop interactive **Mooring Probes**, and monitor real-time `TE / KE / PE`, Volume, Enstrophy, Potential Vorticity, and Okubo–Weiss ($Q$) time series.
3. **Planetary Cubed-Sphere GFD Observatory (`v5.0`, Phases 1–3)** — Zero-polar-singularity **Equiangular Gnomonic Cubed-Sphere (`C24`/`C36 × 6`)** in Rust/WASM with 12 planetary presets: **Williamson Test 2 & 6 (Rossby–Haurwitz $m=4$)**, **Galewsky Jet**, **Jupiter Banded Jets (Rhines scale $L_\beta$)**, **Earth Global Tsunami**, **3D $\sigma$-coordinate Held–Suarez (1994) Atmospheric GCM** with Hadley/Ferrel overturning $\Psi(\phi,\sigma)$, **Tidally Locked Exoplanet**, **3D Boussinesq Earth Global Ocean (OGCM)**, **Clausius–Clapeyron Moist ITCZ**, and **Budyko–Sellers Snowball Earth Ice–Albedo Hysteresis** with a live Solar Constant $S/S_0$ slider and clickable 3D altitude/depth meridional slices!
4. **Inverse GFD: EnKF Data Assimilation & Exact Discrete Adjoint Studio (`v5.1`)** — Open **`Tools → DA / Adjoint`** to run a live **Observing System Simulation Experiment (OSSE)** with a **Serial Stochastic Ensemble Kalman Filter (EnKF)** featuring **Gaspari–Cohn (1999) compact-support localization**, **multiplicative covariance inflation**, **Mooring Buoys** vs. **Satellite Altimetry Swath**, and **cross-variate reconstruction** of unobserved currents $(u, v)$ from $\eta$-only observations — plus **Exact Discrete Adjoints ($\mathcal{M}^T$)** verified live to machine precision ($\epsilon_{\mathrm{adj}} \sim 10^{-14}$) for **Coastal Surge Sensitivity** and **Backward Pollutant Source Inversion**. New to EnKF? Start with **[docs/ENKF_ADJOINT_GUIDE.md](docs/ENKF_ADJOINT_GUIDE.md)**!
5. **2D Arakawa C-Grid Stencil Lab** — Visually inspect all **484 discrete finite-difference stencil combinations** across `Continuity`, `Zonal Momentum (U)`, `Meridional Momentum (V)`, and `Tracer` equations for interior cells, all 15 closed-wall bitmasks (no-slip & free-slip), all 15 open-boundary topologies across 5 OBC schemes, and wet/dry coastal interfaces — with exact live KaTeX equations and color-coded active/masked grid nodes.
6. **Embedded Scientific Lexicon (`54+` KaTeX Entries)** — Click any `?` badge anywhere in the UI to open a contextual **KaTeX reference drawer** covering every physical parameter, Vaschy–Buckingham dimensionless number ($\text{Fr}$, $\text{Ro}$, $\text{Bu}$, $\text{Re}$, $\text{Ek}$, $\text{Ri}$, $R_d$), numerical scheme, cubed-sphere metric, Held–Suarez GCM, Snowball Earth hysteresis, EnKF localization, and exact discrete adjoints.
7. **Built-In Client-Side BYOK AI Tutor & Persistent Second Brain (`34` Curated Notes)** — Click **AI Tutor** (or press `Ctrl/Cmd+K`) to open a 100% client-side scientific copilot with **dynamic model discovery** for **Google Gemini**, **OpenAI / Codex**, **Anthropic Claude**, **GitHub Models / Copilot**, or any custom OpenAI-compatible endpoint (Ollama, LM Studio, `shel-lab relay`). It operates SHEL's live `window.__SHEL_LAB__` AI handles, coaches EnKF beginners step-by-step, and maintains a browser-persisted **IndexedDB Second Brain** pre-loaded with 34 tutorials, GFD science notes, planetary/EnKF guides, numerical recipes, and Obsidian Markdown export.
8. **Portable AI Skill & `shel-lab` CLI (`skills/shel-lab/`, `tools/shel-lab-cli/`)** — Scriptable zero-dependency Node.js CLI running the compiled Rust WASM engine headlessly (`1,000+ steps/s`) for batch runs, parameter sweeps, `#scenario=` URL generation, live CDP browser control, and optional localhost BYOK CORS relay.
9. **Numerical Algorithms & 3D/Baroclinic Physics Sandboxes (Waves 3 & 4)** — **Twin-Engine Split-Screen A/B Diff**, **von Neumann Stability & Arakawa A/B/C/D Dispersion Lab**, **Shock-Capturing Finite-Volume Godunov (`HLL`/`Rusanov`)**, **Live Momentum RHS Force-Balance**, **3D Hydrostatic & Non-Hydrostatic Line-PCG Baroclinic Solver** with **Beckers–Vandermonde `U5`/`MP5`**, **$\beta$-Plane Stommel/Munk Gyres**, **Real-World Bathymetry Importer**, **Live Mid-Run Perturbations & RK4 Drifters**, and **Reproducible `#scenario=` URL Sharing**.

<div align="center">
  <img src="docs/markdown/figs/arakawaCgrid.svg" alt="Arakawa C-grid staggered mesh" width="420"/>
  <p><em>Arakawa C-grid staggered mesh: elevation/depth $(\eta, H)$ at T-cell centres, zonal velocity $u$ on West/East faces, meridional velocity $v$ on South/North faces.</em></p>
</div>

---

## Verified Three-Engine Calibration (`MATLAB / Octave ↔ Python ↔ Rust WASM`)

Every core solver in SHEL is cross-verified against GNU Octave / MATLAB reference trajectories to near IEEE-754 double-precision machine epsilon (`<= 8.7e-15`):

| Benchmark | Physical Phenomenon | Octave ↔ Python Parity | Octave ↔ Rust WASM Parity |
|-----------|---------------------|------------------------|---------------------------|
| **IC-B** | Gaussian bump with Coriolis & open boundaries | `OK` (`~1e-15`) | `OK` (`<= 8.7e-15`) |
| **IC-G** | Closed-basin symmetric wave reflection | `OK` (`~1e-15`) | `OK` (`<= 5.0e-15`) |
| **D-OB** | 4-edge GWE + Flather radiation | `OK` (`~1e-15`) | `OK` (`<= 8.7e-15`) |
| **C-SU** | Wind-driven coastal set-up & bottom drag | `OK` (`~1e-14`) | `OK` (`<= 8.7e-15`) |
| **T-FT** | Flat-top Gaussian tracer advection | `OK` (`~1e-15`) | `OK` (`<= 5.0e-15`) |
| **DIAG / PV / ORCH** | Energy (`TE/KE/PE`), Enstrophy, Okubo–Weiss, PV | `OK` (`~1e-15`) | `OK` (`8/8` Rust tests pass) |
| **Wetting & Drying** | Positive-depth flux-limited coastal run-up | — | Mass drift `2.55e-15` |

---

## Repository Layout

| Directory | Contents |
|-----------|----------|
| [`src/wasm-engine/`](src/wasm-engine/) | Pure-Rust `f64` SWE + Tracer + Wetting/Drying + OBC + Diagnostics core compiled to WebAssembly (`wasm-pack`) |
| [`src/web-lab/`](src/web-lab/) | React 19 + TypeScript + Vite 6 + Tailwind v4 interactive browser lab (WebGL2, Three.js, uPlot, KaTeX, ES-module Web Worker) |
| [`src/python/`](src/python/) | Modular calibrated Python port (`shel.model.solvers`, `boundary_conditions`, `diagnostics`, NetCDF/Parquet/JSON outputs, FastAPI web backend) |
| [`src/matlab/`](src/matlab/) | Original 2010 MATLAB SHEL implementation (`run.m`, GUI, finite-volume C-grid model) |
| [`docs/USER_GUIDE.md`](docs/USER_GUIDE.md) | Hands-on handbook for the interactive WASM Lab, presets, OBCs, and diagnostics |
| [`docs/markdown/`](docs/markdown/) | Full scientific report (corrected 2026 edition: Part 1 Fundamentals, Part 2 Validation, Part 3 Advanced Analysis, References) |
| [`docs/wasm-lab/`](docs/wasm-lab/) | Architecture, frozen ABI contracts, Cloudflare/PostHog setup, and Wave 3/4 multi-session development roadmap |
| [`tests/`](tests/) | Python calibration & regression suite (`153` tests) and golden Octave/WASM reference fixtures |

---

## Quickstart: Running Locally

### 1. Interactive WASM Numerical Lab (Rust + React)

Requirements: Node.js 20+, Rust stable (`rustup target add wasm32-unknown-unknown`), and `wasm-pack`.

```bash
# Build the Rust WebAssembly engine into src/web-lab/src/wasm-pkg/
cd src/wasm-engine
cargo test --release
wasm-pack build --target web --release --out-dir ../web-lab/src/wasm-pkg

# Start the interactive web laboratory
cd ../web-lab
npm install
npm run dev
```

Open `http://localhost:5173` in your browser. Run `npm run typecheck && npm run test` to execute the full TypeScript and compiled-WASM Vitest suite.

### 2. Python Solver & Calibration Suite

Requirements: Python 3.10+.

```bash
pip install -e .
PYTHONPATH=src/python pytest -q

# Run a Flather + sponge example
PYTHONPATH=src/python python3 examples/python/leapfrog_flather_dirichlet_sponge_example.py
```

The Python port also includes a FastAPI + React legacy dashboard (`src/python/shel/web/` + `src/web/`):

<div align="center">
  <img src="docs/markdown/figs/web_dashboard.png" alt="SHEL Python Web Dashboard" width="760"/>
  <p><em>SHEL Python Web Dashboard: real-time 200×200 field visualizations and numerical diagnostics.</em></p>
</div>

### 3. Original MATLAB SHEL (2010)

```matlab
cd src/matlab
run
```

---

## Reference Footage from Original MATLAB SHEL (2010)

SHEL was originally developed during doctoral research at Instituto Superior Técnico (Lisbon) to study geostrophic adjustment, numerical vs. physical viscosity half-lives, and Okubo–Weiss diagnostics of open-boundary reflections:

<div align="center">
  <img src="docs/markdown/figs/radiate-coriolis-energy.svg" alt="Energy evolution during rotating geostrophic adjustment" width="580"/>
  <p><em>Rotating Gaussian bump with GWE + Flather open boundaries: ~2/3 of initial total energy radiates outward in the gravity wave while ~1/3 remains locked in geostrophic balance (split 50/50 between KE and PE).</em></p>
</div>

<div align="center">
  <img src="docs/markdown/figs/radiate-coriolis-velocity-modulus-sam2p.svg" alt="Velocity modulus field with Coriolis effect" width="580"/>
  <p><em>Velocity modulus field during geostrophic adjustment of a Gaussian surface elevation on a rotating f-plane.</em></p>
</div>

---

## Documentation & Scientific Report

- **[EnKF & Discrete Adjoint Beginner's Guide (`v5.1`)](docs/ENKF_ADJOINT_GUIDE.md)** — Zero-barrier, mathematically rigorous tutorial for learning Ensemble Kalman Filtering (OSSEs, Kalman Gain, Gaspari–Cohn localization, multiplicative inflation, cross-variate velocity updates) and Exact Discrete Adjoints (coastal surge sensitivity & backward pollutant source inversion) hands-on in SHEL.
- **[Planetary Cubed-Sphere GFD Specification (`v5.0`)](docs/wasm-lab/PLANETARY_V5_SPEC.md)** — Architecture and physics spec for SHEL's equiangular gnomonic cubed-sphere ($C_N \times 6$), 3D $\sigma$-coordinate Held–Suarez GCM, Earth Global Ocean OGCM, Moist ITCZ, and Snowball Earth hysteresis.
- **[User Guide](docs/USER_GUIDE.md)** — Practical tutorial for exploring presets, sculpting bathymetry, choosing OBCs, inspecting C-grid stencils, and reading telemetry plots.
- **[Scientific Documentation (2026 Corrected Edition)](docs/markdown/README.md)**
  - [Abstract and Keywords](docs/markdown/swe-abstract.md)
  - [Part 1: Governing Equations, Arakawa C-Grid, Boundary Conditions & CTCS Scheme](docs/markdown/swe-part1.md)
  - [Part 2: Gaussian Bump Geometry, Energy & Conservation Validation](docs/markdown/swe-part2.md)
  - [Part 3: Energy Decay Half-Life, Radiation BCs, Geostrophic Equilibrium & Okubo–Weiss Analysis](docs/markdown/swe-part3.md)
  - [Conclusions & Bibliography](docs/markdown/swe-references.md)
- **[Transversal AI-Native Agency Roadmap (Wave 2.5 — First)](docs/wasm-lab/WAVE2.5_AI_ROADMAP.md)** — Planned in-browser AI handles (`window.__SHEL_LAB__`) & data exporters (`X1`), portable AI Skill + `shel-lab` CLI (`X2`), client-side IndexedDB Second Brain with built-in space tutorials (`X3`), and zero-backend multi-provider BYOK AI Tutor chat supporting Gemini, OpenAI/Codex, Anthropic, and GitHub Models/Copilot (`X4`).
- **[Next-Generation Physics & Algorithms Roadmap (Waves 3 & 4)](docs/wasm-lab/WAVE3_ROADMAP.md)** — Planned multi-stream expansion into Twin-Engine A/B Algorithm Diff (`A1`), von Neumann Dispersion Analyzer (`A2`), Finite-Volume HLL/Rusanov Solver (`A3`), Live RHS Force-Balance Inspector (`A4`), $\beta$-Plane Gyres & Kelvin Waves (`B1`), Real Bathymetry Importer (`B2`), Live Perturbation & Drifter Lab (`B3`), and 2-Layer Baroclinic Mode (`B4`).

---

## How to Cite

If you use SHEL in academic courses, theses, or research, please cite:

```bibtex
@techreport{riflet2010shel,
  author      = {Riflet, Guillaume},
  title       = {{SHEL}, a Shallow-Water Numerical Model: Scientific Documentation},
  institution = {Instituto Superior T{\'e}cnico, Universidade T{\'e}cnica de Lisboa},
  year        = {2010},
  url         = {https://github.com/guillaume7/shel}
}
```

## Contact & License

- **Author:** Guillaume Riflet (`guillaume.riflet [at] gmail.com`)
- **License:** See [`COPYING`](COPYING)
- Issues, classroom case studies, and pull requests are warmly welcome!
