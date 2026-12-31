# SHEL v6.8.0 — Official Scientific Documentation

**Shallow-Water & Hydrostatic Equations Laboratory** · **Author:** Guillaume Riflet · **Tag:** `v6.8.0` (`master`)

!!! tip "Interactive Laboratory & Version Switcher"
    - Launch the browser-native Rust/WASM + WebGPU laboratory at **[guillaume7.github.io/shel](https://guillaume7.github.io/shel/)**.
    - Looking for earlier editions? Select **`v6.3.0`** ([v6.3.0 Snapshot](../v6.3.0/)) or **`legacy (2010–2026)`** ([Original Legacy Edition](../legacy/)) in the version switcher above.

## Six Canonical Modeling Modes

Every experiment in SHEL `v6.8.0` belongs univocally to one of **six canonical physical modes** governed by a frozen `shel-experiment-contract/v1` specification:

| Mode | Identifier | Governing Core | Chapter |
| :--- | :--- | :--- | :--- |
| **Mode 1** | `1d_column` | 1D Vertical Water Column (GOTM $k$–$\varepsilon$ / MY2.5, Thomas TDMA, COARE/Jerlov) | [Chapter 3](ch03-1d-column/index.md) |
| **Mode 2** | `2d_barotropic` | 2D Barotropic SWE (Arakawa C-grid, Godunov FV HLL/Rusanov, Wetting & Drying, Peregrine) | [Chapter 4](ch04-2d-barotropic/index.md) |
| **Mode 3** | `2.5d_isopycnal` | 2.5D Multi-Isopycnal Layers (Reduced-Gravity Baroclinic, Beckers U5/MP5 + SSP-RK3) | [Chapter 5](ch05-2.5d-isopycnal/index.md) |
| **Mode 4** | `3d_baroclinic` | 3D Baroclinic Ocean ($\sigma$ / lopped-$z$ / hybrid $\sigma$-top, CSR, Track 3 `f32` cure, Track 4 Coriolis4, Non-Hydrostatic Line-PCG) | [Chapter 6](ch06-3d-baroclinic/index.md) |
| **Mode 5** | `2d_planetary` | 2D Planetary SWE (Equiangular Gnomonic Cubed-Sphere $6 \times N_c^2$, Hyperdiffusion, $M_2$ Tides) | [Chapter 7](ch07-2d-planetary/index.md) |
| **Mode 6** | `3d_planetary` | 3D Planetary Baroclinic GCM & Global OGCM ($6 \times N_c^2 \times N_z$, ETOPO1, Semi-Implicit Helmholtz) | [Chapter 8](ch08-3d-planetary/index.md) |

## Cross-Cutting Chapters

- **[Chapter 1 — Foundations of Geophysical Fluid Dynamics](ch01-foundations/index.md):** First-principles derivations from rotating Navier–Stokes to Boussinesq, Hydrostatic, Shallow-Water, Isopycnal, and Spherical Primitive Equations; energy, PV, and RPE/APE budgets.
- **[Chapter 2 — Numerical Recipes & Master Stencil Atlas](ch02-numerics/index.md):** Complete discrete operator reference with SVG stencil diagrams for every PDE term, time integrator, and boundary condition.
- **[Chapter 9 — Data Assimilation, Adjoints & Verification](ch09-assimilation/index.md):** Serial Stochastic EnKF, exact discrete adjoints ($\mathcal{M}^T$), CPU vs. WebGPU twin-engine parity, and Experiment Setup Sheets.
- **[Bibliography](references.md):** Complete peer-reviewed references.
