# SHEL v5.0 — Planetary Spherical GFD Architecture & Contract Spec (`CONTRACTS_V4`)

> **Scientific Leap Path (Phase 1 of Planetary GFD):** Moves SHEL beyond Cartesian regional domains onto a seamless **Equiangular Gnomonic Cubed-Sphere (`6 × N × N`)** running pure Rust/WebAssembly (`f64`), paired with an interactive **Three.js 3D Planetary Globe**, synced 2D global projections, and literature-verified spherical benchmarks.

---

## 1. Guiding Invariants

1. **100% Additive & Backwards-Compatible (`shel-scenario/v1`):**
   - `ScenarioConfig.planetary?: PlanetaryConfigV4` (`#[serde(default)]` in Rust).
   - Zero heap allocation when `planetary` is `None` or `enabled == false`.
   - All existing 1D, 2D, 2.5D, 2DV, and 3D regional presets, ABI methods, and tests remain untouched.
2. **Forward-Compatible with Phase 2 (3D Baroclinic Planetary GCM):**
   - `CubedSphereGrid` (`src/wasm-engine/src/planetary/grid.rs`) cleanly separates spherical metric tensors, panel topology, and 6-face vector halo exchange from the 2D shallow-water physics kernel so Phase 2 (`6 × N × N × Nz` Held–Suarez & Global OGCM) reuses the exact same geometry core.
3. **Pure `f64` Conservation & Verification:**
   - Global mass, total energy (KE + PE), potential enstrophy, and axial angular momentum ($\mathcal{L}_z$) are integrated strictly in `f64`.
   - Exact telescopic mass flux matching across all 12 cube panel edges guarantees machine-precision global mass conservation ($\Delta M / M_0 < 10^{-13}$).

---

## 2. Mathematical Formulation — Equiangular Gnomonic Cubed-Sphere

### 2.1 Panel Parametrization
Each of the 6 faces $p \in \{0,\dots,5\}$ spans $(\xi, \eta) \in [-\pi/4, +\pi/4]^2$ with $X = \tan\xi$, $Y = \tan\eta$, $\delta = \sqrt{1 + X^2 + Y^2}$, and outward right-handed unit sphere mapping $\mathbf{r}(\xi,\eta) \in S^2$:

| Panel $p$ | Region | $\mathbf{r} = \frac{1}{\delta}(\dots)$ |
| :---: | :--- | :--- |
| `0` | Equatorial $+x$ ($\lambda \in [-45^\circ, 45^\circ]$) | $(1,\; X,\; Y)$ |
| `1` | Equatorial $+y$ ($\lambda \in [45^\circ, 135^\circ]$) | $(-X,\; 1,\; Y)$ |
| `2` | Equatorial $-x$ ($\lambda \in [135^\circ, 225^\circ]$) | $(-1,\; -X,\; Y)$ |
| `3` | Equatorial $-y$ ($\lambda \in [-135^\circ, -45^\circ]$) | $(X,\; -1,\; Y)$ |
| `4` | North Polar $+z$ | $(-Y,\; X,\; 1)$ |
| `5` | South Polar $-z$ | $(Y,\; X,\; -1)$ |

### 2.2 Exact Analytic Metric Tensor
With covariant tangent basis $\mathbf{a}_1 = R \partial_\xi \mathbf{r}$ and $\mathbf{a}_2 = R \partial_\eta \mathbf{r}$:

$$g_{ij} = \frac{R^2 (1+X^2)(1+Y^2)}{\delta^4}\begin{pmatrix} 1+X^2 & -XY \\ -XY & 1+Y^2 \end{pmatrix}, \qquad \sqrt{g} = R^2\frac{(1+X^2)(1+Y^2)}{\delta^3}$$

$$g^{ij} = \frac{\delta^2}{R^2 (1+X^2)(1+Y^2)}\begin{pmatrix} 1+Y^2 & XY \\ XY & 1+X^2 \end{pmatrix}$$

### 2.3 Vector-Invariant Covariant Spherical Shallow-Water Equations
Prognostic state per cell $(p, i, j)$: fluid thickness $h$, covariant velocity $(u_1, u_2)$, and optional passive tracer $q$. Contravariant velocity is $u^a = g^{ab} u_b$, physical 3D tangent vector is $\mathbf{v} = u^1 \mathbf{a}_1 + u^2 \mathbf{a}_2 \in \mathbb{R}^3$.

$$\frac{\partial (\sqrt{g} h)}{\partial t} + \frac{\partial (\sqrt{g} h u^1)}{\partial \xi} + \frac{\partial (\sqrt{g} h u^2)}{\partial \eta} = -\sqrt{g}\,\frac{h - h_{\text{eq}}(\lambda,\phi)}{\tau_{\text{rad}}}$$

$$\frac{\partial u_1}{\partial t} = -\frac{\partial E}{\partial \xi} + \sqrt{g}\, u^2 (f + \zeta) - r_{\text{drag}} u_1 + F^{\text{ext}}_1 + \mathcal{D}_1$$

$$\frac{\partial u_2}{\partial t} = -\frac{\partial E}{\partial \eta} - \sqrt{g}\, u^1 (f + \zeta) - r_{\text{drag}} u_2 + F^{\text{ext}}_2 + \mathcal{D}_2$$

where:
- $E = g(h + h_s) + \Phi_{\text{tide}}(\lambda,\phi,t) + \frac{1}{2}(u_1 u^1 + u_2 u^2)$ is the Bernoulli head (absorbing all Christoffel curvature terms identically),
- $\zeta = \frac{1}{\sqrt{g}}\left(\frac{\partial u_2}{\partial \xi} - \frac{\partial u_1}{\partial \eta}\right)$ is the exact relative vorticity,
- $f = 2\Omega \sin\phi$ is the full spherical Coriolis parameter,
- $\Phi_{\text{tide}}(\lambda,\phi,t) = -g (1+k_2-h_2) A_{M_2} \cos^2\phi \cos(2\lambda - \omega_{M_2} t)$ is the optional astronomical $M_2$ lunar equilibrium tidal potential,
- $\mathcal{D}$ is 4th-order hyperdiffusion ($\nabla^4$) scaled to grid spacing $\Delta\xi$ to damp $2\Delta\xi$ modes without eroding planetary Rossby waves.

### 2.4 Six-Face Halo Exchange & Mass Flux Matching
- Each face carries `ng = 2` ghost rings (`stride = nc + 4`).
- Ghost cell centers map to exact unit-sphere points $\mathbf{r}_g \in S^2$, precomputed once into 4-point 1D cubic Lagrange stencils (for edge halos) and 4×4 bicubic stencils (for corner halos) on the owning neighbor panel $q$.
- Velocity is interpolated in **singularity-free 3D Cartesian space** $\mathbf{v} \in \mathbb{R}^3$ and re-projected onto the receiving panel's analytic basis $(\mathbf{a}_1, \mathbf{a}_2)$.
- Normal mass fluxes across all 12 shared cube edges are pairwise averaged between adjacent faces prior to divergence accumulation, enforcing exact global mass conservation.
- Time integration uses **3-stage SSP-RK3** (Shu–Osher).

---

## 3. Phase 1 Flagship Planetary Benchmark Suite (7 Scenarios)

| ID | Benchmark | Planet / Domain | Key Physics & Verification Target |
| :--- | :--- | :--- | :--- |
| `p5-williamson-2` | **Williamson #2 (1992)** Steady Nonlinear Geostrophic Flow ($\alpha = 45^\circ$) | Earth aqua-planet | Exact analytical steady state tilted across cube corners; $L_2(h) < 5 \times 10^{-3}$ after 5 days, mass drift $< 10^{-13}$. |
| `p5-williamson-5` | **Williamson #5 (1992)** Zonal Flow over Isolated Mountain | Earth + conical mountain ($2000\text{ m}$ at $30^\circ\text{N}$) | Planetary Rossby wave train radiating globally around the sphere over 15 days. |
| `p5-williamson-6` | **Williamson #6 (1992)** Rossby–Haurwitz Wave ($R = 4$) | Earth aqua-planet | Wavenumber-4 planetary pattern propagating eastward at theoretical Haurwitz phase speed. |
| `p5-galewsky-jet` | **Galewsky et al. (2004)** Barotropic Jet Instability | Earth aqua-planet (mid-latitude $80\text{ m/s}$ jet) | Balanced jet + localized $120\text{ m}$ perturbation rolling up into sharp PV vortices by Day 6. |
| `p5-earth-m2-tides` | **Earth Global $M_2$ Lunar Tides** | Real Earth continents + abyssal/shelf bathymetry | Astronomical $M_2$ equilibrium potential generating live oceanic **amphidromic points** and cotidal rotation. |
| `p5-jupiter-jets` | **Jupiter Banded Zonal Jets** (Rhines-Scale Turbulence) | Fast-rotating giant planet ($\Omega \approx 1.76\times 10^{-4}\text{ s}^{-1}$) | Inverse energy cascade arrested at the Rhines scale $L_\beta = \sqrt{U/\beta}$, self-organizing into alternating zonal bands. |
| `p5-tidally-locked` | **Tidally Locked Exoplanet** (Showman–Polvani 1-Layer) | Synchronous hot-Jupiter / super-Earth | Permanent day-side radiative heating / night-side cooling driving Matsuno–Gill standing waves and eastward hot-spot shift. |

---

## 4. Additive Contracts (`CONTRACTS_V4`)

### 4.1 `PlanetaryConfigV4` (TypeScript & Rust `#[serde(default)]`)

```ts
export type PlanetaryPresetKind =
  | 'williamson_2'
  | 'williamson_5'
  | 'williamson_6'
  | 'galewsky_jet'
  | 'earth_m2_tides'
  | 'jupiter_jets'
  | 'tidally_locked';

export interface PlanetaryConfigV4 {
  enabled: boolean;
  /** Cells per cubed-sphere face edge (total cells = 6 * nc * nc). Default: 24. */
  nc: number;
  preset: PlanetaryPresetKind;
  /** Planet mean radius [m] (Earth = 6.37122e6, Jupiter = 6.9911e7). */
  radiusM: number;
  /** Planetary rotation rate Omega [rad/s] (Earth = 7.29212e-5). */
  omegaRadS: number;
  /** Gravitational acceleration [m/s^2] (Earth = 9.80616). */
  gravityMs2: number;
  /** Reference mean fluid depth H0 [m]. */
  meanDepthM: number;
  /** Tilt angle alpha [deg] for Williamson #2 (default 45 deg across cube corners). */
  tiltAlphaDeg?: number;
  /** Linear Rayleigh drag rate [1/s] (0 = inviscid). */
  rayleighDragS1?: number;
  /** Quadratic bottom drag Cd (for ocean tides). */
  quadraticDragCd?: number;
  /** Dimensionless 4th-order hyperdiffusion coefficient (0.0 .. 0.08). */
  hyperdiffCoeff?: number;
  /** Radiative relaxation timescale [s] (>0 activates Newtonian h -> h_eq forcing). */
  radRelaxTauS?: number;
  /** Day-night equilibrium height contrast [m] for tidally locked exoplanet. */
  dayNightDeltaHM?: number;
  /** Enable Earth continental mask & global ocean bathymetry. */
  useEarthContinents?: boolean;
  /** Enable astronomical M2 lunar tidal potential. */
  enableM2Tides?: boolean;
}
```

### 4.2 Additive `#[wasm_bindgen]` Methods on `ShelEngine`

| Method | Signature | Purpose |
| :--- | :--- | :--- |
| `planetary_enabled` | `pub fn planetary_enabled(&self) -> bool` | Returns `true` when cubed-sphere planetary mode is active. |
| `planetary_nc` | `pub fn planetary_nc(&self) -> usize` | Returns `nc` (cells per face edge; total cells = `6 * nc * nc`). |
| `pack_planetary_field_f32` | `pub fn pack_planetary_field_f32(&mut self, field_id: u32) -> usize` | Packs `[6 * nc * nc]` `f32` array into `f32_volume_scratch`: `0=h`, `1=eta`, `2=u_east`, `3=v_north`, `4=speed`, `5=vorticity`, `6=pv`, `7=topo`, `8=tracer`, `9=mask`. |
| `planetary_telemetry_json` | `pub fn planetary_telemetry_json(&self) -> String` | Returns JSON with `time`, `step`, `nc`, `totalMass`, `relMassDrift`, `ke`, `pe`, `totalEnergy`, `relEnergyDrift`, `enstrophy`, `axialAngularMomentum`, `maxSpeed`, `minH`, `maxH`, `cfl`, `w2L2Error` (when `williamson_2`), and 36-bin zonal-mean profiles (`latDeg`, `zonalMeanU`, `zonalMeanH`, `zonalMeanVort`). |

---

## 5. Module Layout

- **Rust Engine (`src/wasm-engine/src/planetary/`):**
  - `mod.rs` — `PlanetaryState`, public stepping, packing, diagnostics & telemetry.
  - `grid.rs` — `CubedSphereGrid`, analytic metric tensor, panel mapping, 1D/2D cubic Lagrange halo stencil builder, and 3D-vector halo exchange.
  - `solver.rs` — Vector-invariant covariant SWE RHS, well-balanced Rusanov + 4th-order central fluxes, coastline impermeability, 4th-order hyperdiffusion, and SSP-RK3 stepper.
  - `earth.rs` — Compact procedural/coarse Earth continental polygon mask & ocean bathymetry (Atlantic, Pacific, Indian, Southern/Drake Passage, Mediterranean, Arctic, shelf/abyssal depth).
  - `presets.rs` — Analytical & literature initial conditions + forcings for all 7 planetary benchmarks (Williamson #2/#5/#6, Galewsky 2004, Earth $M_2$ Tides, Jupiter Jets, Tidally Locked Exoplanet).
  - `tests.rs` — Quantitative Rust verification suite (Williamson #2 $L_2$ accuracy, mass conservation $< 10^{-13}$, Williamson #5 mountain wave excitation, Williamson #6 wave-4 propagation, Galewsky PV instability growth, Earth $M_2$ tidal response, Jupiter zonal jet emergence, Tidally Locked day-night equatorial jet).
- **Web Lab (`src/web-lab/src/features/planetary/`):**
  - `Globe3DViewport.tsx` — Interactive Three.js 3D rotating cubed-sphere planet (6 seamless spherical patches, custom shader colormaps, animated wind/current streamlines on $S^2$, coastline borders, graticule, optional cubed-sphere edge wireframe, day/night terminator, planetary camera presets).
  - `ZonalMeanPanel.tsx` — Live meridional profile plots ($\bar{u}(\phi), \bar{\eta}(\phi)$) and global conservation badges (Mass drift, Energy, $\mathcal{L}_z$, W2 $L_2$).
  - `planetaryPresets.ts` — The 7 flagship planetary `ScenarioConfig` presets integrated into the Experiment Atlas & Model Builder.
