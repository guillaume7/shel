# SHEL User Guide — Exploring Geophysical Fluid Dynamics in Your Browser

Welcome to the **SHEL (SHallow-Water Equations Numerical Laboratory)** user handbook. Whether you are an oceanography student learning geostrophic adjustment for the first time, an instructor demonstrating Arakawa C-grid finite differences, or a numerical modeller testing open-boundary schemes, this guide walks you through every capability of the interactive lab and its Python/MATLAB siblings.

---

## 1. Launching SHEL

Open the live browser application (no account, no server, 100% client-side Rust/WASM execution):

- **Cloudflare Workers (Production):** https://shel-wasm-lab.guillaume-riflet.workers.dev
- **GitHub Pages Mirror (corporate VPN fallback):** https://guillaume7.github.io/shel/

All simulations run locally on your machine inside an isolated **WebAssembly Web Worker** at double precision (`f64`), so the UI stays responsive at 60 FPS even while stepping thousands of iterations.

---

## 2. The Four Workspaces

The top navigation bar switches cleanly between four tightly integrated workspaces:

| Tab | What You Do Here |
|-----|------------------|
| **1. Model Builder** | Pick one of 8 calibrated presets, sculpt custom bathymetry & coastlines, configure grid size, time step ($\Delta t$), physics switches, wind forcing, and per-edge open boundaries. |
| **2. Live Lab** | Run/pause/step the simulation, inspect **2D WebGL2 colormaps** (with velocity quivers, streamlines, and 1D cross-sections) alongside a **3D Three.js displaced water surface & seabed**, drop interactive mooring probes, and watch real-time **uPlot** energy/volume/vorticity telemetry. |
| **3. C-Grid Stencil Lab** | Inspect the exact finite-difference stencils and KaTeX equations used on interior cells, closed walls (no-slip / free-slip), open boundaries (GWE, Flather, Neumann, Dirichlet, Sponge), and wet/dry coastal transitions. |
| **4. Lexicon (`?`)** | Searchable 48-entry mathematical and physical reference drawer — also accessible via any inline `?` icon next to a parameter or diagnostic. |

---

## 3. Guided First Experiments (Built-In Presets)

Start in **Model Builder** and pick any preset, then click **Launch Simulation** to jump straight into **Live Lab**:

1. **IC-B — Rotating Gaussian Bump (Geostrophic Adjustment)** *(default)*
   - **What to watch:** Release a circular mound of water on a rotating $f$-plane ($f = 1.01 \times 10^{-4}\text{ s}^{-1}$) over a shelf with a submerged seamount and passive tracer patch.
   - **Physics revealed:** Roughly 2/3 of the initial potential energy radiates outward as an inertia–gravity wave and exits through the 4 Flather open boundaries, while ~1/3 remains trapped in a **geostrophic anticyclonic eddy** (clockwise in the Northern Hemisphere) where pressure gradient and Coriolis force balance!
2. **IC-G — Closed-Basin Symmetric Wave Reflection**
   - **What to watch:** Non-rotating Gaussian bump inside 4 solid walls. Watch Total Energy (`TE`) hold nearly constant while `KE` and `PE` oscillate cleanly out of phase at every wall reflection, and watch global volume stay conserved to machine precision.
3. **D-OB — 4-Edge Open Boundary Radiation**
   - **What to watch:** Compare **Flather** vs **GWE** vs **Neumann** vs **Closed** on the 4-Edge OBC Compass and look at the **Okubo–Weiss ($Q$)** field near the boundaries to diagnose spurious boundary reflections.
4. **C-SU — Wind-Driven Coastal Set-Up**
   - **What to watch:** Steady zonal wind stress piles water against the leeward coast while bottom quadratic drag limits the velocity until wind stress balances the free-surface pressure gradient.
5. **Active Tidal Inlet (Harmonic Flather Forcing)**
   - **What to watch:** A sinusoidal $M_2$-style tidal wave enters through the Western open boundary while outgoing reflections radiate cleanly away.
6. **Wetting & Drying — Tsunami Coastal Run-Up**
   - **What to watch:** Switch to the **3D view** and watch a solitary wave shoal up a sloping beach, inundate dry cells above sea level ($d < 0$), and drain back down with strictly positive water depth $H \ge H_{\min}$ and zero mass drift (`~1e-15`).
7. **T-FT — Flat-Top Gaussian Tracer Advection**
   - **What to watch:** Switch the 2D colormap to **Tracer ($C$)** to watch how the passive scalar rides currents and responds to horizontal diffusivity.
8. **Sub-Basin Seamount / Bathymetry Interaction**
   - **What to watch:** Watch gravity waves refract over shallow bathymetry ($c = \sqrt{g H}$ slows down over the seamount!) and generate topographic vorticity via conservation of potential vorticity $Q = (\zeta + f)/H$.

---

## 4. Using Dual Colormaps, Probes & Cross-Sections in Live Lab

- **Independent 2D & 3D Field Selectors:** You can map **different physical fields simultaneously** — for example, display **Relative Vorticity ($\zeta$)** or **Okubo–Weiss ($Q$)** on the 2D WebGL2 canvas (with velocity quivers or streamlines overlaid) while viewing **Water Elevation ($\eta$)** sculpted on the 3D Three.js water mesh above the seabed!
- **Auto-Range vs. Symmetric Diverging Scales:** Signed fields ($\eta$, $u$, $v$, $\zeta$, $Q$) use diverging palettes centered at zero so positive/negative structures pop immediately; non-negative fields ($H$, $|\mathbf{u}|$, Tracer) use perceptually uniform sequential palettes (`viridis`, `ocean`, `turbo`).
- **Mooring Probes:** Click inside the 2D map when Probe Mode is active to place virtual tide-gauge moorings and plot their local $\eta(t)$ and $|\mathbf{u}(t)|$ time series in real time.
- **1D Cross-Section Slicer:** Drag or toggle the zonal/meridional transect line to inspect the instantaneous wave profile $\eta(x)$ and seabed depth $-d(x)$ side by side.
- **Share Any Experiment:** Click **Copy Share Link** in the top bar — your complete grid, physics, OBCs, and custom bathymetry are encoded in the `#scenario=` URL fragment.

---

## 5. Choosing Time Steps ($\Delta t$) & Avoiding Blow-Ups

SHEL integrates the shallow-water equations explicitly with a **2nd-order Leapfrog CTCS scheme** stabilized by a **Robert–Asselin time filter** ($\gamma \in [0.05, 0.1]$). For linear gravity-wave stability in 2D, the time step must satisfy the **Courant–Friedrichs–Lewy (CFL) criterion**:

$$\text{CFL} = \Delta t \, \left(\sqrt{g H_{\max}} + U_{\max}\right)\left(\frac{1}{\Delta x} + \frac{1}{\Delta y}\right) < 1$$

- Watch the **CFL Guard Banner** in Model Builder — it computes the exact gravity-wave celerity $c_{\max} = \sqrt{g H_{\max}}$ for your bathymetry and warns you if $\Delta t$ approaches the stability limit (recommend keeping $\text{CFL} \le 0.45$ when nonlinear advection, steep bathymetry, or wetting–drying are active).
- **Wetting–Drying Tip:** When enabling Wetting & Drying on shallow beaches, keep `dt` conservative (`1–2 s` for `dx = 100–250 m`) so the thin-film velocity cap and flux-limiting remain smooth.
- **Physical vs. Numerical Viscosity:** To ensure physical viscosity $\nu$ dominates numerical dispersion rather than grid diffusion, check the cell Péclet criterion $\text{Pe}_{\text{num}} = \frac{U \Delta x}{2\nu} \ll 1$ (see [Part 3: Energy Decay Study](markdown/swe-part3.md#energy-decay-study)).

---

## 6. Sculpting Custom Coastlines & Open Boundaries

In **Model Builder → Bathymetry & Mask Sculptor**:
- **Brush Modes:** Paint `Land` (creates arbitrary islands, headlands, straits, or harbors), `Water`, `Raise Seamount`, `Dig Trench`, or `Flatten Shelf`.
- **4-Edge OBC Compass:** Independently configure **West, East, South, and North** edges:
  - `Closed (No-Slip)` or `Closed (Free-Slip)`: Solid reflecting walls.
  - `Radiation (GWE)`: Sommerfeld gravity-wave explicit radiation on $\eta$ and tangential velocity.
  - `Flather (Passive)`: Normal-velocity characteristic radiation $u_n = \pm \sqrt{g/H}\,\eta$ (best general-purpose open boundary!).
  - `Flather (Active Tidal)`: Prescribes an incoming harmonic wave $\eta_{\text{ext}}(t) = A\sin(2\pi t/T + \phi)$ while still radiating outgoing reflections cleanly.
  - `Cosine Sponge Layer`: Add a 4–12 cell damping rim along any edge to absorb oblique wave reflections.

---

## 7. Mastering the 2D Arakawa C-Grid Stencil Lab

Open the **C-Grid Stencil Lab** tab to see *why* ocean models stagger variables instead of placing $(\eta, u, v)$ at the same point:
1. Pick an equation: **Continuity ($\partial\eta/\partial t$)**, **Zonal Momentum ($\partial Hu/\partial t$)**, **Meridional Momentum ($\partial Hv/\partial t$)**, or **Passive Tracer ($\partial C/\partial t$)**.
2. Choose a boundary regime:
   - **Interior** (standard 2nd-order centered fluxes & 4-point Coriolis average),
   - **Closed Walls** (15 wall bitmasks × No-Slip / Free-Slip — watch masked faces turn red and Coriolis denominators adapt automatically!),
   - **Open Boundaries** (15 open-edge topologies × 5 OBC schemes — compare NVOE Flather signs on West/East/South/North!),
   - **Wetting & Drying** (see exactly how upwind face depths and dry-face flux gating prevent negative water depths).

---

## 8. Going Deeper: Python & Scientific Documentation

- **Reproducible Batch Runs & NetCDF Export:** Use the calibrated Python solver in [`src/python/shel/`](../src/python/shel/) for parameter sweeps, NetCDF/Parquet archival, and automated calibration against GNU Octave (`PYTHONPATH=src/python pytest`).
- **Full Mathematical Derivations:** Read the corrected 2026 edition of the **[SHEL Scientific Documentation](markdown/README.md)**.
- **Contributing / Upcoming Features:** Explore the **[Wave 3 & 4 Roadmap](wasm-lab/WAVE3_ROADMAP.md)** for planned Twin-Engine A/B Diff, von Neumann Dispersion Analysis, Finite-Volume HLL/Rusanov Shock-Capturing, Live RHS Force-Balance Inspection, $\beta$-Plane Gyres, Real Bathymetry Import, Lagrangian Drifters, and 2-Layer Baroclinic Physics.
