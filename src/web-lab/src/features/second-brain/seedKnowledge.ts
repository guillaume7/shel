import type { BrainNoteUpsertInput } from '../../contracts';

/**
 * Semantic schema version for built-in SHEL Second Brain seed knowledge.
 * Bump when canonical seed notes are meaningfully updated.
 */
export const SEED_SCHEMA_VERSION = 'shel-brain-seed/v2';

export const SEED_TIMESTAMP = '2026-12-13T00:00:00.000Z';

/**
 * 26 curated, interlinked seed notes covering:
 * - 7 Space Tutorials (referencing canonical `data-shel-handle` UI controls)
 * - 9 GFD Science Notes (incl. 3D hydrostatic benchmarks & RPE/APE energetics)
 * - 6 Numerical Methods & SHEL Secret Recipes
 * - 4 Interactive Curriculum Lessons (tag: `'curriculum'`)
 */
export const SEED_NOTES: readonly BrainNoteUpsertInput[] = [
  // =========================================================================
  // TRACK 1: SPACE TUTORIALS (7 notes)
  // =========================================================================
  {
    id: 'tutorial/welcome-and-navigation',
    title: 'Welcome to SHEL WASM Lab & Workspace Navigation',
    category: 'tutorial',
    tags: ['tutorial', 'navigation', 'getting-started', 'onboarding', 'spotlight', 'tour'],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Welcome to SHEL WASM Numerical Laboratory

SHEL (**SH**allow **E**quations **L**aboratory) is a browser-native Rust/WebAssembly 2D barotropic Shallow Water Equations solver built on the staggered Arakawa C-Grid. Everything runs locally in a dedicated Web Worker at interactive frame rates.

## The Five Core Workspaces

Use the top navigation bar to switch cleanly between the integrated spaces:

0. **Experiment Atlas** (\`nav.tab.atlas\`) — Browse all 35 curated 1D, 2D, 2.5D, and 3D GFD experiments with scientific thumbnails, faceted filters, and explicit "What This Teaches" spotlights before launching live. See [[science/gfd-atlas-waves-vortices-and-stratified-regimes]].
1. **Model Builder** (\`nav.tab.builder\`) — Configure presets, grid resolution, timestep, bathymetry sculpting, surface initial conditions, physical forcing, 4-edge open boundaries, and wetting & drying. See [[tutorial/model-builder-space]].
2. **Live Lab (Telemetry)** (\`nav.tab.telemetry\`) — Play, pause, single-step, inspect **2D WebGL2** and **3D Three.js** dual-colormap viewports, place virtual mooring probes, slice 1D cross-sections, monitor conservation charts, and export data. See [[tutorial/live-lab-space]].
3. **C-Grid Stencil Lab** (\`nav.tab.stencil\`) — Explore all 484 discrete Arakawa C-Grid stencils, closed no-slip/free-slip wall masks, and NVOE open-boundary signs with live LaTeX formulas. See [[tutorial/stencil-lab-space]].
4. **Geophysics Lexicon** (\`nav.tab.lexicon\`) — Browse 48 KaTeX-typeset equations, diagnostics, and SHEL Secret Recipes linked from every \`?\` icon in the app. See [[tutorial/lexicon-and-sharing]].

## Global Header Actions

- **Share URL** (\`nav.share\`) — Copies a self-contained \`#scenario=\` link encoding your exact grid, bathymetry, physics, and boundary conditions.
- **AI Assistant & Second Brain** (\`nav.ai-assistant\`) — Opens the BYOK AI Tutor and this persistent IndexedDB Second Brain notebook.

## Recommended Spotlight Tour Script

When guiding a new learner, spotlight these handles in sequence:
1. \`nav.tab.builder\` → \`builder.presets\` → \`builder.cfl-banner\` → \`builder.launch\`
2. \`nav.tab.telemetry\` → \`telemetry.transport\` → \`telemetry.map2d\` → \`telemetry.surface3d\`
3. \`nav.tab.stencil\` → \`stencil.canvas\`
4. \`nav.tab.lexicon\` → \`lexicon.search\`
5. \`nav.share\` & \`nav.ai-assistant\`

Ready to start hands-on? Follow [[tutorial/lesson-1-site-tour]] or jump directly to [[tutorial/use-case-modeling-workflow]].`,
  },

  {
    id: 'tutorial/model-builder-space',
    title: 'Model Builder Space: Presets, Bathymetry, Physics & OBC Compass',
    category: 'tutorial',
    tags: ['tutorial', 'model-builder', 'presets', 'bathymetry', 'cfl', 'obc', 'wetting-drying'],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Model Builder Space

The **Model Builder** (\`nav.tab.builder\`) lets you compose any barotropic shallow-water experiment without editing configuration files by hand.

## 1. Scenario Presets (\`builder.presets\`)

Start from curated benchmark presets such as **IC-B: Gaussian Surface Wave (Geostrophic Adjustment)**, **IC-G: Geostrophic Gyre**, **M2 Coastal Tide**, **Sloping Beach Runup**, or SHEL \`v3.0\` full 3D hydrostatic presets (**OWS Papa 1D Vertical Mixing**, **Verzicco 1997 3D Baroclinic Vortex Collapse**, **Mahdinia 2017 3D Gaussian Pancake Vortex** — see [[science/hydrostatic-3d-papa-verzicco-mahdinia]] and [[science/rpe-ape-baroclinic-energetics]]). Selecting a preset populates the grid, bathymetry, physics, and boundary compass consistently.

## 2. Grid & Time Integration (\`builder.grid\`, \`builder.time\`, \`builder.cfl-banner\`)

- **Grid** (\`builder.grid\`): Set \`nx\`, \`ny\`, \`dx\`, and \`dy\` (in meters). Recall that finer grids increase the gravity-wave CFL number linearly and reduce the required timestep \`dt\`.
- **Time** (\`builder.time\`): Choose \`dt\`, total \`numSteps\`, integrator (\`leapfrog_asselin\` or \`rk2_heun\`), and Robert–Asselin filter coefficient $\\nu_{\\text{RA}}$ (see [[numerics/leapfrog-and-robert-asselin]]).
- **CFL Guard Banner** (\`builder.cfl-banner\`): Computes live $c_{\\max} = \\sqrt{g H_{\\max}}$, $\\mathrm{CFL}$, suggested safe $\\Delta t$, and Rossby deformation radius $R_d$. Never launch with a red CFL warning unless intentionally testing instability (see [[numerics/cfl-stability-criterion]]).

## 3. Bathymetry & Interactive Sculptor (\`builder.bathymetry\`, \`builder.sculptor\`)

Choose an analytical bathymetry preset (\`flat\`, \`seamount\`, \`bump\`, \`step\`, \`island\`, \`sloping_beach\`, \`canyon\`) in \`builder.bathymetry\`, or paint custom ridges, harbors, channels, and islands directly onto the 2D canvas with the **Bathymetry Sculptor** (\`builder.sculptor\`).

## 4. Initial Conditions & Physics (\`builder.surface-ic\`, \`builder.physics\`)

- **Surface & Velocity ICs** (\`builder.surface-ic\`): Configure initial elevation $\\eta_0$ (\`gaussian\`, \`dipole\`, \`dam_break\`, \`plane_wave\`, \`geostrophic_from_u\`), initial velocity, and passive tracer patches.
- **Physics Panel** (\`builder.physics\`): Toggle Coriolis ($f$-plane or $\\beta$-plane), horizontal viscosity $\\nu$ (see [[numerics/numerical-vs-physical-viscosity-peclet]]), nonlinear advection, bottom drag (linear or log-law), and wind stress (see [[science/wind-setup-and-bottom-drag]]).

## 5. Four-Edge OBC Compass & Wetting/Drying (\`builder.obc-compass\`, \`builder.wetdry\`)

- **OBC Compass** (\`builder.obc-compass\`): Independently set North, South, East, and West boundaries to \`closed_noslip\`, \`closed_freeslip\`, \`radiative\`, \`flather\`, or \`neumann\`, with optional tangential radiation, sponge layers, and harmonic tidal forcing $\\eta_{\\text{ext}}(t)$ (see [[numerics/open-boundary-conditions-flather-gwe]] and [[science/tidal-forcing-and-shoaling]]).
- **Wetting & Drying** (\`builder.wetdry\`): Enable coastal inundation thresholds $h_{\\text{dry}}$, $h_{\\min}$, and shallow drag ramping (see [[science/coastal-wetting-and-drying]]).

## 6. Launch Simulation (\`builder.launch\`)

Click **Launch in Live Lab** (\`builder.launch\`) to initialize the Rust WASM worker and switch straight into [[tutorial/live-lab-space]].`,
  },

  {
    id: 'tutorial/live-lab-space',
    title: 'Live Lab Space: 2D/3D Dual Colormaps, Mooring Probes & Transects',
    category: 'tutorial',
    tags: [
      'tutorial',
      'live-lab',
      'telemetry',
      '2d',
      '3d',
      'dual-colormap',
      'colormap',
      'mooring',
      'probe',
      'transect',
      'uplot',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Live Lab Space (Real-Time Telemetry & Visualization)

The **Live Lab** (\`nav.tab.telemetry\`) is your interactive oceanography cockpit for steering the WASM solver and diagnosing fluid structures in real time.

## 1. Transport Controls (\`telemetry.transport\`)

Use \`telemetry.transport\` to **Play**, **Pause**, **Single-Step** (ideal for inspecting boundary reflections or CFL growth), **Reset**, or adjust steps-per-frame pacing.

## 2. Independent 2D WebGL2 & 3D Three.js Dual Colormaps

SHEL renders two synchronized, independently configurable viewports side by side:

- **2D WebGL2 Map** (\`telemetry.map2d\`):
  - **Field Selector** (\`telemetry.map2d.field\`): Switch between sea-surface elevation $\\eta$, total depth $H$, speed $|\\mathbf{u}|$, relative vorticity $\\zeta$, potential vorticity $q$, Okubo–Weiss $W$, divergence, and passive tracer $C$.
  - **Colormap Selector** (\`telemetry.map2d.colormap\`): Choose perceptual palettes (\`RdBu\`, \`Viridis\`, \`Cmocean Thermal\`, \`Curl\`, \`Bathymetry\`) independently of the 3D surface.
  - **Vector Overlays** (\`telemetry.map2d.overlays\`): Overlay velocity quivers, streamlines, bathymetry contours, and dry-cell masks.
- **3D Three.js Surface** (\`telemetry.surface3d\`, \`telemetry.surface3d.field\`):
  - Displays exaggerated 3D free-surface elevation $\\eta(x,y)$ over submerged bathymetry $-d(x,y)$ while painting an **independent secondary field and dual colormap** (for example, 2D Okubo–Weiss vortex cores paired with 3D elevation colored by speed or tracer!).

## 3. Virtual Mooring Probes (\`telemetry.probes\`)

Click on the 2D map or use the **Probes panel** (\`telemetry.probes\`) to drop virtual mooring buoys at specific $(i, j)$ grid cells. Each mooring probe records live time series of $\\eta(t)$, $u(t)$, $v(t)$, and tracer concentration—perfect for measuring tidal phases, Poincaré oscillation periods, or geostrophic equilibrium.

## 4. 1D Cross-Section Transect Slicer (\`telemetry.transect\`)

Use \`telemetry.transect\` to slice any horizontal (West→East) or vertical (South→North) cross-section through the domain, plotting free-surface height $\\eta$, seabed profile $-d$, and along/cross-transect velocity profiles.

## 5. Conservation & Diagnostic Charts (\`telemetry.charts\`)

Interactive **uPlot** charts (\`telemetry.charts\`) track total mechanical energy $E = KE + PE$, kinetic vs. potential energy partition, domain volume conservation, $\\max|\\eta|$, and $\\max|\\mathbf{u}|$. Sudden exponential jumps in energy indicate a CFL or boundary instability—see [[numerics/troubleshooting-blowups]].

## 6. Instant Export (\`telemetry.export\`)

Export \`telemetry.csv\`, 2D field CSV grids, and JSON snapshots directly from \`telemetry.export\`. See [[tutorial/data-extraction-guide]] for full file formats.`,
  },

  {
    id: 'tutorial/stencil-lab-space',
    title: 'Stencil Lab Space: Exploring 484 Arakawa C-Grid Stencils & OBC Signs',
    category: 'tutorial',
    tags: ['tutorial', 'stencil-lab', 'c-grid', 'nvoe', 'flather', 'noslip', 'freeslip', 'discrete'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# C-Grid Stencil Lab Space

The **Stencil Lab** (\`nav.tab.stencil\`) is an interactive discrete-numerics microscope covering all **484 C-grid stencil combinations** in SHEL (inner cells, closed wall bitmasks, and open-boundary edges/corners).

## Interactive Controls

- **Equation / Property Selector** (\`stencil.equation\`): Inspect discrete stencils for **Water-Level Continuity** ($T$-cell), **Momentum $u$** ($U$-face), **Momentum $v$** ($V$-face), **Vorticity / Coriolis** ($W$-corner), and **Tracer Advection-Diffusion**.
- **Cell Topology & Wall Bitmask** (\`stencil.topology\`): Toggle between interior cells, closed coastal walls (comparing **no-slip** vs. **free-slip** ghost velocity signs), and open boundaries (N, S, E, W, and multi-side corners).
- **Open-Boundary Scheme** (\`stencil.bc-scheme\`): Inspect **Sommerfeld/GWE \`radiative\`**, **Flather characteristic \`flather\`** (verifying the outward $+\\sqrt{g/H}$ East/North and $-\\sqrt{g/H}$ West/South signs!), **Neumann zero-gradient**, and **tangential \`radiatetan\`**.
- **Interactive Stencil Canvas** (\`stencil.canvas\`): Color-codes $T$-cells, $U$-faces, $V$-faces, and $W$-corners participating in the selected finite-difference update, showing exact Herzfeld (2008) **NVOE** (Normal Velocity Outside of Elevation node) indexing.
- **Discrete Formula Inspector** (\`stencil.formula\`): Renders the exact KaTeX finite-difference formula matching the Rust WASM kernel and canonical MATLAB reference.
- **Apply to Builder** (\`stencil.apply\`): Push the inspected boundary configuration directly into the active scenario in [[tutorial/model-builder-space]].

Deepen your understanding with [[numerics/arakawa-c-grid-staggering]] and [[numerics/open-boundary-conditions-flather-gwe]].`,
  },

  {
    id: 'tutorial/lexicon-and-sharing',
    title: 'Lexicon Reference & Reproducible #scenario= URL Sharing',
    category: 'tutorial',
    tags: ['tutorial', 'lexicon', 'katex', 'sharing', 'scenario-hash', 'reproducibility'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Geophysics Lexicon & Reproducible Scenario Sharing

SHEL pairs every numerical knob with instant mathematical documentation and one-click URL reproducibility.

## Using the 48-Entry KaTeX Lexicon (\`nav.tab.lexicon\`)

- **Contextual \`?\` Icons**: Throughout Model Builder and Live Lab, clicking any \`?\` badge opens the exact Lexicon entry in a slide-over drawer without interrupting your running simulation.
- **Full Lexicon Search** (\`lexicon.search\`): Search by physical concept, equation symbol, variable name, or code reference (e.g., \`Flather\`, \`Asselin\`, \`Okubo-Weiss\`, \`PV\`, \`NVOE\`).
- **Category & Stagger Filters** (\`lexicon.categories\`): Filter by *Governing Equations*, *Physical Variables*, *Numerical Algorithms*, *Boundary Conditions*, *Field Diagnostics*, and *SHEL Secret Recipes*, or by C-grid stagger location ($T$, $U$, $V$, $W$, scalar).
- **Entry Detail & Stencil Jump** (\`lexicon.entry\`): Every entry renders full KaTeX equations, numerical notes, source file references, and a button to open the matching stencil in [[tutorial/stencil-lab-space]].

## Sharing Exact Experiments via \`#scenario=\` (\`nav.share\`)

Click **Share** (\`nav.share\`) in the top bar to serialize the current \`ScenarioConfig v1\` into a compact URL hash token (\`#scenario=...\`).

- Anyone opening that URL immediately loads the identical grid, bathymetry, physics, and OBC configuration.
- You can also attach a \`#scenario=\` hash to any Second Brain note or experiment log so clicking **Load Linked Scenario** restores that exact experiment state in one click!

See [[tutorial/data-extraction-guide]] for archival JSON and CSV exports, and [[tutorial/use-case-modeling-workflow]] for structuring reproducible lab notebooks.`,
  },

  {
    id: 'tutorial/use-case-modeling-workflow',
    title: '6-Step Modeling Workflow: From Hypothesis to Reproducible Archive',
    category: 'tutorial',
    tags: ['tutorial', 'workflow', 'methodology', 'modeling', 'experiment', 'best-practices'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# 6-Step Coastal & Oceanic Modeling Workflow

Follow this disciplined six-step blueprint whenever you design a new SHEL experiment—from classroom exercises to research sensitivity sweeps.

## Step 1: Formulate Physical Scales & Hypothesis
Estimate the controlling dimensionless numbers before touching the grid:
- Wave phase speed $c = \\sqrt{gH}$ and crossing time $L/c$.
- Rossby deformation radius $R_d = \\sqrt{gH}/|f|$ (compare against feature size $L$; see [[science/geostrophic-adjustment-rossby-radius]]).
- Grid Péclet number $\\mathrm{Pe} = U\\Delta x / \\nu$ (see [[numerics/numerical-vs-physical-viscosity-peclet]]).

## Step 2: Configure Geometry & Bathymetry (\`builder.grid\`, \`builder.bathymetry\`, \`builder.sculptor\`)
Choose grid spacing $\\Delta x, \\Delta y$ fine enough to resolve $R_d$ or topographic slopes by at least 6–10 cells. Sculpt shelves, seamounts, or canyons cleanly without single-cell spikes.

## Step 3: Select Physics & Open Boundaries (\`builder.physics\`, \`builder.obc-compass\`, \`builder.wetdry\`)
- Pick closed walls (\`closed_noslip\` / \`closed_freeslip\`) for enclosed basins/seiches or \`radiative\` / \`flather\` for open oceans (see [[numerics/open-boundary-conditions-flather-gwe]]).
- Enable wetting & drying (\`builder.wetdry\`) if total depth $H = d + \\eta$ approaches zero along a sloping beach (see [[science/coastal-wetting-and-drying]]).

## Step 4: Validate Stability (\`builder.cfl-banner\`)
Check the **CFL Guard** before launching. Keep $\\mathrm{CFL} < 0.5$ for nonlinear runs and ensure viscous diffusion satisfies $\\nu \\Delta t / \\Delta x^2 < 0.125$ (see [[numerics/cfl-stability-criterion]]).

## Step 5: Run, Instrument & Diagnose (\`telemetry.transport\`, \`telemetry.probes\`, \`telemetry.charts\`)
Launch into [[tutorial/live-lab-space]], place virtual mooring probes at strategic sites, inspect 2D vorticity/PV alongside 3D surface elevation, and verify energy and volume curves in \`telemetry.charts\`.

## Step 6: Log & Archive (\`nav.share\`, \`telemetry.export\`, \`nav.ai-assistant\`)
Record your hypothesis, observations, scenario parameters, and \`#scenario=\` token as an Experiment Note in this Second Brain, and export raw CSV/JSON artifacts using [[tutorial/data-extraction-guide]]. Practice this full cycle in [[tutorial/lesson-4-build-your-own-model]].`,
  },

  {
    id: 'tutorial/data-extraction-guide',
    title: 'Data Extraction Guide: Scenario JSON, Telemetry CSV, Field Grids & Obsidian Notes',
    category: 'tutorial',
    tags: ['tutorial', 'export', 'csv', 'json', 'obsidian', 'markdown', 'data', 'reproducibility'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Data Extraction & Archival Guide

SHEL keeps every input configuration, diagnostic time series, 2D physical field, and research note portable in open text formats suitable for Python, MATLAB, R, and Obsidian.

## 1. Input Configuration (\`scenario.json\` & \`#scenario=\`)

- Export the exact \`ScenarioConfig v1\` JSON from Model Builder or via the AI handle \`data.exportScenarioJson\`.
- Share lightweight state links via \`nav.share\` (\`data.exportShareUrl\`). See [[tutorial/lexicon-and-sharing]].

## 2. Time-Series Telemetry (\`telemetry.csv\`)

From **Live Lab Export** (\`telemetry.export\`) or \`data.exportTelemetryCsv\`, download a tidy CSV containing every sampled step:
- \`step\`, \`time_sec\`, \`total_energy\`, \`kinetic_energy\`, \`potential_energy\`, \`volume\`, \`max_eta\`, \`max_speed\`, plus any active **virtual mooring probe** columns (\`telemetry.probes\`).

## 3. 2D Spatial Field Grids (\`field.csv\` & \`snapshot.json\`)

- **2D Field CSV** (\`data.exportFieldCsv\`): Exports the active 2D grid (\`eta\`, \`H\`, \`u\`, \`v\`, \`speed\`, \`vorticity\`, \`pv\`, \`okubo_weiss\`, or \`tracer\`) in row-major \`(ny, nx)\` order where \`j = 0\` is South and \`i = 0\` is West.
- **Full Snapshot JSON** (\`data.exportSnapshotJson\`): Bundles scenario metadata, current step/time, diagnostics, and field statistics for automated pipelines or regression checks.

## 4. Second Brain → Obsidian Markdown Vault

Inside the **Second Brain Explorer** (\`nav.ai-assistant\`) or via \`brain.exportMarkdown\`:
- **Export Obsidian Markdown**: Generates YAML frontmatter (\`id\`, \`title\`, \`category\`, \`tags\`, \`scenarioHash\`, timestamps) plus clean Markdown preserving every \`[[wikilink]]\` and KaTeX equation.
- **JSON Backup & Import**: Export all notes as a single \`shel-second-brain/v1\` JSON archive and re-import across browsers without losing your personal experiments.

Combine this guide with [[tutorial/live-lab-space]] and [[tutorial/use-case-modeling-workflow]].`,
  },

  // =========================================================================
  // TRACK 2: GEOPHYSICAL FLUID DYNAMICS SCIENCE (7 notes)
  // =========================================================================
  {
    id: 'science/shallow-water-equations',
    title: 'Shallow Water Equations: Continuity, Momentum & Hydrostatic Balance',
    category: 'science',
    tags: ['science', 'gfd', 'swe', 'continuity', 'momentum', 'hydrostatic', 'pde'],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# The 2D Barotropic Shallow Water Equations (SWE)

When horizontal motion scales $L$ vastly exceed the ocean depth $H$ ($H / L \\ll 1$), vertical accelerations are negligible compared to gravity and the fluid obeys **hydrostatic balance**: $\\partial p / \\partial z = -\\rho_0 g$.

Depth-integrating the Navier–Stokes equations from seabed $z = -d(x,y)$ to free surface $z = \\eta(x,y,t)$, with total water column thickness $H = d + \\eta$, yields SHEL's governing system:

## Mass Continuity

$$\\frac{\\partial \\eta}{\\partial t} + \\frac{\\partial (Hu)}{\\partial x} + \\frac{\\partial (Hv)}{\\partial y} = 0$$

## Horizontal Momentum ($u$ and $v$)

$$\\frac{\\partial u}{\\partial t} + u\\frac{\\partial u}{\\partial x} + v\\frac{\\partial u}{\\partial y} - f v = -g\\frac{\\partial \\eta}{\\partial x} + \\nu \\nabla^2 u + \\frac{\\tau_{s,x} - \\tau_{b,x}}{\\rho_0 H}$$

$$\\frac{\\partial v}{\\partial t} + u\\frac{\\partial v}{\\partial x} + v\\frac{\\partial v}{\\partial y} + f u = -g\\frac{\\partial \\eta}{\\partial y} + \\nu \\nabla^2 v + \\frac{\\tau_{s,y} - \\tau_{b,y}}{\\rho_0 H}$$

## Key Physical Consequences

- **External Gravity Waves**: Linearizing about rest gives non-dispersive gravity waves traveling at $c = \\sqrt{gH}$. On a rotating earth ($f \\neq 0$), these become dispersive **Poincaré waves** with $\\omega^2 = f^2 + gH(k^2 + l^2)$.
- **Energy Budget**: Total mechanical energy $E = \\iint \\left(\\frac{1}{2}\\rho_0 H(u^2+v^2) + \\frac{1}{2}\\rho_0 g \\eta^2\\right) dA$ is conserved in the inviscid, unforced closed limit.
- **Vorticity & Balance**: Rotation organizes balanced eddies via [[science/geostrophic-adjustment-rossby-radius]] and constrains column stretching via [[science/potential-vorticity-conservation]].

Explore how SHEL discretizes these PDEs in [[numerics/arakawa-c-grid-staggering]] and [[numerics/leapfrog-and-robert-asselin]].`,
  },

  {
    id: 'science/geostrophic-adjustment-rossby-radius',
    title: 'Geostrophic Adjustment & the Rossby Radius of Deformation',
    category: 'science',
    tags: ['science', 'gfd', 'geostrophic', 'coriolis', 'rossby-radius', 'poincare-waves'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Geostrophic Adjustment & the Rossby Deformation Radius

When an unbalanced sea-surface elevation anomaly $\\eta_0(x,y)$ is released in a rotating ocean ($f = 2\\Omega\\sin\\phi$), gravity pushes fluid outward while the Coriolis force deflects motion to the right (Northern Hemisphere, $f > 0$).

## Geostrophic Balance

At equilibrium, horizontal pressure gradients balance Coriolis acceleration:

$$u_g = -\\frac{g}{f}\\frac{\\partial \\eta}{\\partial y}, \\qquad v_g = +\\frac{g}{f}\\frac{\\partial \\eta}{\\partial x}$$

Around a positive sea-surface bump ($\\eta > 0$) with $f > 0$, balanced flow circulates **clockwise (anticyclonically)**; around a depression ($\\eta < 0$), it circulates **counterclockwise (cyclonically)**.

## Barotropic Rossby Radius of Deformation

The natural length scale separating gravity-dominated from rotation-dominated dynamics is the **Rossby deformation radius**:

$$R_d = \\frac{\\sqrt{gH}}{|f|}$$

- **Small anomaly ($L \\ll R_d$)**: Most potential energy radiates away rapidly as fast Poincaré gravity waves; the remaining geostrophic lump is weak.
- **Large anomaly ($L \\gtrsim R_d$)**: Rotation arrests the collapse before the bump flattens, trapping a persistent balanced vortex. For a canonical step or Gaussian bump in an open rotating basin, roughly **1/3** of the initial energy stays trapped in the balanced eddy while **2/3** radiates outward through open boundaries.

## Seeing It in SHEL

Run the default **IC-B: Gaussian Surface Wave** preset (see [[tutorial/lesson-2-geostrophic-adjustment]]) and watch:
1. Initial ring of Poincaré waves radiating smoothly through the 4-sided radiative boundaries ([[numerics/open-boundary-conditions-flather-gwe]]).
2. A persistent anticyclonic vortex remaining over the seamount, governed by [[science/potential-vorticity-conservation]] and [[science/okubo-weiss-vortex-strain]].`,
  },

  {
    id: 'science/potential-vorticity-conservation',
    title: 'Potential Vorticity Conservation & Topographic Steering',
    category: 'science',
    tags: ['science', 'gfd', 'potential-vorticity', 'pv', 'vorticity', 'seamount', 'taylor-column'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Potential Vorticity (PV) Conservation

In an inviscid, unforced shallow-water layer, every fluid parcel conserves its **shallow-water potential vorticity** $q$:

$$\\frac{Dq}{Dt} = 0, \\qquad q = \\frac{\\zeta + f}{H}, \\qquad \\zeta = \\frac{\\partial v}{\\partial x} - \\frac{\\partial u}{\\partial y}$$

where $\\zeta$ is relative vorticity, $f = f_0 + \\beta y$ is planetary vorticity, and $H = d + \\eta$ is total water depth.

## Physical Intuition: Vortex Stretching & Squashing

- **Flow onto a Seamount ($H$ decreases)**: To keep $(\\zeta + f)/H$ constant when $f > 0$, relative vorticity $\\zeta$ must **decrease** (become more negative / anticyclonic). Thus a Taylor cap over a submerged seamount spins clockwise in the Northern Hemisphere.
- **Flow into a Deep Canyon ($H$ increases)**: Column stretching forces $\\zeta$ to **increase** (spin cyclonically).
- **Planetary $\\beta$-Effect**: Moving poleward increases $f$, inducing anticyclonic relative vorticity and driving westward-propagating **Rossby waves** on a $\\beta$-plane.

## Diagnosing PV in SHEL

In [[tutorial/live-lab-space]], select **Potential Vorticity ($q$)** or **Relative Vorticity ($\\zeta$)** in \`telemetry.map2d.field\` while viewing 3D elevation over the seamount in \`telemetry.surface3d\`. Compare PV contours against passive tracer filaments to verify material conservation—and notice how excessive viscosity $\\nu$ blurs PV filaments (see [[numerics/numerical-vs-physical-viscosity-peclet]] and [[science/shallow-water-equations]]).`,
  },

  {
    id: 'science/okubo-weiss-vortex-strain',
    title: 'Okubo–Weiss Parameter: Separating Coherent Vortices from Strain',
    category: 'science',
    tags: ['science', 'gfd', 'okubo-weiss', 'vortex', 'strain', 'eddies', 'diagnostics'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Okubo–Weiss Parameter ($W$)

The **Okubo–Weiss parameter** decomposes a 2D velocity gradient field into **strain-dominated (hyperbolic)** regions that stretch tracer filaments and **vorticity-dominated (elliptic)** coherent eddy cores:

$$W = s_n^2 + s_s^2 - \\zeta^2$$

where:
- **Normal strain**: $s_n = \\frac{\\partial u}{\\partial x} - \\frac{\\partial v}{\\partial y}$
- **Shear strain**: $s_s = \\frac{\\partial v}{\\partial x} + \\frac{\\partial u}{\\partial y}$
- **Relative vorticity**: $\\zeta = \\frac{\\partial v}{\\partial x} - \\frac{\\partial u}{\\partial y}$

## Interpreting the Sign of $W$

| Regime | Criterion | Physical Behavior |
| :--- | :--- | :--- |
| **Vortex Core (Elliptic)** | $W < -W_0$ | Rotation dominates; fluid parcels orbit coherently and trap passive tracers inside eddies. |
| **Strain Ring / Saddle (Hyperbolic)** | $W > +W_0$ | Deformation dominates; tracer blobs rapidly elongate into thin filaments along unstable manifolds. |
| **Background Quiescent Flow** | $|W| \\le W_0$ | Weak velocity gradients; often thresholded by $W_0 \\approx 0.2\\,\\sigma_W$. |

## Using Dual Colormaps in SHEL

In [[tutorial/live-lab-space]], set the 2D map (\`telemetry.map2d.field\`) to **Okubo–Weiss ($W$)** with a diverging \`RdBu\` colormap while rendering **Passive Tracer** on the 3D surface (\`telemetry.surface3d.field\`). You will immediately see tracer patches trapped inside negative-$W$ eddy cores while filaments peel off along surrounding positive-$W$ strain rings. Relates directly to [[science/geostrophic-adjustment-rossby-radius]] and [[science/potential-vorticity-conservation]].`,
  },

  {
    id: 'science/wind-setup-and-bottom-drag',
    title: 'Wind Setup, Storm Surge & Bottom Drag Parameterizations',
    category: 'science',
    tags: ['science', 'gfd', 'wind', 'storm-surge', 'bottom-friction', 'drag', 'ekman'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Wind Setup, Storm Surge & Bottom Drag

Wind blowing over a bounded coastal sea transfers momentum across the air–sea interface, piling water up against the downwind shore (**wind setup** or **storm surge**), while seabed friction opposes depth-averaged currents.

## Surface Wind Stress ($\\boldsymbol{\\tau}_s$)

$$\\boldsymbol{\\tau}_s = \\rho_{\\text{air}} C_D |\\mathbf{U}_{10}| \\mathbf{U}_{10}$$

SHEL supports both a constant drag coefficient (\`constant_cd\`) and a wind-speed-dependent piecewise parameterization (\`matlab_piecewise\`, e.g., Wu/Large–Pond scaling). Because surface stress enters the momentum equation as $\\boldsymbol{\\tau}_s / (\\rho_0 H)$, **shallow water accelerates much more strongly than deep water** for the same wind!

In steady 1D equilibrium without rotation, wind stress balances the free-surface pressure gradient:

$$g \\frac{\\partial \\eta}{\\partial x} \\approx \\frac{\\tau_{s,x}}{\\rho_0 H}$$

## Bottom Friction ($\\boldsymbol{\\tau}_b$)

In \`builder.physics\`, SHEL provides three bottom-friction closures:
1. **None** (\`none\`): Inviscid seabed for pure wave/PV benchmarks.
2. **Linear Rayleigh Drag** (\`linear\`): $\\boldsymbol{\\tau}_b / (\\rho_0 H) = r\\,\\mathbf{u}$, giving clean exponential damping $e^{-rt}$.
3. **Quadratic Log-Law Drag** (\`loglaw_matlab\`): Uses von Kármán constant $\\kappa = 0.4$ and roughness length $l_b$ to compute $C_b(H) = \\left[\\frac{\\kappa}{\\ln(H / l_b)}\\right]^2$, yielding $\\boldsymbol{\\tau}_b = \\rho_0 C_b |\\mathbf{u}|\\mathbf{u}$.

When combining wind setup with shallow shelves, enable [[science/coastal-wetting-and-drying]] so receding upwind water does not create negative depths. Also see [[science/shallow-water-equations]] and [[tutorial/model-builder-space]].`,
  },

  {
    id: 'science/tidal-forcing-and-shoaling',
    title: 'Harmonic Tidal Forcing, Shoaling & Green’s Law',
    category: 'science',
    tags: ['science', 'gfd', 'tides', 'm2', 'shoaling', 'greens-law', 'flather', 'harmonic'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Tidal Forcing, Wavelength Compression & Shoaling

Astronomical tides enter coastal seas as long barotropic gravity waves driven from the open ocean boundary. In SHEL, any open edge configured with **Flather** or **Sponge** in \`builder.obc-compass\` can inject harmonic external elevation:

$$\\eta_{\\text{ext}}(t) = A \\sin\\!\\left(\\frac{2\\pi t}{T} + \\varphi_0\\right)$$

The default period $T = 44{,}714\\text{ s}$ ($12.42\\text{ hours}$) matches the principal lunar semidiurnal **$M_2$ tide**.

## Wave Shoaling & Green’s Law

As a long tidal wave travels from deep shelf water ($H_1$) into shallower coastal water ($H_2 < H_1$):
- Phase speed drops as $c = \\sqrt{gH}$, compressing the wavelength $\\lambda = cT$.
- Neglecting friction and reflection, constant energy flux $F \\propto c\\,\\eta^2 = \\text{const}$ yields **Green’s Law**:

$$\\frac{\\eta_2}{\\eta_1} = \\left(\\frac{H_1}{H_2}\\right)^{1/4}$$

- Combined with geometric funneling or quarter-wave harbor resonance ($L_{\\text{bay}} \\approx \\lambda / 4$), modest offshore tides can amplify dramatically near the coast.

## Why Flather Is Essential for Tidal Boundaries

Pairing $\\eta_{\\text{ext}}(t)$ with the Flather characteristic condition

$$u_n^{n+1} = \\pm\\sqrt{\\frac{g}{H^{n+1}}}\\left(\\eta^{n+1} - \\eta_{\\text{ext}}(t^{n+1})\\right)$$

lets the incoming tidal wave enter cleanly while allowing waves reflected off the coastline or bathymetry to exit the open boundary without trapping spurious basin resonance! See [[numerics/open-boundary-conditions-flather-gwe]] and [[science/coastal-wetting-and-drying]].`,
  },

  {
    id: 'science/coastal-wetting-and-drying',
    title: 'Coastal Wetting & Drying: Runup, Drawdown & Mass-Conserving Thresholds',
    category: 'science',
    tags: ['science', 'gfd', 'wetting-drying', 'runup', 'inundation', 'coast', 'beach'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Coastal Wetting & Drying (Inundation Dynamics)

On gently sloping beaches, estuaries, and tidal flats, the moving shoreline crosses grid cells as water rises (**wetting / runup**) and recedes (**drying / drawdown**). Without a wetting-and-drying scheme, total depth $H = d + \\eta$ can become zero or negative, causing instant division-by-zero blowups in $1/H$ friction, wind, and Flather terms.

## SHEL’s Wetting & Drying Parameters (\`builder.wetdry\`)

1. **Dry Threshold ($h_{\\text{dry}}$, default $0.05\\text{ m}$)**: Cells with $H \\le h_{\\text{dry}}$ are flagged dry. Outgoing volume fluxes from dry cells are blocked so a dry cell can never lose water it does not have, while an adjacent wet cell with a higher free surface can still flood into it.
2. **Minimum Floor ($h_{\\min}$, default $10^{-4}\\text{ m}$)**: Numerical safety floor preventing $H \\le 0$ singularities in depth-divided terms.
3. **Drag Ramp Depth ($h_{\\text{ramp}}$, default $0.25\\text{ m}$)**: Smoothly intensifies bottom friction as water thins toward the moving shoreline, suppressing unphysical high-speed shooting jets in millimeter-thin water films.

## Practical Guidelines

- Pair wetting & drying with a \`sloping_beach\` bathymetry preset and either a \`plane_wave\`, \`dam_break\`, or harmonic $M_2$ tide (see [[science/tidal-forcing-and-shoaling]]).
- Monitor **Domain Volume** in \`telemetry.charts\` (\`nav.tab.telemetry\`): a healthy wetting-and-drying run conserves volume cleanly when all boundaries are closed.
- If thin shoreline cells oscillate, slightly increase \`hDry\` or bottom drag, or reduce \`dt\` (see [[numerics/cfl-stability-criterion]] and [[numerics/troubleshooting-blowups]]).`,
  },

  {
    id: 'science/hydrostatic-3d-papa-verzicco-mahdinia',
    title: '3D Hydrostatic CSR Engine: OWS Papa, Verzicco (1997) & Mahdinia (2017)',
    category: 'science',
    tags: [
      'science',
      'gfd',
      'hydrostatic-3d',
      'csr',
      'ows-papa',
      'gotm',
      'verzicco',
      'mahdinia',
      'baroclinic-vortex',
      'ekman',
      'mixed-precision',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Full 3D Hydrostatic Engine & Peer-Reviewed Baroclinic Benchmarks

SHEL \`v3.0\` extends the 2D/2.5D shallow-water solver with a browser-executable **full 3D hydrostatic primitive-equation engine** (\`csr3d.rs\`, \`hydro3d.rs\`) compiled with \`+simd128\` WebAssembly:

$$\\frac{\\partial \\mathbf{u}}{\\partial t} + f\\hat{\\mathbf{k}}\\times\\mathbf{u} = -g\\nabla_H\\eta - \\frac{g}{\\rho_0}\\nabla_H\\!\\int_z^{\\eta}\\rho'(T,S)\\,dz' + \\frac{\\partial}{\\partial z}\\!\\left(\\nu_V\\frac{\\partial \\mathbf{u}}{\\partial z}\\right), \\qquad \\frac{\\partial w}{\\partial z} = -\\nabla_H\\cdot\\mathbf{u}$$

## Column-First CSR Packing & Mixed Precision (\`Core3D<B>\`)

- **Active-Water CSR Packing**: Stores only wet cells contiguously from seabed ($k=0$) to surface ($k=n_z-1$), skipping land columns and below-seabed Cartesian layers so a \`512×512×30\` coastal shelf fits in ~\`180 MB\` of \`wasm32\` RAM.
- **Centered Anomaly Mixed Precision (\`mixed_f64_f32\`)**: Bulk 3D arrays store centered \`f32\` anomalies $(T', S', \\rho')$ relative to exact \`f64\` references $(T_{\\text{ref}}, S_{\\text{ref}}, \\rho_{\\text{ref}})$, while $\\eta, H, \\Delta z_k$, EOS polynomials, SPD 1D implicit vertical Thomas diffusion solves, and global integrals stay strictly \`f64\` ($L_{2,\\text{rel}} \\le 10^{-5}$ vs \`strict_f64\`).
- **Symplectic Forward–Backward Coriolis (\`coriolisOrder3d: 2 | 4\`)**: Cancels $\\Delta t$ identically in steady-state Ekman spirals ($-45^\\circ$ surface deflection, $V_E = -\\tau_x/(\\rho_0 f)$). Optional **4th-order skew-symmetric Kronecker Coriolis** ($\\mathcal{I}_x^{(4)} \\otimes \\mathcal{I}_y^{(4)}$, weights $[-\\frac{1}{16}, \\frac{9}{16}, \\frac{9}{16}, -\\frac{1}{16}]$) preserves exact zero Coriolis work while cutting C-grid $m=4$ anisotropy by $2.4\\times$.
- **Unified Beckers Vandermonde $n$-th Order (\`advectionOrder3d: 1 | 2 | 3 | 5\`) + Unsplit 3D Shu–Osher SSP-RK3**: Physics-split C-grid face reconstruction across all 6 faces (\`w, e, s, n, lo, hi\`): exact divergence-free 2-point symmetric advecting velocities on $U/V$ cells, **unlimited odd-order \`U3\` (\`[-1/6, 5/6, 1/3]\`) / \`U5\` (\`[1/30, -13/60, 47/60, 9/20, -1/20]\`)** for advected momentum (exact centered \`C4\`/\`C6\` + intrinsic hyper-dissipation with zero frontal-jet clipping), and **Koren/DST3FL (\`n=3\`) / Suresh–Huynh MP5 (\`n=5\`)** for tracers $(T, S)$.

## Curated 1D & 3D Peer-Reviewed Presets

1. **OWS Papa (\`50°N, 145°W\`, GOTM \`ows_papa\`)**: 1D 50-layer open-ocean column ($H = 250\\text{ m}$) with Patankar-positive **GOTM $k\\text{–}\\varepsilon$** mixing, storm wind ($14\\text{ m/s}$), surface cooling ($-200\\text{ W/m}^2$), and Jerlov Type I solar penetration $I(z) = I_0(0.58 e^{z/0.35} + 0.42 e^{z/23})$. Tracks mixed-layer deepening and exact surface heat/salt budgets.
2. **Verzicco, Lalli & Campana (1997)** (*Phys. Fluids* 9:419–432) / **Griffiths & Linden (1981)**: 3D collapse of a buoyant cylinder ($R_0 \\approx R_d$, $h_0/H = 0.5$, mode-2 azimuthal seed) under rigid-lid divergence projection ($\\nabla_H\\cdot(H\\bar{\\mathbf{u}}) = 0$). Radial slumping spins up an **anticyclonic upper core** ($\\zeta_{\\text{surf}} < 0$), a **cyclonic lower counter-vortex** ($\\zeta_{\\text{bot}} > 0$), and **bottom-Ekman baroclinic-to-barotropic mode conversion**. Quantify energy conversion & numerical mixing with [[science/rpe-ape-baroclinic-energetics]].
3. **Mahdinia, Hassanzadeh, Marcus & Jiang (2017)** (*J. Fluid Mech.* 824:97–134): 3D Gaussian anticyclonic pancake vortex $p'(r,z) = p_0\\exp(-r^2/L^2 - (z-z_c)^2/H_v^2)$ in exact hydrostatic biconvex density balance ($\\rho' = -\\frac{1}{g}\\partial_z p'$) and thermal-wind swirl ($v_\\theta = \\frac{1}{\\rho_0 f_0}\\partial_r p'$) in a continuously stratified rotating Boussinesq fluid.
4. **Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998)** (*Appl. Math. Modelling* 22(3):165–182, NOMADS 5-model intercomparison): Exact $30\\times 30\\text{ km}$ (+4-cell parabolic relaxation zone = $38\\times 38$, $\\Delta x = \\Delta y = 1\\text{ km}$), $H = 20\\text{ m}$, $20$ $\\sigma$-levels, $52^\\circ\\text{N}$ ($f_0 = 1.15\\times 10^{-4}\\text{ s}^{-1}$, $T_i = 15.18\\text{ h}$), zero wind, zero bottom drag, and zero explicit viscosity/diffusivity; upper $10\\text{ m}$ freshwater cylinder ($R_0 = 3\\text{ km}$) with $S(r) = 1.1(r/R_0)^8 + 33.75\\text{ psu}$ in $S_{\\text{amb}} = 34.85\\text{ psu}$ and linear EOS $\\rho(S) = 1025 + 0.78(S - 33.75)\\text{ kg/m}^3$ ($R_d = 2.49\\text{ km}$, $Bu = 0.69$, radial buoyancy factor $4/5 = 0.80 \\implies \\mathrm{APE}_{0,\\text{exact}} = 9.37\\text{ GJ},\\ \\mathrm{APE}_\\infty = 3.95\\text{ GJ},\\ \\mathrm{KE}_\\infty = 1.07\\text{ GJ}$). Full 144h 5-way shootout (\`n = 1 → 2 → 3 → 5 + Cor4\`) reproduces the exact **Mode-4 → pure Mode-2** phase transition: \`n = 5 U5/MP5 + SSP-RK3 + Cor4\` hits mean $\\mathrm{KE} = 1.69\\text{ GJ}$ (matching IF \`1.68 GJ\`), $\\Theta = 0.404$ ($n \\approx 2.2$), $m_2/m_4 = 3.04\\times$, $u_{\\max} = 12.7\\text{ cm/s}$, $S_{\\min} = 33.752\\text{ psu}$, and record-low $\\Delta\\mathrm{RPE} = +0.132\\text{ GJ}$ ($4.85\\times$ below upwind).

See [[science/geostrophic-adjustment-rossby-radius]], [[science/rpe-ape-baroclinic-energetics]], [[numerics/beckers-vandermonde-3d-cgrid-synthesis]], and [[tutorial/model-builder-space]].`,
  },

  {
    id: 'science/rpe-ape-baroclinic-energetics',
    title: '3D RPE, APE, Numerical Mixing & Analytical Bessel Cylinder Adjustment',
    category: 'science',
    tags: [
      'science',
      'gfd',
      'rpe',
      'ape',
      'reference-potential-energy',
      'available-potential-energy',
      'diapycnal-mixing',
      'bessel',
      'verzicco',
      'winters-1995',
      'ilicak-2012',
      'burger-number',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# 3D Reference & Available Potential Energy (RPE/APE) & Analytical Cylinder Adjustment

In 3D stratified baroclinic flows such as the **Verzicco (1997) / Griffiths & Linden (1981) buoyant cylinder collapse** ([[science/hydrostatic-3d-papa-verzicco-mahdinia]]), total potential energy decomposes into an unavailable background state and a dynamically releasable reservoir (Winters et al. 1995; Ilıcak et al. 2012):

$$\\mathrm{PE} = \\mathrm{RPE} + \\mathrm{APE}, \\qquad \\mathrm{PE} = \\iiint_V g\\,\\rho\\,z\\,dV, \\qquad \\mathrm{RPE} = \\iiint_V g\\,\\rho\\,z^*(\\rho)\\,dV$$

## 1. Discrete 3D Sorting Algorithm & Numerical Diapycnal Mixing (\`rpe_ape.rs\`)

- **Adiabatic Sorting**: SHEL sorts all active 3D CSR fluid parcels $(\\rho'_i, \\Delta V_i)$ in descending density order ($\\rho'_{(1)} \\ge \\rho'_{(2)} \\ge \\dots \\ge \\rho'_{(N)}$) and stacks them from the deepest seabed upward through the exact piecewise-constant basin hypsometry $z^*(V_{\\text{cum}})$.
- **Cancellation-Free Evaluation**: Computing \`peAnomJ\` and \`rpeAnomJ\` on centered anomalies $\\rho' = \\rho - \\rho_{\\text{ref}}$ avoids 3–5 digits of floating-point cancellation from the $\\approx 1025\\text{ kg/m}^3$ ambient offset.
- **Irreversible Diapycnal Mixing Rate (Ilıcak et al. 2012)**: Under pure adiabatic stirring (waves, slumping, geostrophic adjustment), $\\mathrm{RPE}$ is invariant ($\\mathrm{d}(\\mathrm{RPE})/\\mathrm{d}t = 0$). Any positive drift directly quantifies combined explicit + spurious numerical diapycnal mixing:

$$\\Delta\\mathrm{RPE}(t) = \\mathrm{RPE}(t) - \\mathrm{RPE}(0) \\ge 0, \\qquad \\mathcal{M}_{\\text{num}} = \\frac{\\mathrm{d}(\\mathrm{RPE})}{\\mathrm{d}t} \\;\\;[\\text{W}]$$

## 2. Exact Analytical Initial State (Sharp Cylinder of Radius $R_0$, Depth $H_0$, Deficit $\\Delta\\rho$)

In a flat-bottom rigid-lid basin of area $A$, depth $H$, ambient density $\\rho_2$, and cylinder volume $V_{\\text{cyl}} = \\pi R_0^2 H_0$ (sorted equilibrium layer thickness $h^* = V_{\\text{cyl}}/A$):

$$\\mathrm{APE}_0 = \\frac{1}{2}\\pi R_0^2 H_0^2 g\\,\\Delta\\rho\\left(1 - \\frac{\\pi R_0^2}{A}\\right) \\xrightarrow{A \\gg \\pi R_0^2} \\frac{1}{2}\\rho_0 g' V_{\\text{cyl}} H_0$$

## 3. Exact PV-Conserving 1.5-Layer Bessel Final Adjusted State

With reduced gravity $g' = g\\Delta\\rho/\\rho_2$, internal Rossby radius $R_d = \\sqrt{g' H_0}/|f|$, and **Burger number** $Bu = (R_d/R_0)^2 = \\xi_0^{-2}$ (Gill 1982; McWilliams 1988; Verzicco et al. 1997), potential-vorticity conservation ($q = f/H_0$) and geostrophic balance ($f v_\\theta = g' \\partial h / \\partial r$) yield the exact axisymmetric anticyclonic lens profile on $r \\in [0, R_f]$:

$$h(r) = H_0\\left[1 - \\frac{I_0(r/R_d)}{I_0(R_f/R_d)}\\right], \\qquad v_\\theta(r) = -\\sqrt{g' H_0}\\,\\frac{I_1(r/R_d)}{I_0(R_f/R_d)}$$

The adjusted radius $\\xi_f = R_f/R_d$ solves exact volume conservation $\\xi_f^2 - 2\\xi_f I_1(\\xi_f)/I_0(\\xi_f) = \\xi_0^2$, and the final retained APE has an exact Lommel–Bessel closed form:

$$\\frac{\\mathrm{APE}_\\infty}{\\mathrm{APE}_{0,\\text{wide}}} = \\left(\\frac{R_f}{R_0}\\right)^2\\left[1 - \\frac{4}{\\xi_f}\\frac{I_1(\\xi_f)}{I_0(\\xi_f)} + 1 - \\left(\\frac{I_1(\\xi_f)}{I_0(\\xi_f)}\\right)^2\\right], \\qquad \\Delta E_{\\text{wave}} = \\mathrm{APE}_{0,\\text{wide}} - (\\mathrm{APE}_\\infty + \\mathrm{KE}_\\infty)$$

| Regime | $Bu = (R_d/R_0)^2$ | Exact $R_f / R_0$ | Center $h(0)/H_0$ | Energy Partition ($\\mathrm{APE}_\\infty$ / $\\mathrm{KE}_\\infty$ / Waves) |
|---|---|---|---|---|
| **Wide cylinder** | $Bu = 0.01$ ($R_0 = 10 R_d$) | $\\approx 1.10$ ($R_0 + R_d$) | $> 0.99$ | Rim-only adjustment; $>80\\%$ stays APE, $<5\\%$ KE |
| **Transitional** | $Bu = 1.0$ ($R_0 = R_d$) | **$1.8865$** | **$0.5257$** | **$36.3\\%$ APE / $10.8\\%$ KE / $52.9\\%$ Poincaré waves** |
| **Narrow plume** | $Bu = 25$ ($R_0 = 0.2 R_d$) | $\\approx 8^{1/4} Bu^{1/4}$ ($1.682\\sqrt{R_d/R_0}$) | $\\ll 1$ | Strong slumping; $>70\\%$ radiated as gravity waves |

Every \`verzicco_cylinder\` and \`tartinville_cylinder\` run automatically publishes live \`peAnomJ\`, \`rpeAnomJ\`, \`apeJ\`, \`deltaRpeJ\`, \`rpeMixingRateW\`, and the complete \`analyticalCylinder\` object via \`hydro3d_telemetry_json()\` (with exact radial buoyancy integral factor $p_f = 4/5 = 0.80$ for Tartinville's $(r/R_0)^8$ cylinder, yielding $\\mathrm{APE}_{0,\\text{exact}} = 9.37\\text{ GJ}$, $\\mathrm{APE}_\\infty = 3.95\\text{ GJ}$, and $\\mathrm{KE}_\\infty = 1.07\\text{ GJ}$, and obeying the exact identity $\\mathrm{APe}_{\\text{Tartinville}}(t) \\equiv \\mathrm{APE}_{\\text{Winters}}(t) + \\Delta\\mathrm{RPE}(t) + \\mathrm{const}$). Compare with 2D barotropic geostrophic adjustment in [[science/geostrophic-adjustment-rossby-radius]].`,
  },

  // =========================================================================
  // TRACK 3: NUMERICAL METHODS & SHEL SECRET RECIPES (7 notes)
  // =========================================================================
  {
    id: 'numerics/beckers-vandermonde-3d-cgrid-synthesis',
    title: 'Beckers Vandermonde n-th Order 3D C-Grid Advection, Cor4 & Novelty Assessment',
    category: 'numerics',
    tags: [
      'numerics',
      'beckers',
      'vandermonde',
      'u5',
      'mp5',
      'koren',
      'ssp-rk3',
      'coriolis-4th-order',
      'tartinville-1998',
      'rpe',
      'novelty',
      'hydrostatic-3d',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Beckers Vandermonde $n$-th Order 3D C-Grid Synthesis & Literature Novelty

Inspired by **Cushman-Roisin & Beckers (2011, Ch. 6 & Appendix C.2)**, SHEL \`v3.3.0\`–\`v3.4.0\` unifies arbitrary-order finite-volume advection and staggered Arakawa C-grid face interpolation from a single Rust source of truth (\`hydro3d.rs::beckers_face_reconstruct\`) across **3D hydrostatic** (\`advectionOrder3d: 1 | 2 | 3 | 5\`, \`coriolisOrder3d: 2 | 4\`), **2.5D two-layer baroclinic** (\`two_layer.rs\` \`beckers_u5\`), and **2D barotropic tracers** (\`tracer.rs\` \`koren_u3\` / \`mp5\`):

## 1. Unified Vandermonde Face Reconstruction & Physics-Split Operators

- **Exact Divergence-Free Advecting Velocities on $U/V$ Control Volumes**: Using the symmetric 2-point average ($\\mathcal{I}_x^{(2)} u, \\mathcal{I}_x^{(2)} v, \\mathcal{I}_x^{(2)} w$) guarantees $\\nabla_{3D}\\cdot\\mathbf{u}\\big|_U = \\frac{1}{2}(\\nabla_{3D}\\cdot\\mathbf{u}\\big|_{T_L} + \\nabla_{3D}\\cdot\\mathbf{u}\\big|_{T_R}) \\equiv 0$ identically.
- **Unlimited Odd-Order Advected Momentum (\`U3\`, \`U5\`)**:
  - \`n = 3\` (**U3**): $[-\\frac{1}{6}, \\frac{5}{6}, \\frac{1}{3}] = \\text{C4} + \\text{biharmonic hyper-dissipation}$
  - \`n = 5\` (**U5**): $[\\frac{1}{30}, -\\frac{13}{60}, \\frac{47}{60}, \\frac{9}{20}, -\\frac{1}{20}] = \\text{C6} + \\text{6th-order hyper-dissipation}$
  - Avoids TVD peak-clipping at frontal jets while intrinsically damping grid-scale $2\\Delta x$ noise with zero tunable viscosity.
- **Monotonicity-Preserving Tracers ($T, S$)**: **Koren/DST3FL** (\`n = 3\`) or **Suresh & Huynh (1997) MP5** (\`n = 5\`, preserves 5th-order accuracy even at smooth vortex crests while strictly preventing $S < 33.75\\text{ psu}$ undershoots).
- **Unsplit 3D Shu–Osher SSP-RK3**: Linearly stable on the imaginary axis up to $|\\omega\\Delta t| \\le \\sqrt{3} \\approx 1.732$, eliminating directional splitting distortion.
- **4th-Order Skew-Symmetric Kronecker Coriolis ($\\mathcal{I}_x^{(4)} \\otimes \\mathcal{I}_y^{(4)}$)**: Palindromic weights $[-\\frac{1}{16}, \\frac{9}{16}, \\frac{9}{16}, -\\frac{1}{16}]$ guarantee exact zero net Coriolis work in the interior while suppressing C-grid frontal softening and square-grid $m=4$ anisotropy.

## 2. 5-Way 144-Hour Tartinville (1998) Shootout (\`n = 1 → 5 + Cor4\`)

| Scheme | Avg \`KE\` | Avg \`APE_W\` | $\\Theta_W$ | $\\Delta\\mathrm{RPE}$ | $S_{\\min}$ | $u_{\\max}$ | $m_2/m_0$ | $m_4/m_0$ | Mode |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| \`n=1\` Upwind + Cor2 | 0.60 GJ | 5.70 GJ | 0.118 | 0.640 GJ | 34.258 | 3.3 cm/s | 0.023 | 0.062 | Mode 4 |
| \`n=2\` MC-TVD + RK3 + Cor2 | 1.24 GJ | 4.19 GJ | 0.318 | 0.162 GJ | 33.750 | 7.8 cm/s | 0.107 | 0.211 | Mode 4 |
| \`n=3\` U3/Koren + RK3 + Cor2 | 1.49 GJ | 4.52 GJ | 0.359 | 0.187 GJ | 33.790 | 8.6 cm/s | 0.147 | 0.187 | Mixed |
| \`n=5\` U5/MP5 + RK3 + Cor2 | 1.68 GJ | 4.46 GJ | 0.411 | 0.181 GJ | 33.783 | 10.7 cm/s | 0.168 | 0.130 | Mode 2 |
| **\`n=5\` U5/MP5 + RK3 + Cor4** | **1.69 GJ** | **4.61 GJ** | **0.404** | **0.132 GJ** | **33.752** | **12.7 cm/s** | **0.164** | **0.054** | **Pure Mode 2 (3.04×)** |

## 3. Literature Novelty & Attribution Boundary (Uncommon / Noteworthy)

- **Established classics (not novel individually)**: Odd-order upwind-biased decomposition \`U3 = C4 + biharmonic\` / \`U5 = C6 + 6th-order\` (**Shchepetkin & McWilliams 1998**, ROMS; **Wicker & Skamarock 2002**, WRF; **Cushman-Roisin & Beckers 2011**), **Koren (1993)** / MITgcm \`DST3FL\`, **Suresh & Huynh (1997) MP5**, **Shu & Osher (1988) SSP-RK3**, energy-conserving C-grid Coriolis (**Arakawa & Lamb 1981**; **Sadourny 1975**), and **Winters et al. (1995) / Ilıcak et al. (2012)** \`RPE\` mixing diagnostics.
- **What IS genuinely uncommon & noteworthy in SHEL \`v3.3.0\`–\`v3.4.0\`**:
  1. **No mainstream production 3D ocean model (\`ROMS\`, \`CROCO\`, \`MITgcm\`, \`NEMO\`, \`MOM6\`) natively combines all five operators out-of-the-box** (unified Vandermonde \`n = 1, 2, 3, 5\` physics-split unlimited \`U5\` momentum + \`MP5\` tracers on divergence-free 2-point advecting C-grid faces + unsplit 3D \`SSP-RK3\` + 4th-order skew-symmetric Kronecker Coriolis + live exact Winters \`RPE/APE\` telemetry).
  2. **No prior published study** evaluates this exact \`U5/MP5 + SSP-RK3 + Cor4 + Winters RPE\` constellation across $n = 1 \\to 5$ on the **Tartinville et al. (1998)** freshwater cylinder test case.
  3. **Concrete empirical finding**: Adding 4th-order skew-symmetric Kronecker Coriolis on top of \`U5/MP5\` **suppresses Cartesian square-grid $m=4$ imprinting by $2.4\\times$** (\`m4/m0: 0.130 → 0.054\`, yielding **$3.04\\times$ pure Mode-2 dominance** without any artificial mode-2 seed) while **cutting 144h irreversible diapycnal mixing $\\Delta\\mathrm{RPE}$ by an additional $27\\%$** (\`0.181 → 0.132 GJ\`, $4.85\\times$ below upwind) — all executing live inside a mixed-precision \`f64/f32\` CSR \`+simd128\` browser WebAssembly kernel.

## 4. \`v3.4.0\` Cross-Dimensional Unification & Interactive Lab Controls

- **2D Barotropic (\`tracer.rs\`)**: \`mp5\` (5th-order Suresh–Huynh MP5 + SSP-RK3) and \`koren_u3\` (3rd-order Koren/DST3FL + SSP-RK3) upgraded on **Von Kármán Sustained**, **Island Wake**, **Stommel Gyre**, and **Munk Double Gyre** (preserving \`4/4\` Octave golden parity untouched); **Coastal & Equatorial Kelvin** tighten \`asselinNu = 0.04\`.
- **2.5D Two-Layer (\`two_layer.rs\`)**: \`beckers_u5\` pairs unlimited \`U5\` advective-form momentum ($-\\nabla_H\\cdot(\\tilde{\\mathbf{u}}\\hat{u}^{(5)}) + u_c\\nabla_H\\cdot\\tilde{\\mathbf{u}}$) + \`MP5\` telescopic layer continuity ($\\le 10^{-13}$ volume conservation) + 4th-order Kronecker Coriolis inside SSP-RK3 across all 3 baroclinic presets (\`B4-1\`, \`B4-2\`, \`B4-3\`).
- **3D Baroclinic Presets**: **Verzicco (1997)** and **Mahdinia (2017)** upgraded to \`advectionOrder3d: 5, coriolisOrder3d: 4\` alongside **Tartinville (1998)**.
- **Interactive UI**: \`1. Model Builder\` exposes live \`advectionOrder3d\` (\`1 | 2 | 3 | 5\`) & \`coriolisOrder3d\` (\`2 | 4\`) toggles on 3D scenarios; \`3. C-Grid Stencil Lab\` adds a \`3D Baroclinic (Beckers & CSR)\` mode with SVG stencils, KaTeX proofs, and one-click \`Apply to Scenario\`; \`4. Lexicon\` includes full entries for \`algo-beckers-vandermonde\`, \`algo-kronecker-coriolis4\`, and \`recipe-divfree-uv-cv\`.

See [[science/hydrostatic-3d-papa-verzicco-mahdinia]], [[science/rpe-ape-baroclinic-energetics]], and [[numerics/arakawa-c-grid-staggering]].`,
  },

  {
    id: 'numerics/arakawa-c-grid-staggering',
    title: 'Arakawa C-Grid Staggering & Herzfeld NVOE Topology',
    category: 'numerics',
    tags: ['numerics', 'c-grid', 'arakawa', 'nvoe', 'staggering', 'discretization'],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Arakawa C-Grid Staggering & Herzfeld NVOE Topology

SHEL discretizes the shallow-water equations on an **Arakawa C-Grid**, placing scalar elevations and normal velocities at staggered locations to eliminate the 2$\\Delta x$ pressure-velocity checkerboard mode that plagues unstaggered A-grids.

## Variable Staggering

- **$T$-cells** $(i, j)$ — shape \`(ny, nx)\`: elevation $\\eta$, resting depth $d$, total depth $H = d + \\eta$, passive tracer $C$.
- **$U$-faces** $(i \\pm \\tfrac{1}{2}, j)$ — shape \`(ny, nx + 1)\`: zonal velocity $u$.
- **$V$-faces** $(i, j \\pm \\tfrac{1}{2})$ — shape \`(ny + 1, nx)\`: meridional velocity $v$.
- **$W$-corners** $(i \\pm \\tfrac{1}{2}, j \\pm \\tfrac{1}{2})$: relative vorticity $\\zeta$ and potential vorticity $q$.

## Compact 2-Point Stencils

Because $U$-faces sit directly between neighboring $T$-cells, both the pressure gradient and mass divergence take compact, centered 2-point forms:

$$\\left(\\frac{\\partial \\eta}{\\partial x}\\right)_{i+1/2,j} \\approx \\frac{\\eta_{i+1,j} - \\eta_{i,j}}{\\Delta x}, \\qquad \\left(\\frac{\\partial (Hu)}{\\partial x}\\right)_{i,j} \\approx \\frac{\\bar{H}_{i+1/2,j} u_{i+1/2,j} - \\bar{H}_{i-1/2,j} u_{i-1/2,j}}{\\Delta x}$$

Only the Coriolis cross-terms ($-fv$ on $U$-faces and $+fu$ on $V$-faces) require 4-point spatial averaging.

## Herzfeld (2008) NVOE Convention

SHEL uses **NVOE (Normal Velocity Outside of Elevation node)** with **zero external ghost halo**:
- \`u[:, 0]\` lies immediately outside West \`eta[:, 0]\`; \`u[:, nx]\` lies immediately outside East \`eta[:, nx - 1]\`.
- \`v[0, :]\` lies immediately outside South \`eta[0, :]\`; \`v[ny, :]\` lies immediately outside North \`eta[ny - 1, :]\`.
- All 2D arrays in WASM/Python are row-major \`(ny, nx)\` with \`j = 0\` South and \`i = 0\` West.

Inspect every interior, wall, and open-boundary stencil visually in [[tutorial/stencil-lab-space]], and read how NVOE interacts with open boundaries in [[numerics/open-boundary-conditions-flather-gwe]].`,
  },

  {
    id: 'numerics/leapfrog-and-robert-asselin',
    title: 'Leapfrog Time-Stepping, Robert–Asselin Filter & Unfiltered H_old Recipe',
    category: 'numerics',
    tags: ['numerics', 'leapfrog', 'robert-asselin', 'time-stepping', 'secret-recipe', 'rk2'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Leapfrog Time-Stepping & the Robert–Asselin Filter

SHEL’s canonical time integrator (\`leapfrog_asselin\`) advances $\\eta$, $u$, and $v$ with a 3-level centered leapfrog scheme:

$$\\psi^{n+1} = \\psi^{n-1} + 2\\Delta t \\, \\mathcal{F}(\\psi^n)$$

## Eliminating the Computational Mode

Centered leapfrog is second-order accurate and non-dissipative for pure gravity waves, making it ideal for energy-conserving ocean modeling. However, odd and even time levels can decouple into a sawtooth **computational mode** $(-1)^n$.

SHEL suppresses this splitting at the end of every step using the **Robert–Asselin (RA) time filter** (parameter \`asselinNu\` $= \\gamma$, default $0.1$):

$$\\tilde{\\psi}^n = \\psi^n + \\frac{\\gamma}{2}\\left(\\psi^{n-1} - 2\\psi^n + \\psi^{n+1}\\right)$$

## SHEL Secret Recipe: Why $H_{\\text{old}}$ Remains Unfiltered

In canonical SHEL (\`ComputeLeapfrog.m\` and \`src/wasm-engine/src/stepper.rs\`), the Robert–Asselin filter smooths $\\eta$, $u$, and $v$ before shifting them into \`*_old\`, whereas **$H_{\\text{old}}$ receives the raw, UNFILTERED $H^n = d + \\eta^n$**:

$$\\eta_{\\text{old}} \\leftarrow \\tilde{\\eta}^n, \\qquad H_{\\text{old}} \\leftarrow H^n = d + \\eta^n \\neq d + \\tilde{\\eta}^n$$

Filtering $H_{\\text{old}}$ alongside $\\eta_{\\text{old}}$ introduces an $\\mathcal{O}(\\gamma \\Delta t^2)$ drift in momentum denominators, viscosity, and wave phase speed, breaking machine-precision ($L_2 \\le 10^{-12}$) parity with the reference solver!

## When to Switch to \`rk2_heun\`

For strongly diffusive runs or sharp wetting-and-drying fronts ([[science/coastal-wetting-and-drying]]), you can switch \`builder.time\` to the two-stage **RK2 (Heun)** integrator, which has no computational mode. Also see [[numerics/cfl-stability-criterion]] and [[numerics/troubleshooting-blowups]].`,
  },

  {
    id: 'numerics/cfl-stability-criterion',
    title: 'CFL Stability Criterion: Gravity Waves, Diffusion & Coriolis Limits',
    category: 'numerics',
    tags: ['numerics', 'cfl', 'stability', 'timestep', 'courant', 'diffusion'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# CFL Stability Criterion & Timestep Selection

Explicit shallow-water solvers require information to propagate less than one grid cell per timestep. SHEL’s **CFL Guard** (\`builder.cfl-banner\`) continuously computes the fastest barotropic gravity-wave speed and checks your timestep $\\Delta t$.

## 1. 2D Gravity-Wave Courant Number

With maximum wave celerity $c_{\\max} = \\sqrt{g H_{\\max}}$ (including any initial elevation peak), the 2D gravity-wave CFL condition is:

$$\\mathrm{CFL} = c_{\\max}\\,\\Delta t\\sqrt{\\frac{1}{\\Delta x^2} + \\frac{1}{\\Delta y^2}} \\le 1$$

- **Safe Zone**: $\\mathrm{CFL} \\le 0.5$ (recommended for nonlinear advection, steep seamounts, and open boundaries).
- **Caution Zone**: $0.5 < \\mathrm{CFL} < 0.85$ (linear flat-bottom runs may survive, but strong currents $u$ add to $c_{\\max}$).
- **Danger Zone**: $\\mathrm{CFL} \\ge 0.85$ (imminent exponential blowup under leapfrog!).

## 2. Explicit Viscous Diffusion Limit

Horizontal Laplacian viscosity $\\nu \\nabla^2 \\mathbf{u}$ is evaluated at time level $n-1$ (forward-in-time over $2\\Delta t$ inside leapfrog) for stability, requiring:

$$\\frac{2\\Delta t\\,\\nu}{\\Delta x^2} + \\frac{2\\Delta t\\,\\nu}{\\Delta y^2} \\le \\frac{1}{2} \\quad\\Longrightarrow\\quad \\Delta t \\le \\frac{\\Delta x^2}{8\\nu} \\;\\;(\\Delta x = \\Delta y)$$

Notice the **quadratic scaling** $\\Delta t \\propto \\Delta x^2$: halving $\\Delta x$ tightens the viscous limit by $4\\times$!

## 3. Inertial (Coriolis) Limit

On a rotating plane, $|f|\\Delta t \\ll 1$ is almost always satisfied automatically since $f \\sim 10^{-4}\\text{ s}^{-1}$ and $\\Delta t \\sim 1\\text{--}30\\text{ s}$.

Balance diffusion stability against advection dispersion using [[numerics/numerical-vs-physical-viscosity-peclet]], and diagnose crashes with [[numerics/troubleshooting-blowups]].`,
  },

  {
    id: 'numerics/numerical-vs-physical-viscosity-peclet',
    title: 'Numerical vs. Physical Viscosity & the Grid Péclet Criterion',
    category: 'numerics',
    tags: ['numerics', 'viscosity', 'peclet', 'advection', 'dispersion', 'upwind', 'centered'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Numerical vs. Physical Viscosity & the Grid Péclet Number

Choosing the right horizontal viscosity $\\nu$ and advection scheme in \`builder.physics\` is the single most important craft skill in shallow-water modeling.

## Grid Péclet (Cell Reynolds) Number

The **grid Péclet number** measures the ratio of advective transport to explicit viscous diffusion across one grid cell:

$$\\mathrm{Pe} = \\frac{U\\,\\Delta x}{\\nu}$$

- **Centered Advection (\`centered_flux_matlab\`)**: Non-dissipative and energy-preserving, so it keeps vortices crisp—**but** when $\\mathrm{Pe} > 2$, steep velocity or tracer fronts can develop grid-scale $2\\Delta x$ dispersive wiggles. Adding modest physical viscosity $\\nu \\gtrsim \\frac{1}{2} U \\Delta x$ (or switching to biharmonic viscosity) damps $2\\Delta x$ noise cleanly without smearing large eddies.
- **First-Order Upwind (\`upwind_first\`)**: Monotonic and wiggle-free, because it implicitly adds **numerical viscosity**:

$$\\nu_{\\text{num}} \\approx \\frac{|u|\\,\\Delta x}{2}\\left(1 - \\frac{|u|\\Delta t}{\\Delta x}\\right)$$

Beware: if $\\nu_{\\text{num}}$ exceeds your physical $\\nu$, upwind diffusion will artificially damp eddies and erase potential vorticity filaments!

## Practical Tuning Recipe in SHEL

1. Estimate characteristic current speed $U$ (e.g., $0.2\\text{ m/s}$) and grid spacing $\\Delta x$ (e.g., $2000\\text{ m}$).
2. Target $\\mathrm{Pe} \\in [1, 4]$ with centered advection: $\\nu \\sim 50\\text{--}200\\text{ m}^2/\\text{s}$.
3. Verify the explicit viscous CFL bound $\\Delta t \\le \\Delta x^2 / (8\\nu)$ (see [[numerics/cfl-stability-criterion]]).
4. Compare centered vs. upwind runs interactively in [[tutorial/lesson-3-numerics-obc-peclet]].`,
  },

  {
    id: 'numerics/open-boundary-conditions-flather-gwe',
    title: 'Open Boundary Conditions: Flather Eastern Sign Erratum, GWE & NVOE Order',
    category: 'numerics',
    tags: [
      'numerics',
      'obc',
      'flather',
      'eastern',
      'sign',
      'gwe',
      'radiative',
      'nvoe',
      'secret-recipe',
      'erratum',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Open Boundary Conditions: Flather, Sommerfeld GWE & SHEL Secret Recipes

Open boundaries let internal gravity and Poincaré waves radiate cleanly out of a limited-area coastal model without reflecting back into the interior—while optionally letting external tides enter.

## 1. Mandatory NVOE Execution Order (Secret Recipe #2)

On SHEL’s Herzfeld NVOE C-grid ([[numerics/arakawa-c-grid-staggering]]), every open-boundary pass **must** follow this exact sequence:

1. **Zero Continuity on Open T-Ring (Secret Recipe #1)**: Interior continuity does **not** advance outer open boundary T-cells, so pre-OB $H^{n+1}_{\\text{bnd}} = H^{n-1}_{\\text{bnd}}$ during the interior momentum update.
2. **Water-Level Radiation (\`radiatelevel\` / GWE)**: Advance boundary $\\eta^{n+1}_{\\text{bnd}}$ using the 1D Sommerfeld gravity-wave equation with celerity $c = \\sqrt{g H^{n-1}}$.
3. **Refresh Total Depth Immediately**: Update $H^{n+1}_{\\text{bnd}} = \\eta^{n+1}_{\\text{bnd}} + d$ (unmasked!) before any momentum OBC executes.
4. **Normal & Tangential Momentum OBC**: Evaluate Flather (or Neumann) normal velocity and optional \`radiatetan\` tangential radiation using the freshly updated $\\eta^{n+1}$ and $H^{n+1}$.
5. **Corner Pass Order**: Pass 1 runs South/North (updating S/N edges + 4 corners); Pass 2 runs West/East and overwrites the 4 corner T-cells from un-mutated $\\eta^{n-1}, H^{n-1}$.

## 2. Flather Characteristic Sign & the 2026 / 2010 Eastern Boundary Erratum (Secret Recipe #3)

The **Flather (1976)** characteristic normal velocity condition is:

$$u_n^{n+1} = s_{\\text{side}}\\,m_{\\text{face}}\\sqrt{\\frac{g}{H^{n+1}_{\\text{bnd}}}}\\left(\\eta^{n+1}_{\\text{bnd}} - \\eta_{\\text{ext}}\\right) + u_{\\text{ext}}$$

where the outward normal sign vector $s_{\\text{side}}$ is **strictly**:
- **East boundary**: $s_{\\text{East}} = +1 \\implies u^{n+1}_{\\text{East}} = +\\sqrt{\\frac{g}{H^{n+1}}}(\\eta^{n+1} - \\eta_{\\text{ext}})$
- **West boundary**: $s_{\\text{West}} = -1 \\implies u^{n+1}_{\\text{West}} = -\\sqrt{\\frac{g}{H^{n+1}}}(\\eta^{n+1} - \\eta_{\\text{ext}})$
- **North boundary**: $s_{\\text{North}} = +1 \\implies v^{n+1}_{\\text{North}} = +\\sqrt{\\frac{g}{H^{n+1}}}(\\eta^{n+1} - \\eta_{\\text{ext}})$
- **South boundary**: $s_{\\text{South}} = -1 \\implies v^{n+1}_{\\text{South}} = -\\sqrt{\\frac{g}{H^{n+1}}}(\\eta^{n+1} - \\eta_{\\text{ext}})$

> **Critical Erratum**: The 2010 thesis report (\`swe-report.tex\`) famously misprinted a **minus sign** on the **Eastern Flather boundary**, and \`ComputeOB_U.m\` had swapped East/West comments! Physically, a positive elevation crest ($\\eta > 0$) exiting the **East** edge must carry fluid in the $+x$ direction ($u_{\\text{East}} > 0$, i.e. $+\\sqrt{g/H}$). Flipping the Eastern Flather sign injects energy instead of radiating it and causes immediate runaway blowup!

Verify all four signs visually in [[tutorial/stencil-lab-space]], test tidal forcing in [[science/tidal-forcing-and-shoaling]], and practice in [[tutorial/lesson-3-numerics-obc-peclet]].`,
  },

  {
    id: 'numerics/troubleshooting-blowups',
    title: 'Troubleshooting Blowups: NaN, Checkerboards & Energy Spikes',
    category: 'numerics',
    tags: ['numerics', 'debugging', 'blowup', 'nan', 'instability', 'troubleshooting', 'cfl'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Troubleshooting Simulation Blowups & Numerical Artifacts

If the Live Lab status turns **unstable** or energy in \`telemetry.charts\` explodes exponentially, diagnose the root cause systematically using this checklist:

## 1. Gravity-Wave CFL Violation
- **Symptom**: Rapid grid-scale checkerboard blowing up across the deepest part of the basin within 10–50 steps.
- **Fix**: Check \`builder.cfl-banner\` and cut \`dt\` in half so $\\mathrm{CFL} \\le 0.45$ (see [[numerics/cfl-stability-criterion]]).

## 2. Viscous Diffusion CFL Violation
- **Symptom**: High-frequency oscillations exploding immediately even when gravity-wave $\\mathrm{CFL} < 0.3$.
- **Fix**: Check $\\nu \\Delta t / \\Delta x^2 < 0.125$. Lower $\\nu$ or decrease $\\Delta t$, especially after refining $\\Delta x$ (see [[numerics/numerical-vs-physical-viscosity-peclet]]).

## 3. Steep Bathymetry or Negative Total Depth ($H \\le 0$)
- **Symptom**: Instant \`NaN\` along a beach, island shore, or sharp seamount peak.
- **Fix**: Enable **Wetting & Drying** (\`builder.wetdry\`) with $h_{\\text{dry}} \\ge 0.05\\text{ m}$ and drag ramping, or smooth single-cell bathymetry spikes in \`builder.sculptor\` (see [[science/coastal-wetting-and-drying]]).

## 4. Open-Boundary Energy Injection or Corner Noise
- **Symptom**: Energy grows from a single edge or corner of the 2D map.
- **Fix**:
  - Enable a 4–6 cell **Sponge layer** ($\\gamma \\approx 0.05$) in \`builder.obc-compass\`.
  - Verify bathymetry is flat across the outer 2–3 boundary cells so wave speed $c = \\sqrt{gH}$ is well-posed for Flather/GWE radiation (see [[numerics/open-boundary-conditions-flather-gwe]]).

## 5. Leapfrog Time-Splitting
- **Symptom**: Step-to-step alternating oscillation in \`telemetry.charts\`.
- **Fix**: Ensure Robert–Asselin $\\nu_{\\text{RA}} \\in [0.05, 0.15]$ or switch to \`rk2_heun\` (see [[numerics/leapfrog-and-robert-asselin]]).`,
  },

  // =========================================================================
  // TRACK 4: INTERACTIVE CURRICULUM LESSONS (4 notes, tag: 'curriculum')
  // =========================================================================
  {
    id: 'tutorial/lesson-1-site-tour',
    title: 'Lesson 1: Interactive Tour of the SHEL WASM Laboratory',
    category: 'tutorial',
    tags: ['curriculum', 'lesson', 'beginner', 'tour', 'spotlight', 'onboarding'],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Lesson 1: Interactive Tour of the SHEL WASM Laboratory

**Level:** Beginner · **Estimated time:** 5 minutes  
**Prerequisites:** None · **Reference:** [[tutorial/welcome-and-navigation]]

## Learning Objectives
1. Navigate all four SHEL spaces and understand how each contributes to a scientific workflow.
2. Launch a built-in preset and observe live 2D/3D fluid evolution.
3. Place a virtual mooring probe and inspect energy diagnostics.

## Guided Interactive Steps (AI Spotlight Script)

1. **Inspect Model Builder** — Navigate to \`nav.tab.builder\` and spotlight \`builder.presets\`. Load **IC-B: Gaussian Surface Wave**.
2. **Check the CFL Guard** — Spotlight \`builder.cfl-banner\`. Confirm the gravity-wave CFL is green ($< 0.5$) and note the computed Rossby radius $R_d$.
3. **Launch Live Lab** — Click \`builder.launch\` to jump to \`nav.tab.telemetry\`.
4. **Dual 2D/3D Exploration** — Spotlight \`telemetry.transport\`, press Play for ~150 steps, then inspect \`telemetry.map2d\` (set \`telemetry.map2d.field\` to vorticity) alongside \`telemetry.surface3d\`.
5. **Drop a Mooring Probe** — Spotlight \`telemetry.probes\` and add a probe near the domain center to record $\\eta(t)$ oscillations.
6. **Peek Under the Hood** — Visit \`nav.tab.stencil\` (\`stencil.canvas\`) and \`nav.tab.lexicon\` (\`lexicon.search\`) to see the exact discrete math behind what just ran.

## Self-Check
- Why did the initial sea-surface bump split into an outward-traveling wave ring and a lingering central eddy? Continue to [[tutorial/lesson-2-geostrophic-adjustment]] to quantify it!`,
  },

  {
    id: 'tutorial/lesson-2-geostrophic-adjustment',
    title: 'Lesson 2: Geostrophic Adjustment, Rossby Radius & Okubo–Weiss',
    category: 'tutorial',
    tags: ['curriculum', 'lesson', 'geostrophic', 'coriolis', 'rossby-radius', 'okubo-weiss'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Lesson 2: Geostrophic Adjustment & Vortex Coherence

**Level:** Intermediate · **Estimated time:** 12 minutes  
**Science Background:** [[science/geostrophic-adjustment-rossby-radius]], [[science/potential-vorticity-conservation]], [[science/okubo-weiss-vortex-strain]]

## Hypothesis
Increasing Coriolis frequency $f_0$ shrinks the Rossby deformation radius $R_d = \\sqrt{gH}/|f_0|$, trapping a larger fraction of the initial Gaussian bump's potential energy inside a coherent anticyclonic vortex rather than radiating it away as Poincaré waves.

## Hands-On Procedure

1. **Baseline Run ($f_0 = 0$, Non-Rotating)**:
   - In \`builder.presets\`, load **IC-B: Gaussian Surface Wave**.
   - In \`builder.physics\`, temporarily disable Coriolis ($f_0 = 0$).
   - Launch (\`builder.launch\`), run 400 steps in \`telemetry.transport\`, and record final \`totalEnergy\` in \`telemetry.charts\`. Almost 100% of energy radiates out!
2. **Rotating Run ($f_0 = 1.0 \\times 10^{-4}\\text{ s}^{-1}$)**:
   - Re-enable Coriolis in \`builder.physics\` and note $R_d$ in \`builder.cfl-banner\`.
   - Run 400 steps. Observe velocity quivers (\`telemetry.map2d.overlays\`) circulating **clockwise** around the surviving central high.
3. **Vortex Core vs. Strain Ring**:
   - Switch \`telemetry.map2d.field\` to **Okubo–Weiss ($W$)** and \`telemetry.surface3d.field\` to **Tracer ($C$)**.
   - Confirm the negative-$W$ elliptic core traps the rotating eddy while positive-$W$ rings shear tracer filaments.
4. **Log Your Findings**:
   - Save an Experiment Note in your Second Brain comparing trapped energy fractions for $f_0 = 0$, $10^{-4}$, and $2 \\times 10^{-4}\\text{ s}^{-1}$.

Next up: master boundary physics and numerical dissipation in [[tutorial/lesson-3-numerics-obc-peclet]].`,
  },

  {
    id: 'tutorial/lesson-3-numerics-obc-peclet',
    title: 'Lesson 3: Numerical Craft — Open Boundaries, Flather Signs & Péclet Tuning',
    category: 'tutorial',
    tags: ['curriculum', 'lesson', 'numerics', 'flather', 'obc', 'peclet', 'viscosity'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Lesson 3: Numerical Craft — Open Boundaries & Péclet Tuning

**Level:** Intermediate–Advanced · **Estimated time:** 15 minutes  
**Technical References:** [[numerics/open-boundary-conditions-flather-gwe]], [[numerics/numerical-vs-physical-viscosity-peclet]], [[numerics/cfl-stability-criterion]]

## Learning Objectives
1. Quantify boundary reflection differences between closed walls, radiative GWE, and Flather characteristic OBCs.
2. Inspect the exact Eastern Flather $+\\sqrt{g/H}$ stencil sign in the Stencil Lab.
3. Compare centered advection vs. upwind advection across low and high grid Péclet numbers.

## Hands-On Procedure

### Part A — Boundary Reflection Shootout
1. Open \`nav.tab.stencil\`, choose \`momentum_u\` (\`stencil.equation\`), **Open East** (\`stencil.topology\`), and \`flather\` (\`stencil.bc-scheme\`). Confirm the $+\\sqrt{g/H}$ outward sign in \`stencil.formula\`.
2. In \`builder.obc-compass\`, run the same Gaussian pulse with:
   - Run 1: All 4 edges \`closed_noslip\` → energy stays conserved as waves bounce forever.
   - Run 2: All 4 edges \`flather\` → wave ring exits cleanly with minimal reflection in \`telemetry.charts\`.
3. Add a mooring probe (\`telemetry.probes\`) 5 cells from the East boundary to compare reflected amplitude directly.

### Part B — Péclet Number & Tracer Filamentation
1. In \`builder.physics\`, set \`centered_flux_matlab\` with $\\nu = 5\\text{ m}^2/\\text{s}$ (high $\\mathrm{Pe}$) vs. $\\nu = 100\\text{ m}^2/\\text{s}$ (moderate $\\mathrm{Pe}$).
2. Switch advection to \`upwind_first\` and notice how implicit numerical viscosity blurs the tracer edge and damps small-scale vorticity.

Ready to design an original ocean scenario? Proceed to [[tutorial/lesson-4-build-your-own-model]].`,
  },

  {
    id: 'tutorial/lesson-4-build-your-own-model',
    title: 'Lesson 4: Capstone — Build, Validate & Export Your Own Coastal Model',
    category: 'tutorial',
    tags: ['curriculum', 'lesson', 'capstone', 'workflow', 'bathymetry', 'tides', 'export'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Lesson 4: Capstone — Build Your Own Coastal Ocean Model

**Level:** Applied Capstone · **Estimated time:** 20 minutes  
**Workflow Guide:** [[tutorial/use-case-modeling-workflow]], [[tutorial/data-extraction-guide]]

## Mission

Design an original coastal basin experiment from scratch, validate its physical and numerical stability, diagnose its dynamics, and export a complete reproducible research package.

## Choose One Capstone Prompt (or Invent Your Own)

1. **Tidal Shoaling Over a Sculpted Shelf & Canyon**:
   - Use \`builder.sculptor\` to carve a submarine canyon cutting across a continental shelf.
   - Drive an $M_2$ harmonic tide ($T = 44{,}714\\text{ s}$, $A = 0.4\\text{ m}$) on the West Flather boundary (\`builder.obc-compass\`), with closed East coast and wetting & drying enabled (\`builder.wetdry\`).
   - Measure shoaling amplification with two mooring probes (\`telemetry.probes\`) and compare against Green’s Law ([[science/tidal-forcing-and-shoaling]]).
2. **Wind-Driven Coastal Upwelling / Storm Surge**:
   - Enable steady onshore wind in \`builder.physics\` with quadratic log-law bottom drag ([[science/wind-setup-and-bottom-drag]]).
   - Slice a cross-shore 1D transect (\`telemetry.transect\`) to measure steady sea-surface tilt $\\partial \\eta / \\partial x$.

## Capstone Completion Checklist

- [ ] CFL validated green in \`builder.cfl-banner\` ([[numerics/cfl-stability-criterion]]).
- [ ] Simulation ran smoothly without blowup ([[numerics/troubleshooting-blowups]]).
- [ ] At least two mooring probes and one 1D transect analyzed in [[tutorial/live-lab-space]].
- [ ] Structured Experiment Note logged in Second Brain with your \`#scenario=\` link (\`nav.share\`).
- [ ] Data exported via \`telemetry.export\` and notebook backed up as Obsidian Markdown ([[tutorial/data-extraction-guide]]).`,
  },
  {
    id: 'science/gfd-atlas-waves-vortices-and-stratified-regimes',
    title: 'GFD Experiment Atlas: 35 Curated Barotropic, 2.5D & 3D Benchmarks',
    category: 'science',
    tags: ['atlas', 'rossby', 'matsuno-gill', 'taylor', 'upwelling', 'lock-exchange', 'dome', 'plume', 'internal-tide'],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# GFD Experiment Atlas (v4.0 — 35 Curated Experiments)

The **0. Experiment Atlas** workspace (\`nav.tab.atlas\`) organizes all 35 SHEL benchmarks by dimensionality (\`1D\`, \`2D\`, \`2.5D\`, \`3D\`) and physical topic, with scientific thumbnails and explicit **What This Teaches** notes.

## Wave 9 Tier 1 & Tier 2 Benchmark Additions (14 New Presets)

### 2D Rotating Waves, Vortices & Non-Hydrostatic Solitons
1. **Planetary Rossby Waves & $\\beta$-Drift** (\`w9-planetary-rossby\`): Westward eddy migration at $c_R \\approx -\\beta R_d^2$ with dispersive planetary wake.
2. **Matsuno–Gill Equatorial Split** (\`w9-matsuno-gill\`): Localized equatorial pulse splitting into an eastward Kelvin tongue ($+c$) and twin symmetric westward $n=1$ Rossby gyres ($-c/3$).
3. **Taylor's Rotating Gulf & Amphidromic Point** (\`w9-taylor-amphidrome\`): Incident and reflected $M_2$ Kelvin waves creating a cyclonic rotary amphidromic node.
4. **Topographic Rossby / Shelf Waves** (\`w9-topographic-rossby\`): Pure $f$-plane ($\\beta=0$) sloping shelf generating topographic $\\beta_T = (f_0/H)\\partial H/\\partial y$.
5. **Barotropic Kelvin–Helmholtz Bickley Jet** (\`w9-bickley-kh-jet\`): Inflectional $\\operatorname{sech}^2$ jet rolling up into cat's-eye vortices with \`MP5\` dye.
6. **Co-Rotating Vortex Merger (Fujiwhara)** (\`w9-vortex-merger\`): Like-sign eddies below $d/R \\approx 3.3$ spiraling into a merged core (2D inverse energy cascade).
7. **KdV Solitary Wave** (\`w9-boussinesq-soliton\`): Weakly non-hydrostatic Peregrine Boussinesq dispersion balancing nonlinear steepening. See [[numerics/peregrine-boussinesq-kdv-dispersion]].

### 3D Stratified Shelf, Plumes, Overflows & Internal Tides
8. **3D Coastal Upwelling** (\`w9-coastal-upwelling\`): Offshore Ekman transport shoaling cold deep water onto the shelf with GOTM $k\\text{–}\\varepsilon$.
9. **3D Lock-Exchange (Ilıcak 2012 RPE)** (\`w9-lock-exchange-ilicak\`): Zero-diffusivity gravity-current benchmark comparing Winters $\\Delta\\mathrm{RPE}$ across Beckers orders $n=1,2,3,5$.
10. **3D Ekman Pumping** (\`w9-ekman-pumping\`): Wind-stress curl suction $w_E = \\operatorname{curl}(\\boldsymbol{\\tau})/(\\rho_0 f_0)$ doming the deep pycnocline.
11. **DOME Dense-Water Overflow** (\`w9-dome-overflow\`): Rotating downslope gravity current (Legg 2006, Nof speed $g's/f_0$).
12. **3D Coastal Buoyant River Plume** (\`w9-river-plume-yankovsky\`): Anticyclonic bulge + right-turning coast-trapped current driven by 3D freshwater river inflow.
13. **3D Estuarine Salt Wedge (SIPS)** (\`w9-estuarine-salt-wedge\`): Gravitational exchange flow + $M_2$ tidal straining.
14. **3D Internal Tide Ridge** (\`w9-internal-tide-ridge\`): Barotropic-to-baroclinic $M_2$ tidal conversion over a 240 m submarine ridge.`,
  },
  {
    id: 'numerics/peregrine-boussinesq-kdv-dispersion',
    title: 'Peregrine (1967) Weakly Non-Hydrostatic Boussinesq Dispersion',
    category: 'numerics',
    tags: ['boussinesq', 'kdv', 'soliton', 'dispersion', 'thomas-algorithm', 'non-hydrostatic'],
    source: 'seed',
    pinned: false,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Peregrine (1967) Weakly Non-Hydrostatic Boussinesq Dispersion

Classical shallow-water equations assume strictly hydrostatic pressure ($p = \\rho g(\\eta - z)$), causing finite-amplitude waves to steepen indefinitely into shock bores.

## Dispersive Momentum Operator

Enabling \`physics.boussinesqDispersion = true\` applies Peregrine's (1967) depth-averaged non-hydrostatic vertical acceleration operator to the explicit momentum tendencies inside \`leapfrog_asselin\` and both stages of \`rk2_heun\`:

$$\\left(1 - \\frac{H_u^2}{3}\\frac{\\partial^2}{\\partial x^2}\\right)\\frac{\\partial u}{\\partial t} = \\mathrm{RHS}_u^{\\text{SWE}}, \\qquad \\left(1 - \\frac{H_v^2}{3}\\frac{\\partial^2}{\\partial y^2}\\right)\\frac{\\partial v}{\\partial t} = \\mathrm{RHS}_v^{\\text{SWE}}$$

## Numerical Secret Recipe (\`stepper.rs\`)

- Each row/column wet segment forms a **symmetric positive-definite (SPD)** tridiagonal system with diagonal $1 + \\frac{2H^2}{3\\Delta x^2}$ and off-diagonals $-\\frac{H^2}{3\\Delta x^2}$.
- Solved in $O(N_x N_y)$ via the direct Thomas algorithm with zero pivoting and zero overhead when disabled.
- Balances nonlinear steepening ($u\\partial_x u$) on the **KdV Solitary Wave** preset (\`w9-boussinesq-soliton\`) so $\\eta = A\\operatorname{sech}^2(\\kappa(x - x_0 - c_s t))$ travels coherently. See [[science/gfd-atlas-waves-vortices-and-stratified-regimes]].`,
  },
  {
    id: 'numerics/nonhydrostatic-3d-poisson-line-pcg',
    title: 'Full 3D/2DV Non-Hydrostatic Solver (Marshall 1997 Line-PCG)',
    category: 'numerics',
    tags: ['non-hydrostatic', 'poisson', 'line-pcg', 'lock-exchange', 'kelvin-helmholtz', 'mitgcm'],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Full 3D/2DV Non-Hydrostatic Pressure-Projection Solver

When $\\Delta x \\sim \\Delta z$ (e.g., high-resolution 2DV lock-exchange tanks or steep internal wave breaking), the hydrostatic approximation drops $Dw/Dt$ and produces unphysical grid-scale $2\\Delta x$ vertical chimneys instead of rolling Kelvin–Helmholtz billows.

## Marshall et al. (1997) Pressure Split ($p = p_h + q$)

Enabling \`stage2.nonHydrostatic = true\` activates SHEL's full 3D/2DV fractional-step solver in \`hydro3d.rs\`:
1. **Prognostic $w^*$:** Advances vertical face velocity $w_{k+1/2}$ via Beckers \`U5\` unsplit 3D \`SSP-RK3\` + horizontal Laplacian + SPD 1D implicit Thomas vertical viscosity.
2. **Exact Symmetric Finite-Volume 3D Poisson Solve:** Solves $A\\phi = -\\nabla_{3D}\\cdot\\mathbf{u}^*$ ($\\phi = (\\Delta t/\\rho_0)q$) using a cache-local **vertical-line-preconditioned Conjugate Gradient (Line-PCG)** solver (\`NhCellStencil\`, zero per-step heap allocations) that removes $\\Delta z \\ll \\Delta x$ stiffness in one Thomas sweep per iteration.
3. **Exact 3D Projection:** Updates $(u,v,w)^{n+1} = (u^*,v^*,w^*) - \\nabla_{3D}\\phi$, maintaining $|\\nabla_{3D}\\cdot\\mathbf{u}|_\\infty < 10^{-5}\\text{ s}^{-1}$ and global salt conservation $\\sim 5\\times 10^{-10}$.

Try the **2DV Non-Hydrostatic Lock-Exchange (288×88 K–H Billows)** preset (\`w9-lock-exchange-kh-nonhydrostatic\`, \`288×1×88\`, Δx = 0.25 m, Δz = 0.114 m) or the 5 new Wave 10 Non-Hydrostatic & Rotating Capstone presets (**Deep Ocean Convection Plumes**, **Internal Solitary Wave Fission & Shoaling Bolus**, **Sill Lee Waves & Hydraulic Jump**, **Holmboe Shear Instability**, **Symmetric Instability**, **3D Taylor–Proudman Column**, **3D Eady Baroclinic Channel**, **2D Turbulence & Rhines Zonal Jets** — 44 curated presets total). Use **Save Preset** in Live Lab to snapshot your own run with a live 2D/2DV PNG thumbnail and editable *"What This Experiment Teaches..."* metadata, or click **MOHID .zip** to export any model as a runnable MOHID Water project archive. See [[science/gfd-atlas-waves-vortices-and-stratified-regimes]], [[science/rpe-ape-baroclinic-energetics]], and [[science/dimensional-analysis-similitude-and-gfd-numbers]].`,
  },
  {
    id: 'science/dimensional-analysis-similitude-and-gfd-numbers',
    title: 'Dimensional Analysis, Similitude Theory & Vaschy–Buckingham Π-Theorem',
    category: 'science',
    tags: [
      'vaschy-buckingham',
      'similitude',
      'dimensional-analysis',
      'reynolds',
      'burger',
      'mach',
      'rossby',
      'froude',
      'ekman',
      'richardson',
      'peclet',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Dimensional Analysis, Similitude Theory & Vaschy–Buckingham Π-Theorem

Every physical simulation in SHEL—from a 10 m lab lock-exchange tank to a 3,200 km subtropical gyre—is governed by the same dimensionless force ratios predicted by the **Vaschy–Buckingham $\\Pi$-Theorem** (Vaschy 1892; Buckingham 1914).

## 1. The Vaschy–Buckingham $\\Pi$-Theorem

If a dimensionally homogeneous physical law relates $n$ physical variables $(q_1, \\dots, q_n)$ expressed in $r$ independent fundamental dimensions ($M, L, T, \\Theta$), it can always be collapsed to $k = n - r$ independent dimensionless groups $\\Pi_1, \\dots, \\Pi_k$:

$$f(q_1, q_2, \\dots, q_n) = 0 \\iff \\Phi(\\Pi_1, \\Pi_2, \\dots, \\Pi_{n-r}) = 0$$

For rotating, stratified, viscous Boussinesq geophysical flow with $n = 8$ scales $(U, L, H, f_0, N, \\nu, K, g)$ and $r = 2$ independent kinematic dimensions $(L, T)$, exactly $k = 6$ independent $\\Pi$-groups completely determine the dynamical regime.

## 2. Similitude Theory (Geometric, Kinematic & Dynamic)

Two flows at different physical scales (e.g., a rotating tank model and a real ocean basin) exhibit identical dimensionless dynamics when they satisfy three nested conditions:
1. **Geometric Similitude:** Identical shape ratios and aspect ratio $\\delta = H/L$.
2. **Kinematic Similitude:** Geometrically similar streamlines and velocity/period ratios (e.g., Strouhal number $\\mathrm{St} = f_{\\text{shed}} D / U_0$).
3. **Dynamic Similitude:** Identical values of every active governing $\\Pi$-group ($\\mathrm{Re}, \\mathrm{Ro}, \\mathrm{Bu}, \\mathrm{Fr}, \\mathrm{Ek}, \\mathrm{Ri}, \\mathrm{Pe}, \\delta$).

## 3. Canonical GFD Dimensionless Numbers Computed Live in SHEL

| Number | Formula | Physical Ratio | Regime Thresholds |
| :--- | :--- | :--- | :--- |
| **Reynolds ($\\mathrm{Re}$)** | $UL/\\nu$ | Inertia / Viscosity | $\\mathrm{Re} < 47$ laminar wake; $47 \\le \\mathrm{Re} \\lesssim 250$ Von Kármán street; $\\mathrm{Re} \\gg 10^3$ turbulent |
| **Rossby ($\\mathrm{Ro}$)** | $U/(|f_0|L)$ | Inertia / Coriolis | $\\mathrm{Ro} \\ll 1$ geostrophic balance; $\\mathrm{Ro} \\sim O(1)$ ageostrophic/cyclostrophic |
| **Burger ($\\mathrm{Bu}$)** | $(R_d/L)^2 = (NH/(f_0 L))^2$ | Stratification / Rotation | $\\mathrm{Bu} \\ll 1$ rotation-trapped; $\\mathrm{Bu} \\sim 0.7$ baroclinic $m=2$ splitting; $\\mathrm{Bu} \\gg 1$ gravity-wave dominated |
| **Froude ($\\mathrm{Fr}, \\mathrm{Fr}_t$)** | $U/\\sqrt{gH}$, $U/(N h_m)$ | Flow / Wave Speed ($\\mathrm{Ma}_{\\text{sw}}$) | $\\mathrm{Fr} < 1$ subcritical; $\\mathrm{Fr} > 1$ supercritical jump; $\\mathrm{Fr}_t \\approx 0.6$ sill lee waves |
| **Mach ($\\mathrm{Ma}$)** | $U/c_s$ ($c_s \\approx 1500\\text{ m/s}$) | Flow / Sound Speed | $\\mathrm{Ma} \\ll 0.3$ ($\\sim 10^{-4}$ in oceans) confirms incompressible Boussinesq validity |
| **Ekman ($\\mathrm{Ek}$)** | $\\nu_V/(|f_0|H^2)$ | Viscous Friction / Coriolis | $\\mathrm{Ek} \\ll 1$ thin Ekman layer $\\delta_E = H\\sqrt{2\\,\\mathrm{Ek}_V}$ |
| **Richardson ($\\mathrm{Ri}$)** | $N^2 / (\\partial u/\\partial z)^2$ | Buoyancy / Vertical Shear | $\\mathrm{Ri}_g < 1/4$ (Miles–Howard) Kelvin–Helmholtz billows; $\\mathrm{Ri}_b < 1$ Symmetric Instability |
| **Péclet ($\\mathrm{Pe}$)** | $UL/K$ (grid $\\mathrm{Pe}_\\Delta = U\\Delta x/K$) | Advection / Diffusion | $\\mathrm{Pe}_\\Delta > 2$ triggers oscillations in centered schemes (use Beckers \`U5\`/\`MP5\`) |
| **Aspect Ratio ($\\delta$)** | $H/L$ | Depth / Horizontal Scale | $\\delta^2 \\ll 1$ hydrostatic; $\\delta \\sim O(0.1\\text{–}1)$ requires non-hydrostatic Line-PCG |

## 4. Exploring Regimes Interactively in SHEL

- **Model Builder → Critical GFD Controls:** Every preset (and any custom model) dynamically exposes 2–4 critical sliders—such as direct **Reynolds Number ($\\mathrm{Re}$)** on Von Kármán Street, **Planetary $\\beta$ & Drag $r$** on Stommel Gyre, **Coriolis $f_0$ & $\\Delta S$/$\\Delta T$** (controlling $\\mathrm{Bu}$ and $R_{d1}$) on 3D vortices, and **Inflow $U_0$** (controlling $\\mathrm{Fr}_t$) on 2DV Sill Lee Waves.
- **Live Lab → Analysis → GFD Scales:** Inspect the full Vaschy–Buckingham $\\Pi$-group matrix and click any badge to open its KaTeX definition in the Lexicon. See [[science/geostrophic-adjustment-rossby-radius]] and [[numerics/numerical-vs-physical-viscosity-peclet]].`,
  },
  {
    id: 'tutorial/enkf-for-beginners',
    title: 'EnKF Data Assimilation for Beginners (DA / Adjoint Studio)',
    category: 'tutorial',
    tags: [
      'enkf',
      'data-assimilation',
      'osse',
      'kalman-filter',
      'gaspari-cohn',
      'localization',
      'inflation',
      'tutorial',
      'inverse-gfd',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# EnKF Data Assimilation for Beginners

Welcome to **Data Assimilation (DA)**! If you have ever wondered how weather and ocean centers turn a handful of noisy buoys and satellite passes into a complete 3D map of currents and waves, the **Ensemble Kalman Filter (EnKF)** is the workhorse behind modern operational forecasting.

Open **Tools → DA / Adjoint** in SHEL to run a live **Observing System Simulation Experiment (OSSE)** directly in your browser.

## 1. The Core Intuition (No PhD Required)

Imagine you want to track a storm-surge eddy, but:
1. Your **model forecast** starts from the wrong initial position (a "Free Run" drifts away from reality).
2. Your **observations** (sparse mooring buoys or a narrow satellite altimetry swath) only measure sea-surface height $\\eta$ at a few pixels, with measurement noise $\\sigma_{\\text{obs}}$.

How do you blend a *complete-but-imperfect model* with *sparse-but-real observations*?
- Run **$N$ parallel copies** of the shallow-water model (an **ensemble** of $N = 10\\text{–}40$ members), each perturbed slightly.
- Where the ensemble members **agree**, the model is confident. Where they **spread apart**, the model is uncertain — so it should trust the observation more!

## 2. The 5-Step EnKF Cycle

1. **Forecast:** Advance all $N$ ensemble members $\\mathbf{x}_k^f$ forward with the C-grid SWE solver ([[science/shallow-water-equations]]).
2. **Sample Covariance:** Compute the ensemble mean $\\bar{\\mathbf{x}}^f$ and flow-dependent error covariance:
   $$\\mathbf{P}^f = \\frac{1}{N-1}\\sum_{k=1}^N (\\mathbf{x}_k^f - \\bar{\\mathbf{x}}^f)(\\mathbf{x}_k^f - \\bar{\\mathbf{x}}^f)^T$$
3. **Innovation (Surprise):** Compare observation $y$ against what each member predicted at the buoy/satellite location:
   $$d_k = (y + \\epsilon_k) - H\\mathbf{x}_k^f, \\qquad \\epsilon_k \\sim \\mathcal{N}(0, R)$$
4. **Kalman Gain (Optimal Blending Weight):**
   $$\\mathbf{K} = (\\boldsymbol{\\rho}_{\\mathrm{GC}} \\circ \\mathbf{P}^f) H^T \\left(H (\\boldsymbol{\\rho}_{\\mathrm{GC}} \\circ \\mathbf{P}^f) H^T + R\\right)^{-1}$$
   - If model spread $P^f \\gg R$ (noisy model, accurate buoy) $\\Rightarrow K \\to 1$ (trust the buoy).
   - If $P^f \\ll R$ (confident model, noisy buoy) $\\Rightarrow K \\to 0$ (trust the model).
5. **Cross-Variate Analysis Update:**
   $$\\mathbf{x}_k^a = \\mathbf{x}_k^f + \\mathbf{K}\\,d_k$$
   Because $\\mathbf{P}^f$ contains cross-correlations between $\\eta$ and $(u, v)$, assimilating **only sea-surface height $\\eta$** automatically corrects the **unobserved velocity field $(u, v)$** via geostrophic and wave-phase physics!

## 3. Two Crucial Safety Knobs: Localization & Inflation

- **Gaspari–Cohn Localization ($L_{\\mathrm{loc}}$):** With a small ensemble ($N \\approx 20$), distant grid cells can accidentally correlate by pure random chance. Multiplying $\\mathbf{P}^f$ by the smooth compact-support bell $\\rho_{\\mathrm{GC}}(r/L_{\\mathrm{loc}})$ zeroes correlations beyond $r = 2 L_{\\mathrm{loc}}$.
- **Multiplicative Inflation ($\\alpha_{\\mathrm{infl}}$):** Finite ensembles lose spread too quickly and become overconfident ("filter divergence"). Stretching anomalies by $\\sqrt{1 + \\alpha_{\\mathrm{infl}}}$ keeps the filter receptive to new data.

## 4. Hands-On Experiments in SHEL's \`DA / Adjoint\` Studio

1. **Baseline OSSE:** Click **Play** in \`EnKF OSSE\` mode and watch **EnKF RMSE** drop 60–85% below **Free Run RMSE**, while **Unobs u RMSE** falls even though no current meters exist!
2. **Switch to Satellite Swath:** Toggle \`Observation Network → Satellite Swath\` to watch a sweeping SWOT/Jason altimeter track repair the whole basin.
3. **Break Localization:** Drag $L_{\\mathrm{loc}}$ very large or set $N = 6$ to see spurious remote noise corrupt the analysis.
4. **Compare with Adjoints:** Next, read [[numerics/exact-discrete-adjoint-inverse-gfd]] to learn how reverse-mode adjoints trace coastal surges and pollutant leaks backward in time.`,
  },
  {
    id: 'numerics/exact-discrete-adjoint-inverse-gfd',
    title: 'Exact Discrete Adjoints (Mᵀ) & Backward Source Inversion',
    category: 'numerics',
    tags: [
      'adjoint',
      'inverse-gfd',
      'source-inversion',
      'sensitivity',
      'dot-product-test',
      '4dvar',
      'c-grid',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Exact Discrete Adjoints ($\\mathcal{M}^T$) & Backward Source Inversion

While the Ensemble Kalman Filter ([[tutorial/enkf-for-beginners]]) propagates uncertainty **forward** in time, the **Discrete Adjoint** propagates sensitivity **backward** in time — answering: *"Which initial sea-level perturbation or upstream chemical release caused the signal at my coastal sensor at time $T$?"*

## 1. Why Adjoints Are a Superpower

Suppose your grid has $1{,}000$ ocean cells and you want to know how sensitive harbor surge $\\eta(x^*, y^*, T)$ is to the initial height $\\eta_0(i,j)$ at every single cell:
- **Brute-force finite differences:** Run the forward model $1{,}000$ times (one perturbation per cell).
- **Exact discrete adjoint:** Run the **transpose** of the discrete stencil **ONCE** backward from $t = T$ to $t = 0$!

$$\\delta\\mathbf{x}_T = \\mathcal{M}\\,\\delta\\mathbf{x}_0 \\quad\\Longrightarrow\\quad \\nabla_{\\mathbf{x}_0} J = \\mathcal{M}^T \\nabla_{\\mathbf{x}_T} J$$

## 2. The Machine-Precision Dot-Product Identity

A discrete adjoint is mathematically exact if and only if, for arbitrary random vectors $\\delta\\mathbf{x}_0$ and $\\boldsymbol{\\lambda}_T$:

$$\\left\\langle \\mathcal{M}\\,\\delta\\mathbf{x}_0,\\; \\boldsymbol{\\lambda}_T \\right\\rangle = \\left\\langle \\delta\\mathbf{x}_0,\\; \\mathcal{M}^T\\boldsymbol{\\lambda}_T \\right\\rangle$$

In SHEL's Rust engine (\`src/wasm-engine/src/assimilation/adjoint.rs\`), every C-grid divergence, pressure-gradient, Coriolis, and upwind advection line is transposed in reverse order — achieving relative dot-product error $\\epsilon_{\\mathrm{adj}} \\sim 10^{-14}\\text{–}10^{-15}$ (verified live in the UI banner!).

## 3. Two Live Modes in SHEL's \`DA / Adjoint\` Studio

1. **Coastal Surge Sensitivity (SWE Adjoint):** Click any coastal target cell $(x^*, y^*)$ and run the backward SWE adjoint. The resulting map $\\partial\\eta(x^*,y^*,T)/\\partial\\eta_0$ reveals the exact wave-propagation corridors and Coriolis-curved pathways that focus surge energy into that harbor.
2. **Pollutant Source Inversion (Tracer Adjoint):** Given a downstream sensor alert at $(x^*, y^*, T)$, SHEL integrates the exact transpose of the 2D upwind advection–diffusion operator backward in time. The peak of $\\lambda_{C;0}(i,j) = \\partial C(x^*,y^*,T)/\\partial C_0(i,j)$ pinpoints the hidden upstream leak origin!

See also [[numerics/arakawa-c-grid-staggering]] and [[tutorial/enkf-for-beginners]].`,
  },
  {
    id: 'science/planetary-cubed-sphere-gcm-climate',
    title: 'Planetary Cubed-Sphere GFD, 3D GCM & Snowball Earth Hysteresis',
    category: 'science',
    tags: [
      'planetary',
      'cubed-sphere',
      'gcm',
      'held-suarez',
      'rhines',
      'rossby-haurwitz',
      'snowball-earth',
      'itcz',
      'ogcm',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# Planetary Cubed-Sphere GFD, 3D GCM & Snowball Earth Hysteresis

SHEL v5.0 extends regional Cartesian modeling onto the **full rotating sphere** using an **Equiangular Gnomonic Cubed-Sphere ($C_N \\times 6$)** — the same spherical geometry used by NASA GMAO/FV3, GFDL, and MITgcm.

## 1. Classical Spherical Coordinates $(\\lambda, \\phi)$ & The Polar Singularity

On a rotating sphere of radius $R$ and angular velocity $\\Omega$, geographic longitude $\\lambda \\in [-\\pi, \\pi]$ and latitude $\\phi \\in [-\\pi/2, \\pi/2]$ have the line element $ds^2 = R^2\\cos^2\\!\\phi\\,d\\lambda^2 + R^2\\,d\\phi^2$ and Coriolis parameter $f(\\phi) = 2\\Omega\\sin\\phi$:

- **Continuity:**
  $$\\frac{\\partial h}{\\partial t} + \\frac{1}{R\\cos\\phi}\\left[\\frac{\\partial(hu)}{\\partial\\lambda} + \\frac{\\partial(hv\\cos\\phi)}{\\partial\\phi}\\right] = 0$$
- **Momentum (with spherical metric/curvature accelerations $\\frac{uv\\tan\\phi}{R}$ and $-\\frac{u^2\\tan\\phi}{R}$):**
  $$\\frac{Du}{Dt} - \\left(f + \\frac{u\\tan\\phi}{R}\\right)v = -\\frac{g}{R\\cos\\phi}\\frac{\\partial(h+h_s)}{\\partial\\lambda}, \\qquad \\frac{Dv}{Dt} + \\left(f + \\frac{u\\tan\\phi}{R}\\right)u = -\\frac{g}{R}\\frac{\\partial(h+h_s)}{\\partial\\phi}$$
- **Relative Vorticity:**
  $$\\zeta = \\frac{1}{R\\cos\\phi}\\left[\\frac{\\partial v}{\\partial\\lambda} - \\frac{\\partial(u\\cos\\phi)}{\\partial\\phi}\\right]$$

On a standard lat–lon grid, meridians converge to zero spacing at the poles ($\\Delta x = R\\cos\\phi\\,\\Delta\\lambda \\to 0$) and $\\tan\\phi \\to \\infty$, crippling explicit CFL time steps ([[numerics/cfl-stability-criterion]]).

## 2. Equiangular Gnomonic Cubed-Sphere ($C_N \\times 6$) & Vector-Invariant Covariant Equations

Projecting the 6 faces of a cube onto the sphere with equiangular coordinates $(\\xi, \\eta) \\in [-\\pi/4, \\pi/4]^2$ ($X = \\tan\\xi, Y = \\tan\\eta, \\delta = \\sqrt{1 + X^2 + Y^2}$) gives **zero polar singularity**, a quasi-uniform cell area ratio of only $\\sim\\sqrt{2} \\approx 1.414$, and metric Jacobian:

$$g_{ij} = \\frac{R^2}{\\delta^4\\cos^2\\!\\xi\\cos^2\\!\\eta}\\begin{pmatrix} 1+X^2 & -XY \\\\ -XY & 1+Y^2 \\end{pmatrix}, \\qquad \\sqrt{g} = \\frac{R^2(1+X^2)(1+Y^2)}{\\delta^3}$$

- **6 Right-Handed Panels:** Panels 0–3 tile the equator with $\\mathbf{r} \\propto (1, X, Y)$, $(-X, 1, Y)$, $(-1, -X, Y)$, $(X, -1, Y)$; Panels 4–5 cap the North ($-Y, X, 1$) and South ($Y, X, -1$) poles.
- **Christoffel-Free Vector-Invariant Covariant Form (\`solver.rs\`):** Evolving covariant velocities $u_i = \\mathbf{v}\\cdot\\mathbf{a}_i$ (with contravariant $u^i = g^{ij} u_j$ and Bernoulli head $E = g(h+h_s) + \\Phi_{\\mathrm{tide}} + \\frac{1}{2}(u_1 u^1 + u_2 u^2)$) eliminates ALL Christoffel symbols $\\Gamma^k_{ij}$:
  $$\\frac{\\partial h}{\\partial t} = -\\frac{1}{\\sqrt{g}}\\left[\\frac{\\partial(\\sqrt{g}\\,h\\,u^1)}{\\partial\\xi} + \\frac{\\partial(\\sqrt{g}\\,h\\,u^2)}{\\partial\\eta}\\right], \\qquad \\zeta = \\frac{1}{\\sqrt{g}}\\left(\\frac{\\partial u_2}{\\partial\\xi} - \\frac{\\partial u_1}{\\partial\\eta}\\right)$$
  $$\\frac{\\partial u_1}{\\partial t} = -\\frac{\\partial E}{\\partial\\xi} + \\sqrt{g}\\,u^2(f+\\zeta) - r\\,u_1 - \\nu_4\\nabla^4 u_1, \\qquad \\frac{\\partial u_2}{\\partial t} = -\\frac{\\partial E}{\\partial\\eta} - \\sqrt{g}\\,u^1(f+\\zeta) - r\\,u_2 - \\nu_4\\nabla^4 u_2$$
- **Exact 12-Edge Conservation & Halo Coupling:** Shared cube-edge fluxes are telescopically averaged (\`EdgeFluxPair\`) for machine-precision mass conservation, while 2-cell ghost halos (\`NG = 2\`) interpolate 3D Cartesian velocity $\\mathbf{v} = u^1\\mathbf{a}_1 + u^2\\mathbf{a}_2$ via cubic Lagrange stencils and re-project onto the receiving panel's covariant basis.

## 3. Full 3D Spherical Primitive Equations: Boussinesq OGCM & $\\sigma$-Coordinate GCM

Beyond 2D SWE, SHEL's 3D planetary engine (\`baroclinic3d.rs\`, \`6 × nc × nc × nz\`) solves the full hydrostatic primitive equations on the rotating sphere for both oceans and atmospheres:

### A. 3D Spherical Boussinesq Global Ocean (OGCM) in $(\\lambda, \\phi, z)$
- **Horizontal Momentum** (with spherical curvature $\\frac{u\\tan\\phi}{R}$, hydrostatic pressure $p$, wind stress $\\boldsymbol{\\tau}_w$, vertical mixing $K_v$, and biharmonic viscosity $\\nu_4$):
  $$\\frac{Du}{Dt} - \\left(f + \\frac{u\\tan\\phi}{R}\\right)v = -\\frac{1}{\\rho_0 R\\cos\\phi}\\frac{\\partial p}{\\partial\\lambda} + \\frac{\\partial}{\\partial z}\\!\\left(K_v\\frac{\\partial u}{\\partial z}\\right) - \\nu_4\\nabla_h^4 u$$
  $$\\frac{Dv}{Dt} + \\left(f + \\frac{u\\tan\\phi}{R}\\right)u = -\\frac{1}{\\rho_0 R}\\frac{\\partial p}{\\partial\\phi} + \\frac{\\partial}{\\partial z}\\!\\left(K_v\\frac{\\partial v}{\\partial z}\\right) - \\nu_4\\nabla_h^4 v$$
  with $\\frac{D}{Dt} = \\frac{\\partial}{\\partial t} + \\frac{u}{R\\cos\\phi}\\frac{\\partial}{\\partial\\lambda} + \\frac{v}{R}\\frac{\\partial}{\\partial\\phi} + w\\frac{\\partial}{\\partial z}$.
- **3D Incompressible Continuity, Free Surface & Hydrostatic Baroclinic EOS:**
  $$\\frac{1}{R\\cos\\phi}\\left[\\frac{\\partial u}{\\partial\\lambda} + \\frac{\\partial(v\\cos\\phi)}{\\partial\\phi}\\right] + \\frac{\\partial w}{\\partial z} = 0, \\qquad \\frac{\\partial\\eta}{\\partial t} = -\\nabla_S\\cdot\\!\\int_{-H}^0 \\mathbf{u}_h\\,dz$$
  $$\\frac{p(z)}{\\rho_0} = g\\eta + g\\int_z^0 \\frac{\\rho - \\rho_0}{\\rho_0}\\,dz', \\qquad \\frac{\\rho - \\rho_0}{\\rho_0} = -\\alpha_T(T - T_{\\mathrm{ref}})$$
- **Heat Budget & Global Meridional Overturning Circulation (MOC in Sv):**
  $$\\frac{DT}{Dt} = \\frac{\\partial}{\\partial z}\\!\\left(\\kappa_v\\frac{\\partial T}{\\partial z}\\right) + \\frac{T^*(\\phi) - T}{\\tau_T}\\Big|_{k=0} + \\mathcal{C}_{\\mathrm{conv}}, \\qquad \\Psi_{\\mathrm{MOC}}(\\phi, z) = \\iint v\\,R\\cos\\phi\\,dz'\\,d\\lambda$$

### B. 3D Spherical $\\sigma$-Coordinate Atmospheric GCM in $(\\lambda, \\phi, \\sigma)$
- Uses terrain-following pressure coordinate $\\sigma = p/p_s \\in (0, 1]$, Exner function $\\Pi = (p/p_0)^\\kappa$, hydrostatic geopotential $\\frac{\\partial\\Phi}{\\partial\\ln\\sigma} = -R_d T$, surface pressure tendency $\\frac{\\partial p_s}{\\partial t} = -\\int_0^1 \\nabla_S\\cdot(p_s\\mathbf{v}_h)\\,d\\sigma$, and vertical velocity $\\dot{\\sigma}$ ($\\dot{\\sigma} = 0$ at $\\sigma = 0, 1$).
- Both OGCM and Atmospheric GCM share SHEL's **Christoffel-free covariant cubed-sphere discretization** ($\\partial_t u_{1,k} = -\\partial_\\xi E_k + \\sqrt{g}\\,u_k^2(f+\\zeta_k) - w\\partial_z u_1 + \\mathcal{F}_1$ plus $-R_d T_k\\partial_\\xi\\ln p_s$ in $\\sigma$-mode).

## 4. Three Progressive Planetary Regimes in SHEL

1. **2D Spherical Shallow-Water Benchmarks (Phase 1):**
   - **Williamson Test 2 & 6:** Steady geostrophic zonal flow and wavenumber $m=4$ **Rossby–Haurwitz** planetary waves.
   - **Galewsky (2004) Jet:** Mid-latitude barotropic jet rolling up into synoptic Rossby vortices.
   - **Jupiter Banded Jets & Earth Global Tsunami:** Fast-rotation Rhines scale $L_\\beta = \\sqrt{U/\\beta}$ carving multiple alternating zonal jets, and real-continent global tsunami propagation.
2. **3D Baroclinic $\\sigma$-Coordinate GCM & Earth Global Ocean (Phase 2):**
   - **Held & Suarez (1994) Atmosphere:** 6-level hydrostatic primitive equations with Newtonian thermal relaxation and Rayleigh surface drag, spontaneously generating baroclinic eddies, mid-latitude jets, and **Hadley/Ferrel overturning cells** $\\Psi(\\phi, \\sigma)$.
   - **Tidally Locked Exoplanet:** Permanent dayside–nightside heating driving a super-rotating equatorial jet.
   - **Earth Global Ocean (OGCM):** 6-level Boussinesq ocean with continental mask, wind-driven subtropical gyres, and meridional overturning circulation (MOC).
3. **Moist Thermodynamics & Snowball Earth Bifurcation (Phase 3):**
   - **Moist ITCZ:** Clausius–Clapeyron saturation $q_s(T,p)$ and latent heat release concentrating tropical rainfall along the Intertropical Convergence Zone.
   - **Snowball Earth Hysteresis:** Budyko–Sellers sea-ice albedo feedback $\\alpha(T)$ creates two stable climates at $S/S_0 = 1.0$. Drag the live **Solar Constant $S/S_0$** slider below $\\sim 0.92$ to freeze the globe white, then drag it back to $1.00$ — the planet stays frozen until $S/S_0 \\gtrsim 1.20$!

See also [[science/geostrophic-adjustment-rossby-radius]], [[science/potential-vorticity-conservation]], and [[science/dimensional-analysis-similitude-and-gfd-numbers]].`,
  },
  {
    id: 'science/vertical-coordinates-sigma-vs-zlevel',
    title: '3D Vertical Coordinates: Terrain-Following σ vs. Geopotential z-Level & Hybrid',
    category: 'science',
    tags: [
      'vertical-coordinates',
      'sigma',
      'z-level',
      'hybrid',
      'hpge',
      'baroclinic',
      '3d-ocean',
      'roms',
      'mitgcm',
      'mohid',
    ],
    source: 'seed',
    pinned: true,
    createdAt: SEED_TIMESTAMP,
    updatedAt: SEED_TIMESTAMP,
    bodyMarkdown: `# 3D Vertical Coordinates: $\\sigma$ vs. $z$-Level vs. Hybrid

Choosing a vertical coordinate system is one of the classic trade-offs in 3D baroclinic ocean modeling — dividing the community between the **terrain-following $\\sigma$ school** (ROMS, POM, FVCOM) and the **geopotential $z$-level school** (MITgcm, NEMO, MOM), with modern models converging on **hybrid** (\`sigma_top\` / MOHID) and **ALE** (HYCOM, MOM6) coordinates.

## 1. Terrain-Following ($\\sigma$) Coordinates
$$\\sigma = \\frac{z - \\eta(x,y,t)}{H(x,y) + \\eta(x,y,t)} \\in [-1, 0]$$
- **Pros:** Smooth bottom boundary layers (BBL) everywhere without staircase steps; ideal for dense cascading overflows (DOME), sediment resuspension, and idealized shallow estuaries where every column keeps all $n_z$ layers.
- **Cons:**
  - **Hydrostatic Pressure-Gradient Error (HPGE):** $\\nabla_z p = \\nabla_\\sigma p - \\frac{\\partial p}{\\partial \\sigma}\\nabla_\\sigma z$ requires cancelling two large terms over steep slopes (Haney 1991). SHEL's **Shchepetkin & McWilliams (2003) 4th-order cubic-spline PG** (\`cubicSplinePg: true\`) cuts HPGE by 3–10×, but never to exact zero.
  - **Thin-layer wind & CFL amplification:** Over a 50–250× depth ratio (e.g., 6 m Tagus tidal flats next to a 340 m shelf break), an 8-layer $\\sigma$-grid collapses $\\Delta z_{\\text{top}}$ to 0.75 m in the estuary, amplifying wind acceleration $\\tau_w / (\\rho_0 \\Delta z)$ by ~8×.
  - **No depth-adaptive 2D land mask:** Every wet column has all $n_z$ layers, so slicing deeper $\\sigma$-layers does not mask shallow shelves as seabed.

## 2. Geopotential ($z$-Level / \`cartesian\`) Coordinates
- **Pros:**
  - **Exact zero horizontal PG error:** Density gradients lie along strictly horizontal surfaces, so a resting stratified ocean over a 1,500 m cliff (**Nazaré Canyon**, **Camarinal Sill**) stays machine-precision at rest.
  - **Uniform surface mixed layer:** Wind stress and Jerlov shortwave solar penetration act on a consistent top-layer thickness everywhere.
  - **True 3D depth masking:** Deeper layers terminate against the seabed (\`NaN\` rock mask), so sliding down through layers reveals real 3D bathymetric contours.
- **Cons:**
  - **Bottom staircases & shaved cells:** Naive $z$-levels create Lego staircases on slopes. SHEL's \`csr3d.rs\` mitigates this with **MITgcm \`hFacMin = 0.25\` lopped partial bottom cells** (\`removeLandBottomLayers: true\`), tracking true bathymetry without unstable bottom slivers.
  - **Shallow-water resolution:** Requires **stretched $z$-levels** (thin near surface, thick at depth) to resolve both shallow estuaries and abyssal slopes.

## 3. Hybrid (\`sigma_top\`) & Isopycnal / ALE Coordinates
- **MOHID \`sigma_top\` (supported in SHEL):** $\\sigma$-layers in the upper ocean / shallow estuary overlying $z$-levels in the deep interior below a transition depth.
- **HYCOM / MOM6 ALE:** $z$-levels in the mixed layer, **isopycnal** layers in the stratified interior (zero spurious diapycnal mixing), and $\\sigma$-layers on shallow shelves.

## 4. SHEL Rule of Thumb
- **Use \`sigma\` + \`cubicSplinePg\`** for idealized salt wedges, coastal river plumes, and dense overflows with moderate depth ratios ($H_{\\max}/H_{\\min} < 10$).
- **Use stretched \`cartesian\` ($z$-level)** (or \`sigma_top\`) for real shelf-to-abyssal topography (**Tagus Estuary → Lisbon Shelf**, **Strait of Gibraltar**, **Nazaré Submarine Canyon**, **Global OGCM**) where depth jumps 50–250× across steep slopes.

See also [[science/hydrostatic-3d-papa-verzicco-mahdinia]], [[science/rpe-ape-baroclinic-energetics]], and [[science/dimensional-analysis-similitude-and-gfd-numbers]].`,
  },
];

/**
 * Returns the canonical seed notes merged with any Wave 3/4 extension seed notes
 * registered externally (deduplicated by ID, with extension notes appended).
 */
export function getSeedNotes(
  extraSeedNotes: readonly BrainNoteUpsertInput[] = [],
): BrainNoteUpsertInput[] {
  const byId = new Map<string, BrainNoteUpsertInput>();
  for (const note of SEED_NOTES) {
    byId.set(note.id, note);
  }
  for (const extra of extraSeedNotes) {
    if (extra?.id) {
      byId.set(extra.id, extra);
    }
  }
  return Array.from(byId.values());
}
