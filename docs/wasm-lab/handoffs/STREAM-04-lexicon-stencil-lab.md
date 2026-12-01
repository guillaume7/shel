# Handoff Brief — Stream 4: Embedded Lexicon & Interactive 2D Arakawa C-Grid Stencil Lab

- **Wave**: Wave 1 (Concurrent with Streams 1, 2, 4)
- **Exclusive Owned Paths**: `src/web-lab/src/features/lexicon/*`, `src/web-lab/src/features/stencil-lab/*` (DO NOT edit `src/web-lab/src/contracts/*`, `src/web-lab/src/App.tsx`, or other `features/*` directories!)
- **Primary References**:
  - Architecture & ADRs: `docs/wasm-lab/ARCHITECTURE.md`
  - Frozen Contracts: `docs/wasm-lab/CONTRACTS.md` & `src/web-lab/src/contracts/{stencils,lexicon,scenario}.ts`
  - Canonical SHEL Physics & OBC Secret Recipes (Second Brain):
    - `/home/guillaume-riflet/ov/vault01/vault01/wiki/concepts/shallow-water-equations.md`
    - `/home/guillaume-riflet/ov/vault01/vault01/wiki/concepts/arakawa-c-grid-and-leapfrog.md`
    - `/home/guillaume-riflet/ov/vault01/vault01/wiki/concepts/open-boundary-conditions-secret-recipes.md`
  - Canonical MATLAB/Python Stencils:
    - `src/python/shel/model/solvers/waterlevel/continuity.py`
    - `src/python/shel/model/solvers/common/ministep.py`
    - `src/python/shel/model/solvers/momentum/{pressure,diffusion,friction}.py`
    - `src/python/shel/model/boundary_conditions/{waterlevel,momentum}/strategies.py`
    - `src/python/shel/model/solvers/tracer/core.py`

---

## Mission

Build the two signature scientific-pedagogy & method-authoring modules of the SHEL Numerical Laboratory:
1. **Embedded Geophysics & Numerical Methods Lexicon** (`src/web-lab/src/features/lexicon/`) — complete, searchable, KaTeX-rendered reference of every governing equation, physical variable, numerical algorithm, OBC recipe, diagnostic, and SHEL "secret recipe", available both as a dedicated full-screen workspace AND as a slide-over contextual drawer triggered from `?` icons anywhere in the site.
2. **Numerical Method Builder Kit & 2D Arakawa C-Grid Stencil Lab** (`src/web-lab/src/features/stencil-lab/`) — an interactive, mathematically rigorous 2D Arakawa C-Grid stencil visualizer and solver-recipe builder covering **every property** (`waterlevel_continuity`, `momentum_u`, `momentum_v`, `tracer`) across **every topological scenario**:
   - **Inner-domain unbounded cells** (`bitmask = 0`)
   - **Closed cells** — **ALL 15 non-empty North/South/West/East wall combinations** (`bitmask = 1..15`, i.e., 4 edges, 4 corners, 2 channels, 4 three-sided bays, 1 enclosed cell) × `{No-Slip, Free-Slip}`
   - **Open-boundary cells** — **ALL 15 non-empty North/South/West/East open-boundary combinations** (`bitmask = 1..15`) × `{Radiative GWE, Flather, Neumann, Radiative Tangential, Sponge}`
   - **Dry/Wet transition cells** (dry neighbor face gating for wetting & drying)

---

## Required Sub-Modules

### Part A — Embedded Lexicon (`src/web-lab/src/features/lexicon/`)
1. **`lexiconData.ts`**: Comprehensive, mathematically accurate `LexiconEntry[]` catalog (at least 35 rich entries covering):
   - **Equations**: Barotropic Continuity, Conservative $x$/$y$-Momentum, Passive Tracer Advection–Diffusion, Geostrophic Balance, Potential Vorticity Conservation, Energy Budget ($E_k, E_p, E_t$).
   - **Variables**: $\eta, d, H, u, v, f, \beta, g, \rho_0, \nu, K, C, \tau_w, \tau_b, l_b, \kappa, \nu_A, \text{CFL}$.
   - **Algorithms**: Arakawa C-Grid Staggering, Leapfrog + Robert–Asselin Filter (incl. `H_old` vs `eta_old` cycling!), Flux-Form Advection, Un-Averaged Cross-Stream $H_{\text{old}}$ Viscosity, 4-Point Coriolis Averaging, Upwind Face-Flux Tracer + Adaptive `dttr` + Running `(u_a, v_a)`, Wetting & Drying Face Gating.
   - **Boundary Conditions**: Closed No-Slip vs Free-Slip (face-symmetric stencil), GWE Sommerfeld Radiative (`radiatelevel`), Flather Normal Velocity (`gwe_flather`), Neumann Zero-Gradient (`gwe_neumann`), Tangential Radiation (`radiatetan`), Sponge Relaxation Layer, External Tidal Forcing.
   - **Diagnostics**: Corner Curl $\zeta_w$, Shear Strain, Stretch Strain, Divergence, Okubo–Weiss Parameter, Potential Vorticity $q$.
   - **SHEL Secret Recipes**: (1) `RHSeta == 0` on Open T-Strips, (2) Mandatory `eta -> refresh H_new -> momentum` BC Execution Order, (3) Eastern Flather Sign Convention & 2010 Thesis Erratum (`-sqrt(g/H)` vs `+sqrt(g/H)`), (4) Why `H_old` Is Unfiltered While `eta_old` Is Asselin-Filtered.
2. **`KatexMath.tsx`**: Clean synchronous KaTeX renderer component (inline & display modes, safe fallback on error).
3. **`LexiconWorkspace.tsx`**: Full searchable/filterable encyclopedia with category pills, C-grid stagger badge (`T / U / V / W`), interactive cross-reference chips, code source links, and **"Open in Stencil Lab →"** jump buttons!
4. **`LexiconDrawer.tsx`**: Slide-over contextual reference drawer rendered by `App.tsx` whenever any `?` button in Builder, Telemetry, or Stencil Lab is clicked.

### Part B — Interactive 2D Arakawa C-Grid Stencil Lab & Method Builder (`src/web-lab/src/features/stencil-lab/`)
1. **`stencilGenerator.ts`** (pure, deterministic TypeScript engine — 100% unit-testable!):
   - Function `buildStencilSpec(query: StencilQuery): EvaluatedStencil` covering **every** combination of:
     - `property`: `"waterlevel_continuity" | "momentum_u" | "momentum_v" | "tracer"`
     - `subTerm`: full or individual RHS term (`pressure_gradient`, `advection`, `viscosity`, `coriolis`, `forcings` for momentum; `upwind_advection`, `diffusion`, `adaptive_dt` for tracer)
     - `topology`: `"inner" | "closed" | "open" | "dry_wet"`
     - `boundaryMask`: `0..15` (`N=1, E=2, S=4, W=8`) — all 16 bitmasks handled cleanly without ad-hoc gaps!
     - `wallSlip`: `"noslip" | "freeslip"` (for closed boundaries)
     - `openBcScheme`: `"radiative" | "flather" | "neumann" | "radiatetan" | "sponge"` (for open boundaries)
   - Accurately reflects SHEL's exact mathematics:
     - On **closed walls**: shows normal faces zeroed (`mask_u = 0` or `mask_v = 0`), tangential neighbor masks zeroed in **no-slip** (face-symmetric stencil) vs preserved in **free-slip**, and highlights eliminated terms in the LaTeX formula!
     - On **open boundaries**: shows `RHSeta = 0` on open T-strips for continuity (`ComputeContinuity.m:18`), exact outward-normal Sommerfeld radiative stencil (`eta(n+1)` using `eta(n-1)` and interior `eta(n)` with phase speed $c = \sqrt{gH}$), exact Flather normal-velocity stencil with **correct sign per side** (`East: +sqrt(g/H)*eta`, `West: -sqrt(g/H)*eta`, `North: +sqrt(g/H)*eta`, `South: -sqrt(g/H)*eta` — with explicit sign callout!), Neumann zero-gradient copy, `radiatetan` tangential boundary update, and multi-cell sponge relaxation zone!
     - On **corner/multi-side open combinations** (e.g., `N+E`, `S+W`, `N+E+S`, all 4 sides): explicitly shows which faces/cells participate in Pass 1 (X/East–West) vs Pass 2 (Y/North–South) and how corner nodes are resolved!
     - On **dry/wet transitions**: shows dry neighbor cell ($H \le H_{\text{dry}}$), gated face flux ($u = 0$ if draining dry cell, active flooding arrow if $\eta_{\text{wet}} > -d_{\text{dry}} + H_{\text{dry}}$).
2. **`ArakawaCGridCanvas.tsx`**:
   - Crisp interactive **SVG 2D Arakawa C-Grid diagram** ($3\times 3$ cell neighborhood with center target cell $(i,j)$ clearly framed):
     - Distinct geometric markers: **Circles** = T-cells ($\eta, H, C$), **Horizontal Triangles/Squares** = U-faces ($u$), **Vertical Triangles/Squares** = V-faces ($v$), **Diamonds** = W-corners ($\zeta, q$).
     - Distinct boundary visuals: thick solid bars for `closed_noslip`, dashed blue bars for `closed_freeslip`, glowing dashed wave-arrows for `open` boundaries, hatched beige cells for `dry` land.
     - **Interactive Hover & Term Highlighting**: hovering any node, flux arrow, or term chip highlights all linked stencil contributors, shows its exact index `(i+½, j)`, time level (`n-1`, `n`, `n+1`), mask factor (`mask_u`), and sign weight (`+` / `-`) in a live inspector tooltip!
     - Visual **N / S / E / W Bitmask Selector Compass**: click the North, South, East, West edges directly on a mini compass (or pick from quick chips: `Single Edge`, `Corner`, `Channel`, `3-Wall Bay`, `All 4 Sides`) to toggle any of the 15 combinations instantaneously!
3. **`MethodBuilderPanel.tsx`**:
   - Lets the modeller assemble a custom numerical recipe (`Time Integrator`, `Advection Scheme`, `Viscosity Operator`, `4-Side OBCs`, `Wetting & Drying`, `Tracer Advection`) while inspecting the corresponding stencils live, and click **"Apply Method to Scenario & Run →"** (`onApplyMethodToScenario(patch)`).
4. **`StencilLabWorkspace.tsx`** (default exported component mounted by `App.tsx` slot).

---

## Acceptance Criteria & Verification

1. Export `LexiconWorkspace`, `LexiconDrawer`, `LEXICON_ENTRIES` from `src/web-lab/src/features/lexicon/index.ts`.
2. Export `StencilLabWorkspace`, `buildStencilSpec` from `src/web-lab/src/features/stencil-lab/index.ts`.
3. Add comprehensive Vitest unit tests in `src/web-lab/src/features/stencil-lab/__tests__/stencils.test.ts` and `src/web-lab/src/features/lexicon/__tests__/lexicon.test.ts` verifying:
   - **Exhaustive matrix test**: `buildStencilSpec` succeeds with valid non-empty nodes, arrows, and KaTeX LaTeX for **ALL 4 properties × (1 inner + 15 closed × 2 slip modes + 15 open × 5 BC schemes + 15 dry-wet)** = **484+ distinct topology combinations**!
   - Flather signs match canonical SHEL (`East +`, `West -`, `North +`, `South -`)!
   - Open-boundary continuity marks `RHSeta = 0` on open T-strips!
   - Closed no-slip zeroes tangential neighbor masks while free-slip keeps them!
   - Every `lexiconIds` referenced by stencils and every `relatedIds` inside `LEXICON_ENTRIES` resolves to an existing lexicon entry (zero broken cross-links!).
4. Run:
   ```bash
   cd src/web-lab
   npm run typecheck
   npm run test -- src/features/lexicon src/features/stencil-lab
   npm run build
   ```
   All exit `0`.
5. Update Stream 4 status to `DONE` in `docs/wasm-lab/PROGRAM_BOARD.md` and append a short entry to `/home/guillaume-riflet/ov/vault01/vault01/wiki/log.md`.
