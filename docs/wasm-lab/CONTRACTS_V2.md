# SHEL WASM Numerical Laboratory — Frozen Contract Extensions (`CONTRACTS_V2`)

**Applies to:** Wave 3 (`A1–A4`) & Wave 4 (`B1–B4`)  
**Compatibility Rule:** **100% additive and backwards-compatible** with `shel-scenario/v1` (`docs/wasm-lab/CONTRACTS.md`). Every new field in `ScenarioConfig` is optional in TypeScript and annotated `#[serde(default)]` in Rust (`src/wasm-engine/src/config.rs`).

---

## 1. `ScenarioConfig` Additive Extensions (`src/web-lab/src/contracts/scenario.ts` & `config.rs`)

### 1.1 Extended Unions
```ts
// A3: Shock-capturing Finite-Volume Godunov integrators alongside C-grid Leapfrog & RK2
export type IntegratorKind =
  | 'leapfrog_asselin'
  | 'rk2_heun'
  | 'fv_rusanov'
  | 'fv_hll';

// B1: Extended boundary kinds for sustained channel flows & von Kármán wakes
export type BoundaryKindV2 =
  | 'closed_noslip'
  | 'closed_freeslip'
  | 'radiative'
  | 'flather'
  | 'neumann'
  | 'periodic'          // Wraps West<->East (or South<->North) for sustained channels
  | 'inflow_geostrophic'; // Prescribes steady background (U0, eta_geo(y)) while radiating anomalies

// B1: Spatially varying wind forcing patterns for Stommel/Munk gyres & monsoons
export type WindPattern =
  | 'uniform'
  | 'double_gyre_sinusoidal'
  | 'single_gyre_cosine'
  | 'zonal_channel_jet';

// B1: Additional geophysical presets
export type ElevationPreset =
  | 'flat'
  | 'gaussian'
  | 'dipole'
  | 'dam_break'
  | 'plane_wave'
  | 'geostrophic_from_u'
  | 'coastal_kelvin_pulse'
  | 'equatorial_kelvin'
  | 'custom';

// B2: Imported real-world bathymetry metadata
export interface ImportedBathymetryMeta {
  sourceName: string;
  format: 'esri_asc' | 'geotiff' | 'png_heightmap' | 'csv' | 'bundled_tile';
  lonMinDeg?: number;
  lonMaxDeg?: number;
  latMinDeg?: number;
  latMaxDeg?: number;
  verticalOffsetM: number;
  landThresholdM: number;
}
```

### 1.2 New Optional Sections on `ScenarioConfig`
```ts
export interface ScenarioConfigV2Extensions {
  /** A3: Finite-volume reconstruction & hydrostatic well-balancing options */
  finiteVolume?: {
    reconstruction: 'piecewise_constant' | 'muscl_minmod';
    wellBalanced: boolean;
    dryTolerance: number;
  };

  /** A4: Capture per-term momentum RHS buffers + optional wake/channel validation diagnostics */
  rhsDiagnostics?: {
    enabled: boolean;
    /** Optional interior wake-box bounds (excludes boundary sponge corners from enstrophy/OW/vorticity stats) */
    wakeBox?: { ixMin: number; ixMax: number; iyMin: number; iyMax: number };
    /** Track zonal section volume flux Q(x,t) = ∫ H u dy at specified x-indices & island lift/drag C_L, C_D */
    sectionFluxIndices?: number[];
  };

  /** B1: Spatial wind curl pattern (defaults to 'uniform' for v1 configs) */
  windPattern?: {
    kind: WindPattern;
    tau0: number;          // Peak wind stress [N/m^2]
    gyreLobes?: number;    // 1 = single gyre, 2 = double gyre
  };

  /** B1: Steady background channel inflow (U0, V0, optional geostrophic cross-channel eta_geo(y)) for sustained wakes */
  backgroundInflow?: {
    enabled: boolean;
    u0: number;            // Target inflow zonal velocity [m/s]
    v0?: number;           // Target inflow meridional velocity [m/s]
    geostrophicEta: boolean; // Relax toward eta_geo(y) instead of 0 on open/sponge edges
  };

  /** B2: Metadata attached when bathymetry.preset === 'custom' via importer */
  bathymetryMeta?: ImportedBathymetryMeta;

  /** B3: Initial Lagrangian drifter deployment + continuous tracer dye emitter(s) */
  drifters?: {
    enabled: boolean;
    maxCount: number;
    trailLength: number;
    initPattern: 'none' | 'grid_5x5' | 'cross_transect' | 'eddy_ring';
  };
  dyeEmitters?: Array<{
    enabled: boolean;
    kind: 'point' | 'vertical_line';
    xMeters: number;
    yMeters: number;
    halfLengthM?: number;  // For vertical_line emitter upstream of an island
    radiusM: number;
    concentration: number; // Clamped target dye concentration injected each step
  }>;

  /** B4: Opt-in 2-layer reduced-gravity baroclinic solver */
  twoLayer?: {
    enabled: boolean;
    rho1: number;              // Upper layer density [kg/m^3], e.g. 1025.0
    rho2: number;              // Lower layer density [kg/m^3], e.g. 1028.0
    upperLayerRestDepth: number; // Rest pycnocline depth h1_0 [m], e.g. 40.0
    interfacialDrag: number;   // Linear interfacial drag r_i [s^-1]
    initialInterfacePreset: 'flat' | 'gaussian_pycnocline' | 'internal_kelvin' | 'shear_jet';
    interfaceAmp: number;      // Initial interface displacement amplitude [m]
    interfaceSigma: number;    // Width [m]
  };
}
```

---

## 2. Extended `FieldKey` & `FIELD_ID_MAP` (`src/web-lab/src/contracts/worker.ts`)

Existing IDs `0–13` are **strictly immutable**. New fields use disjoint ID blocks per stream:

| Block | Owner | `FieldKey` | Numeric ID | Units | Description |
|-------|-------|------------|------------|-------|-------------|
| `0–13` | `v1` | `eta` .. `wet_mask` | `0..13` | various | Frozen `v1` fields (unchanged) |
| `20–33` | **`A4`** | `rhs_pg_x`, `rhs_pg_y` | `20`, `21` | $\text{m/s}^2$ | Barotropic pressure gradient $-g\partial\eta/\partial x, -g\partial\eta/\partial y$ |
| | **`A4`** | `rhs_cor_x`, `rhs_cor_y` | `22`, `23` | $\text{m/s}^2$ | Coriolis acceleration $+fv, -fu$ |
| | **`A4`** | `rhs_adv_x`, `rhs_adv_y` | `24`, `25` | $\text{m/s}^2$ | Nonlinear momentum advection |
| | **`A4`** | `rhs_visc_x`, `rhs_visc_y` | `26`, `27` | $\text{m/s}^2$ | Horizontal viscous stress divergence |
| | **`A4`** | `rhs_wind_x`, `rhs_wind_y` | `28`, `29` | $\text{m/s}^2$ | Surface wind stress forcing $\tau_w / (\rho_0 H)$ |
| | **`A4`** | `rhs_bot_x`, `rhs_bot_y` | `30`, `31` | $\text{m/s}^2$ | Bottom drag deceleration $-\tau_b / (\rho_0 H)$ |
| | **`A4`** | `geostrophic_residual` | `32` | dimensionless | $\|\text{PG} + \text{Cor}\| / (\|\text{PG}\| + \|\text{Cor}\| + \epsilon)$ (`0` = pure geostrophy!) |
| | **`A4`** | `rossby_local` | `33` | dimensionless | Local Rossby number $|\zeta| / |f|$ |
| `40–47` | **`B4`** | `eta2` | `40` | m | Pycnocline interface displacement $\eta_2$ (positive upward) |
| | **`B4`** | `h1` | `41` | m | Upper-layer thickness $h_1 = h_{1,0} + \eta_1 - \eta_2$ |
| | **`B4`** | `h2` | `42` | m | Lower-layer thickness $h_2 = d - h_{1,0} + \eta_2$ |
| | **`B4`** | `u2_t`, `v2_t` | `43`, `44` | m/s | Lower-layer velocity components interpolated to T-cells |
| | **`B4`** | `baroclinic_shear` | `45` | m/s | Vertical velocity shear $\|(u_1 - u_2, v_1 - v_2)\|$ |
| | **`B4`** | `pv_layer1`, `pv_layer2` | `46`, `47` | $\text{m}^{-1}\text{s}^{-1}$ | Layer-wise potential vorticity $(\zeta_k + f)/h_k$ |

---

## 3. Extended `WorkerCommand` & `WorkerEvent` (`src/web-lab/src/contracts/worker.ts`)

### 3.1 Live Interaction & Drifter Commands (`B3`)
```ts
export type LivePerturbation =
  | {
      kind: 'eta_pulse';
      xMeters: number;
      yMeters: number;
      amplitudeM: number;
      sigmaM: number;
    }
  | {
      kind: 'tracer_plume';
      xMeters: number;
      yMeters: number;
      concentration: number;
      sigmaM: number;
    }
  | {
      kind: 'moving_cyclone';
      active: boolean;
      xMeters: number;
      yMeters: number;
      vxMs: number;
      vyMs: number;
      maxWindMs: number;
      radiusMaxWindM: number;
      pressureDropHpa: number;
    };

export type WorkerCommandV2 =
  | { type: 'INJECT_PERTURBATION'; perturbation: LivePerturbation }
  | { type: 'SPAWN_DRIFTERS'; positions: Array<{ x: number; y: number }> }
  | { type: 'CLEAR_DRIFTERS' }
  | { type: 'SET_RHS_ENABLED'; enabled: boolean };
```

### 3.2 Drifter Frame Payload (`B3`)
```ts
export interface DrifterSnapshot {
  /** Interleaved [x0, y0, x1, y1, ...] in meters */
  positions: Float32Array;
  /** Per-drifter sampled Okubo-Weiss Q for elliptic/hyperbolic coloring */
  okuboWeiss: Float32Array;
  /** Alive flag (1 = wet interior, 0 = exited/grounded) */
  alive: Uint8Array;
  count: number;
}
```
`FrameEvent` gains two optional fields:
- `drifters?: DrifterSnapshot;` (`B3`)
- `baroclinicEnergy?: { apeInternal: number; ke1: number; ke2: number; rdInternal: number };` (`B4`)

---

## 4. Extended `#[wasm_bindgen]` ABI on `ShelEngine` (`src/wasm-engine/src/lib.rs`)

All existing `v1` methods keep identical signatures. Additive `v2` methods:

```rust
// A4: Toggle per-term RHS diagnostics (zero cost when disabled)
pub fn set_rhs_diagnostics_enabled(&mut self, enabled: bool);

// B3: Live mid-run perturbation & Lagrangian drifter API
pub fn inject_eta_pulse(&mut self, x_m: f64, y_m: f64, amp_m: f64, sigma_m: f64);
pub fn inject_tracer_plume(&mut self, x_m: f64, y_m: f64, conc: f64, sigma_m: f64);
pub fn set_moving_cyclone(
    &mut self,
    active: bool,
    x_m: f64,
    y_m: f64,
    vx_ms: f64,
    vy_ms: f64,
    max_wind_ms: f64,
    rmw_m: f64,
    dp_hpa: f64,
);
pub fn spawn_drifters(&mut self, flat_xy_meters: &[f64]);
pub fn clear_drifters(&mut self);
pub fn drifter_count(&self) -> usize;
pub fn copy_drifter_positions_f32(&self) -> Vec<f32>;
pub fn copy_drifter_ow_f32(&self) -> Vec<f32>;

// B4: Baroclinic scalar telemetry JSON (empty/null when twoLayer.enabled == false)
pub fn baroclinic_telemetry_json(&self) -> String;
```

---

## 5. UI Extension Registry (`src/web-lab/src/app/labExtensionRegistry.ts`)

Created in Gate `C2` so streams `A1–A4` and `B1–B4` **never collide on `App.tsx`**:
- `registerWorkspaceTab({ id, label, badge, component })` — used by `A1` (*Twin Diff*) and `A2` (*Dispersion Lab*).
- `registerLiveLabDrawer({ id, label, component })` — used by `A4` (*Force Balance*), `B3` (*Perturb & Drifters*), and `B4` (*Baroclinic Controls*).
- `registerPresetPack(presets: PresetDefinition[])` — used by `B1` (*GFD Gyres & Kelvin*), `A3` (*Shock/Dam-Break*), and `B4` (*Internal Waves*).
- `registerBathymetrySourceTool({ id, label, component })` — used by `B2` (*Import Real Bathymetry*).
