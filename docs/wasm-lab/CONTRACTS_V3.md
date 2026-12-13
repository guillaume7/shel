# SHEL WASM Numerical Laboratory — Additive Contract Extensions (`CONTRACTS_V3`)

- **Applies to:** Waves 5–8 (MOHID Native ZIP Ingestion, Semi-Implicit ADI, Stage 1 Forcings/Boxes, Multi-Tracer Biogeochemistry, Cohesive Sediments/Lagrangian, and Stage 2 Full 3D Mixed-Precision CSR)
- **Compatibility Rule:** **100% additive and backwards-compatible** with `shel-scenario/v1` ([CONTRACTS.md](./CONTRACTS.md)) and `CONTRACTS_V2` ([CONTRACTS_V2.md](./CONTRACTS_V2.md)). Every new `ScenarioConfig` field is optional in TypeScript (`?`) and annotated `#[serde(default)]` in Rust (`src/wasm-engine/src/config.rs`).
- **Upstream MOHID Input Spec:** `/home/guillaume-riflet/git/Mohid/docs/aibrain/mohid_zip_shel_contract.md` (`docs/html/mohid-input-contract.html`)

---

## 1. `IntegratorKind` Extension (`src/web-lab/src/contracts/scenario.ts` & `src/wasm-engine/src/config.rs`)

```ts
export type IntegratorKind =
  | 'leapfrog_asselin'
  | 'rk2_heun'
  | 'fv_rusanov'
  | 'fv_hll'
  | 'semi_implicit_adi'; // Wave 5A (Epic E5.0): Segmented 1D Thomas ADI for high-CFL coastal/MOHID runs
```

---

## 2. Stage 1 MOHID ZIP & Forcing Extensions (Waves 5B–5C, Epics E5.1–E5.2)

```ts
export interface MohidImportReport {
  bundleName: string;
  selectedLevel: string;
  stageMode: '2d_barotropic' | '3d_stage2_deferred';
  mapped: string[];
  approximated: string[];     // e.g., ADI DT clamped for explicit mode, stretched XX/YY averaged
  deferredStage2: string[];   // e.g., 63 Cartesian layers, GOTM, baroclinic T/S
  warnings: string[];
}

export interface TidalConstituent {
  name: string;               // "M2" | "S2" | "N2" | "K2" | "K1" | "O1" | "P1" | "Q1" ...
  amplitudeM: number;
  phaseDeg: number;           // Greenwich phase lag g [deg]
  omegaRadS: number;          // Angular frequency [rad/s]
}

export interface TidalBoundaryForcingV3 {
  mode: 'harmonics' | 'timeseries';
  refLevelM: number;
  constituents?: TidalConstituent[];
  seriesTimesSec?: number[];
  seriesEtaM?: number[];
  edges: ('north' | 'south' | 'east' | 'west')[];
}

export interface RiverDischargeV3 {
  id: string;
  name: string;
  ix: number;                 // 0-based column (J_CELL - 1)
  iy: number;                 // 0-based row (I_CELL - 1)
  slowStartSec: number;       // Linear ramp duration [s]
  isOutflow: boolean;         // Sign flip for intakes
  timesSec: number[];
  flowM3S: number[];          // Piecewise-linear Q(t) [m^3/s]
  tracerConc?: number[];      // Optional river tracer concentration C(t)
}

export interface AtmosphereSeriesV3 {
  timesSec: number[];
  uWindMs: number[];
  vWindMs: number[];
  pressurePa?: number[];
  invertedBarometer: boolean; // IMPOSE_INVERTED_BAROMETER : 1
  refPressurePa: number;      // Default 101325.0 Pa
}

export interface FluxBoxPolygonV3 {
  id: number;
  name: string;
  verticesXY: [number, number][];
}

export interface MooringProbeV3 {
  name: string;
  ix: number;
  iy: number;
}
```

Optional top-level additions on `ScenarioConfig`:

```ts
export interface ScenarioConfigV3Extensions {
  epochStartIso?: string;
  tidalForcing?: TidalBoundaryForcingV3;
  atmosphereSeries?: AtmosphereSeriesV3;
  riverDischarges?: RiverDischargeV3[];
  fluxBoxes?: FluxBoxPolygonV3[];
  mooringProbes?: MooringProbeV3[];
  mohidImportReport?: MohidImportReport;
  waterQuality?: WaterQualityConfigV3; // Wave 6: 14-species pelagic biogeochemistry (`ModuleWaterQuality`)
  sediments?: SedimentConfigV3;        // Wave 7: Cohesive sediments (Krone/Partheniades) & benthic coupling
  lagrangian?: LagrangianConfigV3;     // Wave 7: 3D turbulent random walk, beaching, decay & oil weathering
  stage2?: Stage2ConfigV3;
}
```

### `WaterQualityConfigV3` & Packed Field IDs (`60..=73`, Wave 6)
When `waterQuality.enabled === true`, `MultiTracerState` transports and reacts 14 coupled pelagic species sharing one reusable scratch workspace (`pack_field_f32` IDs `60..=73`):
`60=salinity`, `61=temperature`, `62=oxygen`, `63=bod`, `64=nh4`, `65=no2`, `66=no3`, `67=pon`, `68=don`, `69=po4`, `70=pop`, `71=dop`, `72=phyto`, `73=zoo`.

### `SedimentConfigV3`, `LagrangianConfigV3` & Packed Field IDs (`80..=84`, Wave 7)
When `sediments.enabled === true`, `SedimentState` transports suspended cohesive sediment (`spm` [kg/m³]), tracks erodible bed mass (`bedMass` [kg/m²]), computes bed shear stress $\tau_b = \rho_0 C_d |\mathbf{u}|^2$, applies exact exponential Krone deposition + supply-limited Partheniades erosion, and optionally couples local `spm` light extinction + benthic SOD / $\text{NH}_4$ / $\text{PO}_4$ fluxes into `WaterQualityState` (`pack_field_f32` IDs `80..=84`):
`80=spm_kg_m3`, `81=bed_mass_kg_m2`, `82=tau_bed_pa`, `83=erosion_flux_kg_m2_s`, `84=benthic_sod_g_m2_day`.

When `lagrangian.enabled === true`, `DrifterEnsemble` extends RK4 advection with deterministic 3D Box–Muller turbulent random walk ($\langle\Delta x^2\rangle = 2K_h t$, $\langle\Delta z^2\rangle = 2K_v t$), buoyancy/settling velocity $w_b$, surface windage $\alpha_w \mathbf{u}_{\text{wind}}$, coastline beaching & tidal resuspension, 1st-order mass decay ($T_{90}$), and MOHID `ModuleOil_0D` weathering (evaporation, Mackay emulsification $Y_w$, natural dispersion).

---

## 3. Stage 2 Full 3D, CSR Packing & Mixed-Precision Forward Contract (Wave 8, Epic E8.0)

```ts
export interface Stage2ConfigV3 {
  enabled: boolean;
  /** Default: 'mixed_f64_f32' (2x less 3D RAM, 4x f32 SIMD lanes, exact f64 conservation).
   *  Use 'strict_f64' for machine-epsilon MOHID Fortran golden calibration fixtures. */
  precisionMode: 'mixed_f64_f32' | 'strict_f64';
  csrActiveWaterPacking: boolean; // Column-first in z, skips land/rock cells
  verticalGrid: {
    kind: 'cartesian' | 'sigma' | 'sigma_top';
    domainDepthM: number;
    layers: number[];
    removeLandBottomLayers: boolean;
  };
  verticalMixing: {
    scheme: 'constant' | 'pacanowski_philander' | 'gotm_keps' | 'gotm_my25';
    nuV0: number;
    nuVMax: number;
    implicitThomasVertical: boolean;
  };
  baroclinic3D?: {
    enabled: boolean;
    eos: 'unesco_1983' | 'teos10';
    coareHeatFlux: boolean;
  };
}
```

### Precision Boundary Invariants (`Core3D<B: BulkFloat>`)
* **Always `f64`:** 2D free-surface $\eta$, total depth $H$, bathymetry $d$, barotropic transports $(U, V)$, ADI & vertical Thomas tridiagonal pivots/accumulators, $\Delta z_k$, and global/box conservation integrals (volume, salt, heat, tracer mass, KE/APE/TE).
* **Monomorphized Bulk `B = f32` in `'mixed_f64_f32'` (`f64` in `'strict_f64'`):** Packed CSR 3D $u_{3D}, v_{3D}, w_{3D}, T, S$, **density anomaly $\rho' = \rho - \rho_0$** (never absolute $\rho \approx 1025\text{ kg/m}^3$), $\nu_V, K_V$, and optional two-equation turbulence $(k, \varepsilon)$.
* **Packed WebGL Field IDs (`90..=97`):** `90=u_surface`, `91=v_surface`, `92=u_bottom`, `93=v_bottom`, `94=w_mid`, `95=temp_surface`, `96=salt_surface`, `97=rho_prime_surface`.

---

## 4. `#[wasm_bindgen]` Memory & Verification ABI Additions (`ShelEngine`)

| Method | Signature | Purpose |
|---|---|---|
| `memory_bytes_estimate` | `pub fn memory_bytes_estimate(&self) -> usize` | Sums allocated heap buffer capacities (`Vec::capacity() * size_of::<T>()`) across `Grid`, state fields, `SolverWorkspace`, `DiagnosticsBuffers`, `RhsDiagnosticsBuffers`, `DrifterEnsemble`, `TwoLayerState`, `FluxBoxesState`, `WaterQualityState`, `SedimentState`, and `Hydro3DState` for headless CI memory regression gates. |
| `flux_boxes_telemetry_json` | `pub fn flux_boxes_telemetry_json(&self) -> String` | Returns online C-grid closed-polygon box volumes, mean surface elevations, tracer masses, net boundary inflows, and pairwise inter-box volume & tracer fluxes as JSON (`boxes: []`, `interfaces: []` when disabled). |
| `mooring_probes_json` | `pub fn mooring_probes_json(&self) -> String` | Batch-samples all configured `mooringProbes` (`name`, `ix`, `iy`, `time`, `eta`, `h`, `u`, `v`, `speed`, `pv`, `tracer`, `wet`) as a JSON array (`"[]"` when empty). |
| `water_quality_telemetry_json` | `pub fn water_quality_telemetry_json(&self) -> String` | Returns global pelagic N/P mass integrals (`totalNitrogenKg`, `totalPhosphorusKg`) and volume-weighted mean/min state across all 14 `WaterQuality` species (`"null"` when disabled). |
| `sediment_telemetry_json` | `pub fn sediment_telemetry_json(&self) -> String` | Returns total water/bed/combined cohesive sediment mass [kg], mean/max SPM, mean bed mass, mean/max $\tau_b$, and net erosion flux (`"null"` when disabled). |
| `lagrangian_telemetry_json` | `pub fn lagrangian_telemetry_json(&self) -> String` | Returns particle counts (`alive`, `beached`, `exited`), remaining mass [kg], mean oil evaporation & emulsification $Y_w$, and ensemble position mean/variance (`varX`, `varY`, `meanZ`). |
| `hydro3d_telemetry_json` | `pub fn hydro3d_telemetry_json(&self) -> String` | Returns 3D CSR active-cell counts, fill ratio, precision mode, surface/bottom speeds, max $|w|$, max $\nu_V$, global `f64` volume/salt/heat integrals, and `heapBytes3d` (`"null"` when disabled). |
| `hydro3d_column_profile_json` | `pub fn hydro3d_column_profile_json(&mut self, iy: usize, ix: usize) -> String` | Returns the full vertical column profile (`zMidM`, `dzM`, `uMs`, `vMs`, `wMs`, `tempC`, `saltPsu`, `rhoPrimeKgM3`, `nuVM2s`, `kVM2s`) at `(iy, ix)` (`"null"` when disabled). |
