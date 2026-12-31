/**
 * Frozen ScenarioConfig v1 contract — shared across Model Builder (Stream 2),
 * Telemetry Lab (Stream 3), Stencil Method Kit (Stream 4), and Rust WASM Engine (Stream 1).
 *
 * SI units everywhere. All 2D arrays are row-major (ny, nx) with j=0 South, i=0 West.
 */

export type BoundaryKind =
  | 'closed_noslip'
  | 'closed_freeslip'
  | 'radiative'
  | 'flather'
  | 'neumann'
  | 'periodic'
  | 'inflow_geostrophic';

export type BoundaryKindV2 = BoundaryKind;

export const INTEGRATOR_LABELS = {
  leapfrog_asselin: 'Leapfrog + Asselin',
  rk2_heun: 'RK2 / Heun',
  ho_2d_rk4: 'High-Order 2D SWE (O6 + U5-2D + RK4)',
  fv_rusanov: 'Finite volume (Rusanov)',
  fv_hll: 'Finite volume (HLL)',
  semi_implicit_adi: 'Semi-Implicit ADI (High-CFL)',
  leapfrog_asselin_matlab_start: 'Leapfrog + Asselin (historical MATLAB startup)',
} as const;
export type IntegratorKind = keyof typeof INTEGRATOR_LABELS;
export type CoriolisMode = 'f_plane' | 'beta_plane';
export type ViscosityScheme = 'laplacian_matlab' | 'biharmonic';
export type AdvectionScheme =
  | 'centered_flux_matlab'
  | 'upwind_first'
  | 'muscl'
  | 'beckers_u3'
  | 'beckers_u5'
  | 'u1_2d'
  | 'muscl_2d'
  | 'u3_2d'
  | 'u5_2d';
export type TracerAdvectionScheme =
  | 'tvd_mc'
  | 'upwind_first'
  | 'koren_u3'
  | 'mp5'
  | 'u1_2d'
  | 'muscl_2d'
  | 'u3_2d'
  | 'u5_2d';
export type BottomFrictionScheme = 'none' | 'linear' | 'loglaw_matlab';
export type WindScheme = 'matlab_piecewise' | 'constant_cd';
export type WindPattern =
  | 'uniform'
  | 'double_gyre_sinusoidal'
  | 'single_gyre_cosine'
  | 'zonal_channel_jet';
export type OpenBoundaryNumerics = 'matlab' | 'legacy';

export type BathymetryPreset =
  | 'flat'
  | 'bump'
  | 'seamount'
  | 'step'
  | 'island'
  | 'sloping_beach'
  | 'shelf_slope'
  | 'canyon'
  | 'custom';

export type ElevationPreset =
  | 'flat'
  | 'gaussian'
  | 'dipole'
  | 'dam_break'
  | 'plane_wave'
  | 'geostrophic_from_u'
  | 'coastal_kelvin_pulse'
  | 'equatorial_kelvin'
  | 'vortex_merger'
  | 'solitary_wave'
  | 'turbulent_eddies'
  | 'custom';

export interface ImportedBathymetryMeta {
  sourceName: string;
  format: 'esri_asc' | 'geotiff' | 'png_heightmap' | 'csv' | 'bundled_tile' | 'mohid_griddata_2d';
  lonMinDeg?: number;
  lonMaxDeg?: number;
  latMinDeg?: number;
  latMaxDeg?: number;
  verticalOffsetM: number;
  landThresholdM: number;
}

export interface FiniteVolumeConfig {
  reconstruction: 'piecewise_constant' | 'muscl_minmod';
  wellBalanced: boolean;
  dryTolerance: number;
}

export interface RhsWakeBox {
  ixMin: number;
  ixMax: number;
  iyMin: number;
  iyMax: number;
}

export interface RhsDiagnosticsConfig {
  enabled: boolean;
  /** Optional interior wake-box bounds (excludes boundary sponge corners from enstrophy/OW/vorticity stats) */
  wakeBox?: RhsWakeBox;
  /** Track zonal section volume flux Q(x,t) = ∫ H u dy at specified x-indices & island lift/drag C_L, C_D */
  sectionFluxIndices?: number[];
}

export interface WindPatternConfig {
  kind: WindPattern;
  tau0: number;
  gyreLobes?: number;
}

export interface BackgroundInflowConfig {
  enabled: boolean;
  u0: number;
  v0?: number;
  geostrophicEta: boolean;
}

export interface DriftersConfig {
  enabled: boolean;
  maxCount: number;
  trailLength: number;
  initPattern: 'none' | 'grid_5x5' | 'cross_transect' | 'eddy_ring';
}

export interface DyeEmitterConfig {
  enabled: boolean;
  kind: 'point' | 'vertical_line';
  xMeters: number;
  yMeters: number;
  halfLengthM?: number;
  radiusM: number;
  concentration: number;
}

export interface TwoLayerConfig {
  enabled: boolean;
  rho1: number;
  rho2: number;
  upperLayerRestDepth: number;
  interfacialDrag: number;
  initialInterfacePreset: 'flat' | 'gaussian_pycnocline' | 'internal_kelvin' | 'shear_jet';
  interfaceAmp: number;
  interfaceSigma: number;
}

export interface TidalConstituent {
  name: string;
  amplitudeM: number;
  phaseDeg: number;
  omegaRadS: number;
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
  ix: number;
  iy: number;
  slowStartSec: number;
  isOutflow: boolean;
  timesSec: number[];
  flowM3S: number[];
  tracerConc?: number[];
  wqLoads?: Record<string, number>;
}

export interface AtmosphereSeriesV3 {
  timesSec: number[];
  uWindMs: number[];
  vWindMs: number[];
  pressurePa?: number[];
  invertedBarometer: boolean;
  refPressurePa: number;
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

export interface MohidImportReport {
  bundleName: string;
  selectedLevel: string;
  stageMode: '2d_barotropic' | '3d_stage2_deferred';
  mapped: string[];
  approximated: string[];
  deferredStage2: string[];
  warnings: string[];
}

export interface WaterQualityInitialV3 {
  salinity?: number;
  temperature?: number;
  oxygen?: number;
  bod?: number;
  nh4?: number;
  no2?: number;
  no3?: number;
  pon?: number;
  don?: number;
  po4?: number;
  pop?: number;
  dop?: number;
  phyto?: number;
  zoo?: number;
  customFields?: Record<string, number[]>;
}

export interface WaterQualityConfigV3 {
  enabled: boolean;
  diffusivityK?: number;
  advectionScheme?: 'tvd_mc' | 'upwind_first';
  transportEnabled?: boolean;
  surfaceIrradianceWM2?: number;
  diurnalLight?: boolean;
  keBackground?: number;
  kePhyto?: number;
  keSpm?: number;
  spmMgL?: number;
  reaerationEnabled?: boolean;
  reaerationKaDay?: number;
  windSpeedMs?: number;
  phytoGrowMax?: number;
  phytoRespEndog?: number;
  phytoPhotoresp?: number;
  phytoExcretion?: number;
  phytoMortMax?: number;
  phytoMortKs?: number;
  phytoNKs?: number;
  phytoPKs?: number;
  phytoIOpt?: number;
  phytoTOptMin?: number;
  phytoTOptMax?: number;
  phytoTMin?: number;
  phytoTMax?: number;
  phytoNcRatio?: number;
  phytoPcRatio?: number;
  phytoSolExcrFrac?: number;
  phytoDonExcrFrac?: number;
  zooGrowMax?: number;
  zooIngMax?: number;
  zooAssimEff?: number;
  zooPreyKs?: number;
  zooPreyMin?: number;
  zooRespRef?: number;
  zooMortRate?: number;
  zooNcRatio?: number;
  zooPcRatio?: number;
  zooSolExcrFrac?: number;
  zooDonExcrFrac?: number;
  nitriK1Ref?: number;
  nitriK2Ref?: number;
  nitriTheta?: number;
  nitriO2Ks?: number;
  denitRef?: number;
  denitTheta?: number;
  denitO2Ks?: number;
  denitEnabled?: boolean;
  ponDecompRef?: number;
  ponTheta?: number;
  donMinRef?: number;
  donTheta?: number;
  popDecompRef?: number;
  popTheta?: number;
  dopMinRef?: number;
  dopTheta?: number;
  bodRef?: number;
  bodTheta?: number;
  bodO2Ks?: number;
  ocRatio?: number;
  nit1OnRatio?: number;
  nit2OnRatio?: number;
  minOxygen?: number;
  initial?: WaterQualityInitialV3;
}

export interface SedimentConfigV3 {
  enabled: boolean;
  transportEnabled?: boolean;
  diffusivityK?: number;
  advectionScheme?: 'tvd_mc' | 'upwind_first';
  settlingVelocityMs?: number;
  flocculationKf?: number;
  hinderedKh?: number;
  criticalDepositionPa?: number;
  criticalErosionPa?: number;
  erosionRateKgM2S?: number;
  dragCdOverride?: number;
  initialSpmKgM3?: number;
  initialBedMassKgM2?: number;
  customSpm?: number[];
  customBedMass?: number[];
  benthicCoupling?: boolean;
  benthicSod20GM2Day?: number;
  benthicSodTheta?: number;
  benthicSodO2Ks?: number;
  benthicNh4FluxGM2Day?: number;
  benthicPo4FluxGM2Day?: number;
  benthicAnoxicPo4Mult?: number;
}

export interface OilWeatheringConfigV3 {
  enabled: boolean;
  evapMaxFrac?: number;
  evapRateDay?: number;
  temperatureC?: number;
  emulsificationEnabled?: boolean;
  maxWaterContent?: number;
  emulsificationK?: number;
  dispersionRateDay?: number;
}

export interface LagrangianConfigV3 {
  enabled: boolean;
  khM2S?: number;
  kvM2S?: number;
  buoyancyWsMs?: number;
  windage?: number;
  windUMs?: number;
  windVMs?: number;
  beachingEnabled?: boolean;
  beachingProb?: number;
  resuspensionProb?: number;
  decayRateDay?: number;
  initialMassKg?: number;
  initialZM?: number;
  randomSeed?: number;
  oil?: OilWeatheringConfigV3;
}

export interface ScenarioConfigV3Extensions {
  /** Wave 5B: ISO UTC reference epoch for MOHID time-series & harmonic alignment */
  epochStartIso?: string;
  /** Wave 5B: Multi-constituent harmonic or piecewise-linear open-boundary tidal forcing */
  tidalForcing?: TidalBoundaryForcingV3;
  /** Wave 5B: Time-varying meteorological wind + atmospheric pressure + inverted barometer */
  atmosphereSeries?: AtmosphereSeriesV3;
  /** Wave 5B: Point river inflows / intake outflows with slow-start ramp and tracer conc */
  riverDischarges?: RiverDischargeV3[];
  /** Wave 5B: Closed-polygon flux boxes for online C-grid inter-box volume & tracer fluxes */
  fluxBoxes?: FluxBoxPolygonV3[];
  /** Wave 5B: Named mooring probes for batch time-series sampling */
  mooringProbes?: MooringProbeV3[];
  /** Wave 5C: Structured audit report attached by the MOHID ZIP bundle importer */
  mohidImportReport?: MohidImportReport;
  /** Wave 6: Multi-tracer pelagic biogeochemistry (`ModuleWaterQuality` parity) */
  waterQuality?: WaterQualityConfigV3;
  /** Wave 7: Cohesive sediments (Krone/Partheniades) & benthic–pelagic coupling */
  sediments?: SedimentConfigV3;
  /** Wave 7: 3D turbulent random walk, beaching/resuspension, decay & oil weathering */
  lagrangian?: LagrangianConfigV3;
  /** Wave 8 (Stage 2): Full 3D hydrostatic CSR active-water packing & mixed precision */
  stage2?: Stage2ConfigV3;
}

export interface Stage2ConfigV3 {
  enabled: boolean;
  precisionMode?: 'mixed_f64_f32' | 'strict_f64';
  precisionCureMode?: 'none' | 'sr_only' | 'bg_split' | 'bg_split_sr';
  csrActiveWaterPacking?: boolean;
  verticalGrid?: {
    kind?: 'cartesian' | 'sigma' | 'sigma_top';
    domainDepthM?: number;
    layers?: number[];
    nz?: number;
    removeLandBottomLayers?: boolean;
  };
  verticalMixing?: {
    scheme?: 'constant' | 'pacanowski_philander' | 'gotm_keps' | 'gotm_my25';
    nuV0?: number;
    nuVMax?: number;
    kvBg?: number;
    implicitThomasVertical?: boolean;
  };
  baroclinic3D?: {
    enabled: boolean;
    eos?: 'unesco_1983' | 'teos10' | 'tartinville_linear';
    initial3dPreset?:
      | 'stratified_linear'
      | 'ows_papa'
      | 'verzicco_cylinder'
      | 'mahdinia_gaussian'
      | 'tartinville_cylinder'
      | 'coastal_upwelling'
      | 'ekman_pumping'
      | 'lock_exchange'
      | 'gibraltar_exchange'
      | 'dome_overflow'
      | 'river_plume'
      | 'salt_wedge'
      | 'internal_tide_ridge'
      | 'deep_convection'
      | 'internal_soliton'
      | 'lee_waves_sill'
      | 'holmboe_shear'
      | 'symmetric_instability'
      | 'eady_channel'
      | 'taylor_column';
    coareHeatFlux?: boolean;
    surfaceHeatFluxWM2?: number;
    solarIrradianceWM2?: number;
    initialTempC?: number;
    initialSaltPsu?: number;
    tempStratDeltaC?: number;
    saltStratDeltaPsu?: number;
    tempXGradCPerM?: number;
    saltXGradPsuPerM?: number;
    horizontalDiffusivityK?: number;
    advectionEnabled?: boolean;
    pycnoclineDepthM?: number;
    pycnoclineWidthM?: number;
    vortexRadiusM?: number;
    vortexThicknessM?: number;
    vortexZCenterM?: number;
    vortexDeltaTC?: number;
    vortexPeakSpeedMs?: number;
    perturbMode?: number;
    perturbAmp?: number;
  };
  barotropicCoupling?: boolean;
  horizontalViscosityNu?: number;
  momentumAdvection3d?: boolean;
  /** Beckers Vandermonde 3D advection order: 1 (Upwind), 2 (MC-TVD), 3 (U3/Koren, default), 5 (U5/MP5) + SSP-RK3 */
  advectionOrder3d?: 1 | 2 | 3 | 5;
  /** C-grid 3D Coriolis horizontal interpolation order: 2 (bilinear, default), 4 (4th-order Kronecker), or 6 (6th-order 36-pt Kronecker) */
  coriolisOrder3d?: 2 | 4 | 6;
  /** Horizontal pressure-gradient order for 3D baroclinic / barotropic coupling: 2, 4, or 6 (staggered S6 + GL3) */
  pgOrder3d?: 2 | 4 | 6;
  /** Horizontal diffusion / viscosity order: 2 (Laplacian) or 4 (biharmonic / 4th-order) */
  diffusionOrder3d?: 2 | 4;
  /** Opt-in Full 3D/2DV Non-Hydrostatic Fractional-Step Solver (prognostic w* + Line-PCG 3D Poisson q) */
  nonHydrostatic?: boolean;
  /** Shchepetkin & McWilliams (2003) 4th-order Hermite cubic-spline Density-Jacobian baroclinic PG (default true). */
  cubicSplinePg?: boolean;
}

/** v5.0/v5.1 (CONTRACTS_V4): Planetary Spherical Cubed-Sphere GFD preset kinds. */
export type PlanetaryPresetKind =
  | 'williamson_2'
  | 'williamson_5'
  | 'williamson_6'
  | 'galewsky_jet'
  | 'earth_m2_tides'
  | 'jupiter_jets'
  | 'tidally_locked'
  | 'held_suarez_3d'
  | 'tidally_locked_3d'
  | 'earth_3d_ocean'
  | 'moist_itcz_3d'
  | 'snowball_earth_3d';

/** v5.0/v5.1 (CONTRACTS_V4): Planetary Spherical Cubed-Sphere GFD configuration. */
export interface PlanetaryConfigV4 {
  enabled: boolean;
  /** Cells per cubed-sphere face edge (total cells = 6 * nc * nc). Default: 24. */
  nc: number;
  preset: PlanetaryPresetKind;
  /** Planet mean radius [m] (Earth = 6.37122e6, Jupiter = 6.9911e7). */
  radiusM: number;
  /** Planetary angular rotation rate Omega [rad/s] (Earth = 7.29212e-5). */
  omegaRadS: number;
  /** Gravitational acceleration g [m/s^2] (Earth = 9.80616). */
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
  /** Enable embedded Earth continental mask & global ocean bathymetry. */
  useEarthContinents?: boolean;
  /** Enable astronomical M2 lunar equilibrium tidal potential. */
  enableM2Tides?: boolean;
  // ---- Phase 2 (v5.1): 3D Baroclinic Planetary Primitive Equations (`6 x nc x nc x nz`) ----
  /** Number of vertical levels (`>= 2` activates Phase 2 3D Baroclinic GCM). */
  nz?: number;
  /** 3D baroclinic regime: `'atmosphere_sigma'` or `'ocean_boussinesq'`. */
  baroclinicMode?: 'atmosphere_sigma' | 'ocean_boussinesq';
  refPressurePa?: number;
  gasConstantRd?: number;
  specificHeatCp?: number;
  deltaTempYK?: number;
  deltaThetaZK?: number;
  windStressPa?: number;
  // ---- Phase 3 (v5.2): Planetary Climate Feedbacks (Moisture + Sea Ice / Snowball Earth) ----
  enableMoisture?: boolean;
  enableSeaIce?: boolean;
  solarMultiplier?: number;
  /** Semi-implicit barotropic free-surface Helmholtz solver for 3D Ocean OGCM (default true). */
  semiImplicitBarotropic?: boolean;
}

export interface ScenarioConfigV4Extensions {
  /** v5.0 (CONTRACTS_V4): Opt-in Planetary Cubed-Sphere GFD mode. */
  planetary?: PlanetaryConfigV4;
}

export interface ScenarioConfigV2Extensions {
  /** A3: Finite-volume reconstruction & hydrostatic well-balancing options */
  finiteVolume?: FiniteVolumeConfig;
  /** A4: Capture per-term momentum RHS buffers + optional wake/channel validation diagnostics */
  rhsDiagnostics?: RhsDiagnosticsConfig;
  /** B1: Spatial wind curl pattern (defaults to 'uniform' for v1 configs) */
  windPattern?: WindPatternConfig;
  /** B1: Steady background channel inflow (U0, V0, optional geostrophic cross-channel eta_geo(y)) */
  backgroundInflow?: BackgroundInflowConfig;
  /** B2: Metadata attached when bathymetry.preset === 'custom' via importer */
  bathymetryMeta?: ImportedBathymetryMeta;
  /** B3: Initial Lagrangian drifter deployment */
  drifters?: DriftersConfig;
  /** B3: Continuous tracer dye emitter(s) */
  dyeEmitters?: DyeEmitterConfig[];
  /** B4: Opt-in 2-layer reduced-gravity baroclinic solver */
  twoLayer?: TwoLayerConfig;
}

export type VelocityPreset =
  | 'zero'
  | 'geostrophic_gyre'
  | 'uniform_jet'
  | 'solid_body'
  | 'bickley_jet'
  | 'solitary_wave';
export type TracerPreset = 'cylinder' | 'gaussian' | 'stripe' | 'zero' | 'custom';

export interface SpongeConfig {
  enabled: boolean;
  widthCells: number;
  gamma: number;
}

export interface ExternalEtaConfig {
  enabled: boolean;
  amplitude: number;
  periodSec: number;
  phaseRad: number;
}

export interface SideBoundaryConfig {
  kind: BoundaryKind;
  tangentialRadiation: boolean;
  sponge: SpongeConfig;
  externalEta: ExternalEtaConfig;
}

export interface ScenarioConfig
  extends ScenarioConfigV2Extensions,
    ScenarioConfigV3Extensions,
    ScenarioConfigV4Extensions {
  schemaVersion: 'shel-scenario/v1';
  id: string;
  name: string;
  description: string;
  /** Concise physical & numerical learning objective for students and scientists. */
  teaches?: string;
  grid: {
    nx: number;
    ny: number;
    dx: number;
    dy: number;
    xOrigin: number;
    yOrigin: number;
  };
  time: {
    dt: number;
    numSteps: number;
    asselinNu: number;
    integrator: IntegratorKind;
  };
  physics: {
    gravity: number;
    rho0: number;
    coriolis: {
      enabled: boolean;
      mode: CoriolisMode;
      f0: number;
      beta: number;
      latitudeDeg?: number;
    };
    viscosity: {
      enabled: boolean;
      nu: number;
      scheme: ViscosityScheme;
      /** Enforce physical Dirichlet u_wall = 0 shear stress on solid walls (default false for MATLAB parity). */
      noslipWallStress?: boolean;
    };
    advection: {
      enabled: boolean;
      scheme: AdvectionScheme;
    };
    bottomFriction: {
      scheme: BottomFrictionScheme;
      linearDragR: number;
      roughnessLb: number;
      karman: number;
    };
    wind: {
      enabled: boolean;
      scheme: WindScheme;
      uWind: number;
      vWind: number;
      rhoAir: number;
    };
    /** Weakly non-hydrostatic Peregrine (1967) Boussinesq dispersion filter (1 - H^2/3 d_xx) for KdV solitons */
    boussinesqDispersion?: boolean;
  };
  boundaryConditions: {
    openBoundaryNumerics: OpenBoundaryNumerics;
    noslipWalls: boolean;
    sides: {
      north: SideBoundaryConfig;
      south: SideBoundaryConfig;
      east: SideBoundaryConfig;
      west: SideBoundaryConfig;
    };
  };
  wettingDrying: {
    enabled: boolean;
    hDry: number;
    hMin: number;
    dragRampDepth: number;
  };
  bathymetry: {
    preset: BathymetryPreset;
    params: Record<string, number>;
    customDepth?: number[];
  };
  initialElevation: {
    preset: ElevationPreset;
    params: Record<string, number>;
    customEta?: number[];
  };
  initialVelocity: {
    preset: VelocityPreset;
    params: Record<string, number>;
  };
  tracer: {
    enabled: boolean;
    diffusivityK: number;
    initPreset: TracerPreset;
    params: Record<string, number>;
    customTracer?: number[];
    /** Opt-in legacy MATLAB adaptive `dttr` sub-stepping (default false = smooth every-step advection/mixing). */
    adaptiveDttr?: boolean;
    /** Interactive per-step advection scheme: `'tvd_mc'` (2nd-order MUSCL-TVD + SSP-RK2, default) or `'upwind_first'`. */
    advectionScheme?: TracerAdvectionScheme;
  };
}

export function createDefaultSide(kind: BoundaryKind = 'flather'): SideBoundaryConfig {
  return {
    kind,
    tangentialRadiation: kind === 'radiative' || kind === 'flather',
    sponge: { enabled: false, widthCells: 4, gamma: 0.05 },
    externalEta: { enabled: false, amplitude: 0.2, periodSec: 44714, phaseRad: 0 },
  };
}

export function createDefaultScenario(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'ic-b-gaussian-wave',
    name: 'IC-B: Gaussian Surface Wave (Geostrophic Adjustment)',
    description:
      'Rotating Gaussian elevation bump radiating Poincaré gravity waves cleanly through 4-sided Flather characteristic open boundaries while leaving a geostrophic lump over the seamount.',
    teaches:
      'Rossby geostrophic adjustment: how an unbalanced free-surface mound radiates fast Poincaré inertia-gravity waves while retaining a balanced anticyclonic geostrophic core at scale Rd = √(gH)/f, verifying 4-sided Flather radiation.',
    grid: { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 2, numSteps: 2000, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 50.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides: {
        north: createDefaultSide('flather'),
        south: createDefaultSide('flather'),
        east: createDefaultSide('flather'),
        west: createDefaultSide('flather'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'seamount', params: { depth0: 120, amp: 60, sigma: 18000 } },
    initialElevation: { preset: 'gaussian', params: { amp: 0.5, sigma: 12000 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 600.0,
      initPreset: 'cylinder',
      params: { c0: 1.0, radius: 14000, x_offset: 12000, y_offset: -8000 },
    },
  };
}
