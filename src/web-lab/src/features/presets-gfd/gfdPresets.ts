import { createDefaultSide, type ScenarioConfig } from '../../contracts';

/**
 * Calibrated Wave 4 Stream B1 Geophysical Fluid Dynamics (GFD) Preset Pack:
 *
 * 1. `b1-stommel-gyre`        — Single-gyre beta-plane Stommel Western Boundary Intensification
 * 2. `b1-munk-double-gyre`    — Double-gyre Munk viscous WBC & separating mid-basin jet
 * 3. `b1-coastal-kelvin`      — Coast-trapped Kelvin wave along Southern coast (f > 0, eastward)
 * 4. `b1-equatorial-kelvin`   — Equatorial beta-plane eastward Kelvin waveguide (f0 = 0, beta > 0)
 * 5. `b1-von-karman-sustained`— Sustained island wake Von Karman vortex street (Re = 100, D/dx = 24, U0 = 0.5 m/s)
 *
 * All 5 presets are calibrated well inside the 2D C-grid Leapfrog + Robert-Asselin
 * stability limit (`cfl1d <= 0.28`, `2 * cfl2d < 0.89`).
 */

export interface GfdAnalyticalScales {
  /** Characteristic water depth H (m) */
  depthMeanM: number;
  /** Shallow-water gravity wave speed c = sqrt(g * H) (m/s) */
  gravityWaveSpeedMs: number;
  /** Barotropic Rossby deformation radius Rd = c / |f0| (m), or null if f0 ~ 0 */
  rossbyRadiusM: number | null;
  /** Grid cells per Rossby radius Rd / min(dx, dy) */
  cellsPerRossby: number | null;
  /** Equatorial Rossby deformation radius L_eq = sqrt(c / |beta|) (m), or null if beta ~ 0 */
  equatorialRadiusM: number | null;
  /** Grid cells per equatorial radius L_eq / dy */
  cellsPerEquatorialRadius: number | null;
  /** Stommel western boundary layer width delta_S = r / (|beta| * H) (m), or null if not active */
  stommelWidthM: number | null;
  /** Grid cells per Stommel width delta_S / dx */
  cellsPerStommelWidth: number | null;
  /** Munk western boundary layer width delta_M = (nu / |beta|)^(1/3) (m), or null if not active */
  munkWidthM: number | null;
  /** Grid cells per Munk width delta_M / dx */
  cellsPerMunkWidth: number | null;
  /** Island wake Reynolds number Re = U0 * D / nu, or null when not an island-wake scenario */
  reynoldsNumber: number | null;
  /** Estimated Von Karman shedding period T = D / (0.165 * U0) (s) */
  strouhalPeriodSec: number | null;
  /** 1D gravity-wave CFL: c * dt / min(dx, dy) */
  cfl1d: number;
  /** 2D gravity-wave CFL: c * dt * sqrt(1/dx^2 + 1/dy^2) */
  cfl2d: number;
  /** Exact 2D C-grid Leapfrog stability number: 2 * cfl2d (stable < sqrt(1 - 2*alpha) ~ 0.894) */
  leapfrogStabilityRatio: number;
  /** Short classification label for the active GFD regime */
  dominantRegimeLabel: string;
}

/**
 * Compute live analytical geophysical fluid dynamics scales for any `ScenarioConfig`.
 */
export function computeGfdAnalyticalScales(scenario: ScenarioConfig): GfdAnalyticalScales {
  const { dx, dy } = scenario.grid;
  const { dt } = scenario.time;
  const { gravity, coriolis, viscosity, bottomFriction } = scenario.physics;

  const p = scenario.bathymetry.params;
  const depthMeanM = Math.max(
    1e-3,
    p.depth0 ?? p.depth ?? p.depthDeep ?? p.depth_deep ?? 100.0,
  );
  const g = gravity > 0 ? gravity : 9.81;
  const gravityWaveSpeedMs = Math.sqrt(g * depthMeanM);

  const minGrid = Math.max(1e-6, Math.min(dx, dy));
  const cfl1d = (gravityWaveSpeedMs * dt) / minGrid;
  const cfl2d = gravityWaveSpeedMs * dt * Math.sqrt(1 / (dx * dx) + 1 / (dy * dy));
  const leapfrogStabilityRatio = 2 * cfl2d;

  const absF0 = coriolis.enabled ? Math.abs(coriolis.f0) : 0;
  const absBeta =
    coriolis.enabled && coriolis.mode === 'beta_plane' ? Math.abs(coriolis.beta) : 0;

  const rossbyRadiusM = absF0 > 1e-12 ? gravityWaveSpeedMs / absF0 : null;
  const cellsPerRossby = rossbyRadiusM !== null ? rossbyRadiusM / minGrid : null;

  const equatorialRadiusM =
    absBeta > 1e-18 ? Math.sqrt(gravityWaveSpeedMs / absBeta) : null;
  const cellsPerEquatorialRadius =
    equatorialRadiusM !== null ? equatorialRadiusM / Math.max(1e-6, dy) : null;

  const linearR =
    bottomFriction.scheme === 'linear' && bottomFriction.linearDragR > 0
      ? bottomFriction.linearDragR
      : 0;
  const stommelWidthM =
    absBeta > 1e-18 && linearR > 0 ? linearR / (absBeta * depthMeanM) : null;
  const cellsPerStommelWidth =
    stommelWidthM !== null ? stommelWidthM / Math.max(1e-6, dx) : null;

  const nu = viscosity.enabled && viscosity.nu > 0 ? viscosity.nu : 0;
  const munkWidthM =
    absBeta > 1e-18 && nu > 0 ? Math.cbrt(nu / absBeta) : null;
  const cellsPerMunkWidth =
    munkWidthM !== null ? munkWidthM / Math.max(1e-6, dx) : null;

  const islandRadius =
    scenario.bathymetry.preset === 'island' ? (p.radius ?? 0) : 0;
  const u0 =
    scenario.backgroundInflow?.enabled
      ? Math.abs(scenario.backgroundInflow.u0)
      : Math.abs(scenario.initialVelocity.params.u0 ?? 0);
  const islandDiameter = 2 * islandRadius;
  const reynoldsNumber =
    islandDiameter > 0 && u0 > 0 && nu > 0 ? (u0 * islandDiameter) / nu : null;
  const strouhalPeriodSec =
    islandDiameter > 0 && u0 > 0 ? islandDiameter / (0.165 * u0) : null;

  let dominantRegimeLabel = 'Barotropic Shallow-Water';
  if (scenario.initialElevation.preset === 'equatorial_kelvin' || (absBeta > 1e-18 && absF0 < 1e-12)) {
    dominantRegimeLabel = 'Equatorial β-Plane Waveguide';
  } else if (scenario.initialElevation.preset === 'coastal_kelvin_pulse') {
    dominantRegimeLabel = 'Coastal Kelvin Wave';
  } else if (reynoldsNumber !== null) {
    dominantRegimeLabel = `Island Wake (Re ≈ ${Math.round(reynoldsNumber)})`;
  } else if (stommelWidthM !== null && (munkWidthM === null || stommelWidthM >= munkWidthM)) {
    dominantRegimeLabel = 'Stommel Western Boundary Layer';
  } else if (munkWidthM !== null) {
    dominantRegimeLabel = 'Munk Viscous Western Boundary Layer';
  } else if (rossbyRadiusM !== null) {
    dominantRegimeLabel = 'Rotating f-Plane';
  }

  return {
    depthMeanM,
    gravityWaveSpeedMs,
    rossbyRadiusM,
    cellsPerRossby,
    equatorialRadiusM,
    cellsPerEquatorialRadius,
    stommelWidthM,
    cellsPerStommelWidth,
    munkWidthM,
    cellsPerMunkWidth,
    reynoldsNumber,
    strouhalPeriodSec,
    cfl1d,
    cfl2d,
    leapfrogStabilityRatio,
    dominantRegimeLabel,
  };
}

export function createStommelGyrePreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-stommel-gyre',
    name: 'B1-Stommel: Western Boundary Intensification (Single Gyre)',
    description:
      'Classic Stommel (1948) single subtropical gyre on a β-plane (f0 = 7×10⁻⁵ s⁻¹, β = 2×10⁻¹¹ m⁻¹s⁻¹) forced by τ_x(y) = −τ0 cos(πy/Ly) with linear bottom drag (δ_S = r/(βH) = 200 km). Toggle β = 0 to compare symmetric f-plane vs. Gulf Stream western intensification.',
    teaches:
      'Stommel (1948) planetary β-effect physics: how Sverdrup interior return flow balances wind-stress curl while linear bottom drag closes vorticity in a narrow intensified western boundary current (δ_S = r/(βH)).',
    grid: { nx: 64, ny: 64, dx: 50000, dy: 50000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 180, numSteps: 3200, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 7.0e-5, beta: 2.0e-11, latitudeDeg: 28.7 },
      viscosity: { enabled: true, nu: 4000.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 2.0e-3, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    windPattern: {
      kind: 'single_gyre_cosine',
      tau0: 0.12,
      gyreLobes: 1,
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: createDefaultSide('closed_freeslip'),
        west: createDefaultSide('closed_freeslip'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 500 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 1500.0,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 1.0, width: 600000, x_offset: 0, y_offset: 0, horizontal: 1 },
    },
  };
}

export function createMunkDoubleGyrePreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-munk-double-gyre',
    name: 'B1-Munk-DoubleGyre: Viscous Double-Gyre & Separating Jet',
    description:
      'Munk (1950) subtropical + subpolar double-gyre ocean forced by τ_x(y) = −τ0 cos(2πy/Ly) with lateral viscosity ν = 5×10⁴ m²/s (δ_M = (ν/β)^(1/3) ≈ 136 km) and no-slip walls, driving colliding western boundary currents that separate eastward into a free mid-basin jet.',
    teaches:
      'Munk (1950) viscous western boundary currents (δ_M = (ν/β)^(1/3)), no-slip lateral vorticity production, and mid-basin jet separation where subtropical and subpolar gyres collide—traced via 5th-order MP5 dye.',
    grid: { nx: 64, ny: 64, dx: 50000, dy: 50000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 180, numSteps: 4000, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 7.0e-5, beta: 2.0e-11, latitudeDeg: 28.7 },
      viscosity: { enabled: true, nu: 50000.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 3.0e-4, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    windPattern: {
      kind: 'double_gyre_sinusoidal',
      tau0: 0.16,
      gyreLobes: 2,
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides: {
        north: createDefaultSide('closed_noslip'),
        south: createDefaultSide('closed_noslip'),
        east: createDefaultSide('closed_noslip'),
        west: createDefaultSide('closed_noslip'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 500 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 1500.0,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 1.0, width: 500000, x_offset: 0, y_offset: 0, horizontal: 1 },
    },
  };
}

export function createCoastalKelvinPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-coastal-kelvin',
    name: 'B1-Coastal-Kelvin: Coast-Trapped Kelvin Wave (Southern Coast)',
    description:
      'Northern-Hemisphere coast-trapped Kelvin wave hugging the Southern wall with offshore exponential decay exp(−y/Rd) (Rd ≈ 99 km, c = √(gH) ≈ 9.9 m/s) and open East/West Flather boundaries. Flip f0 → −f0 to reverse propagation direction.',
    teaches:
      'Nondispersive coast-trapped Kelvin wave dynamics: pure gravity-wave speed c = √(gH) with geostrophic offshore decay exp(−y/Rd), strict one-way propagation (coast on the right in NH), and low-damping Asselin filtering (ν_A = 0.04).',
    grid: { nx: 160, ny: 64, dx: 10000, dy: 10000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 250, numSteps: 800, asselinNu: 0.04, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('flather'),
        south: createDefaultSide('closed_freeslip'),
        east: createDefaultSide('flather'),
        west: createDefaultSide('flather'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 10 } },
    initialElevation: {
      preset: 'coastal_kelvin_pulse',
      params: { amp: 0.15, x0: 250000, sigma_x: 90000 },
    },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: false,
      diffusivityK: 0,
      initPreset: 'cylinder',
      params: { c0: 1.0, radius: 60000 },
    },
  };
}

export function createEquatorialKelvinPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-equatorial-kelvin',
    name: 'B1-Equatorial-Kelvin: Equatorial β-Plane Eastward Waveguide',
    description:
      'Equatorial β-plane Kelvin wave (f0 = 0, β = 2.28×10⁻¹¹ m⁻¹s⁻¹, L_eq = √(c/β) ≈ 659 km) trapped symmetrically around the equator with Gaussian meridional decay exp(−β(y−y_c)²/(2c)), propagating strictly Eastward at c = √(gH).',
    teaches:
      'Equatorial waveguide trapping (exp(−βy²/2c) at scale L_eq = √(c/β)) where f = βy changes sign, driving strictly eastward ENSO-like barotropic Kelvin pulses along the equator.',
    grid: { nx: 160, ny: 64, dx: 80000, dy: 80000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 2000, numSteps: 700, asselinNu: 0.04, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 0, beta: 2.28e-11, latitudeDeg: 0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: createDefaultSide('flather'),
        west: createDefaultSide('flather'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 10 } },
    initialElevation: {
      preset: 'equatorial_kelvin',
      params: { amp: 0.2, x0: 2400000, sigma_x: 720000 },
    },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: false,
      diffusivityK: 0,
      initPreset: 'cylinder',
      params: { c0: 1.0, radius: 400000 },
    },
  };
}

export function createVonKarmanSustainedPreset(): ScenarioConfig {
  const westSide = createDefaultSide('inflow_geostrophic');
  westSide.sponge = { enabled: true, widthCells: 6, gamma: 0.08 };
  const eastSide = createDefaultSide('inflow_geostrophic');
  eastSide.sponge = { enabled: true, widthCells: 8, gamma: 0.08 };

  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-von-karman-sustained',
    name: 'B1-VonKarman-Sustained: Island Wake Vortex Street (256×96, Re ≈ 300)',
    description:
      'Max-width 256×96 calibrated sustained Von Kármán vortex street behind a circular no-slip island (D = 96 m, D/Δx = 24, 8.5D wake length, H = 2.5 m, Fr = 0.10, U0 = 0.5 m/s, ν = 0.16 m²/s biharmonic + true no-slip wall shear → Re = 300, St ≈ 0.19, 0.5Δy symmetry seed) using active inflow_geostrophic OBCs + 6-needle wind-tunnel smoke rake advected by 5th-order Beckers MP5 + SSP-RK3.',
    teaches:
      'Bluff-body boundary-layer separation and Strouhal vortex shedding (St ≈ 0.19 at Re = 300), demonstrating the numerical synergy of scale-selective biharmonic viscosity, true no-slip wall stress, active geostrophic inflow OBCs, and 5th-order MP5 + SSP-RK3 filament advection.',
    grid: { nx: 256, ny: 96, dx: 4.0, dy: 4.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.18, numSteps: 28000, asselinNu: 0.06, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 },
      viscosity: { enabled: true, nu: 0.16, scheme: 'biharmonic', noslipWallStress: true },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    backgroundInflow: {
      enabled: true,
      u0: 0.5,
      v0: 0.0,
      geostrophicEta: true,
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: eastSide,
        west: westSide,
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'island',
      params: { depth0: 2.5, radius: 48.0, x0: 200.0, y0: 196.0, land_value: -99 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'uniform_jet', params: { u0: 0.5, v0: 0.0 } },
    tracer: {
      enabled: true,
      diffusivityK: 0.002,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 0.0, width: 8.0, x_offset: -392.0, y_offset: 0.0 },
    },
    dyeEmitters: [
      // 6-needle non-stagnating wind-tunnel dye rake (Taneda / Van Dyke style):
      // 1 & 2. Twin fast-flow separation-shoulder ports (+-1.17 R, zero nose stagnation hotspot)
      {
        enabled: true,
        kind: 'point',
        xMeters: 196.0,
        yMeters: 252.0,
        radiusM: 3.4,
        concentration: 1.0,
      },
      {
        enabled: true,
        kind: 'point',
        xMeters: 196.0,
        yMeters: 140.0,
        radiusM: 3.4,
        concentration: 1.0,
      },
      // 3 & 4. Upper/lower front-quadrant needles (+-0.46 R) -> wrap tightly into inner vortex spirals
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 218.0,
        radiusM: 3.0,
        concentration: 0.85,
      },
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 174.0,
        radiusM: 3.0,
        concentration: 0.85,
      },
      // 5 & 6. Outer meandering-envelope needles (+-1.83 R) -> frame smooth wake undulations
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 284.0,
        radiusM: 2.6,
        concentration: 0.55,
      },
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 108.0,
        radiusM: 2.6,
        concentration: 0.55,
      },
    ],
    rhsDiagnostics: {
      enabled: false,
      wakeBox: { ixMin: 60, ixMax: 240, iyMin: 10, iyMax: 86 },
      sectionFluxIndices: [24, 120, 210],
    },
  };
}

export const GFD_PRESETS: ScenarioConfig[] = [
  createStommelGyrePreset(),
  createMunkDoubleGyrePreset(),
  createCoastalKelvinPreset(),
  createEquatorialKelvinPreset(),
  createVonKarmanSustainedPreset(),
];

export const GFD_PRESET_PACK_ID = 'b1-gfd-gyres-kelvin-pack';
