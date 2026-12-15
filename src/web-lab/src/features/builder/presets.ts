import { createDefaultScenario, createDefaultSide, type ScenarioConfig } from '../../contracts';

export type PresetCategory = 'benchmark' | 'gfd' | 'coastal';

export interface ScenarioPresetMeta {
  id: string;
  code: string;
  title: string;
  subtitle: string;
  category: PresetCategory;
  highlights: string[];
  create: () => ScenarioConfig;
}

/**
 * 8 Curated Scientifically Authentic SHEL Scenarios (ScenarioConfig v1).
 * Includes the 4 calibrated SHEL benchmarks (IC-G, IC-B, C-SU, T-FT) plus
 * 4 signature geophysical & wetting-drying experiments.
 */
export const SCENARIO_PRESETS: ScenarioPresetMeta[] = [
  {
    id: 'ic-g-geostrophic-seamount',
    code: 'IC-G',
    title: 'Geostrophic Seamount',
    subtitle: 'Calibrated SHEL Taylor-column benchmark over submerged topography.',
    category: 'benchmark',
    highlights: ['f-plane geostrophy', 'Channel walls', 'Flather OBC'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'ic-g-geostrophic-seamount',
      name: 'IC-G: Geostrophic Seamount (Taylor Column)',
      description:
        'Calibrated SHEL IC-G benchmark: uniform zonal inflow in geostrophic balance impinging on a submerged seamount inside a rotating channel with Flather open boundaries.',
      grid: { nx: 33, ny: 55, dx: 10000, dy: 10000, xOrigin: 0, yOrigin: 0 },
      time: { dt: 300, numSteps: 600, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.8,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 1.01e-4, beta: 0, latitudeDeg: 43.83 },
        viscosity: { enabled: true, nu: 0.5, scheme: 'laplacian_matlab' },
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
      bathymetry: {
        preset: 'seamount',
        params: { depth0: 10, amp: 3.0, sigma: 32000, channelWalls: 1 },
      },
      initialElevation: { preset: 'geostrophic_from_u', params: {} },
      initialVelocity: { preset: 'uniform_jet', params: { u0: 0.03, v0: 0 } },
      tracer: {
        enabled: false,
        diffusivityK: 50,
        initPreset: 'stripe',
        params: { c0: 1.0, width: 30000, x_offset: 90000, y_offset: 0 },
      },
    }),
  },
  {
    id: 'ic-b-gaussian-wave',
    code: 'IC-B',
    title: 'Gaussian Surface Wave',
    subtitle: 'Geostrophic adjustment: radiating Poincaré waves leaving a rotating geostrophic lump.',
    category: 'benchmark',
    highlights: ['Geostrophic adjustment', 'f-plane Coriolis', '4-Edge Flather OBC'],
    create: (): ScenarioConfig => createDefaultScenario(),
  },
  {
    id: 'c-su-wind-shelf',
    code: 'C-SU',
    title: 'Wind-Driven Rotating Shelf',
    subtitle: 'Calibrated SHEL Ekman transport, wind stress & horizontal viscosity.',
    category: 'benchmark',
    highlights: ['Piecewise Cd wind', 'Coriolis Ekman', '4-Edge Flather OBC'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'c-su-wind-shelf',
      name: 'C-SU: Wind-Driven Rotating Shelf',
      description:
        'Calibrated SHEL C-SU benchmark: northeastward wind stress (8, 8) m/s driving Ekman transport and inertial oscillations on a rotating 10 m shelf with Flather open boundaries.',
      grid: { nx: 37, ny: 37, dx: 20000, dy: 20000, xOrigin: 0, yOrigin: 0 },
      time: { dt: 500, numSteps: 600, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.8,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 1.01e-4, beta: 0, latitudeDeg: 43.83 },
        viscosity: { enabled: true, nu: 100.0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
        wind: { enabled: true, scheme: 'matlab_piecewise', uWind: 8.0, vWind: 8.0, rhoAir: 1.225 },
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
      bathymetry: { preset: 'flat', params: { depth0: 10 } },
      initialElevation: { preset: 'gaussian', params: { amp: 0.01, sigma: 60000 } },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: {
        enabled: false,
        diffusivityK: 1000,
        initPreset: 'cylinder',
        params: { c0: 1.0, radius: 100000, x_offset: 0, y_offset: 0 },
      },
    }),
  },
  {
    id: 't-ft-tracer-plume',
    code: 'T-FT',
    title: 'Advected & Diffused Tracer Plume',
    subtitle: 'Calibrated SHEL upwind passive tracer benchmark with Flather OBC.',
    category: 'benchmark',
    highlights: ['Upwind Tracer FT', 'K = 5000 m²/s', '4-Edge Flather OBC'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 't-ft-tracer-plume',
      name: 'T-FT: Advected & Diffused Tracer Plume',
      description:
        'Calibrated SHEL T-FT benchmark: cylindrical passive dye patch advected by wind-driven rotating flow with explicit K = 5000 m²/s diffusivity and Flather open boundaries.',
      grid: { nx: 37, ny: 37, dx: 20000, dy: 20000, xOrigin: 0, yOrigin: 0 },
      time: { dt: 500, numSteps: 600, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.8,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 1.01e-4, beta: 0, latitudeDeg: 43.83 },
        viscosity: { enabled: true, nu: 100.0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
        wind: { enabled: true, scheme: 'matlab_piecewise', uWind: 5.0, vWind: 5.0, rhoAir: 1.225 },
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
      bathymetry: { preset: 'flat', params: { depth0: 10 } },
      initialElevation: { preset: 'gaussian', params: { amp: 0.01, sigma: 60000 } },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: {
        enabled: true,
        diffusivityK: 5000.0,
        initPreset: 'cylinder',
        params: { c0: 1.0, radius: 120000, x_offset: 40000, y_offset: -20000 },
      },
    }),
  },
  {
    id: 'island-wake-vortex',
    code: 'WAKE',
    title: 'Island Wake / Vortex Street (256×128)',
    subtitle: 'High-Re biharmonic von Kármán vortex street with true no-slip wall shear & TVD dye.',
    category: 'gfd',
    highlights: ['256×128 (Re≈347, Ro≈1.6)', 'Biharmonic + No-slip shear', 'TVD-MC dye rake'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'island-wake-vortex',
      name: 'Island Wake & Vortex Street (256×128 Biharmonic Re≈347)',
      description:
        'Sustained barotropic flow (U₀ = 0.65 m/s, D = 16 km, H = 16 m, ν = 30 m²/s biharmonic → Re ≈ 347, Ro ≈ 1.63, 0.5Δy symmetry seed) past a circular no-slip island on a low-blockage 256×128 channel (L_y = 8D) with true no-slip wall shear stress, active geostrophic inflow/outflow OBCs, and a 5-needle wind-tunnel smoke rake advected by 5th-order Beckers MP5 + SSP-RK3.',
      grid: { nx: 256, ny: 128, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
      time: { dt: 16, numSteps: 28000, asselinNu: 0.06, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 2.5e-5, beta: 0, latitudeDeg: 10.0 },
        viscosity: { enabled: true, nu: 30.0, scheme: 'biharmonic', noslipWallStress: true },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.005, karman: 0.4 },
        wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
      },
      backgroundInflow: {
        enabled: true,
        u0: 0.65,
        v0: 0.0,
        geostrophicEta: true,
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: true,
        sides: {
          north: createDefaultSide('closed_freeslip'),
          south: createDefaultSide('closed_freeslip'),
          east: {
            ...createDefaultSide('inflow_geostrophic'),
            sponge: { enabled: true, widthCells: 8, gamma: 0.08 },
          },
          west: {
            ...createDefaultSide('inflow_geostrophic'),
            sponge: { enabled: true, widthCells: 6, gamma: 0.08 },
          },
        },
      },
      wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
      bathymetry: {
        preset: 'island',
        params: { depth0: 16, radius: 8000, x0: 48000, y0: 65000 },
      },
      initialElevation: { preset: 'geostrophic_from_u', params: {} },
      initialVelocity: { preset: 'uniform_jet', params: { u0: 0.65, v0: 0 } },
      tracer: {
        enabled: true,
        diffusivityK: 0.25,
        initPreset: 'stripe',
        advectionScheme: 'mp5',
        params: { c0: 0.0, width: 2000, x_offset: -96000, y_offset: 0 },
      },
      dyeEmitters: [
        // 6-needle non-stagnating wind-tunnel dye rake for vibrant, razor-thin spiral filaments
        {
          enabled: true,
          kind: 'point',
          xMeters: 47500,
          yMeters: 74400,
          radiusM: 850,
          concentration: 1.0,
        },
        {
          enabled: true,
          kind: 'point',
          xMeters: 47500,
          yMeters: 55600,
          radiusM: 850,
          concentration: 1.0,
        },
        {
          enabled: true,
          kind: 'point',
          xMeters: 36000,
          yMeters: 68600,
          radiusM: 750,
          concentration: 0.85,
        },
        {
          enabled: true,
          kind: 'point',
          xMeters: 36000,
          yMeters: 61400,
          radiusM: 750,
          concentration: 0.85,
        },
        {
          enabled: true,
          kind: 'point',
          xMeters: 36000,
          yMeters: 79600,
          radiusM: 650,
          concentration: 0.55,
        },
        {
          enabled: true,
          kind: 'point',
          xMeters: 36000,
          yMeters: 50400,
          radiusM: 650,
          concentration: 0.55,
        },
      ],
    }),
  },
  {
    id: 'coastal-sloping-beach',
    code: 'RUNUP',
    title: 'Coastal Sloping Beach Run-Up',
    subtitle: 'Shoaling wave crest climbing and draining an exposed sloping beach.',
    category: 'coastal',
    highlights: ['Wetting & Drying ON', 'West Flather OBC', 'Log-law bottom drag'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'coastal-sloping-beach',
      name: 'Coastal Sloping Beach Run-Up (Wet-Dry)',
      description:
        'Mass-conserving wetting and drying benchmark: an incoming wave packet shoals up a linear beach slope, inundating dry upland cells before receding cleanly through a Western Flather boundary.',
      grid: { nx: 64, ny: 40, dx: 200, dy: 200, xOrigin: 0, yOrigin: 0 },
      time: { dt: 5, numSteps: 800, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 },
        viscosity: { enabled: true, nu: 5.0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'loglaw_matlab', linearDragR: 0, roughnessLb: 0.015, karman: 0.4 },
        wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: false,
        sides: {
          north: createDefaultSide('closed_freeslip'),
          south: createDefaultSide('closed_freeslip'),
          east: createDefaultSide('closed_freeslip'),
          west: createDefaultSide('flather'),
        },
      },
      wettingDrying: { enabled: true, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.35 },
      bathymetry: {
        preset: 'sloping_beach',
        params: { depth0: 10, depth_shallow: -2.0, landHeight: 2.0 },
      },
      initialElevation: {
        preset: 'plane_wave',
        params: { amp: 1.6, wavelength: 6000, angleDeg: 0, x0: 9600, sigma: 1200, localized: 1 },
      },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: {
        enabled: true,
        diffusivityK: 3.0,
        initPreset: 'stripe',
        params: { c0: 1.0, width: 1600, x_offset: 1800, y_offset: 0 },
      },
    }),
  },
  {
    id: 'tidal-estuary-flooding',
    code: 'TIDE',
    title: 'Tidal Estuary Flooding',
    subtitle: 'Periodic M2 Flather tide flooding intertidal flats & central channel.',
    category: 'coastal',
    highlights: ['Wetting & Drying ON', 'M2 Flather η_ext(t)', 'Estuary channel'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'tidal-estuary-flooding',
      name: 'Tidal Estuary Flooding (M2 Flather + Wet-Dry)',
      description:
        'Semi-diurnal M2 tidal forcing (T = 44714 s, A = 1.4 m) entering via the Western Flather open boundary, flooding intertidal mudflats and a central estuary channel.',
      grid: { nx: 64, ny: 48, dx: 400, dy: 400, xOrigin: 0, yOrigin: 0 },
      time: { dt: 8, numSteps: 2800, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 1.05e-4, beta: 0, latitudeDeg: 46.0 },
        viscosity: { enabled: true, nu: 8.0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'loglaw_matlab', linearDragR: 0, roughnessLb: 0.02, karman: 0.4 },
        wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: true,
        sides: {
          north: createDefaultSide('closed_noslip'),
          south: createDefaultSide('closed_noslip'),
          east: createDefaultSide('closed_noslip'),
          west: {
            kind: 'flather',
            tangentialRadiation: true,
            sponge: { enabled: false, widthCells: 4, gamma: 0.05 },
            externalEta: { enabled: true, amplitude: 1.4, periodSec: 44714, phaseRad: 0 },
          },
        },
      },
      wettingDrying: { enabled: true, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.4 },
      bathymetry: {
        preset: 'sloping_beach',
        params: { depth0: 14, landHeight: 2.2, channelDepth: 4.5, channelWidth: 2600 },
      },
      initialElevation: { preset: 'flat', params: { eta0: 0 } },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: {
        enabled: true,
        diffusivityK: 8.0,
        initPreset: 'gaussian',
        params: { c0: 1.0, radius: 2400, x_offset: 7500, y_offset: 0 },
      },
    }),
  },
  {
    id: 'dam-break-channel',
    code: 'DAM',
    title: 'Dam Break Channel',
    subtitle: 'Sharp η₀ step discontinuity propagating inside closed free-slip walls.',
    category: 'gfd',
    highlights: ['Sharp η₀ step', 'Closed free-slip box', 'Bore & rarefaction'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'dam-break-channel',
      name: 'Dam Break Channel (Closed Free-Slip)',
      description:
        'Classic nonlinear shallow-water dam break: a 1.5 m initial water-level jump splits into a forward-propagating bore and backward rarefaction wave reflecting off closed free-slip walls.',
      grid: { nx: 96, ny: 32, dx: 80, dy: 80, xOrigin: 0, yOrigin: 0 },
      time: { dt: 2.0, numSteps: 800, asselinNu: 0.12, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 },
        viscosity: { enabled: true, nu: 4.0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'linear', linearDragR: 1e-4, roughnessLb: 0.01, karman: 0.4 },
        wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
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
      bathymetry: { preset: 'flat', params: { depth0: 12 } },
      initialElevation: { preset: 'dam_break', params: { amp: 1.5, xFrac: 0.45, etaRight: 0 } },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: {
        enabled: true,
        diffusivityK: 2.0,
        initPreset: 'stripe',
        params: { c0: 1.0, width: 600, x_offset: 500, y_offset: 0 },
      },
    }),
  },
];

export function getPresetById(id: string): ScenarioPresetMeta | undefined {
  return SCENARIO_PRESETS.find((p) => p.id === id);
}
