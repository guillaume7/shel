import { createDefaultSide, type ScenarioConfig } from '../../contracts';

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
    highlights: ['f-plane geostrophy', 'Channel walls', 'Radiative OBC'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'ic-g-geostrophic-seamount',
      name: 'IC-G: Geostrophic Seamount (Taylor Column)',
      description:
        'Calibrated SHEL IC-G benchmark: uniform zonal inflow in geostrophic balance impinging on a submerged seamount inside a rotating channel.',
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
          east: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          west: { ...createDefaultSide('radiative'), tangentialRadiation: false },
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
    subtitle: 'Calibrated SHEL open radiative gravity-wave benchmark.',
    category: 'benchmark',
    highlights: ['Open Sommerfeld GWE', 'Radial dispersion', 'Flat 10m shelf'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'ic-b-gaussian-wave',
      name: 'IC-B: Gaussian Surface Wave (Open Radiative)',
      description:
        'Calibrated SHEL IC-B benchmark: axisymmetric Gaussian elevation pulse radiating cleanly through 4-sided Sommerfeld GWE open boundaries.',
      grid: { nx: 48, ny: 48, dx: 20, dy: 20, xOrigin: 0, yOrigin: 0 },
      time: { dt: 0.5, numSteps: 400, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.8,
        rho0: 1033.0,
        coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 },
        viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
        wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: true,
        sides: {
          north: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          south: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          east: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          west: { ...createDefaultSide('radiative'), tangentialRadiation: false },
        },
      },
      wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
      bathymetry: { preset: 'flat', params: { depth0: 10 } },
      initialElevation: { preset: 'gaussian', params: { amp: 0.12, sigma: 90 } },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: {
        enabled: false,
        diffusivityK: 1.0,
        initPreset: 'cylinder',
        params: { c0: 1.0, radius: 100, x_offset: 0, y_offset: 0 },
      },
    }),
  },
  {
    id: 'c-su-wind-shelf',
    code: 'C-SU',
    title: 'Wind-Driven Rotating Shelf',
    subtitle: 'Calibrated SHEL Ekman transport, wind stress & horizontal viscosity.',
    category: 'benchmark',
    highlights: ['Piecewise Cd wind', 'Coriolis Ekman', 'Laplacian ν=100'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'c-su-wind-shelf',
      name: 'C-SU: Wind-Driven Rotating Shelf',
      description:
        'Calibrated SHEL C-SU benchmark: northeastward wind stress (8, 8) m/s driving Ekman transport and inertial oscillations on a rotating 10 m shelf.',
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
          north: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          south: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          east: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          west: { ...createDefaultSide('radiative'), tangentialRadiation: false },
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
    subtitle: 'Calibrated SHEL upwind adaptive-dttr passive tracer benchmark.',
    category: 'benchmark',
    highlights: ['Upwind Tracer FT', 'K = 5000 m²/s', 'Wind + Coriolis'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 't-ft-tracer-plume',
      name: 'T-FT: Advected & Diffused Tracer Plume',
      description:
        'Calibrated SHEL T-FT benchmark: cylindrical passive dye patch advected by wind-driven rotating flow with explicit K = 5000 m²/s diffusivity.',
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
          north: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          south: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          east: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          west: { ...createDefaultSide('radiative'), tangentialRadiation: false },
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
    title: 'Island Wake / Vortex Street',
    subtitle: 'Barotropic jet shedding von Kármán eddies past a cylindrical island.',
    category: 'gfd',
    highlights: ['No-slip island', 'Vortex shedding', 'Tracer dye stripe'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'island-wake-vortex',
      name: 'Island Wake & Vortex Street',
      description:
        'Steady barotropic flow past a cylindrical no-slip island on a rotating shelf, shedding alternating cyclonic/anticyclonic eddies visualized by an upstream tracer stripe.',
      grid: { nx: 80, ny: 48, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
      time: { dt: 14, numSteps: 1200, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 8.5e-5, beta: 0, latitudeDeg: 35.6 },
        viscosity: { enabled: true, nu: 35.0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'loglaw_matlab', linearDragR: 0, roughnessLb: 0.005, karman: 0.4 },
        wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: true,
        sides: {
          north: createDefaultSide('closed_freeslip'),
          south: createDefaultSide('closed_freeslip'),
          east: {
            ...createDefaultSide('flather'),
            sponge: { enabled: true, widthCells: 5, gamma: 0.04 },
          },
          west: createDefaultSide('flather'),
        },
      },
      wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
      bathymetry: {
        preset: 'island',
        params: { depth0: 50, radius: 5500, x0: 26000, y0: 24000 },
      },
      initialElevation: { preset: 'geostrophic_from_u', params: {} },
      initialVelocity: { preset: 'uniform_jet', params: { u0: 0.65, v0: 0 } },
      tracer: {
        enabled: true,
        diffusivityK: 15.0,
        initPreset: 'stripe',
        params: { c0: 1.0, width: 6000, x_offset: 24000, y_offset: 0 },
      },
    }),
  },
  {
    id: 'coastal-sloping-beach',
    code: 'RUNUP',
    title: 'Coastal Sloping Beach Run-Up',
    subtitle: 'Shoaling wave crest climbing and draining an exposed sloping beach.',
    category: 'coastal',
    highlights: ['Wetting & Drying ON', 'Exposed beach', 'Log-law bottom drag'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'coastal-sloping-beach',
      name: 'Coastal Sloping Beach Run-Up (Wet-Dry)',
      description:
        'Mass-conserving wetting and drying benchmark: an incoming wave packet shoals up a linear beach slope, inundating dry upland cells before receding cleanly.',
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
          west: createDefaultSide('radiative'),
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
      grid: { nx: 72, ny: 32, dx: 100, dy: 100, xOrigin: 0, yOrigin: 0 },
      time: { dt: 2.5, numSteps: 600, asselinNu: 0.12, integrator: 'leapfrog_asselin' },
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
