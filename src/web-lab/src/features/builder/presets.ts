import { createDefaultScenario, createDefaultSide, type ScenarioConfig } from '../../contracts';

export type PresetCategory = 'benchmark' | 'gfd' | 'coastal';

export interface ScenarioPresetMeta {
  id: string;
  code: string;
  title: string;
  subtitle: string;
  /** Concise physical & numerical learning objective for students and scientists. */
  teaches: string;
  category: PresetCategory;
  highlights: string[];
  create: () => ScenarioConfig;
}

/**
 * 7 Curated Scientifically Authentic SHEL Scenarios (ScenarioConfig v1).
 * Includes the 4 calibrated SHEL benchmarks (IC-G, IC-B, C-SU, T-FT) plus
 * 3 signature coastal wet-dry & nonlinear shock experiments.
 */
export const SCENARIO_PRESETS: ScenarioPresetMeta[] = [
  {
    id: 'ic-g-geostrophic-seamount',
    code: 'IC-G',
    title: 'Geostrophic Seamount',
    subtitle: 'Calibrated SHEL Taylor-column benchmark over submerged topography.',
    teaches:
      'Potential vorticity conservation q = (f + ζ)/H over submerged topography (Taylor–Proudman column deflection) and C-grid geostrophic initialization + Flather OBC verification against SHEL’s MATLAB golden benchmark.',
    category: 'benchmark',
    highlights: ['f-plane geostrophy', 'Channel walls', 'Flather OBC'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'ic-g-geostrophic-seamount',
      name: 'IC-G: Geostrophic Seamount (Taylor Column)',
      description:
        'Calibrated SHEL IC-G benchmark: uniform zonal inflow in geostrophic balance impinging on a submerged seamount inside a rotating channel with Flather open boundaries.',
      teaches:
        'Potential vorticity conservation q = (f + ζ)/H over submerged topography (Taylor–Proudman column deflection) and C-grid geostrophic initialization + Flather OBC verification against SHEL’s MATLAB golden benchmark.',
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
    teaches:
      'Rossby geostrophic adjustment: how an unbalanced free-surface mound radiates fast Poincaré inertia-gravity waves while retaining a balanced anticyclonic geostrophic core at scale Rd = √(gH)/f, verifying 4-sided Flather radiation.',
    category: 'benchmark',
    highlights: ['Geostrophic adjustment', 'f-plane Coriolis', '4-Edge Flather OBC'],
    create: (): ScenarioConfig => createDefaultScenario(),
  },
  {
    id: 'c-su-wind-shelf',
    code: 'C-SU',
    title: 'Wind-Driven Rotating Shelf',
    subtitle: 'Calibrated SHEL Ekman transport, wind stress & horizontal viscosity.',
    teaches:
      'Depth-integrated Ekman transport (90° right of wind) superimposed with inertial oscillations (Tf = 2π/f), illustrating piecewise wind-drag Cd(|U10|) and horizontal Laplacian momentum diffusion.',
    category: 'benchmark',
    highlights: ['Piecewise Cd wind', 'Coriolis Ekman', '4-Edge Flather OBC'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'c-su-wind-shelf',
      name: 'C-SU: Wind-Driven Rotating Shelf',
      description:
        'Calibrated SHEL C-SU benchmark: northeastward wind stress (8, 8) m/s driving Ekman transport and inertial oscillations on a rotating 10 m shelf with Flather open boundaries.',
      teaches:
        'Depth-integrated Ekman transport (90° right of wind) superimposed with inertial oscillations (Tf = 2π/f), illustrating piecewise wind-drag Cd(|U10|) and horizontal Laplacian momentum diffusion.',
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
    teaches:
      'Conservative scalar transport (advection vs. explicit Fickian diffusion K∇²C) on a staggered C-grid, contrasting first-order upwind numerical diffusion (K_num = ½|u|Δx) against higher-order TVD/MP5 limiters.',
    category: 'benchmark',
    highlights: ['Upwind Tracer FT', 'K = 5000 m²/s', '4-Edge Flather OBC'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 't-ft-tracer-plume',
      name: 'T-FT: Advected & Diffused Tracer Plume',
      description:
        'Calibrated SHEL T-FT benchmark: cylindrical passive dye patch advected by wind-driven rotating flow with explicit K = 5000 m²/s diffusivity and Flather open boundaries.',
      teaches:
        'Conservative scalar transport (advection vs. explicit Fickian diffusion K∇²C) on a staggered C-grid, contrasting first-order upwind numerical diffusion (K_num = ½|u|Δx) against higher-order TVD/MP5 limiters.',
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
    id: 'coastal-sloping-beach',
    code: 'RUNUP',
    title: 'Coastal Sloping Beach Run-Up',
    subtitle: 'Shoaling wave crest climbing and draining an exposed sloping beach.',
    teaches:
      'Nonlinear shallow-water shoaling, swash run-up, and drawdown over an exposed beach, demonstrating mass-conserving ROMS/Uchiyama wet-dry face gating (H ≥ H_min) and quadratic log-law bed drag.',
    category: 'coastal',
    highlights: ['Wetting & Drying ON', 'West Flather OBC', 'Log-law bottom drag'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'coastal-sloping-beach',
      name: 'Coastal Sloping Beach Run-Up (Wet-Dry)',
      description:
        'Mass-conserving wetting and drying benchmark: an incoming wave packet shoals up a linear beach slope, inundating dry upland cells before receding cleanly through a Western Flather boundary.',
      teaches:
        'Nonlinear shallow-water shoaling, swash run-up, and drawdown over an exposed beach, demonstrating mass-conserving ROMS/Uchiyama wet-dry face gating (H ≥ H_min) and quadratic log-law bed drag.',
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
          west: {
            ...createDefaultSide('flather'),
            sponge: { enabled: true, widthCells: 6, gamma: 0.0204 },
          },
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
    teaches:
      'Semi-diurnal M₂ tidal propagation, intertidal mudflat inundation/draining, and Coriolis-induced estuarine asymmetry forced by a harmonic Flather open boundary η_ext(t).',
    category: 'coastal',
    highlights: ['Wetting & Drying ON', 'M2 Flather η_ext(t)', 'Estuary channel'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'tidal-estuary-flooding',
      name: 'Tidal Estuary Flooding (M2 Flather + Wet-Dry)',
      description:
        'Semi-diurnal M2 tidal forcing (T = 44714 s, A = 1.4 m) entering via the Western Flather open boundary, flooding intertidal mudflats and a central estuary channel.',
      teaches:
        'Semi-diurnal M₂ tidal propagation, intertidal mudflat inundation/draining, and Coriolis-induced estuarine asymmetry forced by a harmonic Flather open boundary η_ext(t).',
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
    teaches:
      'Nonlinear hyperbolic wave steepening into a shock bore and backward rarefaction fan—and why centered Leapfrog produces dispersive Gibbs ringing at discontinuities compared to Godunov finite-volume solvers.',
    category: 'gfd',
    highlights: ['Sharp η₀ step', 'Closed free-slip box', 'Bore & rarefaction'],
    create: (): ScenarioConfig => ({
      schemaVersion: 'shel-scenario/v1',
      id: 'dam-break-channel',
      name: 'Dam Break Channel (Closed Free-Slip)',
      description:
        'Classic nonlinear shallow-water dam break: a 1.5 m initial water-level jump splits into a forward-propagating bore and backward rarefaction wave reflecting off closed free-slip walls.',
      teaches:
        'Nonlinear hyperbolic wave steepening into a shock bore and backward rarefaction fan—and why centered Leapfrog produces dispersive Gibbs ringing at discontinuities compared to Godunov finite-volume solvers.',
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
