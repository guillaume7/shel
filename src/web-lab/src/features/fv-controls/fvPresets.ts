import { createDefaultSide, type ScenarioConfig } from '../../contracts';
import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';

/**
 * Calibrated Shock-Capturing Finite-Volume Godunov Scenarios (Stream A3).
 *
 * Designed for direct comparison against SHEL's C-grid Leapfrog solver
 * (especially inside the Twin-Engine Diff workspace):
 * 1. 1D/2D Ritter Dam-Break — violent bore & rarefaction over a dry/shallow bed.
 * 2. Transcritical Flow Over a Submerged Bump — standing hydraulic jump over topography.
 */
export function createRitterDamBreakPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'fv-ritter-dambreak',
    name: 'FV-1: Ritter Dam-Break (Dry-Bed Bore)',
    description:
      'Calibrated shock-capturing Ritter dam-break (H_L = 5 m, H_R = 0 m) solved with well-balanced 2nd-order MUSCL HLL Godunov + SSP-RK2. Zero Gibbs ringing and strict H ≥ 0 positivity across the advancing wet/dry front.',
    teaches:
      'Exact dry-bed shallow-water shock propagation (Ritter analytical solution) and why 2nd-order MUSCL–HLL Godunov + SSP-RK2 captures bores monotonically (H ≥ 0) without the dispersive Gibbs oscillations of centered Leapfrog.',
    grid: { nx: 120, ny: 24, dx: 2.0, dy: 2.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.04, numSteps: 600, asselinNu: 0.1, integrator: 'fv_hll' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0 },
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
        east: createDefaultSide('closed_freeslip'),
        west: createDefaultSide('closed_freeslip'),
      },
    },
    wettingDrying: { enabled: true, hDry: 1e-4, hMin: 0.0, dragRampDepth: 0.0 },
    bathymetry: { preset: 'flat', params: { depth0: 0.0 } },
    initialElevation: {
      preset: 'dam_break',
      params: { amp: 5.0, x_split: 80.0, smooth: 0.0 },
    },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 0.0,
      initPreset: 'stripe',
      params: { c0: 1.0, width: 30.0, x_offset: -40.0, y_offset: 0.0 },
    },
    finiteVolume: {
      reconstruction: 'muscl_minmod',
      wellBalanced: true,
      dryTolerance: 1e-4,
    },
  };
}

export function createTranscriticalBumpPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'fv-transcritical-bump',
    name: 'FV-2: Transcritical Flow Over Submerged Bump',
    description:
      'Classical Goutal–Maurel transcritical channel benchmark: subcritical inflow accelerates to supercritical (Fr > 1) over a submerged Gaussian bump and transitions back through a crisp standing hydraulic jump.',
    teaches:
      'Subcritical-to-supercritical transition (Fr < 1 → Fr > 1) over bathymetry and standing hydraulic jump formation, illustrating hydrostatic well-balancing (Audusse reconstruction) against spurious topographic waves.',
    grid: { nx: 120, ny: 24, dx: 2.0, dy: 2.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.05, numSteps: 800, asselinNu: 0.1, integrator: 'fv_hll' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0 },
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
    wettingDrying: { enabled: true, hDry: 1e-4, hMin: 0.0, dragRampDepth: 0.0 },
    bathymetry: {
      preset: 'bump',
      params: { depth0: 2.0, amp: 1.1, sigma: 18.0, x0: 120.0, y0: 24.0 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0.0 } },
    initialVelocity: { preset: 'uniform_jet', params: { u0: 2.2, v0: 0.0 } },
    backgroundInflow: { enabled: true, u0: 2.2, v0: 0.0, geostrophicEta: false },
    tracer: {
      enabled: false,
      diffusivityK: 0.0,
      initPreset: 'stripe',
      params: { c0: 1.0, width: 16.0, x_offset: -60.0, y_offset: 0.0 },
    },
    finiteVolume: {
      reconstruction: 'muscl_minmod',
      wellBalanced: true,
      dryTolerance: 1e-4,
    },
  };
}

export const FV_PRESETS: ScenarioConfig[] = [
  createRitterDamBreakPreset(),
  createTranscriticalBumpPreset(),
];

export const FV_PRESET_PACK_ID = 'fv-shock-godunov-pack';

/**
 * Register the A3 Shock & Dam-Break preset pack in the shared LabExtensionRegistry.
 */
export function registerFvPresetPack(registry: LabExtensionRegistry): () => void {
  return registry.registerPresetPack({
    id: FV_PRESET_PACK_ID,
    label: 'Shock & Dam-Break (FV Godunov)',
    presets: FV_PRESETS,
  });
}
