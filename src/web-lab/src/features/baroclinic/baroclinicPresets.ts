/**
 * Calibrated CFL-safe Two-Layer Reduced-Gravity Baroclinic Presets (Wave 4 Stream B4).
 *
 * 1. `b4-internal-gauss`: Pycnocline Gaussian dome undergoing slow baroclinic geostrophic
 *    adjustment at the first internal Rossby deformation radius R_{d,1}.
 * 2. `b4-internal-kelvin`: Slow coastally trapped internal Kelvin wave propagating eastward
 *    along the southern wall with e-folding width R_{d,1}.
 * 3. `b4-baroclinic-shear`: Vertically sheared Bickley zonal jet (u1 = +U, u2 = -U) in
 *    thermal-wind balance destabilizing into mesoscale baroclinic eddies.
 */

import { createDefaultSide, type ScenarioConfig } from '../../contracts';

export function createInternalGaussPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b4-internal-gauss',
    name: 'B4-1: Internal Pycnocline Dome (Baroclinic Adjustment)',
    description:
      'Stratified two-layer basin (ρ₁ = 1025, ρ₂ = 1028 kg/m³, h₁₀ = 50 m over d = 200 m) initialized with a +15 m Gaussian pycnocline dome (η₂) radiating slow internal Poincaré waves at c₁ ≈ 1.04 m/s while adjusting geostrophically at scale R_{d,1} ≈ 10.4 km — upgraded with Beckers 5th-order U5/MP5 + 4th-order Kronecker Coriolis.',
    teaches:
      'Two-layer reduced-gravity (g′ = gΔρ/ρ₂) geostrophic adjustment at the first internal Rossby radius R_{d,1}, contrasting slow baroclinic internal waves (c₁ ~ 1 m/s) with fast barotropic waves under Beckers U5/MP5 + 4th-order Kronecker Coriolis.',
    grid: { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 20, numSteps: 1800, asselinNu: 0.1, integrator: 'rk2_heun' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 5.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'beckers_u5' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0038 } },
        south: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0038 } },
        east: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0038 } },
        west: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0038 } },
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-3, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 200 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    twoLayer: {
      enabled: true,
      rho1: 1025.0,
      rho2: 1028.0,
      upperLayerRestDepth: 50.0,
      interfacialDrag: 1.0e-6,
      initialInterfacePreset: 'gaussian_pycnocline',
      interfaceAmp: 15.0,
      interfaceSigma: 12000.0,
    },
  };
}

export function createInternalKelvinPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b4-internal-kelvin',
    name: 'B4-2: Coastal Internal Kelvin Wave',
    description:
      'Coastally trapped first-mode internal Kelvin pulse (η₂ = +14 m) hugging the southern wall with cross-shore e-folding scale R_{d,1} ≈ 9.4 km and creeping eastward at c₁ ≈ 0.94 m/s (45× slower than a surface wave) — Beckers 5th-order U5/MP5 + 4th-order Kronecker Coriolis with zero explicit Laplacian smearing.',
    teaches:
      'Coastally trapped baroclinic Kelvin waves propagating ~45× slower than surface waves along a sharp pycnocline, demonstrating zero-explicit-viscosity front preservation using Beckers 5th-order U5/MP5 + SSP-RK3.',
    grid: { nx: 128, ny: 48, dx: 1500, dy: 1500, xOrigin: 0, yOrigin: 0 },
    time: { dt: 15, numSteps: 3000, asselinNu: 0.1, integrator: 'rk2_heun' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'beckers_u5' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0047 } },
        west: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0047 } },
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-3, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 180 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    twoLayer: {
      enabled: true,
      rho1: 1025.0,
      rho2: 1028.0,
      upperLayerRestDepth: 40.0,
      interfacialDrag: 0.0,
      initialInterfacePreset: 'internal_kelvin',
      interfaceAmp: 14.0,
      interfaceSigma: 14000.0,
    },
  };
}

export function createBaroclinicShearPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b4-baroclinic-shear',
    name: 'B4-3: Baroclinic Shear Jet (Mesoscale Eddies)',
    description:
      'Vertically sheared zonal jet (u₁ = +U, u₂ = −U) in thermal-wind balance with a tilted pycnocline and seeded wave perturbation, releasing internal available potential energy (APE) into crisp mesoscale baroclinic meanders and eddies via Beckers 5th-order U5/MP5 + 4th-order Kronecker Coriolis.',
    teaches:
      'Phillips-type baroclinic instability: how a vertically sheared jet in thermal-wind balance converts internal Available Potential Energy (APE) into mesoscale meanders and eddies when resolved with high-order U5/MP5 + Cor4 numerics.',
    grid: { nx: 96, ny: 48, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 18, numSteps: 3200, asselinNu: 0.1, integrator: 'rk2_heun' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 5.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'beckers_u5' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0049 } },
        west: { ...createDefaultSide('flather'), tangentialRadiation: true, sponge: { enabled: true, widthCells: 8, gamma: 0.0049 } },
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-3, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 220 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    twoLayer: {
      enabled: true,
      rho1: 1025.0,
      rho2: 1028.0,
      upperLayerRestDepth: 60.0,
      interfacialDrag: 5.0e-7,
      initialInterfacePreset: 'shear_jet',
      interfaceAmp: 1.5,
      interfaceSigma: 14000.0,
    },
  };
}

export const BAROCLINIC_PRESETS: ScenarioConfig[] = [
  createInternalGaussPreset(),
  createInternalKelvinPreset(),
  createBaroclinicShearPreset(),
];

export const BAROCLINIC_PRESET_PACK_ID = 'b4-two-layer-baroclinic-pack';
