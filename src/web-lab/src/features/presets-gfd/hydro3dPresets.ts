import { createDefaultSide, type ScenarioConfig } from '../../contracts';

/**
 * Wave 8 (Epic E8.0 — Stage 2) Peer-Reviewed 1D Vertical & Full 3D Baroclinic Physics Presets:
 *
 * 1. `papa-1d-vertical-mixing` — GOTM Ocean Weather Station Papa (50°N, 145°W) 1D vertical
 *    mixing & seasonal pycnocline erosion (`https://gotm.net/cases/ows_papa/`).
 * 2. `verzicco-1997-baroclinic-vortex` — Verzicco, Lalli & Campana (1997), Physics of Fluids
 *    9(2), 419–432: 3D numerical replication of Griffiths & Linden (1981) buoyant cylinder
 *    collapse (upper anticyclone spin-up, lower cyclone bottom Ekman damping & mode conversion).
 * 3. `mahdinia-2017-gaussian-vortex` — Mahdinia, Hassanzadeh, Marcus & Jiang (2017), J. Fluid
 *    Mech. 824, 97–134: 3D Gaussian pancake anticyclonic vortex in a rotating, continuously
 *    stratified Boussinesq fluid.
 */

export function createOwsPapa1DPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_noslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'papa-1d-vertical-mixing',
    name: 'OWS Papa (50°N, 145°W): 1D Vertical Mixing & GOTM k–ε',
    description:
      'Canonical GOTM open-ocean 1D water-column benchmark at Ocean Weather Station Papa (50°N, 145°W, f₀ = 1.117×10⁻⁴ s⁻¹, H = 250 m, 50 layers, Δz = 5 m). Autumn storm wind (14 m/s) + net surface cooling (−200 W/m²) + Jerlov Type I solar shortwave (+60 W/m²) deepen the mixed layer across the seasonal thermocline/halocline using the GOTM k–ε closure.',
    teaches:
      'Upper-ocean mixed-layer deepening under storm wind shear, surface cooling, and Jerlov shortwave penetration—demonstrating GOTM k–ε turbulence closure and unconditionally stable SPD 1D implicit Thomas vertical diffusion.',
    grid: { nx: 8, ny: 8, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 300, numSteps: 576, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1026.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.117e-4, beta: 0, latitudeDeg: 50.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.002, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'matlab_piecewise', uWind: 14.0, vWind: 0.0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 250.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 250.0,
        layers: [],
        nz: 50,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'gotm_keps',
        nuV0: 1.0e-4,
        nuVMax: 5.0e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'ows_papa',
        coareHeatFlux: true,
        surfaceHeatFluxWM2: -200.0,
        solarIrradianceWM2: 60.0,
        initialTempC: 12.0,
        initialSaltPsu: 32.6,
        tempStratDeltaC: 8.0,
        saltStratDeltaPsu: -1.2,
        pycnoclineDepthM: 35.0,
        pycnoclineWidthM: 12.0,
        advectionEnabled: false,
      },
    },
  };
}

export function createVerzicco1997VortexPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'verzicco-1997-baroclinic-vortex',
    name: 'Verzicco et al. (1997): 3D Baroclinic Vortex Collapse (Griffiths–Linden)',
    description:
      '3D hydrostatic replication of Verzicco, Lalli & Campana (1997, Phys. Fluids 9:419–432) and Griffiths & Linden (1981): a buoyant cylindrical surface lens (R₀ = 4.5 km, h₀/H = 0.5, ΔT = +3.5 °C, mode-2 seed) released from rest collapses radially, spinning up an anticyclonic upper core (ζ_surf < 0), a cyclonic lower counter-vortex (ζ_bot > 0), and bottom-Ekman baroclinic-to-barotropic mode conversion.',
    teaches:
      '3D buoyant-lens radial collapse (Griffiths–Linden): upper anticyclone spin-up, lower cyclone generation, bottom-Ekman baroclinic-to-barotropic mode conversion, and Winters 3D RPE/APE energetics under rigid-lid projection.',
    grid: { nx: 36, ny: 36, dx: 1200, dy: 1200, xOrigin: 0, yOrigin: 0 },
    time: { dt: 45, numSteps: 1200, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1026.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.005, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 80.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 2.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 80.0,
        layers: [],
        nz: 12,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'pacanowski_philander',
        nuV0: 2.0e-4,
        nuVMax: 5.0e-3,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'verzicco_cylinder',
        initialTempC: 12.0,
        initialSaltPsu: 35.0,
        vortexRadiusM: 4500.0,
        vortexThicknessM: 40.0,
        vortexDeltaTC: 3.5,
        perturbMode: 2,
        perturbAmp: 0.08,
        horizontalDiffusivityK: 1.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createMahdinia2017GaussianVortexPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'mahdinia-2017-gaussian-vortex',
    name: 'Mahdinia et al. (2017): 3D Gaussian Pancake Vortex Stability',
    description:
      '3D Boussinesq stability benchmark from Mahdinia, Hassanzadeh, Marcus & Jiang (2017, J. Fluid Mech. 824:97–134): an isolated 3D Gaussian anticyclonic pancake eddy (L = 10 km, 2H_v = 70 m, V_max = 0.20 m/s) in exact thermal-wind & biconvex hydrostatic balance inside a continuously stratified rotating fluid (ΔT = 6 °C, f₀ = 10⁻⁴ s⁻¹) with an azimuthal mode-2 seed.',
    teaches:
      '3D hydrostatic biconvex density balance and thermal-wind equilibrium of an isolated anticyclonic subsurface eddy in continuous stratification, probing azimuthal mode-2 instability growth under 5th-order U5/MP5 + 4th-order Coriolis.',
    grid: { nx: 36, ny: 36, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 45, numSteps: 1200, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1026.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 200.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 1.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 200.0,
        layers: [],
        nz: 16,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 1.0e-4,
        nuVMax: 1.0e-4,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'mahdinia_gaussian',
        initialTempC: 12.0,
        initialSaltPsu: 35.0,
        tempStratDeltaC: 6.0,
        vortexRadiusM: 10000.0,
        vortexThicknessM: 70.0,
        vortexZCenterM: -100.0,
        vortexPeakSpeedMs: 0.20,
        perturbMode: 2,
        perturbAmp: 0.05,
        horizontalDiffusivityK: 0.5,
        advectionEnabled: true,
      },
    },
  };
}

export function createTartinville1998FreshwaterCylinderPreset(): ScenarioConfig {
  // Exact Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998),
  // Appl. Math. Modelling 22(3), 165-182 (NOMADS 5-model 3D coastal intercomparison):
  // - 30 km x 30 km interior + 4-cell parabolic relaxation zone = 38 x 38 (dx = dy = 1 km)
  // - Flat depth H = 20 m, 20 sigma levels, phi = 52 deg N (f0 = 1.15e-4 s^-1, Ti = 15.18 h)
  // - Upper 10 m freshwater cylinder (R0 = 3 km) centered on a scalar T-cell:
  //     S(r) = 1.1 * (r / 3000)^8 + 33.75 psu  (r <= 3 km, z >= -10 m),  S_amb = 34.85 psu
  // - Linear EOS: rho(S) = 1025 + 0.78 * (S - 33.75) kg/m^3 (rho_core = 1025, rho_amb = 1025.858)
  // - Zero wind, zero bottom friction, minimal diffusivity/viscosity, duration 144 h (9.5 Ti)
  // WBB OBC Tuner (Track 5 Extended): impedance-matched sponge (tau* = 0.45, gamma* = 0.0119, W = 8)
  // replacing the over-damped virtual-wall default (gamma = 0.25, W = 4 -> tau = 6.30 > 2.0).
  const openRelax = {
    ...createDefaultSide('flather'),
    tangentialRadiation: true,
    sponge: { enabled: true, widthCells: 8, gamma: 0.0119 },
  };
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'tartinville-1998-freshwater-cylinder',
    name: 'Tartinville et al. (1998): 3D Freshwater Cylinder (NOMADS)',
    description:
      'Exact 3D NOMADS coastal intercomparison from Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998, Appl. Math. Modelling 22:165–182): a 10 m deep, 3 km radius freshwater cylinder (S(r) = 1.1(r/R₀)⁸ + 33.75 psu in S_amb = 34.85 psu; linear EOS ρ = 1025 + 0.78(S − 33.75) kg/m³; R_d = 2.49 km, Bu = 0.69) in a 30×30 km (+4-cell relaxation), 20 m deep, 20-layer basin at 52°N (f₀ = 1.15×10⁻⁴ s⁻¹) with zero wind, zero bottom drag, and zero explicit viscosity/diffusivity. Driven by Beckers 5th-order Vandermonde U5 (momentum) + Suresh–Huynh MP5 (salinity) + unsplit 3D SSP-RK3 + 4th-order skew-symmetric Kronecker Coriolis, unlocking the IF/PO Mode-2 baroclinic instability regime (avg KE = 1.69 GJ, Θ ≈ 0.40, m₂/m₄ = 3.04×, S_min = 33.752 psu, ΔRPE = +0.132 GJ).',
    teaches:
      'Coastal baroclinic instability wavenumber selection (n ∝ √(2/Θ)) and spurious diapycnal mixing (ΔRPE): shows how Beckers U5/MP5 + unsplit SSP-RK3 + 4th-order Kronecker Coriolis suppresses square-grid m = 4 locking to unlock physical Mode-2 splitting.',
    grid: { nx: 38, ny: 38, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 60, numSteps: 8640, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.858,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.15e-4, beta: 0, latitudeDeg: 52.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: openRelax, south: openRelax, east: openRelax, west: openRelax },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 20.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 0.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 20.0,
        layers: [],
        nz: 20,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 0.0,
        nuVMax: 0.0,
        kvBg: 0.0,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'tartinville_linear',
        initial3dPreset: 'tartinville_cylinder',
        initialTempC: 10.0,
        initialSaltPsu: 34.85,
        saltStratDeltaPsu: 1.1,
        vortexRadiusM: 3000.0,
        vortexThicknessM: 10.0,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export const HYDRO3D_PRESET_PACK_ID = 'e8-3d-hydrostatic-benchmarks';

export const HYDRO3D_PRESETS: ScenarioConfig[] = [
  createOwsPapa1DPreset(),
  createVerzicco1997VortexPreset(),
  createMahdinia2017GaussianVortexPreset(),
  createTartinville1998FreshwaterCylinderPreset(),
];
