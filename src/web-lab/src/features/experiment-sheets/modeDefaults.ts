/**
 * Canonical Mode Inference & Mode Baseline Defaults for SHEL Experiments.
 *
 * Each of SHEL's six canonical modes (`1d_column`, `2d_barotropic`, `2.5d_isopycnal`,
 * `3d_baroclinic`, `2d_planetary`, `3d_planetary`) defines a single, univocal baseline
 * ScenarioConfig. Any experiment in that mode can then be exported either as:
 *   - a **Baseline Sheet** (complete univocal contract of every parameter), or
 *   - a **Simplified Sheet** (only the non-default parameters relative to the mode baseline).
 */

import {
  createDefaultSide,
  type ExperimentMode,
  type ScenarioConfig,
} from '../../contracts';

export const EARTH_RADIUS_M = 6.37122e6;
export const EARTH_OMEGA_RAD_S = 7.29212e-5;
export const EARTH_GRAVITY_MS2 = 9.80616;

/**
 * Univocally classify any SHEL `ScenarioConfig` into one of the 6 canonical experiment modes.
 */
export function inferExperimentMode(scenario: ScenarioConfig): ExperimentMode {
  if (scenario.planetary?.enabled) {
    return (scenario.planetary.nz ?? 0) >= 2 ? '3d_planetary' : '2d_planetary';
  }
  if (scenario.stage2?.enabled) {
    if (
      scenario.stage2.baroclinic3D?.initial3dPreset === 'ows_papa' ||
      (scenario.grid.nx <= 10 && scenario.grid.ny <= 10)
    ) {
      return '1d_column';
    }
    return '3d_baroclinic';
  }
  if (scenario.twoLayer?.enabled) {
    return '2.5d_isopycnal';
  }
  return '2d_barotropic';
}

/**
 * Return the canonical baseline `ScenarioConfig` for a given `ExperimentMode`.
 *
 * Every parameter in the returned object is explicitly populated with SI units so that
 * baseline vs. simplified sheet comparisons are deterministic and unambiguous.
 */
export function createModeBaselineScenario(mode: ExperimentMode): ScenarioConfig {
  switch (mode) {
    case '1d_column': {
      const closed = createDefaultSide('closed_noslip');
      return {
        schemaVersion: 'shel-scenario/v1',
        id: 'baseline-1d-column',
        name: 'Mode Baseline: 1D Water Column',
        description:
          'Canonical 1D vertical water-column baseline (H = 250 m, 50 σ-layers, GOTM k–ε closure, UNESCO-1983 EOS, implicit Thomas vertical diffusion).',
        grid: { nx: 8, ny: 8, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
        time: { dt: 300, numSteps: 576, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
        physics: {
          gravity: 9.81,
          rho0: 1026.0,
          coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
          viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab', noslipWallStress: false },
          advection: { enabled: false, scheme: 'centered_flux_matlab' },
          bottomFriction: { scheme: 'linear', linearDragR: 0.002, roughnessLb: 0.01, karman: 0.4 },
          wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
          boussinesqDispersion: false,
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
        tracer: {
          enabled: false,
          diffusivityK: 0,
          initPreset: 'cylinder',
          params: {},
          adaptiveDttr: false,
          advectionScheme: 'tvd_mc',
        },
        stage2: {
          enabled: true,
          precisionMode: 'mixed_f64_f32',
          precisionCureMode: 'none',
          csrActiveWaterPacking: true,
          barotropicCoupling: false,
          horizontalViscosityNu: 0,
          momentumAdvection3d: false,
          advectionOrder3d: 3,
          coriolisOrder3d: 2,
          nonHydrostatic: false,
          cubicSplinePg: true,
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
            initial3dPreset: 'stratified_linear',
            coareHeatFlux: false,
            surfaceHeatFluxWM2: 0,
            solarIrradianceWM2: 0,
            initialTempC: 12.0,
            initialSaltPsu: 35.0,
            tempStratDeltaC: 0,
            saltStratDeltaPsu: 0,
            horizontalDiffusivityK: 0,
            advectionEnabled: false,
            pycnoclineDepthM: 35.0,
            pycnoclineWidthM: 12.0,
          },
        },
      };
    }

    case '2d_barotropic': {
      return {
        schemaVersion: 'shel-scenario/v1',
        id: 'baseline-2d-barotropic',
        name: 'Mode Baseline: 2D Barotropic Shallow Water',
        description:
          'Canonical 2D depth-integrated shallow-water baseline on a 64×64 Cartesian Arakawa C-grid (Δx = Δy = 2000 m, H₀ = 100 m, Leapfrog + Asselin, 4-sided Flather OBCs).',
        grid: { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
        time: { dt: 2, numSteps: 2000, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
        physics: {
          gravity: 9.81,
          rho0: 1025.0,
          coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
          viscosity: { enabled: true, nu: 50.0, scheme: 'laplacian_matlab', noslipWallStress: false },
          advection: { enabled: true, scheme: 'centered_flux_matlab' },
          bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
          wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
          boussinesqDispersion: false,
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
        bathymetry: { preset: 'flat', params: { depth0: 100 } },
        initialElevation: { preset: 'flat', params: { eta0: 0 } },
        initialVelocity: { preset: 'zero', params: {} },
        tracer: {
          enabled: false,
          diffusivityK: 0,
          initPreset: 'cylinder',
          params: {},
          adaptiveDttr: false,
          advectionScheme: 'tvd_mc',
        },
      };
    }

    case '2.5d_isopycnal': {
      return {
        schemaVersion: 'shel-scenario/v1',
        id: 'baseline-2.5d-isopycnal',
        name: 'Mode Baseline: 2.5D Multi-Isopycnal Layers',
        description:
          'Canonical 2.5D multi-isopycnal layered shallow-water baseline (2 active layers, ρ₁ = 1025, ρ₂ = 1028 kg/m³, h₁₀ = 50 m over H₀ = 200 m, Beckers U5 + SSP-RK3).',
        grid: { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
        time: { dt: 20, numSteps: 1800, asselinNu: 0.1, integrator: 'rk2_heun' },
        physics: {
          gravity: 9.81,
          rho0: 1025.0,
          coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
          viscosity: { enabled: true, nu: 5.0, scheme: 'laplacian_matlab', noslipWallStress: false },
          advection: { enabled: true, scheme: 'beckers_u5' },
          bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
          wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
          boussinesqDispersion: false,
        },
        boundaryConditions: {
          openBoundaryNumerics: 'matlab',
          noslipWalls: false,
          sides: {
            north: createDefaultSide('flather'),
            south: createDefaultSide('flather'),
            east: createDefaultSide('flather'),
            west: createDefaultSide('flather'),
          },
        },
        wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-3, dragRampDepth: 0.25 },
        bathymetry: { preset: 'flat', params: { depth0: 200 } },
        initialElevation: { preset: 'flat', params: { eta0: 0 } },
        initialVelocity: { preset: 'zero', params: {} },
        tracer: {
          enabled: false,
          diffusivityK: 0,
          initPreset: 'cylinder',
          params: {},
          adaptiveDttr: false,
          advectionScheme: 'tvd_mc',
        },
        twoLayer: {
          enabled: true,
          rho1: 1025.0,
          rho2: 1028.0,
          upperLayerRestDepth: 50.0,
          interfacialDrag: 0.0,
          initialInterfacePreset: 'flat',
          interfaceAmp: 0.0,
          interfaceSigma: 12000.0,
        },
      };
    }

    case '3d_baroclinic': {
      const closed = createDefaultSide('closed_freeslip');
      return {
        schemaVersion: 'shel-scenario/v1',
        id: 'baseline-3d-baroclinic',
        name: 'Mode Baseline: 3D Baroclinic Ocean',
        description:
          'Canonical 3D hydrostatic Boussinesq baroclinic baseline (36×36×16 σ-levels, rigid-lid CSR active-water packing, U3/MP3 advection, 2nd-order Coriolis, cubic-spline PG, UNESCO-1983 EOS, Pacanowski–Philander vertical mixing).',
        grid: { nx: 36, ny: 36, dx: 1200, dy: 1200, xOrigin: 0, yOrigin: 0 },
        time: { dt: 30, numSteps: 1200, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
        physics: {
          gravity: 9.81,
          rho0: 1026.0,
          coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
          viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab', noslipWallStress: false },
          advection: { enabled: false, scheme: 'centered_flux_matlab' },
          bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
          wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
          boussinesqDispersion: false,
        },
        boundaryConditions: {
          openBoundaryNumerics: 'matlab',
          noslipWalls: false,
          sides: { north: closed, south: closed, east: closed, west: closed },
        },
        wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
        bathymetry: { preset: 'flat', params: { depth0: 100.0 } },
        initialElevation: { preset: 'flat', params: { eta0: 0 } },
        initialVelocity: { preset: 'zero', params: {} },
        tracer: {
          enabled: false,
          diffusivityK: 0,
          initPreset: 'cylinder',
          params: {},
          adaptiveDttr: false,
          advectionScheme: 'tvd_mc',
        },
        stage2: {
          enabled: true,
          precisionMode: 'mixed_f64_f32',
          precisionCureMode: 'none',
          csrActiveWaterPacking: true,
          barotropicCoupling: false,
          horizontalViscosityNu: 0,
          momentumAdvection3d: true,
          advectionOrder3d: 3,
          coriolisOrder3d: 2,
          nonHydrostatic: false,
          cubicSplinePg: true,
          verticalGrid: {
            kind: 'sigma',
            domainDepthM: 100.0,
            layers: [],
            nz: 16,
            removeLandBottomLayers: true,
          },
          verticalMixing: {
            scheme: 'pacanowski_philander',
            nuV0: 1.0e-4,
            nuVMax: 5.0e-3,
            kvBg: 1.0e-5,
            implicitThomasVertical: true,
          },
          baroclinic3D: {
            enabled: true,
            eos: 'unesco_1983',
            initial3dPreset: 'stratified_linear',
            coareHeatFlux: false,
            surfaceHeatFluxWM2: 0,
            solarIrradianceWM2: 0,
            initialTempC: 12.0,
            initialSaltPsu: 35.0,
            tempStratDeltaC: 0,
            saltStratDeltaPsu: 0,
            horizontalDiffusivityK: 0,
            advectionEnabled: true,
          },
        },
      };
    }

    case '2d_planetary': {
      return {
        schemaVersion: 'shel-scenario/v1',
        id: 'baseline-2d-planetary',
        name: 'Mode Baseline: 2D Planetary Shallow Water',
        description:
          'Canonical 2D spherical cubed-sphere shallow-water baseline (Earth R = 6371.22 km, Ω = 7.29212×10⁻⁵ s⁻¹, g = 9.80616 m/s², C24 = 6×24×24, H₀ = 5960 m, SSP-RK3).',
        grid: {
          nx: 120,
          ny: 60,
          dx: (2 * Math.PI * EARTH_RADIUS_M) / 120,
          dy: (Math.PI * EARTH_RADIUS_M) / 60,
          xOrigin: -180,
          yOrigin: -90,
        },
        time: { dt: 300, numSteps: 1440, asselinNu: 0, integrator: 'rk2_heun' },
        physics: {
          gravity: EARTH_GRAVITY_MS2,
          rho0: 1025.0,
          coriolis: {
            enabled: true,
            mode: 'beta_plane',
            f0: 2 * EARTH_OMEGA_RAD_S,
            beta: (2 * EARTH_OMEGA_RAD_S) / EARTH_RADIUS_M,
            latitudeDeg: 0,
          },
          viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
          advection: { enabled: true, scheme: 'centered_flux_matlab' },
          bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
          wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
        },
        boundaryConditions: {
          openBoundaryNumerics: 'matlab',
          noslipWalls: false,
          sides: {
            north: createDefaultSide('periodic'),
            south: createDefaultSide('periodic'),
            east: createDefaultSide('periodic'),
            west: createDefaultSide('periodic'),
          },
        },
        wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
        bathymetry: { preset: 'flat', params: { depth0: 5960 } },
        initialElevation: { preset: 'flat', params: {} },
        initialVelocity: { preset: 'zero', params: {} },
        tracer: { enabled: true, diffusivityK: 0, initPreset: 'stripe', params: {} },
        planetary: {
          enabled: true,
          nc: 24,
          preset: 'williamson_2',
          radiusM: EARTH_RADIUS_M,
          omegaRadS: EARTH_OMEGA_RAD_S,
          gravityMs2: EARTH_GRAVITY_MS2,
          meanDepthM: 5960,
          tiltAlphaDeg: 0,
          rayleighDragS1: 0,
          quadraticDragCd: 0,
          hyperdiffCoeff: 0.02,
          radRelaxTauS: 0,
          dayNightDeltaHM: 0,
          useEarthContinents: false,
          enableM2Tides: false,
        },
      };
    }

    case '3d_planetary': {
      return {
        schemaVersion: 'shel-scenario/v1',
        id: 'baseline-3d-planetary',
        name: 'Mode Baseline: 3D Planetary Baroclinic GCM / OGCM',
        description:
          'Canonical 3D spherical cubed-sphere baroclinic baseline (Earth R = 6371.22 km, Ω = 7.29212×10⁻⁵ s⁻¹, C24×6 σ-atmosphere, p_ref = 10⁵ Pa, R_d = 287.05 J/(kg·K), c_p = 1004.5 J/(kg·K)).',
        grid: {
          nx: 120,
          ny: 60,
          dx: (2 * Math.PI * EARTH_RADIUS_M) / 120,
          dy: (Math.PI * EARTH_RADIUS_M) / 60,
          xOrigin: -180,
          yOrigin: -90,
        },
        time: { dt: 240, numSteps: 3600, asselinNu: 0, integrator: 'rk2_heun' },
        physics: {
          gravity: EARTH_GRAVITY_MS2,
          rho0: 1025.0,
          coriolis: {
            enabled: true,
            mode: 'beta_plane',
            f0: 2 * EARTH_OMEGA_RAD_S,
            beta: (2 * EARTH_OMEGA_RAD_S) / EARTH_RADIUS_M,
            latitudeDeg: 0,
          },
          viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
          advection: { enabled: true, scheme: 'centered_flux_matlab' },
          bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
          wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
        },
        boundaryConditions: {
          openBoundaryNumerics: 'matlab',
          noslipWalls: false,
          sides: {
            north: createDefaultSide('periodic'),
            south: createDefaultSide('periodic'),
            east: createDefaultSide('periodic'),
            west: createDefaultSide('periodic'),
          },
        },
        wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
        bathymetry: { preset: 'flat', params: { depth0: 10000 } },
        initialElevation: { preset: 'flat', params: {} },
        initialVelocity: { preset: 'zero', params: {} },
        tracer: { enabled: true, diffusivityK: 0, initPreset: 'stripe', params: {} },
        planetary: {
          enabled: true,
          nc: 24,
          nz: 6,
          baroclinicMode: 'atmosphere_sigma',
          preset: 'held_suarez_3d',
          radiusM: EARTH_RADIUS_M,
          omegaRadS: EARTH_OMEGA_RAD_S,
          gravityMs2: EARTH_GRAVITY_MS2,
          meanDepthM: 10000,
          rayleighDragS1: 0,
          quadraticDragCd: 0,
          hyperdiffCoeff: 0.04,
          radRelaxTauS: 0,
          useEarthContinents: false,
          enableM2Tides: false,
          refPressurePa: 1e5,
          gasConstantRd: 287.05,
          specificHeatCp: 1004.5,
          deltaTempYK: 60,
          deltaThetaZK: 10,
          windStressPa: 0,
          enableMoisture: false,
          enableSeaIce: false,
          solarMultiplier: 1.0,
          semiImplicitBarotropic: false,
        },
      };
    }
  }
}
