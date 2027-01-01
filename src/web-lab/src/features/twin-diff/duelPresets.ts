/**
 * Curated pedagogical A/B duel presets and ScenarioConfig diff/clone helpers
 * for the Twin-Engine Split-Screen A/B Diff Mode (Wave 3 Stream A1).
 */

import {
  createDefaultScenario,
  createDefaultSide,
  type BoundaryKind,
  type ScenarioConfig,
} from '../../contracts';

export interface TwinDuelPreset {
  id: string;
  title: string;
  shortTitle: string;
  category: 'numerics' | 'boundaries' | 'physics' | 'solver' | 'custom';
  labelA: string;
  labelB: string;
  pedagogicalGoal: string;
  watchFor: string;
  recommendedField:
    | 'eta'
    | 'speed'
    | 'curl_t'
    | 'tracer'
    | 'pv_t'
    | 'H'
    | 'salt_surf_3d'
    | 'temp_surf_3d'
    | 'rho_prime_3d';
  scenarioA: ScenarioConfig;
  scenarioB: ScenarioConfig;
}

export interface ScenarioDiffEntry {
  key: string;
  label: string;
  valueA: string;
  valueB: string;
}

/**
 * Deep-clone a ScenarioConfig without mutating the source object.
 */
export function cloneScenarioConfig(scenario: ScenarioConfig): ScenarioConfig {
  return JSON.parse(JSON.stringify(scenario)) as ScenarioConfig;
}

/**
 * Deep-merge a partial ScenarioConfig patch onto a cloned base scenario.
 */
export function mergeScenarioPatch(
  base: ScenarioConfig,
  patch?: Partial<ScenarioConfig>,
): ScenarioConfig {
  const next = cloneScenarioConfig(base);
  if (!patch) return next;

  return {
    ...next,
    ...patch,
    grid: patch.grid ? { ...next.grid, ...patch.grid } : next.grid,
    time: patch.time ? { ...next.time, ...patch.time } : next.time,
    physics: patch.physics
      ? {
          ...next.physics,
          ...patch.physics,
          coriolis: patch.physics.coriolis
            ? { ...next.physics.coriolis, ...patch.physics.coriolis }
            : next.physics.coriolis,
          viscosity: patch.physics.viscosity
            ? { ...next.physics.viscosity, ...patch.physics.viscosity }
            : next.physics.viscosity,
          advection: patch.physics.advection
            ? { ...next.physics.advection, ...patch.physics.advection }
            : next.physics.advection,
          bottomFriction: patch.physics.bottomFriction
            ? { ...next.physics.bottomFriction, ...patch.physics.bottomFriction }
            : next.physics.bottomFriction,
          wind: patch.physics.wind
            ? { ...next.physics.wind, ...patch.physics.wind }
            : next.physics.wind,
        }
      : next.physics,
    boundaryConditions: patch.boundaryConditions
      ? {
          ...next.boundaryConditions,
          ...patch.boundaryConditions,
          sides: patch.boundaryConditions.sides
            ? {
                north: {
                  ...next.boundaryConditions.sides.north,
                  ...patch.boundaryConditions.sides.north,
                },
                south: {
                  ...next.boundaryConditions.sides.south,
                  ...patch.boundaryConditions.sides.south,
                },
                east: {
                  ...next.boundaryConditions.sides.east,
                  ...patch.boundaryConditions.sides.east,
                },
                west: {
                  ...next.boundaryConditions.sides.west,
                  ...patch.boundaryConditions.sides.west,
                },
              }
            : next.boundaryConditions.sides,
        }
      : next.boundaryConditions,
    wettingDrying: patch.wettingDrying
      ? { ...next.wettingDrying, ...patch.wettingDrying }
      : next.wettingDrying,
    bathymetry: patch.bathymetry
      ? {
          ...next.bathymetry,
          ...patch.bathymetry,
          params: patch.bathymetry.params
            ? { ...next.bathymetry.params, ...patch.bathymetry.params }
            : next.bathymetry.params,
        }
      : next.bathymetry,
    initialElevation: patch.initialElevation
      ? {
          ...next.initialElevation,
          ...patch.initialElevation,
          params: patch.initialElevation.params
            ? { ...next.initialElevation.params, ...patch.initialElevation.params }
            : next.initialElevation.params,
        }
      : next.initialElevation,
    initialVelocity: patch.initialVelocity
      ? {
          ...next.initialVelocity,
          ...patch.initialVelocity,
          params: patch.initialVelocity.params
            ? { ...next.initialVelocity.params, ...patch.initialVelocity.params }
            : next.initialVelocity.params,
        }
      : next.initialVelocity,
    tracer: patch.tracer
      ? {
          ...next.tracer,
          ...patch.tracer,
          params: patch.tracer.params
            ? { ...next.tracer.params, ...patch.tracer.params }
            : next.tracer.params,
        }
      : next.tracer,
    finiteVolume: patch.finiteVolume
      ? { ...(next.finiteVolume ?? { reconstruction: 'muscl_minmod', wellBalanced: true, dryTolerance: 1e-4 }), ...patch.finiteVolume }
      : next.finiteVolume,
  };
}

function makeAllSides(kind: BoundaryKind) {
  return {
    north: createDefaultSide(kind),
    south: createDefaultSide(kind),
    east: createDefaultSide(kind),
    west: createDefaultSide(kind),
  };
}

/**
 * Create a custom A/B duel by cloning any active ScenarioConfig into A
 * and applying optional parameter overrides to B.
 */
export function createCustomDuelFromScenario(
  base: ScenarioConfig,
  patchB?: Partial<ScenarioConfig>,
  options?: { id?: string; title?: string; labelA?: string; labelB?: string },
): TwinDuelPreset {
  const scenarioA = cloneScenarioConfig(base);
  const scenarioB = mergeScenarioPatch(base, patchB);
  scenarioA.id = `${base.id}-twin-a`;
  scenarioB.id = `${base.id}-twin-b`;

  return {
    id: options?.id ?? `custom-${base.id}`,
    title: options?.title ?? `Custom Duel: ${base.name}`,
    shortTitle: 'Custom A vs B',
    category: 'custom',
    labelA: options?.labelA ?? 'Model A (Active)',
    labelB: options?.labelB ?? 'Model B (Modified)',
    pedagogicalGoal:
      'Compare your active Model Builder configuration against a single-parameter perturbation in lock-step.',
    watchFor: 'Adjust any Model B override below and observe where Δ = A − B first emerges.',
    recommendedField: 'eta',
    scenarioA,
    scenarioB,
  };
}

/**
 * Summarize the meaningful numerical & physical differences between Model A and Model B.
 */
export function summarizeScenarioDiff(
  a: ScenarioConfig,
  b: ScenarioConfig,
): ScenarioDiffEntry[] {
  const diffs: ScenarioDiffEntry[] = [];

  if (a.time.integrator !== b.time.integrator) {
    diffs.push({
      key: 'integrator',
      label: 'Integrator',
      valueA: a.time.integrator,
      valueB: b.time.integrator,
    });
  }
  if (a.time.asselinNu !== b.time.asselinNu) {
    diffs.push({
      key: 'asselinNu',
      label: 'Asselin ν',
      valueA: String(a.time.asselinNu),
      valueB: String(b.time.asselinNu),
    });
  }
  if (a.time.dt !== b.time.dt) {
    diffs.push({
      key: 'dt',
      label: 'Time Step Δt',
      valueA: `${a.time.dt} s`,
      valueB: `${b.time.dt} s`,
    });
  }

  if (
    a.physics.coriolis.enabled !== b.physics.coriolis.enabled ||
    a.physics.coriolis.f0 !== b.physics.coriolis.f0 ||
    a.physics.coriolis.mode !== b.physics.coriolis.mode
  ) {
    diffs.push({
      key: 'coriolis',
      label: 'Coriolis',
      valueA: a.physics.coriolis.enabled
        ? `${a.physics.coriolis.mode} (f₀=${a.physics.coriolis.f0.toExponential(1)})`
        : 'OFF (f=0)',
      valueB: b.physics.coriolis.enabled
        ? `${b.physics.coriolis.mode} (f₀=${b.physics.coriolis.f0.toExponential(1)})`
        : 'OFF (f=0)',
    });
  }

  if (
    a.physics.viscosity.enabled !== b.physics.viscosity.enabled ||
    a.physics.viscosity.nu !== b.physics.viscosity.nu ||
    a.physics.viscosity.scheme !== b.physics.viscosity.scheme
  ) {
    diffs.push({
      key: 'viscosity',
      label: 'Viscosity',
      valueA: a.physics.viscosity.enabled
        ? `${a.physics.viscosity.nu} m²/s (${a.physics.viscosity.scheme})`
        : 'OFF',
      valueB: b.physics.viscosity.enabled
        ? `${b.physics.viscosity.nu} m²/s (${b.physics.viscosity.scheme})`
        : 'OFF',
    });
  }

  if (
    a.physics.advection.enabled !== b.physics.advection.enabled ||
    a.physics.advection.scheme !== b.physics.advection.scheme
  ) {
    diffs.push({
      key: 'advection',
      label: 'Advection',
      valueA: a.physics.advection.enabled ? a.physics.advection.scheme : 'OFF',
      valueB: b.physics.advection.enabled ? b.physics.advection.scheme : 'OFF',
    });
  }

  if (
    a.physics.bottomFriction.scheme !== b.physics.bottomFriction.scheme ||
    a.physics.bottomFriction.linearDragR !== b.physics.bottomFriction.linearDragR
  ) {
    diffs.push({
      key: 'bottomFriction',
      label: 'Bottom Friction',
      valueA: a.physics.bottomFriction.scheme,
      valueB: b.physics.bottomFriction.scheme,
    });
  }

  const sidesA = [
    a.boundaryConditions.sides.north.kind,
    a.boundaryConditions.sides.south.kind,
    a.boundaryConditions.sides.east.kind,
    a.boundaryConditions.sides.west.kind,
  ];
  const sidesB = [
    b.boundaryConditions.sides.north.kind,
    b.boundaryConditions.sides.south.kind,
    b.boundaryConditions.sides.east.kind,
    b.boundaryConditions.sides.west.kind,
  ];
  if (sidesA.join(',') !== sidesB.join(',')) {
    const fmt = (arr: string[]) => (new Set(arr).size === 1 ? `4× ${arr[0]}` : arr.join('/'));
    diffs.push({
      key: 'boundaries',
      label: 'Boundaries',
      valueA: fmt(sidesA),
      valueB: fmt(sidesB),
    });
  }

  const fmtSponge = (sc: ScenarioConfig) => {
    const sp = Object.values(sc.boundaryConditions.sides).find((s) => s.sponge?.enabled)?.sponge;
    return sp?.enabled ? `W=${sp.widthCells}, γ=${sp.gamma}` : 'OFF';
  };
  const spongeA = fmtSponge(a);
  const spongeB = fmtSponge(b);
  if (spongeA !== spongeB) {
    diffs.push({
      key: 'sponge',
      label: 'OBC Sponge',
      valueA: spongeA,
      valueB: spongeB,
    });
  }

  if (a.wettingDrying.enabled !== b.wettingDrying.enabled) {
    diffs.push({
      key: 'wettingDrying',
      label: 'Wetting/Drying',
      valueA: a.wettingDrying.enabled ? 'ON' : 'OFF',
      valueB: b.wettingDrying.enabled ? 'ON' : 'OFF',
    });
  }

  // Stage 2 (3D Baroclinic) numerical diffs
  const s2A = a.stage2;
  const s2B = b.stage2;
  if (s2A?.enabled || s2B?.enabled) {
    if (s2A?.precisionMode !== s2B?.precisionMode) {
      diffs.push({
        key: 'precisionMode3d',
        label: '3D Precision',
        valueA: s2A?.precisionMode ?? 'mixed_f64_f32',
        valueB: s2B?.precisionMode ?? 'mixed_f64_f32',
      });
    }
    if (s2A?.verticalGrid?.kind !== s2B?.verticalGrid?.kind) {
      diffs.push({
        key: 'verticalGridKind',
        label: 'Vertical Coordinate',
        valueA: s2A?.verticalGrid?.kind ?? 'sigma',
        valueB: s2B?.verticalGrid?.kind ?? 'sigma',
      });
    }
    if (s2A?.advectionOrder3d !== s2B?.advectionOrder3d) {
      diffs.push({
        key: 'advectionOrder3d',
        label: '3D Advection Order',
        valueA: `Order ${s2A?.advectionOrder3d ?? 3}`,
        valueB: `Order ${s2B?.advectionOrder3d ?? 3}`,
      });
    }
    if (Boolean(s2A?.cubicSplinePg ?? true) !== Boolean(s2B?.cubicSplinePg ?? true)) {
      diffs.push({
        key: 'cubicSplinePg',
        label: 'Cubic-Spline PG',
        valueA: (s2A?.cubicSplinePg ?? true) ? 'ON' : 'OFF',
        valueB: (s2B?.cubicSplinePg ?? true) ? 'ON' : 'OFF',
      });
    }
  }

  return diffs;
}

/**
 * Build the 6 curated pedagogical A/B duels specified in Stream A1.
 */
export function createBuiltInDuelPresets(): TwinDuelPreset[] {
  // 1. Time Integrator Duel: Leapfrog + Robert-Asselin (nu=0.1) vs RK2 / Heun
  const base1 = createDefaultScenario();
  base1.grid = { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };
  base1.time = { dt: 2, numSteps: 1500, asselinNu: 0.1, integrator: 'leapfrog_asselin' };
  base1.bathymetry = { preset: 'flat', params: { depth0: 100 } };
  base1.initialElevation = { preset: 'gaussian', params: { amp: 0.6, sigma: 12000 } };
  base1.boundaryConditions.sides = makeAllSides('closed_freeslip');

  const duel1A = cloneScenarioConfig(base1);
  duel1A.id = 'duel-1-leapfrog';
  duel1A.name = 'Leapfrog + Robert–Asselin (ν=0.1)';

  const duel1B = mergeScenarioPatch(base1, {
    id: 'duel-1-rk2',
    name: 'RK2 / Heun',
    time: { ...base1.time, integrator: 'rk2_heun', asselinNu: 0 },
  });

  // 2. Open Boundary Duel: 4-Edge Flather Radiation vs 4-Edge Closed No-Slip
  const base2 = createDefaultScenario();
  base2.grid = { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };
  base2.time = { dt: 2, numSteps: 1500, asselinNu: 0.05, integrator: 'leapfrog_asselin' };
  base2.bathymetry = { preset: 'flat', params: { depth0: 100 } };
  base2.initialElevation = { preset: 'gaussian', params: { amp: 0.5, sigma: 11000 } };
  base2.physics.coriolis.enabled = false;
  base2.physics.coriolis.f0 = 0;

  const duel2A = mergeScenarioPatch(base2, {
    id: 'duel-2-flather',
    name: '4-Edge Flather Radiation',
    boundaryConditions: {
      ...base2.boundaryConditions,
      sides: makeAllSides('flather'),
    },
  });

  const duel2B = mergeScenarioPatch(base2, {
    id: 'duel-2-closed',
    name: '4-Edge Closed No-Slip',
    boundaryConditions: {
      ...base2.boundaryConditions,
      noslipWalls: true,
      sides: makeAllSides('closed_noslip'),
    },
  });

  // 3. Advection Scheme Duel: Centered Flux (2nd-order CTCS) vs 1st-Order Upwind
  const base3 = createDefaultScenario();
  base3.grid = { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };
  base3.time = { dt: 2, numSteps: 1500, asselinNu: 0.05, integrator: 'leapfrog_asselin' };
  base3.bathymetry = { preset: 'seamount', params: { depth0: 120, amp: 55, sigma: 16000 } };
  base3.initialElevation = { preset: 'dipole', params: { amp: 0.8, sigma: 10000 } };
  base3.physics.viscosity = { enabled: true, nu: 20, scheme: 'laplacian_matlab' };
  base3.boundaryConditions.sides = makeAllSides('flather');

  const duel3A = mergeScenarioPatch(base3, {
    id: 'duel-3-centered',
    name: 'Centered Flux (2nd-Order CTCS)',
    physics: {
      ...base3.physics,
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
    },
  });

  const duel3B = mergeScenarioPatch(base3, {
    id: 'duel-3-upwind',
    name: '1st-Order Upwind Advection',
    physics: {
      ...base3.physics,
      advection: { enabled: true, scheme: 'upwind_first' },
    },
  });

  // 4. Viscosity Regime (Péclet) Duel: nu = 50 m^2/s vs nu = 5000 m^2/s
  const base4 = createDefaultScenario();
  base4.grid = { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };
  base4.time = { dt: 1.5, numSteps: 1500, asselinNu: 0.05, integrator: 'leapfrog_asselin' };
  base4.bathymetry = { preset: 'flat', params: { depth0: 100 } };
  base4.initialElevation = { preset: 'dipole', params: { amp: 0.7, sigma: 11000 } };
  base4.boundaryConditions.sides = makeAllSides('closed_freeslip');

  const duel4A = mergeScenarioPatch(base4, {
    id: 'duel-4-pe-low-visc',
    name: 'Low Viscosity (ν = 50 m²/s)',
    physics: {
      ...base4.physics,
      viscosity: { enabled: true, nu: 50, scheme: 'laplacian_matlab' },
    },
  });

  const duel4B = mergeScenarioPatch(base4, {
    id: 'duel-4-pe-high-visc',
    name: 'High Viscosity (ν = 5000 m²/s)',
    physics: {
      ...base4.physics,
      viscosity: { enabled: true, nu: 5000, scheme: 'laplacian_matlab' },
    },
  });

  // 5. Coriolis Physics Duel: Rotating f-Plane (f = 1e-4 s^-1) vs Non-Rotating (f = 0)
  const base5 = createDefaultScenario();
  base5.grid = { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };
  base5.time = { dt: 2, numSteps: 1500, asselinNu: 0.05, integrator: 'leapfrog_asselin' };
  base5.bathymetry = { preset: 'flat', params: { depth0: 100 } };
  base5.initialElevation = { preset: 'gaussian', params: { amp: 0.6, sigma: 12000 } };
  base5.boundaryConditions.sides = makeAllSides('flather');

  const duel5A = mergeScenarioPatch(base5, {
    id: 'duel-5-rotating',
    name: 'Rotating f-Plane (f = 1e-4 s⁻¹)',
    physics: {
      ...base5.physics,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
    },
  });

  const duel5B = mergeScenarioPatch(base5, {
    id: 'duel-5-nonrotating',
    name: 'Non-Rotating (f = 0)',
    physics: {
      ...base5.physics,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 },
    },
  });

  // 6. Solver Family Duel: C-Grid Leapfrog CTCS vs Finite-Volume HLL on Dam-Break shock wave
  const base6 = createDefaultScenario();
  base6.grid = { nx: 64, ny: 64, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 };
  base6.time = { dt: 1.0, numSteps: 1200, asselinNu: 0.1, integrator: 'leapfrog_asselin' };
  base6.bathymetry = { preset: 'flat', params: { depth0: 25 } };
  base6.initialElevation = { preset: 'dam_break', params: { amp: 1.2, x_step: 0 } };
  base6.physics.coriolis = { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 };
  base6.physics.viscosity = { enabled: true, nu: 10, scheme: 'laplacian_matlab' };
  base6.boundaryConditions.sides = makeAllSides('closed_freeslip');

  const duel6A = mergeScenarioPatch(base6, {
    id: 'duel-6-leapfrog-dambreak',
    name: 'C-Grid Leapfrog CTCS (Dam-Break)',
    time: { ...base6.time, integrator: 'leapfrog_asselin', asselinNu: 0.1 },
  });

  const duel6B = mergeScenarioPatch(base6, {
    id: 'duel-6-fv-hll-dambreak',
    name: 'Finite-Volume HLL (Dam-Break)',
    time: { ...base6.time, integrator: 'fv_hll', asselinNu: 0 },
    finiteVolume: {
      reconstruction: 'muscl_minmod',
      wellBalanced: true,
      dryTolerance: 1e-4,
    },
  });

  // --- Helper for Track 1 3D Baroclinic Scientific Duels ---
  const base3DBaroclinic = (
    id: string,
    name: string,
    opts: {
      nx: number;
      ny: number;
      dx: number;
      dy: number;
      dt: number;
      depth0: number;
      bathyPreset?: 'flat' | 'seamount' | 'sloping_beach';
      bathyParams?: Record<string, number>;
      vKind: 'sigma' | 'cartesian' | 'sigma_top';
      nz: number;
      layers?: number[];
      precisionMode: 'mixed_f64_f32' | 'strict_f64';
      advectionOrder3d: 1 | 2 | 3 | 5;
      cubicSplinePg?: boolean;
      initial3dPreset: 'lock_exchange' | 'stratified_linear' | 'salt_wedge' | 'taylor_column';
      initialTempC?: number;
      tempStratDeltaC?: number;
      initialSaltPsu?: number;
      saltStratDeltaPsu?: number;
    },
  ): ScenarioConfig => {
    const s = createDefaultScenario();
    s.id = id;
    s.name = name;
    s.grid = { nx: opts.nx, ny: opts.ny, dx: opts.dx, dy: opts.dy, xOrigin: 0, yOrigin: 0 };
    s.time = { dt: opts.dt, numSteps: 600, asselinNu: 0.1, integrator: 'semi_implicit_adi' };
    s.bathymetry = {
      preset: opts.bathyPreset ?? 'flat',
      params: opts.bathyParams ?? { depth0: opts.depth0 },
    };
    s.initialElevation = { preset: 'flat', params: { eta0: 0 } };
    s.physics.coriolis = { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 };
    s.physics.viscosity = { enabled: false, nu: 0, scheme: 'laplacian_matlab' };
    s.physics.advection = { enabled: false, scheme: 'centered_flux_matlab' };
    s.physics.bottomFriction = { scheme: 'linear', linearDragR: 0.002, roughnessLb: 0.01, karman: 0.4 };
    s.boundaryConditions.sides = makeAllSides('closed_freeslip');
    s.stage2 = {
      enabled: true,
      precisionMode: opts.precisionMode,
      csrActiveWaterPacking: true,
      barotropicCoupling: true,
      horizontalViscosityNu: 2.0,
      momentumAdvection3d: true,
      advectionOrder3d: opts.advectionOrder3d,
      coriolisOrder3d: 2,
      cubicSplinePg: opts.cubicSplinePg ?? true,
      verticalGrid: {
        kind: opts.vKind,
        domainDepthM: opts.depth0,
        layers: opts.layers ?? [],
        nz: opts.nz,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'gotm_keps',
        nuV0: 1.0e-4,
        nuVMax: 2.0e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: opts.initial3dPreset,
        initialTempC: opts.initialTempC ?? 15.0,
        tempStratDeltaC: opts.tempStratDeltaC ?? 0.0,
        initialSaltPsu: opts.initialSaltPsu ?? 30.0,
        saltStratDeltaPsu: opts.saltStratDeltaPsu ?? 5.0,
        horizontalDiffusivityK: 0.5,
        advectionEnabled: true,
      },
    };
    return s;
  };

  // --- Duel 7 (Track 1): Mixed f64/f32 vs Strict f64 (3D Lock-Exchange) ---
  const duel7A = base3DBaroclinic(
    'duel-3d-mixed-f32',
    '3D Lock-Exchange (mixed_f64_f32)',
    {
      nx: 48,
      ny: 12,
      dx: 100,
      dy: 100,
      dt: 5.0,
      depth0: 20,
      vKind: 'sigma',
      nz: 10,
      precisionMode: 'mixed_f64_f32',
      advectionOrder3d: 3,
      initial3dPreset: 'lock_exchange',
      initialSaltPsu: 30.0,
      saltStratDeltaPsu: 5.0,
    },
  );
  const duel7B = cloneScenarioConfig(duel7A);
  duel7B.id = 'duel-3d-strict-f64';
  duel7B.name = '3D Lock-Exchange (strict_f64)';
  duel7B.stage2!.precisionMode = 'strict_f64';

  // --- Duel 8 (Track 1): Terrain-Following σ (+ Cubic-Spline PG) vs Lopped z-Level (Steep Seamount) ---
  const duel8A = base3DBaroclinic(
    'duel-3d-sigma-seamount',
    'Steep Seamount: σ + Cubic-Spline PG',
    {
      nx: 40,
      ny: 40,
      dx: 500,
      dy: 500,
      dt: 5.0,
      depth0: 200,
      bathyPreset: 'seamount',
      bathyParams: { depth0: 200, peakHeight: 140, radius: 3500 },
      vKind: 'sigma',
      nz: 8,
      precisionMode: 'strict_f64',
      advectionOrder3d: 3,
      cubicSplinePg: true,
      initial3dPreset: 'taylor_column',
      initialTempC: 14.0,
      tempStratDeltaC: 8.0,
      initialSaltPsu: 35.0,
      saltStratDeltaPsu: 0.0,
    },
  );
  const duel8B = cloneScenarioConfig(duel8A);
  duel8B.id = 'duel-3d-zlevel-seamount';
  duel8B.name = 'Steep Seamount: Stretched z-Level';
  duel8B.stage2!.verticalGrid = {
    kind: 'cartesian',
    domainDepthM: 200,
    layers: [50, 40, 32, 26, 20, 14, 10, 8],
    nz: 8,
    removeLandBottomLayers: true,
  };

  // --- Duel 9 (Track 1): MOHID Hybrid sigma_top vs Pure z-Level (Sloping Coastal Shelf) ---
  const duel9A = base3DBaroclinic(
    'duel-3d-hybrid-sigmatop',
    'Coastal Slope: MOHID Hybrid sigma_top',
    {
      nx: 48,
      ny: 16,
      dx: 300,
      dy: 300,
      dt: 5.0,
      depth0: 120,
      bathyPreset: 'sloping_beach',
      bathyParams: { depthWest: 120, depthEast: 12 },
      vKind: 'sigma_top',
      nz: 8,
      layers: [32, 26, 20, 14, 10, 8, 6, 4],
      precisionMode: 'mixed_f64_f32',
      advectionOrder3d: 3,
      initial3dPreset: 'salt_wedge',
      initialSaltPsu: 35.0,
      saltStratDeltaPsu: 12.0,
    },
  );
  const duel9B = cloneScenarioConfig(duel9A);
  duel9B.id = 'duel-3d-pure-zlevel';
  duel9B.name = 'Coastal Slope: Pure z-Level';
  duel9B.stage2!.verticalGrid!.kind = 'cartesian';

  // --- Duel 10 (Track 1): 3D Advection Order U1 Upwind vs MP5 (Ilıcak ΔRPE Mixing) ---
  const duel10A = base3DBaroclinic(
    'duel-3d-adv-u1',
    '3D Lock-Exchange (1st-Order Upwind)',
    {
      nx: 48,
      ny: 12,
      dx: 100,
      dy: 100,
      dt: 5.0,
      depth0: 20,
      vKind: 'sigma',
      nz: 10,
      precisionMode: 'mixed_f64_f32',
      advectionOrder3d: 1,
      initial3dPreset: 'lock_exchange',
      initialSaltPsu: 30.0,
      saltStratDeltaPsu: 5.0,
    },
  );
  const duel10B = cloneScenarioConfig(duel10A);
  duel10B.id = 'duel-3d-adv-mp5';
  duel10B.name = '3D Lock-Exchange (5th-Order MP5)';
  duel10B.stage2!.advectionOrder3d = 5;

  return [
    {
      id: 'integrator-leapfrog-vs-rk2',
      title: 'Time Integrator: Leapfrog (RA ν=0.1) vs. RK2 Heun',
      shortTitle: 'Leapfrog vs RK2',
      category: 'numerics',
      labelA: 'Leapfrog + RA (ν=0.1)',
      labelB: 'RK2 / Heun',
      pedagogicalGoal:
        'Isolate Robert–Asselin time-filter numerical damping against 2nd-order Runge–Kutta energy retention in a closed basin.',
      watchFor: 'Watch TE_A decay faster than TE_B while Δ = A − B highlights phase dispersion rings.',
      recommendedField: 'eta',
      scenarioA: duel1A,
      scenarioB: duel1B,
    },
    {
      id: 'open-boundary-flather-vs-closed',
      title: 'Open Boundary: 4-Edge Flather vs. Closed No-Slip',
      shortTitle: 'Flather vs Closed',
      category: 'boundaries',
      labelA: '4-Edge Flather Open',
      labelB: '4-Edge Closed No-Slip',
      pedagogicalGoal:
        'Visualize boundary reflection artifacts directly: Flather radiates gravity waves out cleanly while closed walls bounce them back.',
      watchFor: 'Once the wavefront hits the edges, Δ = A − B isolates the pure reflected wave train.',
      recommendedField: 'eta',
      scenarioA: duel2A,
      scenarioB: duel2B,
    },
    {
      id: 'advection-centered-vs-upwind',
      title: 'Advection: Centered Flux (CTCS) vs. 1st-Order Upwind',
      shortTitle: 'Centered vs Upwind',
      category: 'numerics',
      labelA: 'Centered Flux (2nd)',
      labelB: '1st-Order Upwind',
      pedagogicalGoal:
        'Compare dispersive 2nd-order centered momentum advection against diffusive 1st-order upwind smearing of steep vorticity gradients.',
      watchFor: 'Switch field to ζ (curl_t) or |u| to see upwind damping of sharp shear filaments.',
      recommendedField: 'curl_t',
      scenarioA: duel3A,
      scenarioB: duel3B,
    },
    {
      id: 'viscosity-peclet-50-vs-5000',
      title: 'Viscosity Regime (Péclet): ν = 50 vs. ν = 5000 m²/s',
      shortTitle: 'Péclet: ν=50 vs 5000',
      category: 'physics',
      labelA: 'ν = 50 m²/s (High Pe)',
      labelB: 'ν = 5000 m²/s (Low Pe)',
      pedagogicalGoal:
        'Reproduce the SHEL thesis half-life viscosity regime study: numerical-diffusion dominated vs. physical-viscosity dominated decay.',
      watchFor: 'Compare KE_A vs KE_B exponential decay rates and dipole core smoothing in Δ.',
      recommendedField: 'speed',
      scenarioA: duel4A,
      scenarioB: duel4B,
    },
    {
      id: 'coriolis-fplane-vs-nonrotating',
      title: 'Coriolis Physics: Rotating f-Plane vs. Non-Rotating (f=0)',
      shortTitle: 'f-Plane vs f=0',
      category: 'physics',
      labelA: 'f-Plane (f = 1e-4 s⁻¹)',
      labelB: 'Non-Rotating (f = 0)',
      pedagogicalGoal:
        'Reveal geostrophic adjustment: rotation traps a balanced Rossby-scale mound while the non-rotating bump radiates completely away.',
      watchFor: 'Panel Δ = η_A − η_B isolates the pure trapped geostrophic mound at the basin center.',
      recommendedField: 'eta',
      scenarioA: duel5A,
      scenarioB: duel5B,
    },
    {
      id: 'solver-leapfrog-vs-fv-hll',
      title: 'Solver Family: C-Grid Leapfrog vs. Finite-Volume HLL (Dam-Break)',
      shortTitle: 'Leapfrog vs FV-HLL',
      category: 'solver',
      labelA: 'C-Grid Leapfrog CTCS',
      labelB: 'Finite-Volume HLL',
      pedagogicalGoal:
        'Contrast dispersive C-grid finite differences against shock-capturing Godunov Finite-Volume HLL across a discontinuous dam-break bore.',
      watchFor: 'Look for Gibbs oscillations trailing the bore in Model A vs. crisp monotonic shock capture in Model B.',
      recommendedField: 'eta',
      scenarioA: duel6A,
      scenarioB: duel6B,
    },
    {
      id: 'baroclinic-precision-f32-vs-f64',
      title: '3D Baroclinic Precision: Mixed f64/f32 vs. Strict f64 (Lock-Exchange)',
      shortTitle: '3D f32 vs f64',
      category: 'numerics',
      labelA: 'Mixed f64/f32 (CSR)',
      labelB: 'Strict f64 Oracle',
      pedagogicalGoal:
        'Quantify single-precision bulk storage rounding drift against strict double precision on a nonlinear UNESCO-1983 gravity current.',
      watchFor: 'Check L₂ relative error and ΔRPE mixing ratio — mixed f64/f32 retains f64 vertical pivots & EOS while accelerating 3D memory bandwidth.',
      recommendedField: 'salt_surf_3d',
      scenarioA: duel7A,
      scenarioB: duel7B,
    },
    {
      id: 'baroclinic-vcoord-sigma-vs-zlevel',
      title: '3D Vertical Coordinates: σ (+ Cubic-Spline PG) vs. Lopped z-Level (Seamount)',
      shortTitle: 'σ vs z-Level (PG)',
      category: 'numerics',
      labelA: 'σ + Cubic-Spline PG',
      labelB: 'Stretched z-Level (hFacMin)',
      pedagogicalGoal:
        'Test resting-ocean Hydrostatic Pressure-Gradient Error (Haney 1991) over a steep 140 m submarine seamount: σ vs. exact horizontal z-levels.',
      watchFor: 'In a resting stratified ocean, z-levels stay machine-precision at rest (|u| = 0) while σ exhibits small residual cubic-spline PG currents.',
      recommendedField: 'speed',
      scenarioA: duel8A,
      scenarioB: duel8B,
    },
    {
      id: 'baroclinic-vcoord-hybrid-vs-zlevel',
      title: '3D Vertical Coordinates: MOHID Hybrid sigma_top vs. Pure z-Level (Slope)',
      shortTitle: 'Hybrid σ-top vs z',
      category: 'numerics',
      labelA: 'MOHID Hybrid sigma_top',
      labelB: 'Pure Stretched z-Level',
      pedagogicalGoal:
        'Compare MOHID-style hybrid coordinates (top σ-layers resolving shallow estuaries over deep horizontal z-levels) against pure z-levels.',
      watchFor: 'Observe sharper estuarine salt-wedge resolution on the shallow eastern shelf in Model A while preserving zero deep-slope PG error.',
      recommendedField: 'salt_surf_3d',
      scenarioA: duel9A,
      scenarioB: duel9B,
    },
    {
      id: 'baroclinic-advection-u1-vs-mp5',
      title: '3D Numerical Mixing (Ilıcak): 1st-Order Upwind vs. 5th-Order MP5',
      shortTitle: '3D U1 vs MP5 (ΔRPE)',
      category: 'numerics',
      labelA: '1st-Order Upwind (U1)',
      labelB: '5th-Order MP5 + SSP-RK3',
      pedagogicalGoal:
        'Measure irreversible spurious diapycnal mixing ΔRPE = RPE(t) − RPE(0) across advection orders on a 3D gravitational lock exchange.',
      watchFor: 'Compare ΔRPE_A vs ΔRPE_B in the 3D Energetics strip: U1 produces dramatically higher spurious mixing and smears the gravity-current nose.',
      recommendedField: 'salt_surf_3d',
      scenarioA: duel10A,
      scenarioB: duel10B,
    },
    (() => {
      // Track 5 (JCP): Generalized WBB Identity & Active-Collar Sponge Tuning Duel (Suite C)
      const makeSuiteC = (id: string, name: string, gamma: number, widthCells: number): ScenarioConfig => {
        const nx = 64;
        const ny = 64;
        const dx = 1000;
        const customEta = new Array<number>(nx * ny);
        const inv2s2 = 1 / (2 * 6000 * 6000);
        for (let j = 0; j < ny; j++) {
          const y = (j + 0.5) * dx;
          for (let i = 0; i < nx; i++) {
            const x = (i + 0.5) * dx;
            const r2 = (x - 52000) * (x - 52000) + (y - 32000) * (y - 32000);
            customEta[j * nx + i] = 0.25 * Math.exp(-r2 * inv2s2);
          }
        }
        const side = {
          kind: 'flather' as BoundaryKind,
          tangentialRadiation: false,
          sponge: { enabled: gamma > 0, widthCells, gamma },
          externalEta: { enabled: false, amplitude: 0, periodSec: 44714, phaseRad: 0 },
        };
        return {
          ...createDefaultScenario(),
          id,
          name,
          grid: { nx, ny, dx, dy: dx, xOrigin: 0, yOrigin: 0 },
          time: { dt: 4.0, numSteps: 1350, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
          physics: {
            gravity: 9.81,
            rho0: 1025.0,
            coriolis: { enabled: true, mode: 'f_plane', f0: 1e-3, beta: 0, latitudeDeg: 0 },
            viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab', noslipWallStress: false },
            advection: { enabled: true, scheme: 'centered_flux_matlab' },
            bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
            wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
          },
          boundaryConditions: {
            openBoundaryNumerics: 'matlab',
            noslipWalls: false,
            sides: { north: { ...side }, south: { ...side }, east: { ...side }, west: { ...side } },
          },
          bathymetry: { preset: 'flat', params: { depth0: 50 } },
          initialElevation: { preset: 'custom', params: {}, customEta },
          initialVelocity: { preset: 'zero', params: {} },
          tracer: { enabled: false, diffusivityK: 0, initPreset: 'zero', params: {} },
        };
      };
      return {
        id: 'track5-wbb-sponge-duel',
        title: 'Track 5 WBB OBC Duel: Optimal Sponge (γ=0.005) vs. Steep Virtual-Wall Sponge (γ=0.08)',
        shortTitle: 'Track 5 WBB Sponge',
        category: 'boundaries' as const,
        labelA: 'Flather + Optimal Sponge (γ=0.005)',
        labelB: 'Flather + Steep Sponge (γ=0.08)',
        pedagogicalGoal:
          'Demonstrate the Generalized Weiss–Bourguignon–Brezis (WBB) active-collar OBC diagnostic (ΔB_{2,6}): a steep sponge acts as a virtual wall causing impedance-mismatch reflection.',
        watchFor:
          'Watch the East open boundary (x = 64 km) after t = 540 s: Model A transmits the grazing rotating eddy cleanly while Model B pinches and reflects wave energy inside the collar.',
        recommendedField: 'eta' as const,
        scenarioA: makeSuiteC('track5-eddy-east-opt', 'Track 5 Suite C (Optimal Sponge γ=0.005)', 0.005, 8),
        scenarioB: makeSuiteC('track5-eddy-east-steep', 'Track 5 Suite C (Steep Sponge γ=0.08)', 0.08, 6),
      };
    })(),
  ];
}

export const BUILT_IN_DUEL_PRESETS: TwinDuelPreset[] = createBuiltInDuelPresets();
