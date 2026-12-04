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
  recommendedField: 'eta' | 'speed' | 'curl_t' | 'tracer' | 'pv_t' | 'H';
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

  if (a.wettingDrying.enabled !== b.wettingDrying.enabled) {
    diffs.push({
      key: 'wettingDrying',
      label: 'Wetting/Drying',
      valueA: a.wettingDrying.enabled ? 'ON' : 'OFF',
      valueB: b.wettingDrying.enabled ? 'ON' : 'OFF',
    });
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
  base3.boundaryConditions.sides = makeAllSides('radiative');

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
  ];
}

export const BUILT_IN_DUEL_PRESETS: TwinDuelPreset[] = createBuiltInDuelPresets();
