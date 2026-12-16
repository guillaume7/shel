// @vitest-environment node
import { beforeAll, describe, expect, it } from 'vitest';
import { initSync, ShelEngine, type InitOutput } from '../../wasm-pkg/shel_wasm_engine.js';
import {
  createDefaultScenario,
  createDefaultSide,
  FIELD_ID_MAP,
  type FieldKey,
  type ProbeSample,
  type ScalarTelemetry,
  type ScenarioConfig,
} from '../../contracts';
import { SCENARIO_PRESETS, getPresetById } from '../../features/builder/presets';

interface NodeFsMinimal {
  readFileSync(path: URL): Uint8Array;
  readFileSync(path: URL, encoding: 'utf8'): string;
}

async function loadNodeFs(): Promise<NodeFsMinimal> {
  const modName = 'node:fs';
  return (await import(/* @vite-ignore */ modName)) as NodeFsMinimal;
}

function relL2(actual: ArrayLike<number>, expected: ArrayLike<number>): number {
  let num = 0;
  let den = 0;
  for (let i = 0; i < expected.length; i++) {
    const diff = actual[i] - expected[i];
    num += diff * diff;
    den += expected[i] * expected[i];
  }
  const n = Math.sqrt(num);
  const d = Math.sqrt(den);
  return d < 1e-12 ? n : n / d;
}

describe('Compiled Rust WASM ShelEngine integration, parity & throughput', () => {
  let wasm: InitOutput;
  let fs: NodeFsMinimal;

  beforeAll(async () => {
    fs = await loadNodeFs();
    const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
    const wasmBytes = fs.readFileSync(wasmUrl);
    wasm = initSync({ module: wasmBytes });
  });

  it('matches frozen Octave/Python golden fixture IC-G to L2_rel <= 1e-12 in WASM runtime', () => {
    const fixtureUrl = new URL('../../../../../tests/golden_wasm/ic_g.json', import.meta.url);
    const fixture = JSON.parse(fs.readFileSync(fixtureUrl, 'utf8')) as {
      grid: { nx: number; ny: number; dx: number; dy: number };
      static: { d: number[] };
      snapshots: Record<
        string,
        {
          step: number;
          time: number;
          eta: number[];
          u: number[];
          v: number[];
          H: number[];
        }
      >;
    };

    const { nx, ny, dx, dy } = fixture.grid;
    const scenario: ScenarioConfig = {
      schemaVersion: 'shel-scenario/v1',
      id: 'ic-g-golden-wasm',
      name: 'IC-G Golden Parity',
      description: 'Exact IC-G golden calibration scenario.',
      grid: { nx, ny, dx, dy, xOrigin: 0, yOrigin: 0 },
      time: { dt: 300, numSteps: 100, asselinNu: 0.1, integrator: 'leapfrog_asselin_matlab_start' },
      physics: {
        gravity: 9.8,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 1.01e-4, beta: 0 },
        viscosity: { enabled: true, nu: 0.5, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'linear', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
        wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: false,
        sides: {
          north: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          south: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          east: { ...createDefaultSide('radiative'), tangentialRadiation: false },
          west: { ...createDefaultSide('radiative'), tangentialRadiation: false },
        },
      },
      wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
      bathymetry: { preset: 'custom', params: {}, customDepth: fixture.static.d },
      initialElevation: { preset: 'geostrophic_from_u', params: {} },
      initialVelocity: { preset: 'uniform_jet', params: { u0: 0.03, v0: 0.0 } },
      tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    };

    const engine = new ShelEngine(JSON.stringify(scenario));
    try {
      const nt = nx * ny;
      const nu = ny * (nx + 1);
      const nv = (ny + 1) * nx;

      const checkSnapshot = (snapKey: string) => {
        const snap = fixture.snapshots[snapKey];
        const eta = new Float64Array(wasm.memory.buffer, engine.eta_ptr(), nt);
        const u = new Float64Array(wasm.memory.buffer, engine.u_ptr(), nu);
        const v = new Float64Array(wasm.memory.buffer, engine.v_ptr(), nv);
        expect(Number(engine.step_count())).toBe(snap.step);
        expect(relL2(eta, snap.eta)).toBeLessThanOrEqual(1e-12);
        expect(relL2(u, snap.u)).toBeLessThanOrEqual(1e-12);
        expect(relL2(v, snap.v)).toBeLessThanOrEqual(1e-12);
      };

      checkSnapshot('0');
      expect(engine.step_n(1)).toBe(true);
      checkSnapshot('1');
      expect(engine.step_n(9)).toBe(true);
      checkSnapshot('10');
      expect(engine.step_n(90)).toBe(true);
      checkSnapshot('100');
    } finally {
      engine.free();
    }
  });

  it('runs all 7 curated Model Builder presets stably for 50 steps and packs all 14 f32 fields', () => {
    const allFields = (Object.keys(FIELD_ID_MAP) as FieldKey[]).filter(
      (k) => FIELD_ID_MAP[k] <= 13,
    );

    for (const meta of SCENARIO_PRESETS) {
      const scenario = meta.create();
      const engine = new ShelEngine(JSON.stringify(scenario));
      try {
        expect(engine.nx()).toBe(scenario.grid.nx);
        expect(engine.ny()).toBe(scenario.grid.ny);
        expect(engine.step_n(50)).toBe(true);
        engine.compute_diagnostics();

        const telemetry = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
        expect(telemetry.step).toBe(50);
        expect(Number.isFinite(telemetry.totalEnergy)).toBe(true);
        expect(telemetry.totalEnergy).toBeGreaterThan(0);
        expect(Number.isFinite(telemetry.cfl)).toBe(true);

        const nt = scenario.grid.nx * scenario.grid.ny;
        for (const field of allFields) {
          const ptr = engine.pack_field_f32(FIELD_ID_MAP[field]);
          const len = engine.field_f32_len();
          expect(len).toBe(nt);
          const view = new Float32Array(wasm.memory.buffer, ptr, len);
          let allFinite = true;
          for (let i = 0; i < len; i++) {
            if (!Number.isFinite(view[i])) {
              allFinite = false;
              break;
            }
          }
          expect(allFinite).toBe(true);
        }

        const probe = JSON.parse(
          engine.sample_probe_json(Math.floor(scenario.grid.ny / 2), Math.floor(scenario.grid.nx / 2)),
        ) as ProbeSample;
        expect(Number.isFinite(probe.eta)).toBe(true);
        expect(Number.isFinite(probe.h)).toBe(true);
      } finally {
        engine.free();
      }
    }
  });

  it('evolves wet/dry shoreline dynamically with zero NaNs and non-negative depth on Coastal Sloping Beach', () => {
    const beachMeta = getPresetById('coastal-sloping-beach');
    expect(beachMeta).toBeDefined();
    const scenario = beachMeta!.create();
    const engine = new ShelEngine(JSON.stringify(scenario));
    try {
      engine.compute_diagnostics();
      const initialTel = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
      expect(initialTel.wetCellFraction).toBeGreaterThan(0.5);
      expect(initialTel.wetCellFraction).toBeLessThan(1.0);

      const wetFractions = new Set<number>([Number(initialTel.wetCellFraction.toFixed(6))]);
      // Run 50 steps and verify shoreline actively floods dry upland beach cells
      for (let batch = 0; batch < 5; batch++) {
        expect(engine.step_n(10)).toBe(true);
        engine.compute_diagnostics();
        const tel = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
        expect(Number.isFinite(tel.totalVolume)).toBe(true);
        expect(Number.isFinite(tel.totalEnergy)).toBe(true);
        wetFractions.add(Number(tel.wetCellFraction.toFixed(6)));
      }

      // Shoreline actually moves (cells wet/dry as the shoaling wave climbs the beach)
      expect(wetFractions.size).toBeGreaterThan(1);

      // Verify H >= 0 everywhere
      const hPtr = engine.pack_field_f32(FIELD_ID_MAP.H);
      const hView = new Float32Array(wasm.memory.buffer, hPtr, engine.field_f32_len());
      for (let i = 0; i < hView.length; i++) {
        expect(hView[i]).toBeGreaterThanOrEqual(0);
      }
    } finally {
      engine.free();
    }
  });

  it('runs createDefaultScenario (dt=2s) cleanly for 500 steps with finite energy and low CFL', () => {
    const scenario = createDefaultScenario();
    expect(scenario.time.dt).toBe(2);
    const engine = new ShelEngine(JSON.stringify(scenario));
    try {
      expect(engine.step_n(500)).toBe(true);
      engine.compute_diagnostics();
      const tel = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
      expect(Number.isFinite(tel.totalEnergy)).toBe(true);
      expect(tel.totalEnergy).toBeGreaterThan(0);
      expect(tel.cfl).toBeLessThan(0.1);
      expect(Math.abs(tel.maxEta)).toBeLessThan(2.0);
    } finally {
      engine.free();
    }
  });

  it('exceeds 60 steps/s throughput on a 128x128 full-physics grid in WASM', () => {
    const scenario: ScenarioConfig = {
      schemaVersion: 'shel-scenario/v1',
      id: 'bench-128x128',
      name: '128x128 Full-Physics Benchmark',
      description: 'Throughput benchmark with Coriolis, viscosity, advection, bottom drag & tracer.',
      grid: { nx: 128, ny: 128, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 },
      time: { dt: 8, numSteps: 500, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
      physics: {
        gravity: 9.81,
        rho0: 1033.0,
        coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0 },
        viscosity: { enabled: true, nu: 35.0, scheme: 'laplacian_matlab' },
        advection: { enabled: true, scheme: 'centered_flux_matlab' },
        bottomFriction: { scheme: 'loglaw_matlab', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
        wind: { enabled: true, scheme: 'matlab_piecewise', uWind: 6.0, vWind: 3.0, rhoAir: 1.225 },
      },
      boundaryConditions: {
        openBoundaryNumerics: 'matlab',
        noslipWalls: true,
        sides: {
          north: createDefaultSide('radiative'),
          south: createDefaultSide('radiative'),
          east: createDefaultSide('flather'),
          west: createDefaultSide('radiative'),
        },
      },
      wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
      bathymetry: { preset: 'seamount', params: { depth0: 120, amp: 55, sigma: 18000 } },
      initialElevation: { preset: 'gaussian', params: { amp: 0.4, sigma: 14000 } },
      initialVelocity: { preset: 'zero', params: {} },
      tracer: {
        enabled: true,
        diffusivityK: 50.0,
        initPreset: 'cylinder',
        params: { c0: 1.0, radius: 14000, x_offset: 0, y_offset: 0 },
      },
    };

    const engine = new ShelEngine(JSON.stringify(scenario));
    try {
      // Warmup
      expect(engine.step_n(10)).toBe(true);
      engine.compute_diagnostics();

      const steps = 100;
      const t0 = performance.now();
      for (let k = 0; k < steps; k += 2) {
        expect(engine.step_n(2)).toBe(true);
        engine.compute_diagnostics();
        engine.pack_field_f32(FIELD_ID_MAP.eta);
        engine.pack_field_f32(FIELD_ID_MAP.u_t);
        engine.pack_field_f32(FIELD_ID_MAP.v_t);
        engine.pack_field_f32(FIELD_ID_MAP.wet_mask);
      }
      const elapsedSec = (performance.now() - t0) / 1000;
      const stepsPerSec = steps / elapsedSec;
      // eslint-disable-next-line no-console
      console.log(
        `[WASM Benchmark] 128x128 full-physics + tracer + diagnostics + 4x f32 pack: ${stepsPerSec.toFixed(1)} steps/s (${((elapsedSec * 1000) / steps).toFixed(2)} ms/step)`,
      );
      expect(stepsPerSec).toBeGreaterThanOrEqual(60);
    } finally {
      engine.free();
    }
  });
});
