// @vitest-environment node
/**
 * Track 3 Phase 1 — Precision Cure Ablation Benchmark (M0 vs M_sr vs M1 vs M2/M3 vs strict_f64).
 *
 * Tests whether vertical background-profile splitting T_0(z), S_0(z), rho_0(z) (M1),
 * deterministic unbiased PCG32 stochastic rounding (M_sr), and their combination (M2/M3)
 * cure the 44.6-138.8% f32 Delta-RPE breakdown discovered in Track 1 & Track 2 across
 * all 14 idealized and real Iberian steep-margin regimes.
 *
 * Run via: `cd src/web-lab && npm run benchmark:track3-cure`
 * Output: `docs/paper/data/track3_precision_cure_ablation.csv` (gitignored in shel, synced to shel-papers)
 */
import { describe, expect, it } from 'vitest';
import { initSync, ShelEngine, type InitOutput } from '../../wasm-pkg/shel_wasm_engine.js';
import {
  createDefaultScenario,
  createDefaultSide,
  type ScenarioConfig,
} from '../../contracts';
import {
  buildLiveRealOceanScenario,
  LIVE_OCEAN_SITES,
} from '../bathy-import/liveOceanCoupler';
import { cloneScenarioConfig } from '../twin-diff/duelPresets';

const ENABLED = Boolean(
  (globalThis as unknown as { process?: { env?: Record<string, string | undefined> } }).process
    ?.env?.RUN_TRACK3_CURE,
);

interface NodeFs {
  readFileSync(path: URL | string, encoding?: 'utf8'): Uint8Array | string;
  writeFileSync(path: URL | string, data: string, encoding?: 'utf8'): void;
  mkdirSync(path: URL | string, opts?: { recursive?: boolean }): void;
}

async function loadFs(): Promise<NodeFs> {
  const mod = 'node:fs';
  return (await import(/* @vite-ignore */ mod)) as NodeFs;
}

function makeIdealizedCase(opts: {
  id: string;
  depthM: number;
  preset: 'lock_exchange' | 'stratified_linear' | 'coastal_upwelling';
  tempDeltaC: number;
  saltDeltaPsu: number;
  pycnoclineDepthM?: number;
  pycnoclineWidthM?: number;
  windU?: number;
  dt?: number;
}): ScenarioConfig {
  const s = createDefaultScenario();
  s.id = opts.id;
  s.name = opts.id;
  s.grid = { nx: 32, ny: 12, dx: 400, dy: 400, xOrigin: 0, yOrigin: 0 };
  s.time = { dt: opts.dt ?? 4.0, numSteps: 100, asselinNu: 0.1, integrator: 'semi_implicit_adi' };
  s.bathymetry = { preset: 'flat', params: { depth0: opts.depthM } };
  s.initialElevation = { preset: 'flat', params: { eta0: 0 } };
  s.physics.coriolis = { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 };
  s.physics.viscosity = { enabled: false, nu: 0, scheme: 'laplacian_matlab' };
  s.physics.advection = { enabled: false, scheme: 'centered_flux_matlab' };
  s.physics.bottomFriction = { scheme: 'linear', linearDragR: 0.002, roughnessLb: 0.01, karman: 0.4 };
  s.physics.wind = {
    enabled: Boolean(opts.windU),
    scheme: 'constant_cd',
    uWind: opts.windU ?? 0,
    vWind: 0,
    rhoAir: 1.225,
  };
  const closed = createDefaultSide('closed_freeslip');
  s.boundaryConditions.sides = { north: closed, south: closed, east: closed, west: closed };
  s.stage2 = {
    enabled: true,
    precisionMode: 'strict_f64',
    precisionCureMode: 'none',
    csrActiveWaterPacking: true,
    barotropicCoupling: true,
    horizontalViscosityNu: 5.0,
    momentumAdvection3d: true,
    advectionOrder3d: 3,
    coriolisOrder3d: 2,
    cubicSplinePg: true,
    verticalGrid: {
      kind: 'cartesian',
      domainDepthM: opts.depthM,
      layers: [],
      nz: 8,
      removeLandBottomLayers: true,
    },
    verticalMixing: {
      scheme: 'gotm_keps',
      nuV0: 2.0e-4,
      nuVMax: 2.0e-2,
      kvBg: 2.0e-5,
      implicitThomasVertical: true,
    },
    baroclinic3D: {
      enabled: true,
      eos: 'unesco_1983',
      initial3dPreset: opts.preset,
      initialTempC: 16.0,
      tempStratDeltaC: opts.tempDeltaC,
      initialSaltPsu: 35.0,
      saltStratDeltaPsu: opts.saltDeltaPsu,
      pycnoclineDepthM: opts.pycnoclineDepthM ?? Math.max(10, opts.depthM * 0.25),
      pycnoclineWidthM: opts.pycnoclineWidthM ?? Math.max(5, opts.depthM * 0.1),
      horizontalDiffusivityK: 2.0,
      advectionEnabled: true,
      solarIrradianceWM2: 0,
    },
  };
  return s;
}

function runMode(
  baseCfg: ScenarioConfig,
  steps: number,
  precisionMode: 'strict_f64' | 'mixed_f64_f32',
  cureMode: 'none' | 'sr_only' | 'bg_split' | 'bg_split_sr',
  wasm: InitOutput,
) {
  const cfg = cloneScenarioConfig(baseCfg);
  cfg.stage2!.precisionMode = precisionMode;
  cfg.stage2!.precisionCureMode = cureMode;
  const eng = new ShelEngine(JSON.stringify(cfg));
  const ok = eng.step_n(steps);
  eng.compute_diagnostics();
  const h3 = JSON.parse(eng.hydro3d_telemetry_json()) as Record<string, number>;
  const readVol = (propId: number) => {
    const ptr = eng.pack_hydro3d_volume_f32(propId);
    const len = eng.hydro3d_volume_f32_len();
    return len > 0 ? new Float32Array(wasm.memory.buffer, ptr, len).slice() : new Float32Array(0);
  };
  const tempVol = readVol(4);
  const saltVol = readVol(5);
  eng.free();
  return {
    ok,
    deltaRpeJ: h3.deltaRpeJ ?? 0,
    tempVol,
    saltVol,
  };
}

function l2Rel(a: Float32Array, b: Float32Array): number {
  const n = Math.min(a.length, b.length);
  let num = 0;
  let den = 0;
  for (let i = 0; i < n; i += 1) {
    if (Number.isFinite(a[i]) && Number.isFinite(b[i])) {
      const d = a[i] - b[i];
      num += d * d;
      den += b[i] * b[i];
    }
  }
  return den > 1e-24 ? Math.sqrt(num / den) : Math.sqrt(num);
}

describe.skipIf(!ENABLED)('Track 3 Phase 1 — Precision Cure Ablation (M0 -> M_sr -> M1 -> M2/M3)', () => {
  it(
    'evaluates M0, M_sr, M1 (bg_split), and M2/M3 (bg_split_sr) vs strict_f64 across all 14 regimes',
    async () => {
      const fs = await loadFs();
      const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
      const wasm = initSync({ module: fs.readFileSync(wasmUrl) as Uint8Array });

      const localFetch = async (url: string) => {
        if (url.includes('samples/bathymetry/')) {
          const clean = url.replace(/^\/+/, '');
          const fileUrl = new URL(`../../../public/${clean}`, import.meta.url);
          const text = fs.readFileSync(fileUrl, 'utf8') as string;
          return { ok: true, status: 200, statusText: 'OK', text: async () => text } as Response;
        }
        throw new Error('offline');
      };

      const cases: Array<{ id: string; hMaxM: number; steps: number; cfg: ScenarioConfig }> = [
        { id: 'ideal_lock_20m', hMaxM: 20, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_lock_20m', depthM: 20, preset: 'lock_exchange', tempDeltaC: 0, saltDeltaPsu: 5.0 }) },
        { id: 'ideal_linear_50m', hMaxM: 50, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_linear_50m', depthM: 50, preset: 'stratified_linear', tempDeltaC: 6.0, saltDeltaPsu: 0.5, windU: 8.0 }) },
        { id: 'ideal_linear_200m', hMaxM: 200, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_linear_200m', depthM: 200, preset: 'stratified_linear', tempDeltaC: 8.0, saltDeltaPsu: 0.5, windU: 8.0 }) },
        { id: 'ideal_linear_1500m', hMaxM: 1500, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_linear_1500m', depthM: 1500, preset: 'stratified_linear', tempDeltaC: 12.0, saltDeltaPsu: 0.5, windU: 8.0, dt: 2.0 }) },
        { id: 'ideal_pycno_300m', hMaxM: 300, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_pycno_300m', depthM: 300, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 50, pycnoclineWidthM: 20, windU: 8.0, dt: 3.0 }) },
        { id: 'ideal_pycno_800m', hMaxM: 800, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_pycno_800m', depthM: 800, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 60, pycnoclineWidthM: 22, windU: 8.0, dt: 2.0 }) },
        { id: 'ideal_pycno_1500m', hMaxM: 1500, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_pycno_1500m', depthM: 1500, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 60, pycnoclineWidthM: 25, windU: 8.0, dt: 1.5 }) },
        { id: 'ideal_pycno_ultra_1500m', hMaxM: 1500, steps: 80, cfg: makeIdealizedCase({ id: 'ideal_pycno_ultra_1500m', depthM: 1500, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 40, pycnoclineWidthM: 12, windU: 8.0, dt: 1.5 }) },
      ];

      for (const site of LIVE_OCEAN_SITES) {
        const hMaxM =
          site.tileId === 'tagus-estuary-shelf' ? 338 : site.tileId === 'gibraltar-strait' ? 935 : 1505;
        for (const vc of ['cartesian', 'sigma_top'] as const) {
          const { scenario } = await buildLiveRealOceanScenario(site, localFetch as typeof fetch, {
            mode: '3d_baroclinic',
            verticalGridKind: vc,
            precisionMode: 'strict_f64',
            advectionOrder3d: 3,
          });
          cases.push({ id: `${site.tileId}_${vc}`, hMaxM, steps: 80, cfg: scenario });
        }
      }

      const headers = [
        'case_id',
        'h_max_m',
        'drpe_f64_j',
        'drpe_m0_j',
        'rel_err_m0',
        'drpe_sr_j',
        'rel_err_sr',
        'drpe_m1_bgsplit_j',
        'rel_err_m1',
        'drpe_m2_bgsplit_sr_j',
        'rel_err_m2',
        'l2_rel_temp_m2',
        'l2_rel_salt_m2',
      ];
      const rows: Array<Array<string | number>> = [];

      console.log(
        'CASE                         |   H(m) |   M0 (naive) |  M_sr (SR)   | M1 (BGsplit) | M2 (BG+SR)   ',
      );
      console.log('-'.repeat(98));

      for (const c of cases) {
        const f64 = runMode(c.cfg, c.steps, 'strict_f64', 'none', wasm);
        const m0 = runMode(c.cfg, c.steps, 'mixed_f64_f32', 'none', wasm);
        const msr = runMode(c.cfg, c.steps, 'mixed_f64_f32', 'sr_only', wasm);
        const m1 = runMode(c.cfg, c.steps, 'mixed_f64_f32', 'bg_split', wasm);
        const m2 = runMode(c.cfg, c.steps, 'mixed_f64_f32', 'bg_split_sr', wasm);

        const denom = Math.max(Math.abs(f64.deltaRpeJ), 1.0);
        const e0 = Math.abs(m0.deltaRpeJ - f64.deltaRpeJ) / denom;
        const esr = Math.abs(msr.deltaRpeJ - f64.deltaRpeJ) / denom;
        const e1 = Math.abs(m1.deltaRpeJ - f64.deltaRpeJ) / denom;
        const e2 = Math.abs(m2.deltaRpeJ - f64.deltaRpeJ) / denom;
        const l2T = l2Rel(m2.tempVol, f64.tempVol);
        const l2S = l2Rel(m2.saltVol, f64.saltVol);

        console.log(
          `${c.id.padEnd(28)} | ${String(c.hMaxM).padStart(6)} | ${(e0 * 100).toFixed(3).padStart(11)}% | ${(esr * 100).toFixed(3).padStart(11)}% | ${(e1 * 100).toFixed(3).padStart(11)}% | ${(e2 * 100).toFixed(3).padStart(11)}%`,
        );

        rows.push([
          c.id,
          c.hMaxM,
          f64.deltaRpeJ.toExponential(4),
          m0.deltaRpeJ.toExponential(4),
          e0.toExponential(4),
          msr.deltaRpeJ.toExponential(4),
          esr.toExponential(4),
          m1.deltaRpeJ.toExponential(4),
          e1.toExponential(4),
          m2.deltaRpeJ.toExponential(4),
          e2.toExponential(4),
          l2T.toExponential(4),
          l2S.toExponential(4),
        ]);
      }

      const dataDir = new URL('../../../../../docs/paper/data/', import.meta.url);
      fs.mkdirSync(dataDir, { recursive: true });
      const csv = [headers.join(','), ...rows.map((r) => r.join(','))].join('\n') + '\n';
      fs.writeFileSync(new URL('track3_precision_cure_ablation.csv', dataDir), csv, 'utf8');
      expect(rows).toHaveLength(14);
    },
    300_000,
  );
});
