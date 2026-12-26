// @vitest-environment node
/**
 * Controlled Validation Sweep for the f32 RPE Precision-Fidelity Diagnostics (S_32 and Q_RPE).
 *
 * Tests 14 paired (mixed_f64_f32 vs strict_f64) 3D baroclinic configurations spanning
 * shallow estuaries, lock-exchange tanks, deep linearly-stratified basins, deep sharp-pycnocline
 * canyons, and our 3 real Iberian margins (Tagus, Gibraltar, Nazaré).
 *
 * Run via: `cd src/web-lab && npm run benchmark:rpe-precision`
 * Output: `docs/paper/data/rpe_precision_sweep.csv` (gitignored in shel, synced to shel-papers)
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
    ?.env?.RUN_RPE_SWEEP,
);

const EPS_F32 = Math.pow(2, -24); // 5.960464477539063e-8
const G = 9.81;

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

function runSingle(cfg: ScenarioConfig, steps: number, wasm: InitOutput) {
  const eng = new ShelEngine(JSON.stringify(cfg));
  const readVol = (propId: number) => {
    const ptr = eng.pack_hydro3d_volume_f32(propId);
    const len = eng.hydro3d_volume_f32_len();
    return len > 0 ? new Float32Array(wasm.memory.buffer, ptr, len).slice() : new Float32Array(0);
  };
  // Initial-state density range (t = 0) for a priori N^2 and |Delta RPE|_est proxy
  const rho0Vol = readVol(6);
  let rho0Min = Infinity;
  let rho0Max = -Infinity;
  for (let i = 0; i < rho0Vol.length; i += 1) {
    const v = rho0Vol[i];
    if (Number.isFinite(v)) {
      if (v < rho0Min) rho0Min = v;
      if (v > rho0Max) rho0Max = v;
    }
  }
  const deltaRho0 = Number.isFinite(rho0Max - rho0Min) ? Math.max(rho0Max - rho0Min, 1e-6) : 1.0;

  const ok = eng.step_n(steps);
  eng.compute_diagnostics();
  const h3 = JSON.parse(eng.hydro3d_telemetry_json()) as Record<string, number>;
  const nx = cfg.grid.nx;
  const ny = cfg.grid.ny;
  const nz = eng.hydro3d_nz();

  const saltVol = readVol(5);
  const rhoVol = readVol(6);
  const spdVol = readVol(3);
  eng.free();

  // Compute rho_scale and deep-column vertical density step (median in lower half of water column)
  let rhoMin = Infinity;
  let rhoMax = -Infinity;
  const deepSteps: number[] = [];
  const nt = nx * ny;
  for (let i = 0; i < rhoVol.length; i += 1) {
    const v = rhoVol[i];
    if (Number.isFinite(v)) {
      if (v < rhoMin) rhoMin = v;
      if (v > rhoMax) rhoMax = v;
    }
  }
  const kMid = Math.max(1, Math.floor(nz / 2));
  for (let k = 0; k < kMid; k += 1) {
    for (let cell = 0; cell < nt; cell += 1) {
      const rLo = rhoVol[k * nt + cell];
      const rHi = rhoVol[(k + 1) * nt + cell];
      if (Number.isFinite(rLo) && Number.isFinite(rHi)) {
        deepSteps.push(Math.abs(rLo - rHi));
      }
    }
  }
  deepSteps.sort((a, b) => a - b);
  const deltaRhoDeep =
    deepSteps.length > 0 ? deepSteps[Math.floor(deepSteps.length * 0.25)] : 0;
  const rhoScale = Math.max(
    1.0,
    Number.isFinite(rhoMax - rhoMin) ? Math.max(Math.abs(rhoMax), Math.abs(rhoMin), rhoMax - rhoMin) : 1.0,
  );

  return {
    ok,
    deltaRpeJ: h3.deltaRpeJ ?? 0,
    apeJ: h3.apeJ ?? 0,
    volM3: h3.totalWaterVolumeM3 ?? 0,
    maxSpd3d: h3.maxSpeed3dMs ?? 0,
    meanSss: h3.meanSurfaceSaltPsu ?? 0,
    rhoScale,
    deltaRho0,
    deltaRhoDeep,
    saltVol,
    spdVol,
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

describe.skipIf(!ENABLED)('S_32 & Q_RPE Precision-Fidelity Validation Sweep', () => {
  it(
    'validates S_32 and Q_RPE across 14 idealized & real Iberian steep-margin regimes',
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

      const cases: Array<{ id: string; regime: string; hMaxM: number; steps: number; cfg: ScenarioConfig }> = [
        {
          id: 'ideal_lock_20m',
          regime: 'idealized_strong',
          hMaxM: 20,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_lock_20m', depthM: 20, preset: 'lock_exchange', tempDeltaC: 0, saltDeltaPsu: 5.0 }),
        },
        {
          id: 'ideal_linear_50m',
          regime: 'idealized_linear',
          hMaxM: 50,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_linear_50m', depthM: 50, preset: 'stratified_linear', tempDeltaC: 6.0, saltDeltaPsu: 0.5, windU: 8.0 }),
        },
        {
          id: 'ideal_linear_200m',
          regime: 'idealized_linear',
          hMaxM: 200,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_linear_200m', depthM: 200, preset: 'stratified_linear', tempDeltaC: 8.0, saltDeltaPsu: 0.5, windU: 8.0 }),
        },
        {
          id: 'ideal_linear_1500m',
          regime: 'idealized_linear_deep',
          hMaxM: 1500,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_linear_1500m', depthM: 1500, preset: 'stratified_linear', tempDeltaC: 12.0, saltDeltaPsu: 0.5, windU: 8.0, dt: 2.0 }),
        },
        {
          id: 'ideal_pycno_300m',
          regime: 'idealized_sharp_pycno',
          hMaxM: 300,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_pycno_300m', depthM: 300, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 50, pycnoclineWidthM: 20, windU: 8.0, dt: 3.0 }),
        },
        {
          id: 'ideal_pycno_800m',
          regime: 'idealized_sharp_pycno',
          hMaxM: 800,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_pycno_800m', depthM: 800, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 60, pycnoclineWidthM: 22, windU: 8.0, dt: 2.0 }),
        },
        {
          id: 'ideal_pycno_1500m',
          regime: 'idealized_sharp_pycno',
          hMaxM: 1500,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_pycno_1500m', depthM: 1500, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 60, pycnoclineWidthM: 25, windU: 8.0, dt: 1.5 }),
        },
        {
          id: 'ideal_pycno_ultra_1500m',
          regime: 'idealized_sharp_pycno',
          hMaxM: 1500,
          steps: 80,
          cfg: makeIdealizedCase({ id: 'ideal_pycno_ultra_1500m', depthM: 1500, preset: 'coastal_upwelling', tempDeltaC: 7.5, saltDeltaPsu: -0.3, pycnoclineDepthM: 40, pycnoclineWidthM: 12, windU: 8.0, dt: 1.5 }),
        },
      ];

      // Add the 3 real Iberian margins (cartesian & sigma_top)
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
          cases.push({
            id: `${site.tileId}_${vc}`,
            regime: 'real_iberian_margin',
            hMaxM,
            steps: 80,
            cfg: scenario,
          });
        }
      }

      const headers = [
        'case_id',
        'regime',
        'h_max_m',
        'steps',
        'vol_m3',
        'rho_scale',
        'delta_rho_0',
        'delta_rho_deep',
        's32_quant_number',
        'q_rpe_ratio',
        'drpe_apriori_j',
        'q_rpe_apriori',
        'drpe_f64_j',
        'drpe_f32_j',
        'rel_err_drpe',
        'l2_rel_salt',
        'l2_rel_spd',
        'f32_safe_for_rpe',
      ];
      const rows: Array<Array<string | number | boolean>> = [];

      for (const c of cases) {
        const cfg64 = cloneScenarioConfig(c.cfg);
        cfg64.stage2!.precisionMode = 'strict_f64';
        const cfg32 = cloneScenarioConfig(c.cfg);
        cfg32.stage2!.precisionMode = 'mixed_f64_f32';

        const r64 = runSingle(cfg64, c.steps, wasm);
        const r32 = runSingle(cfg32, c.steps, wasm);

        const deltaRho32 = EPS_F32 * r64.rhoScale;
        const s32 = deltaRho32 / Math.max(r64.deltaRhoDeep, 1e-12);
        const qRpe =
          (G * deltaRho32 * r64.volM3 * c.hMaxM * Math.sqrt(c.steps)) /
          Math.max(Math.abs(r64.deltaRpeJ), 1.0);
        // A priori lower-bound proxy (zero f64 oracle):
        // |Delta RPE|_est = kappa_v * rho_0 * N^2 * V_tot * t = kappa_v * (g * deltaRho0 / H_max) * V_tot * (N_steps * dt)
        const kvBg = c.cfg.stage2?.verticalMixing?.kvBg ?? 2.0e-5;
        const tTotal = c.steps * c.cfg.time.dt;
        const drpeApriori = Math.max(
          1.0,
          kvBg * (G * r64.deltaRho0 / Math.max(c.hMaxM, 1.0)) * r64.volM3 * tTotal,
        );
        const qRpeApriori =
          (G * deltaRho32 * r64.volM3 * c.hMaxM * Math.sqrt(c.steps)) / drpeApriori;
        const relErrDrpe =
          Math.abs(r32.deltaRpeJ - r64.deltaRpeJ) / Math.max(Math.abs(r64.deltaRpeJ), 1.0);
        const l2Salt = l2Rel(r32.saltVol, r64.saltVol);
        const l2Spd = l2Rel(r32.spdVol, r64.spdVol);
        const safe = relErrDrpe < 0.05; // < 5% ΔRPE error

        console.log(
          `[${c.id.padEnd(28)}] H=${String(c.hMaxM).padStart(4)}m Q_RPE=${qRpe.toExponential(2)} Q_apriori=${qRpeApriori.toExponential(2)} | relErr=${(relErrDrpe * 100).toFixed(2)}% safe=${safe}`,
        );

        rows.push([
          c.id,
          c.regime,
          c.hMaxM,
          c.steps,
          r64.volM3.toExponential(3),
          Number(r64.rhoScale.toFixed(3)),
          r64.deltaRho0.toExponential(3),
          r64.deltaRhoDeep.toExponential(3),
          s32.toExponential(3),
          qRpe.toExponential(3),
          drpeApriori.toExponential(3),
          qRpeApriori.toExponential(3),
          r64.deltaRpeJ.toExponential(3),
          r32.deltaRpeJ.toExponential(3),
          relErrDrpe.toExponential(3),
          l2Salt.toExponential(3),
          l2Spd.toExponential(3),
          safe,
        ]);
      }

      const dataDir = new URL('../../../../../docs/paper/data/', import.meta.url);
      fs.mkdirSync(dataDir, { recursive: true });
      const csv = [headers.join(','), ...rows.map((r) => r.join(','))].join('\n') + '\n';
      fs.writeFileSync(new URL('rpe_precision_sweep.csv', dataDir), csv, 'utf8');
      expect(rows).toHaveLength(14);

      // Multi-N_steps scaling validation sweep (tests sqrt(N_steps) vs ULP stagnation!)
      const nStepsList = [40, 80, 160, 320, 640];
      const nStepsHeaders = [
        'case_id',
        'h_max_m',
        'steps',
        'q_rpe_ratio',
        'drpe_f64_j',
        'drpe_f32_j',
        'rel_err_drpe',
        'l2_rel_salt',
        'l2_rel_spd',
      ];
      const nStepsRows: Array<Array<string | number>> = [];
      const nStepsTargets = cases.filter(
        (c) => c.id === 'ideal_linear_200m' || c.id === 'tagus-estuary-shelf_cartesian',
      );
      for (const c of nStepsTargets) {
        for (const nSt of nStepsList) {
          const cfg64 = cloneScenarioConfig(c.cfg);
          cfg64.stage2!.precisionMode = 'strict_f64';
          const cfg32 = cloneScenarioConfig(c.cfg);
          cfg32.stage2!.precisionMode = 'mixed_f64_f32';
          const r64 = runSingle(cfg64, nSt, wasm);
          const r32 = runSingle(cfg32, nSt, wasm);
          const deltaRho32 = EPS_F32 * r64.rhoScale;
          const qRpe =
            (G * deltaRho32 * r64.volM3 * c.hMaxM * Math.sqrt(nSt)) /
            Math.max(Math.abs(r64.deltaRpeJ), 1.0);
          const relErrDrpe =
            Math.abs(r32.deltaRpeJ - r64.deltaRpeJ) / Math.max(Math.abs(r64.deltaRpeJ), 1.0);
          const l2Salt = l2Rel(r32.saltVol, r64.saltVol);
          const l2Spd = l2Rel(r32.spdVol, r64.spdVol);
          console.log(
            `[N_steps ${c.id.padEnd(28)}] N=${String(nSt).padStart(3)} Q_RPE=${qRpe.toExponential(2)} relErr=${(relErrDrpe * 100).toFixed(3)}% l2_S=${l2Salt.toExponential(2)}`,
          );
          nStepsRows.push([
            c.id,
            c.hMaxM,
            nSt,
            qRpe.toExponential(3),
            r64.deltaRpeJ.toExponential(3),
            r32.deltaRpeJ.toExponential(3),
            relErrDrpe.toExponential(3),
            l2Salt.toExponential(3),
            l2Spd.toExponential(3),
          ]);
        }
      }
      const nStepsCsv =
        [nStepsHeaders.join(','), ...nStepsRows.map((r) => r.join(','))].join('\n') + '\n';
      fs.writeFileSync(new URL('rpe_nsteps_sweep.csv', dataDir), nStepsCsv, 'utf8');
      expect(nStepsRows).toHaveLength(10);
    },
    240_000,
  );
});
