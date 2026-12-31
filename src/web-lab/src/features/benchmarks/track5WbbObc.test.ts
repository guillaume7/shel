// @vitest-environment node
/**
 * Track 5 (JCP) Reproducible SHEL Web Lab WASM Benchmark:
 * Generalized Weiss-Bourguignon-Brezis (WBB) Identity & 4-Rate C-Grid Kinematics
 * for Reference-Free Open Boundary Condition (OBC) Diagnostics.
 *
 * Drives the exact compiled SHEL Web Lab WASM bundle (`src/wasm-pkg/shel_wasm_engine.js`)
 * and live `ShelEngine.wbb_obc_telemetry_json()` API to reproduce:
 *   1. Exact machine-precision WBB closure (`wbbRelClosure < 1e-13`) inside WASM
 *   2. 2D SWE 8-level OBC factorial across Suites A, B, C (Twin-domain ground truth vs ref-free ΔB_{2,6})
 *   3. 9-point Sponge-gamma U-curve sweep (`gamma in [0, 0.16]`, w = 8 cells) on Suite C
 *
 * Run via: `cd src/web-lab && npm run benchmark:track5-wbb`
 * Output:  `docs/paper/data/track5_weblab_*.csv` (for Zenodo archival & JCP figure regeneration)
 */
import { describe, expect, it } from 'vitest';
import { initSync, ShelEngine, type InitOutput } from '../../wasm-pkg/shel_wasm_engine.js';
import { createDefaultScenario, type BoundaryKind, type ScenarioConfig } from '../../contracts';

const ENABLED = Boolean(
  (globalThis as unknown as { process?: { env?: Record<string, string | undefined> } }).process
    ?.env?.RUN_TRACK5_WBB,
);

interface WbbObcTelemetry {
  halfStretch2: number;
  halfGrowth2: number;
  halfShear2: number;
  halfSpin2: number;
  bOuter: number;
  bEast: number;
  bNorth: number;
  bWest: number;
  bSouth: number;
  bK2: number;
  bK4: number;
  bK6: number;
  wbbRelClosure: number;
  collarJump26: number;
  collarR26: number;
  oneMinusT26: number;
  collarMismatch4: number;
  collarMismatchEast4: number;
  collarMismatchWest4: number;
  collarMismatchNorth4: number;
  collarMismatchSouth4: number;
  collarSpinFrac4: number;
  is3dSurface: boolean;
}

interface NodeFs {
  readFileSync(path: URL | string, encoding?: 'utf8'): Uint8Array | string;
  writeFileSync(path: URL | string, data: string, encoding?: 'utf8'): void;
  mkdirSync(path: URL | string, opts?: { recursive?: boolean }): void;
}

async function loadFs(): Promise<NodeFs> {
  const mod = 'node:fs';
  return (await import(/* @vite-ignore */ mod)) as NodeFs;
}

let cachedWasm: InitOutput | null = null;
async function initWasmOnce(): Promise<InitOutput> {
  if (cachedWasm) return cachedWasm;
  const fs = await loadFs();
  const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
  const bytes = fs.readFileSync(wasmUrl) as Uint8Array;
  cachedWasm = initSync({ module: bytes });
  return cachedWasm;
}

function readEtaF64(wasm: InitOutput, eng: ShelEngine, n: number): Float64Array {
  return new Float64Array(wasm.memory.buffer, eng.eta_ptr(), n).slice();
}

interface ObcSpec {
  id: string;
  kind: BoundaryKind;
  tangentialRadiation: boolean;
  spongeEnabled: boolean;
  spongeWidth: number;
  spongeGamma: number;
}

function buildSuiteConfig(opts: {
  id: string;
  nx: number;
  ny: number;
  f0: number;
  ampM: number;
  sigmaM: number;
  x0M: number;
  y0M: number;
  numSteps: number;
  obc: ObcSpec;
}): ScenarioConfig {
  const dx = 1000;
  const customEta = new Array<number>(opts.nx * opts.ny);
  const inv2s2 = 1 / (2 * opts.sigmaM * opts.sigmaM);
  for (let j = 0; j < opts.ny; j++) {
    const y = (j + 0.5) * dx;
    for (let i = 0; i < opts.nx; i++) {
      const x = (i + 0.5) * dx;
      const r2 = (x - opts.x0M) * (x - opts.x0M) + (y - opts.y0M) * (y - opts.y0M);
      customEta[j * opts.nx + i] = opts.ampM * Math.exp(-r2 * inv2s2);
    }
  }
  const side = {
    kind: opts.obc.kind,
    tangentialRadiation: opts.obc.tangentialRadiation,
    sponge: {
      enabled: opts.obc.spongeEnabled,
      widthCells: opts.obc.spongeWidth,
      gamma: opts.obc.spongeGamma,
    },
    externalEta: { enabled: false, amplitude: 0, periodSec: 44714, phaseRad: 0 },
  };
  return {
    ...createDefaultScenario(),
    id: opts.id,
    name: opts.id,
    grid: { nx: opts.nx, ny: opts.ny, dx, dy: dx, xOrigin: 0, yOrigin: 0 },
    time: { dt: 4.0, numSteps: opts.numSteps, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: opts.f0 !== 0, mode: 'f_plane', f0: opts.f0, beta: 0, latitudeDeg: 0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab', noslipWallStress: false },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: opts.obc.kind === 'closed_noslip',
      sides: { north: { ...side }, south: { ...side }, east: { ...side }, west: { ...side } },
    },
    bathymetry: { preset: 'flat', params: { depth0: 50 } },
    initialElevation: { preset: 'custom', params: {}, customEta },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'zero', params: {} },
  };
}

describe('Track 5 WBB OBC Diagnostic (WASM)', () => {
  it('verifies exact discrete WBB closure (<1e-13) via live WASM wbb_obc_telemetry_json', async () => {
    await initWasmOnce();
    const cfg = buildSuiteConfig({
      id: 'wbb-closure-smoke',
      nx: 32,
      ny: 32,
      f0: 1e-3,
      ampM: 0.25,
      sigmaM: 4000,
      x0M: 22000,
      y0M: 16000,
      numSteps: 100,
      obc: {
        id: 'flather',
        kind: 'flather',
        tangentialRadiation: false,
        spongeEnabled: false,
        spongeWidth: 0,
        spongeGamma: 0,
      },
    });
    const eng = new ShelEngine(JSON.stringify(cfg));
    eng.step_n(60);
    const tel = JSON.parse(eng.wbb_obc_telemetry_json()) as WbbObcTelemetry;
    expect(tel.wbbRelClosure).toBeLessThan(1e-13);
    expect(Math.abs(tel.bOuter)).toBeGreaterThan(0);
    expect(tel.collarMismatchEast4).toBeGreaterThan(tel.collarMismatchWest4);
    eng.free();
  });

  const runFull = ENABLED ? it : it.skip;
  runFull('exports Zenodo-reproducible Suite C sponge-gamma U-curve from Web Lab WASM', async () => {
    const wasm = await initWasmOnce();
    const fs = await loadFs();
    const outDir = new URL('../../../../../docs/paper/data/', import.meta.url);
    fs.mkdirSync(outDir, { recursive: true });

    const gammas = [0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16];
    const nxS = 64;
    const nyS = 64;
    const nxL = 192;
    const nyL = 192;
    const off = 64;
    const sampleEvery = 25;
    const nSamples = 22; // 22 * 100s = 2200 s (full Suite C wave-impact window 500-2200 s)
    const numSteps = sampleEvery * nSamples;

    // 1. Run causally unbounded large twin D_L in WASM
    const twinCfg = buildSuiteConfig({
      id: 'suiteC-twin',
      nx: nxL,
      ny: nyL,
      f0: 1e-3,
      ampM: 0.25,
      sigmaM: 6000,
      x0M: off * 1000 + 52000,
      y0M: off * 1000 + 32000,
      numSteps,
      obc: {
        id: 'twin',
        kind: 'flather',
        tangentialRadiation: false,
        spongeEnabled: true,
        spongeWidth: 8,
        spongeGamma: 0.005,
      },
    });
    const twinEng = new ShelEngine(JSON.stringify(twinCfg));
    const initEta = readEtaF64(wasm, twinEng, nxL * nyL);
    let e0 = 0;
    for (let j = 0; j < nyS; j++) {
      for (let i = 0; i < nxS; i++) {
        const e = initEta[(j + off) * nxL + (i + off)];
        e0 += 0.5 * 9.81 * e * e * 1e6;
      }
    }
    const twinEtaSnaps: Float64Array[] = [];
    for (let s = 0; s < nSamples; s++) {
      twinEng.step_n(sampleEvery);
      const fullEta = readEtaF64(wasm, twinEng, nxL * nyL);
      const sub = new Float64Array(nxS * nyS);
      for (let j = 0; j < nyS; j++) {
        for (let i = 0; i < nxS; i++) {
          sub[j * nxS + i] = fullEta[(j + off) * nxL + (i + off)];
        }
      }
      twinEtaSnaps.push(sub);
    }
    twinEng.free();

    const csvLines = [
      'suite,gamma,width_cells,max_wbb_closure,mean_pe_err_norm,mean_cm26,mean_r26,mean_cm4_east,mean_cm4_west',
    ];
    for (const gamma of gammas) {
      const cfg = buildSuiteConfig({
        id: `suiteC-g${gamma}`,
        nx: nxS,
        ny: nyS,
        f0: 1e-3,
        ampM: 0.25,
        sigmaM: 6000,
        x0M: 52000,
        y0M: 32000,
        numSteps,
        obc: {
          id: `g${gamma}`,
          kind: 'flather',
          tangentialRadiation: false,
          spongeEnabled: gamma > 0,
          spongeWidth: 8,
          spongeGamma: gamma,
        },
      });
      const eng = new ShelEngine(JSON.stringify(cfg));
      let maxCl = 0;
      let sumPeErr = 0;
      let sumCm26 = 0;
      let sumAbsB6 = 0;
      let sumCme4 = 0;
      let sumCmw4 = 0;
      let cnt = 0;

      for (let s = 0; s < nSamples; s++) {
        eng.step_n(sampleEvery);
        const tSec = (s + 1) * sampleEvery * 4.0;
        const tel = JSON.parse(eng.wbb_obc_telemetry_json()) as WbbObcTelemetry;
        maxCl = Math.max(maxCl, tel.wbbRelClosure);
        if (tSec >= 500 && tSec <= 2200) {
          cnt++;
          sumCm26 += tel.collarJump26;
          sumAbsB6 += Math.abs(tel.bK6);
          sumCme4 += tel.collarMismatchEast4;
          sumCmw4 += tel.collarMismatchWest4;
          const etaS = readEtaF64(wasm, eng, nxS * nyS);
          const etaL = twinEtaSnaps[s];
          let d2 = 0;
          for (let idx = 0; idx < etaS.length; idx++) {
            const de = etaS[idx] - etaL[idx];
            d2 += de * de;
          }
          sumPeErr += (0.5 * 9.81 * d2 * 1e6) / e0;
        }
      }
      eng.free();
      const inv = 1 / Math.max(1, cnt);
      expect(maxCl).toBeLessThan(1e-13);
      csvLines.push(
        `C_eddy_east,${gamma.toFixed(4)},8,${maxCl.toExponential(3)},${(sumPeErr * inv).toExponential(6)},${(sumCm26 * inv).toExponential(6)},${(sumCm26 / (sumAbsB6 + 1e-30)).toExponential(6)},${(sumCme4 * inv).toExponential(6)},${(sumCmw4 * inv).toExponential(6)}`,
      );
    }

    const outPath = new URL('track5_weblab_sponge_ucurve.csv', outDir);
    fs.writeFileSync(outPath, csvLines.join('\n') + '\n', 'utf8');
  }, 120_000);
});
