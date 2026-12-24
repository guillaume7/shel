// @vitest-environment node
/**
 * SHEL Phase 2 — Reproducible Headless Paper Benchmark & Table Generator
 * (Track 2 GMD Verification Ladder + Track 1 Ocean Modelling Steep-Margin Matrix).
 *
 * Run via: `cd src/web-lab && npm run benchmark:paper`
 * Outputs:
 *   - docs/paper/data/track2_verification_ladder.csv
 *   - docs/paper/data/track1_steep_margin_matrix.csv
 *   - docs/paper/tables/paper_tables.md
 */
import { describe, expect, it } from 'vitest';
import { initSync, ShelEngine, type InitOutput } from '../../wasm-pkg/shel_wasm_engine.js';
import { PLANETARY_FLAGSHIP_PRESETS } from '../planetary';
import {
  buildLiveRealOceanScenario,
  LIVE_OCEAN_SITES,
} from '../bathy-import/liveOceanCoupler';
import { BUILT_IN_DUEL_PRESETS, cloneScenarioConfig } from '../twin-diff/duelPresets';
import type {
  Planetary3DTelemetrySummary,
  PlanetaryTelemetrySummary,
  ScenarioConfig,
} from '../../contracts';

const ENABLED = Boolean(
  (globalThis as unknown as { process?: { env?: Record<string, string | undefined> } }).process
    ?.env?.RUN_PAPER_BENCHMARK,
);

interface NodeFs {
  readFileSync(path: URL | string, encoding?: 'utf8'): Uint8Array | string;
  writeFileSync(path: URL | string, data: string, encoding?: 'utf8'): void;
  mkdirSync(path: URL | string, opts?: { recursive?: boolean }): void;
}
interface NodeOs {
  platform(): string;
  arch(): string;
  cpus(): Array<{ model: string }>;
}

async function loadNodeModules(): Promise<{ fs: NodeFs; os: NodeOs }> {
  const fsMod = 'node:fs';
  const osMod = 'node:os';
  const [fs, os] = await Promise.all([
    import(/* @vite-ignore */ fsMod),
    import(/* @vite-ignore */ osMod),
  ]);
  return { fs: fs as NodeFs, os: os as NodeOs };
}

function csvEscape(v: string | number | boolean): string {
  const s = String(v);
  return s.includes(',') || s.includes('"') || s.includes('\n')
    ? `"${s.replace(/"/g, '""')}"`
    : s;
}

function toCsv(headers: string[], rows: Array<Array<string | number | boolean>>): string {
  return [headers.join(','), ...rows.map((r) => r.map(csvEscape).join(','))].join('\n') + '\n';
}

function run3DScenario(
  scenario: ScenarioConfig,
  steps: number,
  wasm: InitOutput,
): {
  ok: boolean;
  wallMs: number;
  msPerStep: number;
  maxEta: number;
  maxSpd2d: number;
  maxSpd3d: number;
  meanSst: number;
  meanSss: number;
  apeJ: number;
  rpeAnomJ: number;
  deltaRpeJ: number;
  mNumW: number;
  bcKeJ: number;
  btKeJ: number;
  saltVol: Float32Array;
} {
  const eng = new ShelEngine(JSON.stringify(scenario));
  const t0 = performance.now();
  const ok = eng.step_n(steps);
  const wallMs = performance.now() - t0;
  eng.compute_diagnostics();
  const tel = JSON.parse(eng.telemetry_json()) as Record<string, number>;
  const h3 = JSON.parse(eng.hydro3d_telemetry_json()) as Record<string, number>;

  const ptrS = eng.pack_hydro3d_volume_f32(5);
  const lenS = eng.hydro3d_volume_f32_len();
  const saltVol =
    lenS > 0 ? new Float32Array(wasm.memory.buffer, ptrS, lenS).slice() : new Float32Array(0);

  eng.free();
  return {
    ok,
    wallMs,
    msPerStep: wallMs / Math.max(1, steps),
    maxEta: Math.max(Math.abs(tel.maxEta ?? 0), Math.abs(tel.minEta ?? 0)),
    maxSpd2d: tel.maxSpeed ?? 0,
    maxSpd3d: h3.maxSpeed3dMs ?? 0,
    meanSst: h3.meanSurfaceTempC ?? 0,
    meanSss: h3.meanSurfaceSaltPsu ?? 0,
    apeJ: h3.apeJ ?? 0,
    rpeAnomJ: h3.rpeAnomJ ?? 0,
    deltaRpeJ: h3.deltaRpeJ ?? 0,
    mNumW: h3.rpeMixingRateW ?? 0,
    bcKeJ: h3.baroclinicKeJ ?? 0,
    btKeJ: h3.barotropicKeJ ?? 0,
    saltVol,
  };
}

function l2RelDiff(a: Float32Array, b: Float32Array): number {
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

describe.skipIf(!ENABLED)('SHEL Track 1 + Track 2 Headless Paper Benchmark Suite', () => {
  it(
    'executes Track 2 Verification Ladder + Track 1 Iberian Steep-Margin Matrix and writes CSVs & tables',
    async () => {
      const { fs, os } = await loadNodeModules();
      const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
      const wasmBytes = fs.readFileSync(wasmUrl) as Uint8Array;
      const wasm = initSync({ module: wasmBytes });

      const localFetch = async (url: string) => {
        if (url.includes('samples/bathymetry/')) {
          const clean = url.replace(/^\/+/, '');
          const fileUrl = new URL(`../../../public/${clean}`, import.meta.url);
          const text = fs.readFileSync(fileUrl, 'utf8') as string;
          return { ok: true, status: 200, statusText: 'OK', text: async () => text } as Response;
        }
        throw new Error('offline climatology mode for reproducible benchmark');
      };

      const dataDir = new URL('../../../../../docs/paper/data/', import.meta.url);
      const tableDir = new URL('../../../../../docs/paper/tables/', import.meta.url);
      fs.mkdirSync(dataDir, { recursive: true });
      fs.mkdirSync(tableDir, { recursive: true });

      // =========================================================================
      // PART A: TRACK 2 — CANONICAL GFD VERIFICATION LADDER
      // =========================================================================
      const t2Headers = [
        'benchmark_id',
        'category',
        'grid',
        'steps',
        'wall_ms',
        'ms_per_step',
        'primary_metric_name',
        'primary_metric_value',
        'secondary_metric_name',
        'secondary_metric_value',
        'status',
      ];
      const t2Rows: Array<Array<string | number | boolean>> = [];

      // A1. Planetary Spherical Cubed-Sphere Benchmarks
      const planetaryTargets = [
        { presetKey: 'williamson_2', steps: 100, label: 'Williamson #2 (Tilted 45° Geostrophic)' },
        { presetKey: 'williamson_6', steps: 100, label: 'Williamson #6 (Rossby-Haurwitz m=4)' },
        { presetKey: 'galewsky_jet', steps: 100, label: 'Galewsky (2004) Barotropic Jet' },
        { presetKey: 'held_suarez_3d', steps: 60, label: 'Held & Suarez (1994) 3D Atm GCM' },
        { presetKey: 'earth_3d_ocean', steps: 60, label: 'Earth 3D Thermohaline OGCM (ETOPO1)' },
      ];

      for (const target of planetaryTargets) {
        const preset = PLANETARY_FLAGSHIP_PRESETS.find(
          (p) => p.planetary?.preset === target.presetKey,
        );
        if (!preset) continue;
        const eng = new ShelEngine(JSON.stringify(preset));
        const t0 = performance.now();
        const ok = eng.step_n(target.steps);
        const wallMs = performance.now() - t0;
        eng.compute_diagnostics();
        const is3d = (preset.planetary?.nz ?? 0) >= 2;
        const nc = eng.planetary_nc();
        const gridLabel = is3d ? `C${nc}x6x${eng.planetary_nz()}` : `C${nc}x6`;
        if (is3d) {
          const tel = JSON.parse(eng.planetary3d_telemetry_json()) as Planetary3DTelemetrySummary;
          t2Rows.push([
            target.presetKey,
            'planetary_3d',
            gridLabel,
            target.steps,
            Number(wallMs.toFixed(1)),
            Number((wallMs / target.steps).toFixed(3)),
            'rel_mass_drift',
            tel.relMassDrift.toExponential(3),
            'max_speed_ms',
            Number(tel.maxSpeed.toFixed(3)),
            ok ? 'PASS' : 'FAIL',
          ]);
        } else {
          const tel = JSON.parse(eng.planetary_telemetry_json()) as PlanetaryTelemetrySummary;
          const m1Name = target.presetKey === 'williamson_2' ? 'l2_eta_error' : 'rel_mass_drift';
          const m1Val =
            target.presetKey === 'williamson_2'
              ? (tel.w2L2Error ?? 0).toExponential(3)
              : tel.relMassDrift.toExponential(3);
          t2Rows.push([
            target.presetKey,
            'planetary_2d',
            gridLabel,
            target.steps,
            Number(wallMs.toFixed(1)),
            Number((wallMs / target.steps).toFixed(3)),
            m1Name,
            m1Val,
            'max_speed_ms',
            Number(tel.maxSpeed.toFixed(3)),
            ok ? 'PASS' : 'FAIL',
          ]);
        }
        eng.free();
      }

      // A2. Haney (1991) Steep Seamount Resting-Ocean HPGE Comparison
      const seamountDuel = BUILT_IN_DUEL_PRESETS.find(
        (d) => d.id === 'baroclinic-vcoord-sigma-vs-zlevel',
      )!;
      const haneyConfigs: Array<{ id: string; cfg: ScenarioConfig }> = [
        {
          id: 'haney_sigma_linear_pg',
          cfg: (() => {
            const c = cloneScenarioConfig(seamountDuel.scenarioA);
            c.stage2!.cubicSplinePg = false;
            return c;
          })(),
        },
        {
          id: 'haney_sigma_cubic_spline_pg',
          cfg: cloneScenarioConfig(seamountDuel.scenarioA),
        },
        {
          id: 'haney_zlevel_lopped',
          cfg: cloneScenarioConfig(seamountDuel.scenarioB),
        },
        {
          id: 'haney_hybrid_sigma_top',
          cfg: (() => {
            const c = cloneScenarioConfig(seamountDuel.scenarioB);
            c.stage2!.verticalGrid!.kind = 'sigma_top';
            return c;
          })(),
        },
      ];
      for (const hc of haneyConfigs) {
        const res = run3DScenario(hc.cfg, 100, wasm);
        t2Rows.push([
          hc.id,
          'baroclinic_hpge',
          `${hc.cfg.grid.nx}x${hc.cfg.grid.ny}x${hc.cfg.stage2!.verticalGrid!.nz}`,
          100,
          Number(res.wallMs.toFixed(1)),
          Number(res.msPerStep.toFixed(3)),
          'spurious_max_spd3d_ms',
          res.maxSpd3d.toExponential(3),
          'delta_rpe_j',
          res.deltaRpeJ.toExponential(3),
          res.ok ? 'PASS' : 'FAIL',
        ]);
      }

      // A3. Ilıcak (2012) 3D Lock-Exchange Advection Order (U1 / U2 / U3 / MP5)
      const advDuel = BUILT_IN_DUEL_PRESETS.find((d) => d.id === 'baroclinic-advection-u1-vs-mp5')!;
      for (const ord of [1, 2, 3, 5] as const) {
        const cfg = cloneScenarioConfig(advDuel.scenarioA);
        cfg.stage2!.advectionOrder3d = ord;
        const res = run3DScenario(cfg, 100, wasm);
        t2Rows.push([
          `ilicak_lock_exchange_u${ord}`,
          'baroclinic_mixing',
          `${cfg.grid.nx}x${cfg.grid.ny}x${cfg.stage2!.verticalGrid!.nz}`,
          100,
          Number(res.wallMs.toFixed(1)),
          Number(res.msPerStep.toFixed(3)),
          'delta_rpe_j',
          res.deltaRpeJ.toExponential(3),
          'mixing_power_w',
          res.mNumW.toExponential(3),
          res.ok ? 'PASS' : 'FAIL',
        ]);
      }

      // A4. Mixed-Precision (mixed_f64_f32) vs Strict f64 Oracle
      const precDuel = BUILT_IN_DUEL_PRESETS.find(
        (d) => d.id === 'baroclinic-precision-f32-vs-f64',
      )!;
      const resF32 = run3DScenario(precDuel.scenarioA, 120, wasm);
      const resF64 = run3DScenario(precDuel.scenarioB, 120, wasm);
      const saltL2Rel = l2RelDiff(resF32.saltVol, resF64.saltVol);
      const precSpeedup = resF64.msPerStep / Math.max(1e-6, resF32.msPerStep);
      t2Rows.push([
        'precision_mixed_f64_f32_vs_strict_f64',
        'baroclinic_precision',
        '48x12x10',
        120,
        Number(resF32.wallMs.toFixed(1)),
        Number(resF32.msPerStep.toFixed(3)),
        'l2_rel_salt_diff',
        saltL2Rel.toExponential(3),
        'speedup_f64_over_f32',
        Number(precSpeedup.toFixed(3)),
        resF32.ok && resF64.ok ? 'PASS' : 'FAIL',
      ]);

      // =========================================================================
      // PART B: TRACK 1 — REAL IBERIAN STEEP-MARGIN FACTORIAL MATRIX
      // (Tagus Estuary, Strait of Gibraltar, Nazaré Canyon × 3 vcoords × 2 prec × 2 adv)
      // =========================================================================
      const t1Headers = [
        'site',
        'vcoord',
        'precision',
        'adv_order',
        'grid',
        'dt_s',
        'steps',
        'wall_ms',
        'ms_per_step',
        'max_eta_m',
        'max_spd_2d_ms',
        'max_spd_3d_ms',
        'mean_sst_c',
        'mean_sss_psu',
        'ape_j',
        'delta_rpe_j',
        'm_num_w',
        'bc_ke_j',
        'stable',
      ];
      const t1Rows: Array<Array<string | number | boolean>> = [];

      const vcoords: Array<'sigma' | 'cartesian' | 'sigma_top'> = [
        'sigma',
        'cartesian',
        'sigma_top',
      ];
      const precs: Array<'mixed_f64_f32' | 'strict_f64'> = ['mixed_f64_f32', 'strict_f64'];
      const advOrders: Array<1 | 3> = [1, 3];
      const marginSteps = 80;

      for (const site of LIVE_OCEAN_SITES) {
        for (const vcoord of vcoords) {
          for (const precision of precs) {
            for (const advOrder of advOrders) {
              const { scenario } = await buildLiveRealOceanScenario(
                site,
                localFetch as typeof fetch,
                {
                  mode: '3d_baroclinic',
                  verticalGridKind: vcoord,
                  precisionMode: precision,
                  advectionOrder3d: advOrder,
                },
              );
              const res = run3DScenario(scenario, marginSteps, wasm);
              const stable =
                res.ok &&
                Number.isFinite(res.bcKeJ) &&
                res.maxEta < 3.0 &&
                res.maxSpd3d < 3.0;
              t1Rows.push([
                site.tileId,
                vcoord,
                precision,
                advOrder,
                `${scenario.grid.nx}x${scenario.grid.ny}x${scenario.stage2!.verticalGrid!.nz}`,
                scenario.time.dt,
                marginSteps,
                Number(res.wallMs.toFixed(1)),
                Number(res.msPerStep.toFixed(3)),
                Number(res.maxEta.toFixed(4)),
                Number(res.maxSpd2d.toFixed(4)),
                Number(res.maxSpd3d.toFixed(4)),
                Number(res.meanSst.toFixed(3)),
                Number(res.meanSss.toFixed(3)),
                res.apeJ.toExponential(3),
                res.deltaRpeJ.toExponential(3),
                res.mNumW.toExponential(3),
                res.bcKeJ.toExponential(3),
                stable,
              ]);
            }
          }
        }
      }

      // Write CSV datasets
      fs.writeFileSync(
        new URL('track2_verification_ladder.csv', dataDir),
        toCsv(t2Headers, t2Rows),
        'utf8',
      );
      fs.writeFileSync(
        new URL('track1_steep_margin_matrix.csv', dataDir),
        toCsv(t1Headers, t1Rows),
        'utf8',
      );

      // Build Markdown + LaTeX publication summary tables
      const cpuModel = os.cpus()[0]?.model ?? 'unknown';
      const nowIso = new Date().toISOString();
      const mdLines: string[] = [
        '# SHEL Automated Paper Benchmark Tables (Track 1 + Track 2)',
        '',
        `- **Generated:** \`${nowIso}\``,
        `- **Host:** \`${os.platform()} / ${os.arch()}\` — \`${cpuModel}\``,
        `- **Reproduce Command:** \`cd src/web-lab && npm run benchmark:paper\``,
        '',
        '## Table 1 — Track 2 Canonical GFD Verification Ladder (*GMD* / *JOSS*)',
        '',
        '| Benchmark | Category | Grid | Steps | ms/step | Metric 1 | Metric 2 | Status |',
        '|---|---|---|---:|---:|---|---|---|',
        ...t2Rows.map(
          (r) =>
            `| \`${r[0]}\` | ${r[1]} | ${r[2]} | ${r[3]} | ${r[5]} | ${r[6]} = \`${r[7]}\` | ${r[8]} = \`${r[9]}\` | ${r[10]} |`,
        ),
        '',
        '## Table 2 — Track 1 Real Iberian Steep-Margin Factorial Matrix (*Ocean Modelling*)',
        '',
        '| Site | V-Coord | Precision | Adv | ms/step | max\\|u₃D\\| (m/s) | mean SSS (psu) | ΔRPE (J) | M_num (W) | Stable |',
        '|---|---|---|---:|---:|---:|---:|---:|---:|---|',
        ...t1Rows.map(
          (r) =>
            `| \`${r[0]}\` | \`${r[1]}\` | \`${r[2]}\` | U${r[3]} | ${r[8]} | ${r[11]} | ${r[13]} | \`${r[15]}\` | \`${r[16]}\` | ${r[18] ? 'PASS' : 'FAIL'} |`,
        ),
        '',
      ];
      fs.writeFileSync(
        new URL('paper_tables.md', tableDir),
        mdLines.join('\n'),
        'utf8',
      );

      console.log(
        `[paperBenchmark] Wrote ${t2Rows.length} Track-2 rows & ${t1Rows.length} Track-1 rows to docs/paper/`,
      );
      expect(t2Rows.length).toBeGreaterThanOrEqual(14);
      expect(t1Rows.length).toBe(36);
    },
    180_000,
  );
});
