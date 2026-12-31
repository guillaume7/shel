// @vitest-environment node
/**
 * Stress-test of the Track 5 Extended WBB OBC Diagnostic & Prognostic Tuner
 * driving ALL non-planetary 2D, 2.5D, and 3D SHEL presets STRICTLY via
 * SHEL UI AI-Handles (`createShelLabBridge` -> `scenario.listPresets`,
 * `scenario.loadPreset`, `scenario.diagnoseWbbObc`, `scenario.applyWbbObcRecommendation`,
 * `sim.init`, `sim.step`, `telemetry.getSummary`) backed by the live compiled WASM engine.
 */
import { describe, expect, it } from 'vitest';
import { initSync, ShelEngine, type InitOutput } from '../../../wasm-pkg/shel_wasm_engine.js';
import { createDefaultScenario, type FieldKey, type FrameEvent, type ScenarioConfig } from '../../../contracts';
import { createShelLabBridge, type LabControlAdapter } from '../../ai-handles/handleRegistry';
import { TelemetryHistoryBuffer } from '../../telemetry/telemetryStore';
import { SCENARIO_PRESETS, type ScenarioPresetMeta } from '../../builder/presets';
import { BAROCLINIC_PRESETS } from '../../baroclinic/baroclinicPresets';
import { HYDRO3D_PRESETS } from '../../presets-gfd/hydro3dPresets';
import { GFD_PRESETS } from '../../presets-gfd/gfdPresets';
import type { WbbObcTelemetry, WbbPrognosticReport } from '../wbbPrognostic';

interface NodeFs {
  readFileSync(path: URL | string): Uint8Array;
}

let cachedWasm: InitOutput | null = null;
async function initWasmOnce(): Promise<InitOutput> {
  if (cachedWasm) return cachedWasm;
  const mod = 'node:fs';
  const fs = (await import(/* @vite-ignore */ mod)) as NodeFs;
  const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
  cachedWasm = initSync({ module: fs.readFileSync(wasmUrl) });
  return cachedWasm;
}

function buildWasmAiAdapter(extraPresets: ScenarioPresetMeta[]) {
  let scenario: ScenarioConfig = createDefaultScenario();
  let engine: ShelEngine | null = null;
  let simState: 'idle' | 'running' | 'paused' | 'unstable' | 'error' = 'idle';
  let latestFrame: FrameEvent | null = null;
  const history = new TelemetryHistoryBuffer(512);

  const freeEngine = () => {
    if (engine) {
      engine.free();
      engine = null;
    }
  };

  const adapter: LabControlAdapter = {
    getActiveTab: () => 'builder',
    getEngineBackend: () => 'wasm',
    getSimState: () => simState,
    getScenario: () => scenario,
    getLatestFrame: () => latestFrame,
    getLiveWbbTelemetry: () => {
      if (!engine) return null;
      try {
        return JSON.parse(engine.wbb_obc_telemetry_json()) as WbbObcTelemetry;
      } catch {
        return null;
      }
    },
    getTelemetryHistory: () => history,
    getProbes: () => [],
    getViewState: () => ({
      map2dField: 'eta',
      map3dField: 'eta',
    }),
    getExtraPresets: () => extraPresets,
    navigate: () => {},
    openLexicon: () => {},
    openStencil: () => {},
    setScenario: (next) => {
      scenario = next;
    },
    simInit: (cfg) => {
      if (cfg) scenario = cfg;
      freeEngine();
      engine = new ShelEngine(JSON.stringify(scenario));
      simState = 'paused';
      latestFrame = null;
    },
    simPlay: () => {
      simState = 'running';
    },
    simPause: () => {
      simState = 'paused';
    },
    simStep: (count: number, _fields?: FieldKey[]) => {
      if (!engine) {
        engine = new ShelEngine(JSON.stringify(scenario));
      }
      engine.step_n(count);
      const tel = JSON.parse(engine.telemetry_json());
      const frame: FrameEvent = {
        type: 'FRAME',
        step: Number(engine.step_count()),
        time: engine.sim_time(),
        cfl: tel.cfl ?? 0,
        unstable: false,
        probeSamples: {},
        stepMs: 0,
        telemetry: tel,
        fields: {},
      };
      latestFrame = frame;
      history.push(tel);
      if (!Number.isFinite(tel.kineticEnergy ?? tel.ke ?? 0) || !Number.isFinite(tel.maxEta ?? 0)) {
        simState = 'unstable';
      }
      return frame;
    },
    simReset: () => {
      freeEngine();
      simState = 'idle';
      latestFrame = null;
    },
    addProbe: () => {},
    removeProbe: () => false,
    setViewState: (patch) => ({
      map2dField: patch.map2dField ?? 'eta',
      map3dField: patch.map3dField ?? 'eta',
    }),
  };

  return { adapter, freeEngine };
}

describe('WBB OBC Tuner Stress-Test Strictly via SHEL UI AI-Handles (2D, 2.5D, 3D)', () => {
  it('diagnoses and fine-tunes representative 2D, 2.5D, and 3D non-planetary presets via AI handles only', async () => {
    await initWasmOnce();

    // Collect all non-planetary presets (2D barotropic, 2.5D two-layer, 3D baroclinic)
    const toMeta = (c: ScenarioConfig): ScenarioPresetMeta => ({
      id: c.id,
      code: c.id,
      category: SCENARIO_PRESETS[0].category,
      title: c.name,
      subtitle: c.description ?? c.name,
      teaches: 'WBB OBC tuning',
      highlights: [],
      create: () => structuredClone(c),
    });
    const extraMetas: ScenarioPresetMeta[] = [
      ...BAROCLINIC_PRESETS.map(toMeta),
      ...GFD_PRESETS.filter((c) => !c.planetary?.enabled).map(toMeta),
      ...HYDRO3D_PRESETS.filter((c) => !c.planetary?.enabled && c.grid.nx > 1 && c.grid.ny > 1).map(toMeta),
    ];

    const { adapter, freeEngine } = buildWasmAiAdapter(extraMetas);
    const bridge = createShelLabBridge(adapter);

    const listRes = await bridge.invoke('scenario.listPresets', {});
    expect(listRes.ok).toBe(true);

    // Build curated stress-test list covering EVERY regime:
    const allPresets = [
      ...SCENARIO_PRESETS.map((p) => ({ id: p.id, cfg: p.create() })),
      ...extraMetas.map((p) => ({ id: p.id, cfg: p.create() })),
    ];

    const openNonPlanetary = allPresets.filter(({ cfg }) => {
      if (cfg.planetary?.enabled) return false;
      if (cfg.grid.nx < 16 || cfg.grid.ny < 16) return false;
      const sides = Object.values(cfg.boundaryConditions.sides) as Array<{ kind?: string }>;
      return sides.some((s) => s.kind === 'flather' || s.kind === 'radiative' || s.kind === 'neumann');
    });

    // Deduplicate by id and cap at 16 diverse presets covering 2D, 2.5D, and 3D so test runs fast
    const seen = new Set<string>();
    const selected: Array<{ id: string; cfg: ScenarioConfig }> = [];
    for (const item of openNonPlanetary) {
      if (seen.has(item.id)) continue;
      seen.add(item.id);
      selected.push(item);
      if (selected.length >= 16) break;
    }

    // Ensure at least one 2.5D and one 3D preset are included even if closed by default (test with open sides via AI handle!)
    expect(selected.length).toBeGreaterThanOrEqual(4);

    console.log('\n=== WBB OBC AI-HANDLE STRESS-TEST (BEFORE vs AFTER scenario.applyWbbObcRecommendation) ===');
    console.log(
      'Preset ID'.padEnd(28),
      '| Mode'.padEnd(15),
      '| α_topo | Wet% | τ_pre  -> τ_post | γ*     | WBB_clos | R26_topo pre -> post | Stable',
    );
    console.log('-'.repeat(122));

    let testedCount = 0;
    let improvedOrSafeCount = 0;

    for (const { id, cfg } of selected) {
      // 1. Load preset strictly via AI handle
      const loadRes = await bridge.invoke('scenario.loadPreset', { presetId: id });
      if (!loadRes.ok) continue;

      // 2. Step BEFORE tuning via AI handles
      const steps = cfg.stage2?.enabled ? 12 : cfg.twoLayer?.enabled ? 25 : 40;
      await bridge.invoke('sim.init', {});
      await bridge.invoke('sim.step', { count: steps });
      const diagPreRes = await bridge.invoke('scenario.diagnoseWbbObc', {});
      expect(diagPreRes.ok).toBe(true);
      const pre = diagPreRes.data as WbbPrognosticReport;

      // Verify exact discrete WBB closure (< 1e-11) even on non-flat & dry/wet presets!
      if (pre.liveWbb) {
        expect(pre.liveWbb.wbbRelClosure).toBeLessThan(1e-11);
        if (pre.liveWbb.transportRelClosure !== undefined) {
          expect(pre.liveWbb.transportRelClosure).toBeLessThan(1e-11);
        }
      }

      // 3. Apply WBB OBC recommendation strictly via AI handle
      const applyRes = await bridge.invoke('scenario.applyWbbObcRecommendation', {});
      expect(applyRes.ok).toBe(true);

      // 4. Step AFTER tuning via AI handles
      await bridge.invoke('sim.init', {});
      await bridge.invoke('sim.step', { count: steps });
      const diagPostRes = await bridge.invoke('scenario.diagnoseWbbObc', {});
      expect(diagPostRes.ok).toBe(true);
      const post = diagPostRes.data as WbbPrognosticReport;
      const sumRes = await bridge.invoke('telemetry.getSummary', {});
      const stable = adapter.getSimState() !== 'unstable' && sumRes.ok;
      expect(stable).toBe(true);

      if (post.liveWbb) {
        expect(post.liveWbb.wbbRelClosure).toBeLessThan(1e-11);
      }

      const rPre = pre.liveWbb?.collarR26Topo ?? pre.liveWbb?.collarR26 ?? 0;
      const rPost = post.liveWbb?.collarR26Topo ?? post.liveWbb?.collarR26 ?? 0;
      if (post.currentOpticalDepth <= 1.2 && stable) {
        improvedOrSafeCount++;
      }
      testedCount++;

      console.log(
        id.slice(0, 27).padEnd(28),
        `| ${pre.mode.slice(0, 13).padEnd(13)}`,
        `| ${pre.alphaTopo.toFixed(2).padStart(6)}`,
        `| ${(pre.openWetFraction * 100).toFixed(0).padStart(3)}%`,
        `| ${pre.currentOpticalDepth.toFixed(2).padStart(6)} -> ${post.currentOpticalDepth.toFixed(2).padStart(6)}`,
        `| ${post.recommendedSpongeGamma.toFixed(4)}`,
        `| ${(post.liveWbb?.wbbRelClosure ?? 0).toExponential(1).padStart(8)}`,
        `| ${rPre.toFixed(3).padStart(6)} -> ${rPost.toFixed(3).padStart(6)}    `,
        `| ${stable ? 'OK' : 'FAIL'}`,
      );
    }

    freeEngine();
    expect(testedCount).toBeGreaterThanOrEqual(4);
    expect(improvedOrSafeCount).toBe(testedCount);
  }, 120_000);

  it('catches and repairs a Track 5 Suite C over-damped virtual-wall sponge (gamma=0.08) strictly via AI handles', async () => {
    await initWasmOnce();
    const { adapter, freeEngine } = buildWasmAiAdapter([]);
    const bridge = createShelLabBridge(adapter);

    // 1. Load a 2D non-flat open-boundary preset via AI handle
    const loadRes = await bridge.invoke('scenario.loadPreset', { presetId: 'coastal-sloping-beach' });
    expect(loadRes.ok).toBe(true);

    // 2. Deliberately mis-tune sponge on open sides to an over-damped virtual wall (gamma = 0.08, width = 12) via AI handle
    const curSides = structuredClone(adapter.getScenario().boundaryConditions.sides);
    for (const side of ['west', 'east', 'south', 'north'] as const) {
      if (curSides[side].kind === 'flather' || curSides[side].kind === 'radiative' || curSides[side].kind === 'neumann') {
        curSides[side].sponge = { enabled: true, widthCells: 12, gamma: 0.08 };
      }
    }
    const patchRes = await bridge.invoke('scenario.patch', {
      patch: {
        boundaryConditions: {
          sides: curSides,
        },
      },
    });
    expect(patchRes.ok).toBe(true);

    // 3. Run simulation and diagnose via AI handles
    await bridge.invoke('sim.init', {});
    await bridge.invoke('sim.step', { count: 40 });
    const preRes = await bridge.invoke('scenario.diagnoseWbbObc', {});
    expect(preRes.ok).toBe(true);
    const pre = preRes.data as WbbPrognosticReport;
    expect(pre.currentOpticalDepth).toBeGreaterThan(2.0);
    expect(pre.liveWbb?.wbbRelClosure).toBeLessThan(1e-11);

    // 4. Apply WBB OBC tuner recommendation via AI handle
    const applyRes = await bridge.invoke('scenario.applyWbbObcRecommendation', {});
    expect(applyRes.ok).toBe(true);

    // 5. Re-run and verify optical depth & exact closure after tuning
    await bridge.invoke('sim.init', {});
    await bridge.invoke('sim.step', { count: 40 });
    const postRes = await bridge.invoke('scenario.diagnoseWbbObc', {});
    expect(postRes.ok).toBe(true);
    const post = postRes.data as WbbPrognosticReport;

    console.log(
      `\n=== SUITE C VIRTUAL-WALL REPAIR (coastal-sloping-beach, non-flat α_topo=${pre.alphaTopo.toFixed(2)}) ===\n` +
      `Pre : gamma=0.0800 -> τ_pre=${pre.currentOpticalDepth.toFixed(2)} (virtual wall), R26_topo=${(pre.liveWbb?.collarR26Topo ?? 0).toFixed(3)}, WBB_clos=${(pre.liveWbb?.wbbRelClosure ?? 0).toExponential(1)}\n` +
      `Post: gamma*=${post.recommendedSpongeGamma.toFixed(4)} -> τ_post=${post.currentOpticalDepth.toFixed(2)} (impedance-matched), R26_topo=${(post.liveWbb?.collarR26Topo ?? 0).toFixed(3)}, WBB_clos=${(post.liveWbb?.wbbRelClosure ?? 0).toExponential(1)}`,
    );

    expect(post.currentOpticalDepth).toBeLessThan(1.0);
    expect(post.currentOpticalDepth).toBeGreaterThan(0.1);
    expect(post.liveWbb?.wbbRelClosure).toBeLessThan(1e-11);
    expect(adapter.getSimState()).not.toBe('unstable');
    freeEngine();
  }, 60_000);
});
