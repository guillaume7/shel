// @vitest-environment node
import { beforeAll, describe, expect, it } from 'vitest';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import { initSync, ShelEngine } from '../../../wasm-pkg/shel_wasm_engine.js';
import { computeStabilityMetrics, evaluateBathymetry, evaluateInitialElevation } from '../../builder';
import {
  GFD_STRATIFIED_3D_PACK_ID,
  GFD_STRATIFIED_3D_PRESETS,
  GFD_WAVES_VORTICES_PACK_ID,
  GFD_WAVES_VORTICES_PRESETS,
  registerGfdAtlasPresets,
} from '../index';

interface NodeFsMinimal {
  readFileSync(path: URL): Uint8Array;
}

async function loadNodeFs(): Promise<NodeFsMinimal> {
  const modName = 'node:fs';
  return (await import(/* @vite-ignore */ modName)) as NodeFsMinimal;
}

const ALL_WAVE9_PRESETS = [...GFD_WAVES_VORTICES_PRESETS, ...GFD_STRATIFIED_3D_PRESETS];

describe('Wave 9 GFD Atlas — 14 Tier 1 & Tier 2 Presets', () => {
  beforeAll(async () => {
    const fs = await loadNodeFs();
    const wasmBytes = fs.readFileSync(
      new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url),
    );
    initSync({ module: wasmBytes });
  });

  it('exports 23 distinct presets across both Wave 9 & Wave 10 packs with rich teaches metadata', () => {
    expect(GFD_WAVES_VORTICES_PRESETS).toHaveLength(8);
    expect(GFD_STRATIFIED_3D_PRESETS).toHaveLength(15);
    expect(ALL_WAVE9_PRESETS).toHaveLength(23);

    const ids = new Set(ALL_WAVE9_PRESETS.map((p) => p.id));
    expect(ids.size).toBe(23);

    for (const preset of ALL_WAVE9_PRESETS) {
      expect(preset.schemaVersion).toBe('shel-scenario/v1');
      expect(preset.name.length).toBeGreaterThan(8);
      expect(preset.description.length).toBeGreaterThan(40);
      expect(preset.teaches && preset.teaches.length).toBeGreaterThan(30);
    }
  });

  it('registers and unregisters both Wave 9/10 packs cleanly on LabExtensionRegistry', () => {
    const reg = createLabExtensionRegistry();
    const unreg = registerGfdAtlasPresets(reg);
    const packs = reg.listPresetPacks();
    expect(packs).toHaveLength(2);
    expect(packs[0].id).toBe(GFD_WAVES_VORTICES_PACK_ID);
    expect(packs[0].presets).toHaveLength(8);
    expect(packs[1].id).toBe(GFD_STRATIFIED_3D_PACK_ID);
    expect(packs[1].presets).toHaveLength(15);
    unreg();
    expect(reg.listPresetPacks()).toHaveLength(0);
  });

  it('calibrates every Wave 9 preset strictly within safe stability bounds', () => {
    for (const preset of ALL_WAVE9_PRESETS) {
      const depth = evaluateBathymetry(preset);
      const eta = evaluateInitialElevation(preset, depth);
      const metrics = computeStabilityMetrics(preset, depth, eta);
      expect(
        metrics.status,
        `Preset ${preset.id} stability status=${metrics.status} (cfl2d=${metrics.cfl2d.toFixed(3)})`,
      ).toBe('safe');
    }
  });

  it('steps every Wave 9 & Wave 10 preset cleanly in compiled Rust WASM with finite telemetry', () => {
    for (const preset of ALL_WAVE9_PRESETS) {
      const engine = new ShelEngine(JSON.stringify(preset));
      const steps = preset.stage2?.nonHydrostatic ? 6 : preset.stage2?.enabled ? 12 : 25;
      const ok = engine.step_n(steps);
      expect(ok, `Preset ${preset.id} diverged within ${steps} steps`).toBe(true);

      const tel = JSON.parse(engine.telemetry_json()) as {
        kineticEnergy: number;
        maxEta: number;
        maxSpeed: number;
      };
      expect(Number.isFinite(tel.kineticEnergy), `${preset.id} KE not finite`).toBe(true);
      expect(Number.isFinite(tel.maxEta), `${preset.id} maxEta not finite`).toBe(true);
      expect(Number.isFinite(tel.maxSpeed), `${preset.id} maxSpeed not finite`).toBe(true);

      if (preset.stage2?.enabled) {
        const tel3d = JSON.parse(engine.hydro3d_telemetry_json()) as {
          maxSpeed3dMs: number;
          maxAbsWMs: number;
          totalWaterVolumeM3: number;
        };
        expect(Number.isFinite(tel3d.maxSpeed3dMs), `${preset.id} 3D speed not finite`).toBe(true);
        expect(Number.isFinite(tel3d.maxAbsWMs), `${preset.id} 3D w not finite`).toBe(true);
        expect(tel3d.totalWaterVolumeM3, `${preset.id} 3D volume must be > 0`).toBeGreaterThan(0);
      }

      engine.free();
    }
  }, 30_000);
});
