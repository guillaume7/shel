// @vitest-environment node
import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { beforeAll, describe, expect, it } from 'vitest';
import { initSync, ShelEngine, type InitOutput } from '../../../wasm-pkg/shel_wasm_engine.js';
import {
  PLANETARY_FIELD_ID_MAP,
  type Planetary3DTelemetrySummary,
  type PlanetaryTelemetrySummary,
} from '../../../contracts';
import { MeridionalSlicePanel, PLANETARY_FLAGSHIP_PRESETS, ZonalMeanPanel } from '../index';

interface NodeFsMinimal {
  readFileSync(path: URL): Uint8Array;
}

async function loadNodeFs(): Promise<NodeFsMinimal> {
  const modName = 'node:fs';
  return (await import(/* @vite-ignore */ modName)) as NodeFsMinimal;
}

describe('SHEL v5.0 Planetary Cubed-Sphere WASM & UI integration', () => {
  let wasm: InitOutput;

  beforeAll(async () => {
    const fs = await loadNodeFs();
    const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
    const wasmBytes = fs.readFileSync(wasmUrl);
    wasm = initSync({ module: wasmBytes });
  });

  it('runs all 12 flagship planetary benchmarks (7 2D SWE + 5 3D Baroclinic/Climate GCMs) in compiled Rust WASM', () => {
    expect(PLANETARY_FLAGSHIP_PRESETS).toHaveLength(12);

    for (const preset of PLANETARY_FLAGSHIP_PRESETS) {
      const engine = new ShelEngine(JSON.stringify(preset));
      expect(engine.planetary_enabled()).toBe(true);
      const nc = engine.planetary_nc();
      expect(nc).toBeGreaterThanOrEqual(16);

      // Step 20 steps and verify stability & packing
      const ok = engine.step_n(20);
      expect(ok).toBe(true);
      engine.compute_diagnostics();

      const is3d = (preset.planetary?.nz ?? 0) >= 2;
      if (is3d) {
        expect(engine.planetary_nz()).toBe(preset.planetary?.nz);
        const tel3d = JSON.parse(engine.planetary3d_telemetry_json()) as Planetary3DTelemetrySummary;
        expect(tel3d.step).toBe(20);
        expect(tel3d.latDeg).toHaveLength(36);
        expect(tel3d.zonalMeanU2d).toHaveLength(tel3d.nz * 36);
        expect(tel3d.zonalMeanPsi2d).toHaveLength(tel3d.nz * 36);
        expect(tel3d.relMassDrift).toBeLessThan(1e-12);
        expect(Number.isFinite(tel3d.maxSpeed)).toBe(true);

        // Verify level switching works cleanly
        engine.set_planetary_layer_k(0);
        const html3d = renderToStaticMarkup(
          createElement(MeridionalSlicePanel, {
            telemetry: tel3d,
            activeLayerK: 0,
            onSelectLayerK: () => {},
          }),
        );
        expect(html3d).toContain(`3D Baroclinic C${nc}×${tel3d.nz}`);
      } else {
        const tel = JSON.parse(engine.planetary_telemetry_json()) as PlanetaryTelemetrySummary;
        expect(tel.step).toBe(20);
        expect(tel.latDeg).toHaveLength(36);
        expect(tel.zonalMeanU).toHaveLength(36);
        expect(Number.isFinite(tel.totalEnergy)).toBe(true);
        expect(Number.isFinite(tel.maxSpeed)).toBe(true);
        if (preset.planetary?.preset !== 'tidally_locked') {
          expect(tel.relMassDrift).toBeLessThan(1e-12);
        }

        // Verify ZonalMeanPanel renders telemetry cleanly
        const html = renderToStaticMarkup(createElement(ZonalMeanPanel, { telemetry: tel }));
        expect(html).toContain(`Cubed-Sphere C${nc}`);
        expect(html).toContain('Zonal-Mean Velocity');
      }

      // Verify native [6 * nc * nc] cubed-sphere field packing
      const ptr = engine.pack_planetary_field_f32(PLANETARY_FIELD_ID_MAP.eta);
      const len = engine.planetary_field_f32_len();
      expect(len).toBe(6 * nc * nc);
      const view = new Float32Array(wasm.memory.buffer, ptr, len);
      expect(view.length).toBe(6 * nc * nc);

      // Verify 2D equirectangular projection packing for Map2DViewport
      const mapPtr = engine.pack_field_f32(0);
      const mapLen = engine.field_f32_len();
      expect(mapLen).toBe(preset.grid.nx * preset.grid.ny);
      const mapView = new Float32Array(wasm.memory.buffer, mapPtr, mapLen);
      expect(Number.isFinite(mapView[0])).toBe(true);

      engine.free();
    }
  });

  it('verifies Williamson #2 tilted alpha=45 deg exact L2 error via WASM ABI', () => {
    const w2 = PLANETARY_FLAGSHIP_PRESETS.find((p) => p.id === 'p5-williamson-2')!;
    const engine = new ShelEngine(JSON.stringify(w2));
    // Run 1 full Earth day (288 steps at dt=300s)
    expect(engine.step_n(288)).toBe(true);
    engine.compute_diagnostics();
    const tel = JSON.parse(engine.planetary_telemetry_json()) as PlanetaryTelemetrySummary;
    expect(tel.w2L2Error).toBeDefined();
    expect(tel.w2L2Error!).toBeLessThan(5e-4);
    expect(tel.relMassDrift).toBeLessThan(1e-13);
    engine.free();
  });
});
