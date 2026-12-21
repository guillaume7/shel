// @vitest-environment node
import { beforeAll, describe, expect, it } from 'vitest';
import { initSync, DataAssimilationLab, type InitOutput } from '../../../wasm-pkg/shel_wasm_engine.js';
import { createDefaultScenario } from '../../../contracts';

interface NodeFsMinimal {
  readFileSync(path: URL): Uint8Array;
}

async function loadNodeFs(): Promise<NodeFsMinimal> {
  const modName = 'node:fs';
  return (await import(/* @vite-ignore */ modName)) as NodeFsMinimal;
}

describe('SHEL v5.1 Inverse GFD — EnKF & Exact Discrete Adjoint WASM Integration', () => {
  let wasm: InitOutput;

  beforeAll(async () => {
    const fs = await loadNodeFs();
    const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
    const wasmBytes = fs.readFileSync(wasmUrl);
    wasm = initSync({ module: wasmBytes });
  });

  it('runs EnKF OSSE assimilation and exact discrete adjoints via WASM ABI', () => {
    const base = createDefaultScenario();
    const sc = {
      ...base,
      grid: { nx: 28, ny: 28, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
      time: { dt: 4, numSteps: 100, asselinNu: 0, integrator: 'rk2_heun' as const },
      bathymetry: { preset: 'flat' as const, params: { depth0: 100 } },
    };
    const lab = new DataAssimilationLab(
      JSON.stringify(sc),
      JSON.stringify({
        ensembleSize: 10,
        obsSigma: 0.015,
        locRadiusCells: 8,
        inflation: 1.04,
        satelliteSwath: true,
        seed: 777,
      }),
    );

    expect(lab.nx()).toBe(28);
    expect(lab.ny()).toBe(28);

    // 4 EnKF cycles
    for (let c = 0; c < 4; c += 1) {
      expect(lab.step_n(10)).toBe(true);
      lab.assimilate_now();
    }
    const tel = JSON.parse(lab.telemetry_json()) as {
      assimilationCount: number;
      rmseFreeEta: number;
      rmseEnkfEta: number;
    };
    expect(tel.assimilationCount).toBe(4);
    expect(tel.rmseEnkfEta).toBeLessThan(tel.rmseFreeEta);

    // Pack field & verify length
    const ptr = lab.pack_field_f32(2);
    const len = lab.field_f32_len();
    expect(len).toBe(28 * 28);
    const view = new Float32Array(wasm.memory.buffer, ptr, len);
    expect(Number.isFinite(view[0])).toBe(true);

    // Exact SWE discrete adjoint dot-product identity
    const surge = JSON.parse(lab.run_surge_adjoint_json(14, 14, 15)) as {
      dotProductRelErr: number;
      peakSensitivity: number;
    };
    expect(surge.dotProductRelErr).toBeLessThan(1e-12);
    expect(Math.abs(surge.peakSensitivity)).toBeGreaterThan(0);

    // Exact tracer backward source inversion
    const inv = JSON.parse(lab.run_source_inversion_json(10, 14, 18, 14, 24)) as {
      dotProductRelErr: number;
      peakIx: number;
    };
    expect(inv.dotProductRelErr).toBeLessThan(1e-12);
    expect(inv.peakIx).toBeLessThan(18);

    lab.free();
  });
});
