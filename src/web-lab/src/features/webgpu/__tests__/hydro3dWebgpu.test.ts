// @vitest-environment node
import { describe, expect, it } from 'vitest';
import {
  initSync,
  Hydro3dBenchKernelF32,
  Hydro3dBenchKernelF64,
} from '../../../wasm-pkg/shel_wasm_engine.js';
import {
  HYDRO3D_CONTINUITY_WGSL,
  HYDRO3D_EOS_PG_WGSL,
  HYDRO3D_MOMENTUM_WGSL,
  HYDRO3D_TRACERS_WGSL,
} from '../hydro3dWgsl';
import {
  HybridHydro3dComputeEngine,
  makeDefaultHydro3dConfig,
} from '../webgpuHydro3dEngine';

interface NodeFsMinimal {
  readFileSync(path: URL): Uint8Array;
}

let wasmReady = false;
async function ensureWasm(): Promise<void> {
  if (wasmReady) return;
  const modName = 'node:fs';
  const fs = (await import(/* @vite-ignore */ modName)) as NodeFsMinimal;
  const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
  const bytes = fs.readFileSync(wasmUrl);
  initSync({ module: bytes });
  wasmReady = true;
}

describe('Track 3 Phase 2 — 3D Baroclinic WebGPU Core & WASM Baselines', () => {
  it('defines all 4 WGSL 3D column-thread compute passes with Knuth TwoSum PCG32 SR', () => {
    for (const src of [
      HYDRO3D_EOS_PG_WGSL,
      HYDRO3D_MOMENTUM_WGSL,
      HYDRO3D_CONTINUITY_WGSL,
      HYDRO3D_TRACERS_WGSL,
    ]) {
      expect(src).toContain('@compute @workgroup_size(16, 16)');
      expect(src).toContain('fn main(');
      expect(src).toContain('fn add_sr_f32(');
      expect(src).toContain('fn pcg_u01(');
    }
    expect(HYDRO3D_TRACERS_WGSL).toContain('add_sr_f32(temp_in[idx], dt_anom');
  });

  it('gracefully falls back on zero-GPU hosts and computes finite initial RPE', async () => {
    const cfg = makeDefaultHydro3dConfig(16, 16, 8, true, true);
    const eng = await HybridHydro3dComputeEngine.create(cfg, true);
    expect(eng.backend).toBe('cpu_fallback');
    expect(Number.isFinite(eng.computeRpeJ())).toBe(true);
    expect(Math.abs(eng.computeDeltaRpeJ())).toBeLessThan(1e-6);
    const stats = await eng.stepN(2, false);
    expect(stats.stepsRun).toBe(2);
    eng.dispose();
  });

  it('proves BG-split + Knuth TwoSum PCG32 SR cures Delta-RPE on deep 1500m sharp pycnocline vs f64 oracle', async () => {
    await ensureWasm();
    const cfg = makeDefaultHydro3dConfig(32, 32, 16, true, true);
    const steps = 40;

    const kF64 = new Hydro3dBenchKernelF64(
      cfg.nx,
      cfg.ny,
      cfg.nz,
      cfg.dx,
      cfg.dy,
      cfg.depth0,
      cfg.dt,
      cfg.tempDeltaC,
      cfg.pycnoDepthM,
      cfg.pycnoWidthM,
      cfg.tauX,
    );
    kF64.step_n(steps);
    const refDrpe = kF64.delta_rpe_j();
    const refTemp = kF64.temp_total_copy();
    kF64.free();

    const kNaive = new Hydro3dBenchKernelF32(
      cfg.nx,
      cfg.ny,
      cfg.nz,
      cfg.dx,
      cfg.dy,
      cfg.depth0,
      cfg.dt,
      cfg.tempDeltaC,
      cfg.pycnoDepthM,
      cfg.pycnoWidthM,
      cfg.tauX,
      false,
      false,
    );
    kNaive.step_n(steps);
    const naiveDrpe = kNaive.delta_rpe_j();
    kNaive.free();

    const kCured = new Hydro3dBenchKernelF32(
      cfg.nx,
      cfg.ny,
      cfg.nz,
      cfg.dx,
      cfg.dy,
      cfg.depth0,
      cfg.dt,
      cfg.tempDeltaC,
      cfg.pycnoDepthM,
      cfg.pycnoWidthM,
      cfg.tauX,
      true,
      true,
    );
    kCured.step_n(steps);
    const curedDrpe = kCured.delta_rpe_j();
    const curedTemp = kCured.temp_total_copy();
    kCured.free();

    const denom = Math.max(Math.abs(refDrpe), 1e-12);
    const naiveErrPct = (Math.abs(naiveDrpe - refDrpe) / denom) * 100;
    const curedErrPct = (Math.abs(curedDrpe - refDrpe) / denom) * 100;

    let num = 0;
    let den = 0;
    for (let i = 0; i < refTemp.length; i += 1) {
      const d = curedTemp[i] - refTemp[i];
      num += d * d;
      den += refTemp[i] * refTemp[i];
    }
    const l2RelT = Math.sqrt(num / Math.max(den, 1e-24));

    console.info(
      `[Track 3 3D Parity 32x32x16] refDeltaRpe=${refDrpe.toExponential(3)} J | naiveErr=${naiveErrPct.toFixed(3)}% | curedErr=${curedErrPct.toFixed(4)}% | L2_rel(T)=${l2RelT.toExponential(3)}`,
    );

    expect(Math.abs(refDrpe)).toBeGreaterThan(0);
    expect(curedErrPct).toBeLessThan(5.0);
    expect(l2RelT).toBeLessThan(1e-4);
  });

  it('measures compiled WASM 3D f32 & f64 throughput baseline on 64x64x16', async () => {
    await ensureWasm();
    const cfg = makeDefaultHydro3dConfig(64, 64, 16, true, true);
    const cells = cfg.nx * cfg.ny * cfg.nz;
    const steps = 10;

    const kF64 = new Hydro3dBenchKernelF64(
      cfg.nx,
      cfg.ny,
      cfg.nz,
      cfg.dx,
      cfg.dy,
      cfg.depth0,
      cfg.dt,
      cfg.tempDeltaC,
      cfg.pycnoDepthM,
      cfg.pycnoWidthM,
      cfg.tauX,
    );
    kF64.step_n(1);
    const t0 = performance.now();
    kF64.step_n(steps);
    const msF64 = Math.max(0.05, performance.now() - t0);
    kF64.free();
    const mcF64 = (((steps / msF64) * 1000) * cells) / 1e6;

    const kF32 = new Hydro3dBenchKernelF32(
      cfg.nx,
      cfg.ny,
      cfg.nz,
      cfg.dx,
      cfg.dy,
      cfg.depth0,
      cfg.dt,
      cfg.tempDeltaC,
      cfg.pycnoDepthM,
      cfg.pycnoWidthM,
      cfg.tauX,
      true,
      true,
    );
    kF32.step_n(1);
    const t1 = performance.now();
    kF32.step_n(steps);
    const msF32 = Math.max(0.05, performance.now() - t1);
    kF32.free();
    const mcF32 = (((steps / msF32) * 1000) * cells) / 1e6;

    console.info(
      `[Track 3 WASM 3D Baseline 64x64x16] f64=${mcF64.toFixed(2)} Mcells/s | f32(BG+SR)=${mcF32.toFixed(2)} Mcells/s`,
    );
    expect(mcF64).toBeGreaterThan(0);
    expect(mcF32).toBeGreaterThan(0);
  });
});
