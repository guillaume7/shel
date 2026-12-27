import { useCallback, useEffect, useRef, useState } from 'react';
import { Code2, Cpu, Download, Gauge, Layers, Pause, Play, RefreshCw, Zap } from 'lucide-react';
import initWasm, {
  Hydro3dBenchKernelF32,
  Hydro3dBenchKernelF64,
  LinearSweF32Kernel,
  ShelEngine,
} from '../../wasm-pkg/shel_wasm_engine.js';
import { createDefaultScenario } from '../../contracts';
import { getColormapLUT } from '../telemetry/colormaps';
import { detectWebGpuCapabilities, type WebGpuCapabilities } from './webgpuDetect';
import {
  HybridSweComputeEngine,
  type ComputeStepStats,
  type SweComputeConfig,
} from './webgpuSweEngine';
import {
  HybridHydro3dComputeEngine,
  makeDefaultHydro3dConfig,
} from './webgpuHydro3dEngine';
import { SWE_CONTINUITY_WGSL, SWE_MOMENTUM_WGSL } from './sweComputeWgsl';
import { HYDRO3D_EOS_PG_WGSL, HYDRO3D_TRACERS_WGSL } from './hydro3dWgsl';

interface HeadToHeadRow {
  gridN: number;
  gridLabel: string;
  steps: number;
  replicates: number;
  wasmF64StepsPerSec: number;
  wasmF64Mcells: number;
  wasmF64IqrMcells: number;
  wasmF32StepsPerSec: number;
  wasmF32Mcells: number;
  wasmF32IqrMcells: number;
  cpuF64StepsPerSec: number;
  cpuF64Mcells: number;
  cpuF64IqrMcells: number;
  cpuF32StepsPerSec: number;
  cpuF32Mcells: number;
  cpuF32IqrMcells: number;
  webgpuStepsPerSec: number | null;
  webgpuMcells: number | null;
  webgpuIqrMcells: number | null;
  speedupVsWasm: number | null;
  speedupVsWasmF32: number | null;
  speedupVsCpuF32: number | null;
  speedupVsCpuF64: number | null;
  l2RelEtaGpuVsF64: number | null;
  l2RelEtaWasmF32VsF64: number;
}

interface HeadToHead3dRow {
  nx: number;
  ny: number;
  nz: number;
  gridLabel: string;
  cells: number;
  replicates: number;
  wasmF64StepsPerSec: number;
  wasmF64Mcells: number;
  wasmF64IqrMcells: number;
  wasmF32StepsPerSec: number;
  wasmF32Mcells: number;
  wasmF32IqrMcells: number;
  webgpuStepsPerSec: number | null;
  webgpuMcells: number | null;
  webgpuIqrMcells: number | null;
  speedupVsWasmF64: number | null;
  speedupVsWasmF32: number | null;
  relErrDeltaRpeWasmNaivePct: number;
  relErrDeltaRpeWasmCuredPct: number;
  l2RelTempWasmCuredVsF64: number;
  relErrDeltaRpeGpuNaivePct: number | null;
  relErrDeltaRpeGpuCuredPct: number | null;
  l2RelTempGpuCuredVsF64: number | null;
}

const GRID_SIZES = [128, 256, 512, 1024] as const;

const GRID_SIZES_3D = [
  { nx: 64, ny: 64, nz: 16, wasmSteps: 20, gpuSteps: 80, paritySteps: 40 },
  { nx: 128, ny: 128, nz: 16, wasmSteps: 10, gpuSteps: 60, paritySteps: 20 },
  { nx: 256, ny: 256, nz: 16, wasmSteps: 4, gpuSteps: 40, paritySteps: 10 },
  { nx: 256, ny: 256, nz: 32, wasmSteps: 2, gpuSteps: 20, paritySteps: 6 },
] as const;

function quantile(sorted: number[], p: number): number {
  if (sorted.length === 0) return 0;
  const idx = (sorted.length - 1) * p;
  const lo = Math.floor(idx);
  const hi = Math.ceil(idx);
  if (lo === hi) return sorted[lo];
  return sorted[lo] * (1 - (idx - lo)) + sorted[hi] * (idx - lo);
}

function medianAndIqr(vals: number[]): { median: number; iqr: number } {
  const s = [...vals].sort((a, b) => a - b);
  return {
    median: quantile(s, 0.5),
    iqr: quantile(s, 0.75) - quantile(s, 0.25),
  };
}

function runSameKernelCpuF64(cfg: SweComputeConfig, steps: number): {
  eta: Float64Array;
  stepsPerSec: number;
  mcellsPerSec: number;
} {
  const { nx, ny, dx, dy, dt, g, f0, drag, nu, depth0 } = cfg;
  const n = nx * ny;
  const eta = new Float64Array(n);
  const etaNext = new Float64Array(n);
  const u = new Float64Array(n);
  const uNext = new Float64Array(n);
  const v = new Float64Array(n);
  const vNext = new Float64Array(n);
  const cx = 0.5 * nx;
  const cy = 0.5 * ny;
  const sig2 = Math.pow(Math.min(nx, ny) * 0.08, 2);
  for (let j = 1; j < ny - 1; j += 1) {
    for (let i = 1; i < nx - 1; i += 1) {
      const d2 = (i - cx) * (i - cx) + (j - cy) * (j - cy);
      eta[j * nx + i] = 0.8 * Math.exp(-d2 / (2 * sig2));
    }
  }
  const invDx = 1 / dx;
  const invDy = 1 / dy;
  const invDx2 = invDx * invDx;
  const invDy2 = invDy * invDy;
  const damp = Math.max(0, 1 - dt * drag);
  const stepOnce = () => {
    for (let j = 1; j < ny - 1; j += 1) {
      const row = j * nx;
      for (let i = 1; i < nx - 1; i += 1) {
        const idx = row + i;
        const dEtaDx = (eta[idx + 1] - eta[idx]) * invDx;
        const dEtaDy = (eta[idx + nx] - eta[idx]) * invDy;
        const vBar = 0.25 * (v[idx] + v[idx + 1] + v[idx - nx] + v[idx - nx + 1]);
        const uBar = 0.25 * (u[idx] + u[idx - 1] + u[idx + nx] + u[idx + nx - 1]);
        const lapU = (u[idx - 1] + u[idx + 1] - 2 * u[idx]) * invDx2 + (u[idx - nx] + u[idx + nx] - 2 * u[idx]) * invDy2;
        const lapV = (v[idx - 1] + v[idx + 1] - 2 * v[idx]) * invDx2 + (v[idx - nx] + v[idx + nx] - 2 * v[idx]) * invDy2;
        uNext[idx] = damp * u[idx] + dt * (-g * dEtaDx + f0 * vBar + nu * lapU);
        vNext[idx] = damp * v[idx] + dt * (-g * dEtaDy - f0 * uBar + nu * lapV);
      }
    }
    for (let j = 1; j < ny - 1; j += 1) {
      const row = j * nx;
      for (let i = 1; i < nx - 1; i += 1) {
        const idx = row + i;
        const hTot = Math.max(0.5, depth0 + eta[idx]);
        const div = (uNext[idx] - uNext[idx - 1]) * invDx + (vNext[idx] - vNext[idx - nx]) * invDy;
        etaNext[idx] = eta[idx] - dt * hTot * div;
      }
    }
    u.set(uNext);
    v.set(vNext);
    eta.set(etaNext);
  };
  stepOnce();
  stepOnce();
  const t0 = performance.now();
  for (let s = 0; s < steps; s += 1) stepOnce();
  const ms = Math.max(0.05, performance.now() - t0);
  const stepsPerSec = (steps / ms) * 1000;
  return { eta, stepsPerSec, mcellsPerSec: (stepsPerSec * n) / 1e6 };
}

function l2RelEta(a: Float32Array, b: Float64Array): number {
  let num = 0;
  let den = 0;
  const n = Math.min(a.length, b.length);
  for (let i = 0; i < n; i += 1) {
    const d = a[i] - b[i];
    num += d * d;
    den += b[i] * b[i];
  }
  return den > 1e-24 ? Math.sqrt(num / den) : Math.sqrt(num);
}

function makeComputeConfig(n: number): SweComputeConfig {
  const dx = 160000 / n;
  const cMax = Math.sqrt(9.81 * 100);
  const dt = Number((0.42 * (dx / cMax)).toFixed(2));
  return {
    nx: n,
    ny: n,
    dx,
    dy: dx,
    dt,
    g: 9.81,
    f0: 1.0e-4,
    drag: 1.5e-5,
    nu: 12.0,
    depth0: 100.0,
  };
}

export function WebGpuComputeWorkspace() {
  const [caps, setCaps] = useState<WebGpuCapabilities | null>(null);
  const [gridN, setGridN] = useState<number>(128);
  const [preferGpu, setPreferGpu] = useState<boolean>(true);
  const [running, setRunning] = useState<boolean>(false);
  const [showWgsl, setShowWgsl] = useState<boolean>(false);
  const [stats, setStats] = useState<ComputeStepStats | null>(null);
  const [stepCount, setStepCount] = useState<number>(0);
  const [benchRunning, setBenchRunning] = useState<boolean>(false);
  const [benchRows, setBenchRows] = useState<HeadToHeadRow[]>([]);
  const [bench3dRunning, setBench3dRunning] = useState<boolean>(false);
  const [bench3dRows, setBench3dRows] = useState<HeadToHead3dRow[]>([]);

  const engineRef = useRef<HybridSweComputeEngine | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const busyRef = useRef<boolean>(false);
  const wasmInitRef = useRef<boolean>(false);

  const runHeadToHeadBenchmark = useCallback(async () => {
    if (benchRunning) return;
    setRunning(false);
    setBenchRunning(true);
    try {
      if (!wasmInitRef.current) {
        const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
        await initWasm({ module_or_path: wasmUrl });
        wasmInitRef.current = true;
      }
      const rows: HeadToHeadRow[] = [];
      const replicates = 10;
      for (const n of GRID_SIZES) {
        const wasmSteps = n === 1024 ? 10 : n === 512 ? 20 : n === 256 ? 40 : 100;
        const sameKernelCpuSteps = n === 1024 ? 20 : n === 512 ? 40 : n === 256 ? 80 : 160;
        const gpuSteps = n === 1024 ? 100 : n === 512 ? 200 : n === 256 ? 300 : 400;
        const cfg = makeComputeConfig(n);

        // 1. Full Nonlinear Rust/WASM (f64) ShelEngine (median + IQR of n=10 replicates)
        const base = createDefaultScenario();
        const sc = {
          ...base,
          id: `bench-${n}`,
          grid: { nx: n, ny: n, dx: cfg.dx, dy: cfg.dy, xOrigin: 0, yOrigin: 0 },
          time: { dt: cfg.dt, numSteps: wasmSteps + 10, asselinNu: 0, integrator: 'forward_backward' as const },
          bathymetry: { preset: 'flat' as const, params: { depth0: 100 } },
          initialElevation: { preset: 'gaussian' as const, params: { amp: 0.5, sigma: 12000 } },
        };
        const wasmSpsRuns: number[] = [];
        for (let rep = 0; rep < replicates; rep += 1) {
          const wasmEng = new ShelEngine(JSON.stringify(sc));
          wasmEng.step_n(2);
          const tw0 = performance.now();
          wasmEng.step_n(wasmSteps);
          const twMs = Math.max(0.05, performance.now() - tw0);
          wasmEng.free();
          wasmSpsRuns.push((wasmSteps / twMs) * 1000);
        }
        const wasmF64Stats = medianAndIqr(wasmSpsRuns);
        const wasmF64StepsPerSec = wasmF64Stats.median;
        const wasmF64Mcells = (wasmF64StepsPerSec * n * n) / 1e6;
        const wasmF64IqrMcells = (wasmF64Stats.iqr * n * n) / 1e6;

        // 2. Same-Kernel Compiled Rust/WASM (f32) — 1:1 stencil parity with WGSL
        const wasmF32SpsRuns: number[] = [];
        for (let rep = 0; rep < replicates; rep += 1) {
          const k = new LinearSweF32Kernel(
            cfg.nx, cfg.ny, cfg.dx, cfg.dy, cfg.dt, cfg.g, cfg.f0, cfg.drag, cfg.nu, cfg.depth0,
          );
          k.step_n(2);
          const t0 = performance.now();
          k.step_n(sameKernelCpuSteps);
          const ms = Math.max(0.05, performance.now() - t0);
          k.free();
          wasmF32SpsRuns.push((sameKernelCpuSteps / ms) * 1000);
        }
        const wasmF32Stats = medianAndIqr(wasmF32SpsRuns);
        const wasmF32StepsPerSec = wasmF32Stats.median;
        const wasmF32Mcells = (wasmF32StepsPerSec * n * n) / 1e6;
        const wasmF32IqrMcells = (wasmF32Stats.iqr * n * n) / 1e6;

        // 3. Same-Kernel CPU (f64) reference + accuracy oracle (replicates for IQR)
        const cpuF64Ref = runSameKernelCpuF64(cfg, gpuSteps);
        const cpuF64SpsRuns: number[] = [];
        for (let rep = 0; rep < replicates; rep += 1) {
          cpuF64SpsRuns.push(runSameKernelCpuF64(cfg, sameKernelCpuSteps).stepsPerSec);
        }
        const cpuF64Stats = medianAndIqr(cpuF64SpsRuns);
        const cpuF64StepsPerSec = cpuF64Stats.median;
        const cpuF64Mcells = (cpuF64StepsPerSec * n * n) / 1e6;
        const cpuF64IqrMcells = (cpuF64Stats.iqr * n * n) / 1e6;

        // Verify Same-Kernel WASM f32 parity vs CPU f64 oracle (exact same 2 + gpuSteps)
        const wasmF32Parity = new LinearSweF32Kernel(
          cfg.nx, cfg.ny, cfg.dx, cfg.dy, cfg.dt, cfg.g, cfg.f0, cfg.drag, cfg.nu, cfg.depth0,
        );
        wasmF32Parity.step_n(2 + gpuSteps);
        const l2RelEtaWasmF32VsF64 = l2RelEta(wasmF32Parity.eta_copy(), cpuF64Ref.eta);
        wasmF32Parity.free();

        // 4. Same-Kernel JS Typed-Array CPU (f32)
        const cpuSpsRuns: number[] = [];
        for (let rep = 0; rep < replicates; rep += 1) {
          const cpuEng = await HybridSweComputeEngine.create(cfg, false);
          await cpuEng.stepN(2);
          const cs = await cpuEng.stepN(sameKernelCpuSteps);
          cpuEng.dispose();
          cpuSpsRuns.push(cs.stepsPerSec);
        }
        const cpuF32Stats = medianAndIqr(cpuSpsRuns);
        const cpuF32StepsPerSec = cpuF32Stats.median;
        const cpuF32Mcells = (cpuF32StepsPerSec * n * n) / 1e6;
        const cpuF32IqrMcells = (cpuF32Stats.iqr * n * n) / 1e6;

        // 5. Hardware WebGPU Compute (WGSL f32, long window + L2_rel(eta) parity vs CPU f64)
        let webgpuStepsPerSec: number | null = null;
        let webgpuMcells: number | null = null;
        let webgpuIqrMcells: number | null = null;
        let speedupVsWasm: number | null = null;
        let speedupVsWasmF32: number | null = null;
        let speedupVsCpuF32: number | null = null;
        let speedupVsCpuF64: number | null = null;
        let l2RelEtaGpuVsF64: number | null = null;
        const gpuProbe = await HybridSweComputeEngine.create(cfg, true);
        if (gpuProbe.backend === 'webgpu') {
          // Parity run (exact same 2 + gpuSteps as cpuF64Ref)
          await gpuProbe.stepN(2);
          await gpuProbe.stepN(gpuSteps);
          l2RelEtaGpuVsF64 = l2RelEta(gpuProbe.eta, cpuF64Ref.eta);
          gpuProbe.dispose();

          // Timed replicates (with 20-step warmup)
          const gpuSpsRuns: number[] = [];
          for (let rep = 0; rep < replicates; rep += 1) {
            const gpuEng = await HybridSweComputeEngine.create(cfg, true);
            await gpuEng.stepN(20);
            const gs = await gpuEng.stepN(gpuSteps);
            gpuEng.dispose();
            gpuSpsRuns.push(gs.stepsPerSec);
          }
          const gpuStats = medianAndIqr(gpuSpsRuns);
          webgpuStepsPerSec = gpuStats.median;
          webgpuMcells = (webgpuStepsPerSec * n * n) / 1e6;
          webgpuIqrMcells = (gpuStats.iqr * n * n) / 1e6;
          speedupVsWasm = webgpuStepsPerSec / Math.max(1e-6, wasmF64StepsPerSec);
          speedupVsWasmF32 = webgpuStepsPerSec / Math.max(1e-6, wasmF32StepsPerSec);
          speedupVsCpuF32 = webgpuStepsPerSec / Math.max(1e-6, cpuF32StepsPerSec);
          speedupVsCpuF64 = webgpuStepsPerSec / Math.max(1e-6, cpuF64StepsPerSec);
        } else {
          gpuProbe.dispose();
        }

        rows.push({
          gridN: n,
          gridLabel: `${n}×${n}`,
          steps: gpuSteps,
          replicates,
          wasmF64StepsPerSec,
          wasmF64Mcells,
          wasmF64IqrMcells,
          wasmF32StepsPerSec,
          wasmF32Mcells,
          wasmF32IqrMcells,
          cpuF64StepsPerSec,
          cpuF64Mcells,
          cpuF64IqrMcells,
          cpuF32StepsPerSec,
          cpuF32Mcells,
          cpuF32IqrMcells,
          webgpuStepsPerSec,
          webgpuMcells,
          webgpuIqrMcells,
          speedupVsWasm,
          speedupVsWasmF32,
          speedupVsCpuF32,
          speedupVsCpuF64,
          l2RelEtaGpuVsF64,
          l2RelEtaWasmF32VsF64,
        });
      }
      setBenchRows(rows);
      return rows;
    } finally {
      setBenchRunning(false);
    }
  }, [benchRunning]);

  const exportBenchmarkCsv = useCallback(() => {
    if (benchRows.length === 0) return;
    const vendor = (caps?.vendor ?? 'unknown').replace(/,/g, ';');
    const arch = (caps?.architecture ?? 'unknown').replace(/,/g, ';');
    const adapter = (caps?.adapterName ?? 'unknown').replace(/,/g, ';');
    const hostCores = navigator.hardwareConcurrency ?? 0;
    const hostPlatform = (navigator.platform || 'unknown').replace(/,/g, ';');
    const hostUa = (navigator.userAgent || 'unknown').replace(/,/g, ';').replace(/"/g, "'");
    const header = [
      'grid_n',
      'grid_label',
      'cells',
      'steps',
      'replicates',
      'wasm_f64_steps_s',
      'wasm_f64_mcells_s',
      'wasm_f64_iqr_mcells_s',
      'wasm_f32_steps_s',
      'wasm_f32_mcells_s',
      'wasm_f32_iqr_mcells_s',
      'cpu_f64_steps_s',
      'cpu_f64_mcells_s',
      'cpu_f64_iqr_mcells_s',
      'cpu_f32_steps_s',
      'cpu_f32_mcells_s',
      'cpu_f32_iqr_mcells_s',
      'webgpu_f32_steps_s',
      'webgpu_f32_mcells_s',
      'webgpu_f32_iqr_mcells_s',
      'speedup_gpu_vs_wasm_f64',
      'speedup_gpu_vs_wasm_f32',
      'speedup_gpu_vs_cpu_f32',
      'speedup_gpu_vs_cpu_f64',
      'l2_rel_eta_gpu_vs_f64',
      'l2_rel_eta_wasm_f32_vs_f64',
      'adapter_vendor',
      'adapter_arch',
      'adapter_name',
      'host_cpu_threads',
      'host_platform',
      'host_user_agent',
    ].join(',');
    const lines = benchRows.map((r) =>
      [
        r.gridN,
        r.gridLabel,
        r.gridN * r.gridN,
        r.steps,
        r.replicates,
        r.wasmF64StepsPerSec.toFixed(3),
        r.wasmF64Mcells.toFixed(4),
        r.wasmF64IqrMcells.toFixed(4),
        r.wasmF32StepsPerSec.toFixed(3),
        r.wasmF32Mcells.toFixed(4),
        r.wasmF32IqrMcells.toFixed(4),
        r.cpuF64StepsPerSec.toFixed(3),
        r.cpuF64Mcells.toFixed(4),
        r.cpuF64IqrMcells.toFixed(4),
        r.cpuF32StepsPerSec.toFixed(3),
        r.cpuF32Mcells.toFixed(4),
        r.cpuF32IqrMcells.toFixed(4),
        r.webgpuStepsPerSec !== null ? r.webgpuStepsPerSec.toFixed(3) : '',
        r.webgpuMcells !== null ? r.webgpuMcells.toFixed(4) : '',
        r.webgpuIqrMcells !== null ? r.webgpuIqrMcells.toFixed(4) : '',
        r.speedupVsWasm !== null ? r.speedupVsWasm.toFixed(3) : '',
        r.speedupVsWasmF32 !== null ? r.speedupVsWasmF32.toFixed(3) : '',
        r.speedupVsCpuF32 !== null ? r.speedupVsCpuF32.toFixed(3) : '',
        r.speedupVsCpuF64 !== null ? r.speedupVsCpuF64.toFixed(3) : '',
        r.l2RelEtaGpuVsF64 !== null ? r.l2RelEtaGpuVsF64.toExponential(4) : '',
        r.l2RelEtaWasmF32VsF64.toExponential(4),
        `"${vendor}"`,
        `"${arch}"`,
        `"${adapter}"`,
        hostCores,
        `"${hostPlatform}"`,
        `"${hostUa}"`,
      ].join(','),
    );
    const csv = [header, ...lines].join('\n') + '\n';
    const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = 'track2_webgpu_speedup.csv';
    a.click();
    URL.revokeObjectURL(url);
  }, [benchRows, caps]);

  const run3dBaroclinicBenchmark = useCallback(async () => {
    if (bench3dRunning) return;
    setRunning(false);
    setBench3dRunning(true);
    try {
      if (!wasmInitRef.current) {
        const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
        await initWasm({ module_or_path: wasmUrl });
        wasmInitRef.current = true;
      }
      const rows: HeadToHead3dRow[] = [];
      const replicates = 10;
      for (const spec of GRID_SIZES_3D) {
        const { nx, ny, nz, wasmSteps, gpuSteps, paritySteps } = spec;
        const cells = nx * ny * nz;
        const cfgCured = makeDefaultHydro3dConfig(nx, ny, nz, true, true);
        const cfgNaive = makeDefaultHydro3dConfig(nx, ny, nz, false, false);

        // 1. Same-Kernel Compiled Rust/WASM 3D (f64 oracle)
        const wasmF64Runs: number[] = [];
        for (let rep = 0; rep < replicates; rep += 1) {
          const k = new Hydro3dBenchKernelF64(
            cfgCured.nx,
            cfgCured.ny,
            cfgCured.nz,
            cfgCured.dx,
            cfgCured.dy,
            cfgCured.depth0,
            cfgCured.dt,
            cfgCured.tempDeltaC,
            cfgCured.pycnoDepthM,
            cfgCured.pycnoWidthM,
            cfgCured.tauX,
          );
          k.step_n(1);
          const t0 = performance.now();
          k.step_n(wasmSteps);
          const ms = Math.max(0.05, performance.now() - t0);
          k.free();
          wasmF64Runs.push((wasmSteps / ms) * 1000);
        }
        const wasmF64Stats = medianAndIqr(wasmF64Runs);
        const wasmF64StepsPerSec = wasmF64Stats.median;
        const wasmF64Mcells = (wasmF64StepsPerSec * cells) / 1e6;
        const wasmF64IqrMcells = (wasmF64Stats.iqr * cells) / 1e6;

        // 2. Same-Kernel Compiled Rust/WASM 3D (f32 BG-split + PCG32 SR)
        const wasmF32Runs: number[] = [];
        for (let rep = 0; rep < replicates; rep += 1) {
          const k = new Hydro3dBenchKernelF32(
            cfgCured.nx,
            cfgCured.ny,
            cfgCured.nz,
            cfgCured.dx,
            cfgCured.dy,
            cfgCured.depth0,
            cfgCured.dt,
            cfgCured.tempDeltaC,
            cfgCured.pycnoDepthM,
            cfgCured.pycnoWidthM,
            cfgCured.tauX,
            true,
            true,
          );
          k.step_n(1);
          const t0 = performance.now();
          k.step_n(wasmSteps);
          const ms = Math.max(0.05, performance.now() - t0);
          k.free();
          wasmF32Runs.push((wasmSteps / ms) * 1000);
        }
        const wasmF32Stats = medianAndIqr(wasmF32Runs);
        const wasmF32StepsPerSec = wasmF32Stats.median;
        const wasmF32Mcells = (wasmF32StepsPerSec * cells) / 1e6;
        const wasmF32IqrMcells = (wasmF32Stats.iqr * cells) / 1e6;

        // 3. Exact f64 Delta-RPE & T parity at paritySteps
        const kF64 = new Hydro3dBenchKernelF64(
          cfgCured.nx,
          cfgCured.ny,
          cfgCured.nz,
          cfgCured.dx,
          cfgCured.dy,
          cfgCured.depth0,
          cfgCured.dt,
          cfgCured.tempDeltaC,
          cfgCured.pycnoDepthM,
          cfgCured.pycnoWidthM,
          cfgCured.tauX,
        );
        kF64.step_n(paritySteps);
        const refDeltaRpe = kF64.delta_rpe_j();
        const refTemp = kF64.temp_total_copy();
        kF64.free();
        const denomRpe = Math.max(Math.abs(refDeltaRpe), 1e-12);

        const kNaive = new Hydro3dBenchKernelF32(
          cfgNaive.nx,
          cfgNaive.ny,
          cfgNaive.nz,
          cfgNaive.dx,
          cfgNaive.dy,
          cfgNaive.depth0,
          cfgNaive.dt,
          cfgNaive.tempDeltaC,
          cfgNaive.pycnoDepthM,
          cfgNaive.pycnoWidthM,
          cfgNaive.tauX,
          false,
          false,
        );
        kNaive.step_n(paritySteps);
        const relErrDeltaRpeWasmNaivePct =
          (Math.abs(kNaive.delta_rpe_j() - refDeltaRpe) / denomRpe) * 100;
        kNaive.free();

        const kCured = new Hydro3dBenchKernelF32(
          cfgCured.nx,
          cfgCured.ny,
          cfgCured.nz,
          cfgCured.dx,
          cfgCured.dy,
          cfgCured.depth0,
          cfgCured.dt,
          cfgCured.tempDeltaC,
          cfgCured.pycnoDepthM,
          cfgCured.pycnoWidthM,
          cfgCured.tauX,
          true,
          true,
        );
        kCured.step_n(paritySteps);
        const relErrDeltaRpeWasmCuredPct =
          (Math.abs(kCured.delta_rpe_j() - refDeltaRpe) / denomRpe) * 100;
        const l2RelTempWasmCuredVsF64 = l2RelEta(kCured.temp_total_copy(), refTemp);
        kCured.free();

        // 4. Hardware WebGPU 3D Compute (WGSL f32 BG-split + Knuth TwoSum PCG32 SR)
        let webgpuStepsPerSec: number | null = null;
        let webgpuMcells: number | null = null;
        let webgpuIqrMcells: number | null = null;
        let speedupVsWasmF64: number | null = null;
        let speedupVsWasmF32: number | null = null;
        let relErrDeltaRpeGpuNaivePct: number | null = null;
        let relErrDeltaRpeGpuCuredPct: number | null = null;
        let l2RelTempGpuCuredVsF64: number | null = null;

        const gpuProbe = await HybridHydro3dComputeEngine.create(cfgCured, true);
        if (gpuProbe.backend === 'webgpu') {
          await gpuProbe.stepN(paritySteps, true);
          relErrDeltaRpeGpuCuredPct =
            (Math.abs(gpuProbe.computeDeltaRpeJ() - refDeltaRpe) / denomRpe) * 100;
          l2RelTempGpuCuredVsF64 = l2RelEta(gpuProbe.getTotalTempCopy(), refTemp);
          gpuProbe.dispose();

          const gpuNaive = await HybridHydro3dComputeEngine.create(cfgNaive, true);
          await gpuNaive.stepN(paritySteps, true);
          relErrDeltaRpeGpuNaivePct =
            (Math.abs(gpuNaive.computeDeltaRpeJ() - refDeltaRpe) / denomRpe) * 100;
          gpuNaive.dispose();

          const gpuRuns: number[] = [];
          for (let rep = 0; rep < replicates; rep += 1) {
            const gEng = await HybridHydro3dComputeEngine.create(cfgCured, true);
            await gEng.stepN(4, false);
            const gs = await gEng.stepN(gpuSteps, false);
            gEng.dispose();
            gpuRuns.push(gs.stepsPerSec);
          }
          const gpuStats = medianAndIqr(gpuRuns);
          webgpuStepsPerSec = gpuStats.median;
          webgpuMcells = (webgpuStepsPerSec * cells) / 1e6;
          webgpuIqrMcells = (gpuStats.iqr * cells) / 1e6;
          speedupVsWasmF64 = webgpuStepsPerSec / Math.max(1e-6, wasmF64StepsPerSec);
          speedupVsWasmF32 = webgpuStepsPerSec / Math.max(1e-6, wasmF32StepsPerSec);
        } else {
          gpuProbe.dispose();
        }

        rows.push({
          nx,
          ny,
          nz,
          gridLabel: `${nx}×${ny}×${nz}`,
          cells,
          replicates,
          wasmF64StepsPerSec,
          wasmF64Mcells,
          wasmF64IqrMcells,
          wasmF32StepsPerSec,
          wasmF32Mcells,
          wasmF32IqrMcells,
          webgpuStepsPerSec,
          webgpuMcells,
          webgpuIqrMcells,
          speedupVsWasmF64,
          speedupVsWasmF32,
          relErrDeltaRpeWasmNaivePct,
          relErrDeltaRpeWasmCuredPct,
          l2RelTempWasmCuredVsF64,
          relErrDeltaRpeGpuNaivePct,
          relErrDeltaRpeGpuCuredPct,
          l2RelTempGpuCuredVsF64,
        });
      }
      setBench3dRows(rows);
      return rows;
    } finally {
      setBench3dRunning(false);
    }
  }, [bench3dRunning]);

  const export3dBenchmarkCsv = useCallback(() => {
    if (bench3dRows.length === 0) return;
    const vendor = (caps?.vendor ?? 'unknown').replace(/,/g, ';');
    const arch = (caps?.architecture ?? 'unknown').replace(/,/g, ';');
    const adapter = (caps?.adapterName ?? 'unknown').replace(/,/g, ';');
    const hostCores = navigator.hardwareConcurrency ?? 0;
    const hostPlatform = (navigator.platform || 'unknown').replace(/,/g, ';');
    const hostUa = (navigator.userAgent || 'unknown').replace(/,/g, ';').replace(/"/g, "'");
    const header = [
      'nx',
      'ny',
      'nz',
      'grid_label',
      'cells_3d',
      'replicates',
      'wasm3d_f64_steps_s',
      'wasm3d_f64_mcells_s',
      'wasm3d_f64_iqr_mcells_s',
      'wasm3d_f32_steps_s',
      'wasm3d_f32_mcells_s',
      'wasm3d_f32_iqr_mcells_s',
      'webgpu3d_f32_steps_s',
      'webgpu3d_f32_mcells_s',
      'webgpu3d_f32_iqr_mcells_s',
      'speedup_gpu_vs_wasm3d_f64',
      'speedup_gpu_vs_wasm3d_f32',
      'rel_err_drpe_wasm_naive_pct',
      'rel_err_drpe_wasm_cured_pct',
      'l2_rel_temp_wasm_cured_vs_f64',
      'rel_err_drpe_gpu_naive_pct',
      'rel_err_drpe_gpu_cured_pct',
      'l2_rel_temp_gpu_cured_vs_f64',
      'adapter_vendor',
      'adapter_arch',
      'adapter_name',
      'host_cpu_threads',
      'host_platform',
      'host_user_agent',
    ].join(',');
    const lines = bench3dRows.map((r) =>
      [
        r.nx,
        r.ny,
        r.nz,
        r.gridLabel,
        r.cells,
        r.replicates,
        r.wasmF64StepsPerSec.toFixed(3),
        r.wasmF64Mcells.toFixed(4),
        r.wasmF64IqrMcells.toFixed(4),
        r.wasmF32StepsPerSec.toFixed(3),
        r.wasmF32Mcells.toFixed(4),
        r.wasmF32IqrMcells.toFixed(4),
        r.webgpuStepsPerSec !== null ? r.webgpuStepsPerSec.toFixed(3) : '',
        r.webgpuMcells !== null ? r.webgpuMcells.toFixed(4) : '',
        r.webgpuIqrMcells !== null ? r.webgpuIqrMcells.toFixed(4) : '',
        r.speedupVsWasmF64 !== null ? r.speedupVsWasmF64.toFixed(3) : '',
        r.speedupVsWasmF32 !== null ? r.speedupVsWasmF32.toFixed(3) : '',
        r.relErrDeltaRpeWasmNaivePct.toFixed(4),
        r.relErrDeltaRpeWasmCuredPct.toFixed(4),
        r.l2RelTempWasmCuredVsF64.toExponential(4),
        r.relErrDeltaRpeGpuNaivePct !== null ? r.relErrDeltaRpeGpuNaivePct.toFixed(4) : '',
        r.relErrDeltaRpeGpuCuredPct !== null ? r.relErrDeltaRpeGpuCuredPct.toFixed(4) : '',
        r.l2RelTempGpuCuredVsF64 !== null ? r.l2RelTempGpuCuredVsF64.toExponential(4) : '',
        `"${vendor}"`,
        `"${arch}"`,
        `"${adapter}"`,
        hostCores,
        `"${hostPlatform}"`,
        `"${hostUa}"`,
      ].join(','),
    );
    const csv = [header, ...lines].join('\n') + '\n';
    const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = 'track3_webgpu_3d_speedup.csv';
    a.click();
    URL.revokeObjectURL(url);
  }, [bench3dRows, caps]);

  useEffect(() => {
    const win = window as unknown as {
      __shelRunWebGpuBenchmark?: () => Promise<HeadToHeadRow[] | undefined>;
      __shelRunTrack3WebGpu3dBenchmark?: () => Promise<HeadToHead3dRow[] | undefined>;
    };
    win.__shelRunWebGpuBenchmark = runHeadToHeadBenchmark;
    win.__shelRunTrack3WebGpu3dBenchmark = run3dBaroclinicBenchmark;
    return () => {
      delete win.__shelRunWebGpuBenchmark;
      delete win.__shelRunTrack3WebGpu3dBenchmark;
    };
  }, [runHeadToHeadBenchmark, run3dBaroclinicBenchmark]);

  useEffect(() => {
    detectWebGpuCapabilities().then(setCaps);
  }, []);

  const drawEta = useCallback(() => {
    const eng = engineRef.current;
    const canvas = canvasRef.current;
    if (!eng || !canvas) return;
    const { nx, ny } = eng.cfg;
    const w = 360;
    const h = 360;
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const eta = eng.eta;
    let amp = 0.05;
    for (let k = 0; k < eta.length; k += 1) {
      const a = Math.abs(eta[k]);
      if (Number.isFinite(a) && a > amp) amp = a;
    }
    const lut = getColormapLUT('RdBu').rgba8;
    const off = ctx.createImageData(nx, ny);
    for (let j = 0; j < ny; j += 1) {
      const srcRow = (ny - 1 - j) * nx;
      const dstRow = j * nx;
      for (let i = 0; i < nx; i += 1) {
        const t = Math.max(0, Math.min(1, (eta[srcRow + i] + amp) / (2 * amp)));
        const li = Math.min(255, Math.floor(t * 255)) * 4;
        const o = (dstRow + i) * 4;
        off.data[o] = lut[li];
        off.data[o + 1] = lut[li + 1];
        off.data[o + 2] = lut[li + 2];
        off.data[o + 3] = 255;
      }
    }
    const tmp = document.createElement('canvas');
    tmp.width = nx;
    tmp.height = ny;
    tmp.getContext('2d')?.putImageData(off, 0, 0);
    ctx.imageSmoothingEnabled = true;
    ctx.drawImage(tmp, 0, 0, w, h);
  }, []);

  const rebuildEngine = useCallback(
    async (n = gridN, useGpu = preferGpu) => {
      setRunning(false);
      engineRef.current?.dispose();
      const eng = await HybridSweComputeEngine.create(makeComputeConfig(n), useGpu);
      engineRef.current = eng;
      setStepCount(0);
      setStats({
        backend: eng.backend,
        stepsRun: 0,
        elapsedMs: 0,
        stepsPerSec: 0,
        mcellsPerSec: 0,
      });
      drawEta();
    },
    [gridN, preferGpu, drawEta],
  );

  useEffect(() => {
    void rebuildEngine(gridN, preferGpu);
    return () => {
      engineRef.current?.dispose();
      engineRef.current = null;
    };
  }, [gridN, preferGpu, rebuildEngine]);

  const runBatch = useCallback(
    async (batchSteps: number) => {
      const eng = engineRef.current;
      if (!eng || busyRef.current) return;
      busyRef.current = true;
      try {
        const res = await eng.stepN(batchSteps);
        setStats(res);
        setStepCount((c) => c + batchSteps);
        drawEta();
      } finally {
        busyRef.current = false;
      }
    },
    [drawEta],
  );

  useEffect(() => {
    if (!running) return;
    let active = true;
    const loop = async () => {
      if (!active) return;
      const batch = engineRef.current?.backend === 'webgpu' ? 12 : gridN >= 256 ? 2 : 6;
      await runBatch(batch);
      if (active) {
        window.requestAnimationFrame(() => {
          void loop();
        });
      }
    };
    const id = window.requestAnimationFrame(() => {
      void loop();
    });
    return () => {
      active = false;
      window.cancelAnimationFrame(id);
    };
  }, [running, gridN, runBatch]);

  const handleCanvasClick = (e: React.MouseEvent<HTMLCanvasElement>) => {
    const eng = engineRef.current;
    if (!eng) return;
    const rect = e.currentTarget.getBoundingClientRect();
    const xFrac = (e.clientX - rect.left) / Math.max(1, rect.width);
    const yFrac = 1 - (e.clientY - rect.top) / Math.max(1, rect.height);
    eng.seedGaussian(xFrac, yFrac, 0.75);
    drawEta();
  };

  return (
    <div className="flex h-full flex-col gap-3 overflow-y-auto bg-slate-950 p-4 text-xs text-slate-200">
      {/* Header & Hardware Status */}
      <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/90 px-4 py-3">
        <div className="flex items-center gap-3">
          <div className="flex h-9 w-9 items-center justify-center rounded-lg bg-cyan-500/20 text-cyan-300 ring-1 ring-cyan-400/40">
            {caps?.hardwareAccelerated ? <Zap className="h-5 w-5" /> : <Cpu className="h-5 w-5" />}
          </div>
          <div>
            <h2 className="text-sm font-bold text-slate-100">
              WebGPU Compute Accelerator (WGSL → Vulkan / D3D12 / Metal)
            </h2>
            <p className="text-[11px] text-slate-400">
              {caps
                ? `${caps.adapterName} — ${caps.reason}`
                : 'Probing browser WebGPU hardware adapter…'}
            </p>
          </div>
        </div>

        <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
          <span
            className={`rounded-md border px-2.5 py-1 font-semibold ${
              stats?.backend === 'webgpu'
                ? 'border-emerald-500/50 bg-emerald-500/20 text-emerald-300'
                : 'border-amber-500/50 bg-amber-500/15 text-amber-200'
            }`}
          >
            Active Backend: {stats?.backend === 'webgpu' ? 'WebGPU Compute (f32)' : 'CPU Fallback (Zero-GPU Safe)'}
          </span>
          <label className="inline-flex items-center gap-1.5 rounded border border-slate-700 bg-slate-950 px-2 py-1 text-slate-300">
            <input
              type="checkbox"
              checked={preferGpu}
              onChange={(e) => setPreferGpu(e.target.checked)}
            />
            Prefer WebGPU
          </label>
        </div>
      </div>

      {/* Controls & Live Benchmark */}
      <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/70 px-4 py-2.5">
        <div className="flex flex-wrap items-center gap-2">
          <button
            type="button"
            onClick={() => setRunning((v) => !v)}
            className={`inline-flex items-center gap-1 rounded-lg px-3 py-1.5 font-semibold ${
              running ? 'bg-amber-500 text-slate-950' : 'bg-cyan-500 text-slate-950'
            }`}
          >
            {running ? <Pause className="h-3.5 w-3.5" /> : <Play className="h-3.5 w-3.5" />}
            {running ? 'Pause' : 'Run Compute'}
          </button>
          <button
            type="button"
            disabled={benchRunning || bench3dRunning}
            onClick={() => void runHeadToHeadBenchmark()}
            className="inline-flex items-center gap-1 rounded-lg border border-emerald-500/50 bg-emerald-500/15 px-2.5 py-1.5 font-semibold text-emerald-200 hover:bg-emerald-500/25 disabled:opacity-50"
          >
            <Gauge className="h-3.5 w-3.5" /> {benchRunning ? 'Benchmarking 2D…' : '2D Head-to-Head'}
          </button>
          <button
            type="button"
            disabled={benchRunning || bench3dRunning}
            onClick={() => void run3dBaroclinicBenchmark()}
            className="inline-flex items-center gap-1 rounded-lg border border-violet-500/50 bg-violet-500/15 px-2.5 py-1.5 font-semibold text-violet-200 hover:bg-violet-500/25 disabled:opacity-50"
          >
            <Layers className="h-3.5 w-3.5" />{' '}
            {bench3dRunning ? 'Benchmarking 3D…' : '3D Baroclinic Benchmark (Track 3)'}
          </button>
          <button
            type="button"
            onClick={() => void rebuildEngine(gridN, preferGpu)}
            className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-300 hover:bg-slate-700"
          >
            <RefreshCw className="h-3.5 w-3.5" /> Reset
          </button>

          <div className="ml-2 flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-950 p-0.5 text-[11px]">
            {GRID_SIZES.map((n) => (
              <button
                key={n}
                type="button"
                onClick={() => setGridN(n)}
                className={`rounded px-2 py-0.5 font-mono ${
                  gridN === n ? 'bg-cyan-500/25 text-cyan-200' : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                {n}×{n}
              </button>
            ))}
          </div>

          <button
            type="button"
            onClick={() => setShowWgsl((v) => !v)}
            className={`inline-flex items-center gap-1 rounded-lg border px-2.5 py-1.5 ${
              showWgsl
                ? 'border-violet-400/60 bg-violet-500/20 text-violet-200'
                : 'border-slate-700 bg-slate-950 text-slate-300'
            }`}
          >
            <Code2 className="h-3.5 w-3.5" /> {showWgsl ? 'Hide WGSL' : 'Inspect WGSL Shaders'}
          </button>
        </div>

        <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
          <span className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-slate-300">
            Step: {stepCount}
          </span>
          <span className="rounded border border-sky-500/40 bg-sky-500/10 px-2 py-0.5 text-sky-200">
            {stats ? `${stats.stepsPerSec.toFixed(0)} steps/s` : '—'}
          </span>
          <span className="rounded border border-emerald-500/40 bg-emerald-500/15 px-2 py-0.5 font-semibold text-emerald-300">
            {stats ? `${stats.mcellsPerSec.toFixed(1)} Mcells/s` : '—'}
          </span>
        </div>
      </div>

      {/* Main Canvas + Architecture Guide */}
      <div className="grid grid-cols-1 gap-4 lg:grid-cols-2">
        <div className="flex flex-col items-center gap-2 rounded-xl border border-slate-800 bg-slate-900/70 p-3">
          <div className="w-full text-[11px] font-semibold text-slate-200">
            Interactive {gridN}×{gridN} C-Grid SWE Field η (Click anywhere to drop a gravity-wave pulse!)
          </div>
          <canvas
            ref={canvasRef}
            onClick={handleCanvasClick}
            className="aspect-square w-full max-w-[400px] cursor-crosshair rounded-lg border border-slate-800 bg-slate-950 ring-1 ring-cyan-500/30"
          />
          <div className="text-[10px] text-slate-400">
            Workgroup size: 16×16 threads ({Math.ceil(gridN / 16)}×{Math.ceil(gridN / 16)} workgroups) · Ping-pong storage buffers
          </div>
        </div>

        <div className="flex flex-col gap-3 rounded-xl border border-slate-800 bg-slate-900/70 p-3.5 text-[11px] leading-relaxed text-slate-300">
          <div className="text-xs font-bold text-cyan-300">
            How WebGPU Accelerates SHEL (CUDA, Vulkan, Metal &amp; TPUs)
          </div>
          <ul className="list-disc space-y-1.5 pl-4">
            <li>
              <strong className="text-slate-100">Native GPU Compilation:</strong> Browser compiles WGSL compute kernels directly to <strong>Vulkan</strong> (Linux/Android), <strong>Direct3D 12</strong> (Windows), or <strong>Metal</strong> (macOS/Apple Silicon).
            </li>
            <li>
              <strong className="text-slate-100">NVIDIA GPUs &amp; CUDA:</strong> WebGPU does not call the proprietary CUDA API, but Vulkan/D3D12 execute on the <em>exact same NVIDIA streaming multiprocessors (CUDA cores)</em> at ~70–90% of native CUDA stencil bandwidth.
            </li>
            <li>
              <strong className="text-slate-100">Google TPUs:</strong> TPUs are cloud-only matrix-multiply ASICs (JAX/XLA) — browsers cannot access TPUs via WebGPU.
            </li>
            <li>
              <strong className="text-slate-100">Broken / Missing GPU Safety:</strong> If <code>navigator.gpu</code> is unavailable or only returns a software adapter (llvmpipe/SwiftShader), SHEL automatically falls back to CPU/Rust-WASM with zero crashes.
            </li>
          </ul>
          {caps && (
            <div className="rounded-lg border border-slate-800 bg-slate-950 p-2.5 font-mono text-[10px] text-slate-400">
              <div>Vendor: {caps.vendor} · Arch: {caps.architecture}</div>
              <div>Hardware Accelerated: {caps.hardwareAccelerated ? 'YES' : 'NO (CPU Fallback Active)'}</div>
              <div>Max Workgroup X: {caps.maxWorkgroupSizeX} · Max Storage Buffer: {caps.maxStorageBufferMB} MB</div>
            </div>
          )}

          {benchRows.length > 0 && (
            <div className="overflow-x-auto rounded-lg border border-emerald-500/30 bg-slate-950 p-2.5">
              <div className="mb-1.5 flex items-center justify-between gap-2">
                <div className="font-mono text-[10px] font-semibold text-emerald-300">
                  Live Head-to-Head Throughput (steps/s · Mcells/s)
                </div>
                <button
                  type="button"
                  onClick={exportBenchmarkCsv}
                  className="inline-flex items-center gap-1 rounded border border-emerald-500/40 bg-emerald-500/15 px-2 py-0.5 font-mono text-[10px] font-semibold text-emerald-200 hover:bg-emerald-500/25"
                >
                  <Download className="h-3 w-3" />
                  Export Paper CSV
                </button>
              </div>
              <table className="w-full text-left font-mono text-[10px]">
                <thead className="border-b border-slate-800 text-slate-400">
                  <tr>
                    <th className="py-1 pr-2">Grid</th>
                    <th className="py-1 pr-2">WASM (f64)</th>
                    <th className="py-1 pr-2">WASM (f32)*</th>
                    <th className="py-1 pr-2">JS CPU (f32)</th>
                    <th className="py-1 pr-2">WebGPU (f32)</th>
                    <th className="py-1">GPU/WASM f32</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-slate-900 text-slate-200">
                  {benchRows.map((r) => (
                    <tr key={r.gridLabel}>
                      <td className="py-1 pr-2 font-semibold text-cyan-300">{r.gridLabel}</td>
                      <td className="py-1 pr-2">
                        {r.wasmF64Mcells.toFixed(1)} ±{(r.wasmF64IqrMcells / 2).toFixed(1)} Mc/s
                      </td>
                      <td className="py-1 pr-2 text-sky-300">
                        {r.wasmF32Mcells.toFixed(1)} ±{(r.wasmF32IqrMcells / 2).toFixed(1)} Mc/s
                      </td>
                      <td className="py-1 pr-2">
                        {r.cpuF32Mcells.toFixed(1)} ±{(r.cpuF32IqrMcells / 2).toFixed(1)} Mc/s
                      </td>
                      <td className="py-1 pr-2 text-emerald-300">
                        {r.webgpuMcells !== null && r.webgpuIqrMcells !== null
                          ? `${r.webgpuMcells.toFixed(1)} ±${(r.webgpuIqrMcells / 2).toFixed(1)} Mc/s`
                          : 'No HW GPU'}
                      </td>
                      <td className="py-1 font-semibold text-amber-300">
                        {r.speedupVsWasmF32 !== null ? `${r.speedupVsWasmF32.toFixed(1)}×` : '—'}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}

          {bench3dRows.length > 0 && (
            <div className="overflow-x-auto rounded-lg border border-violet-500/35 bg-slate-950 p-2.5">
              <div className="mb-1.5 flex items-center justify-between gap-2">
                <div className="font-mono text-[10px] font-semibold text-violet-300">
                  Track 3 — 3D Baroclinic WebGPU (WGSL f32 BG+SR) vs Compiled Rust/WASM 3D (n=10)
                </div>
                <button
                  type="button"
                  onClick={export3dBenchmarkCsv}
                  className="inline-flex items-center gap-1 rounded border border-violet-500/40 bg-violet-500/15 px-2 py-0.5 font-mono text-[10px] font-semibold text-violet-200 hover:bg-violet-500/25"
                >
                  <Download className="h-3 w-3" />
                  Export Track 3 3D CSV
                </button>
              </div>
              <table className="w-full text-left font-mono text-[10px]">
                <thead className="border-b border-slate-800 text-slate-400">
                  <tr>
                    <th className="py-1 pr-2">3D Grid</th>
                    <th className="py-1 pr-2">WASM f64</th>
                    <th className="py-1 pr-2">WASM f32</th>
                    <th className="py-1 pr-2">WebGPU 3D</th>
                    <th className="py-1 pr-2">GPU/f32</th>
                    <th className="py-1">ΔRPE Err (Naive → BG+SR)</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-slate-900 text-slate-200">
                  {bench3dRows.map((r) => {
                    const naivePct = r.relErrDeltaRpeGpuNaivePct ?? r.relErrDeltaRpeWasmNaivePct;
                    const curedPct = r.relErrDeltaRpeGpuCuredPct ?? r.relErrDeltaRpeWasmCuredPct;
                    return (
                      <tr key={r.gridLabel}>
                        <td className="py-1 pr-2 font-semibold text-violet-300">{r.gridLabel}</td>
                        <td className="py-1 pr-2">
                          {r.wasmF64Mcells.toFixed(1)} ±{(r.wasmF64IqrMcells / 2).toFixed(1)} Mc/s
                        </td>
                        <td className="py-1 pr-2 text-sky-300">
                          {r.wasmF32Mcells.toFixed(1)} ±{(r.wasmF32IqrMcells / 2).toFixed(1)} Mc/s
                        </td>
                        <td className="py-1 pr-2 text-emerald-300">
                          {r.webgpuMcells !== null && r.webgpuIqrMcells !== null
                            ? `${r.webgpuMcells.toFixed(1)} ±${(r.webgpuIqrMcells / 2).toFixed(1)} Mc/s`
                            : 'No HW GPU'}
                        </td>
                        <td className="py-1 pr-2 font-semibold text-amber-300">
                          {r.speedupVsWasmF32 !== null ? `${r.speedupVsWasmF32.toFixed(1)}×` : '—'}
                        </td>
                        <td className="py-1 text-emerald-300">
                          {naivePct.toFixed(1)}% → <strong>{curedPct.toFixed(3)}%</strong>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          )}
        </div>
      </div>

      {showWgsl && (
        <div className="grid grid-cols-1 gap-3 lg:grid-cols-2">
          <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-3">
            <div className="mb-1.5 font-mono text-[11px] font-semibold text-violet-300">
              WGSL Pass 1 — step_momentum (@workgroup_size(16, 16))
            </div>
            <pre className="max-h-72 overflow-auto rounded bg-slate-950 p-2.5 font-mono text-[10px] text-slate-300">
              {SWE_MOMENTUM_WGSL.trim()}
            </pre>
          </div>
          <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-3">
            <div className="mb-1.5 font-mono text-[11px] font-semibold text-cyan-300">
              WGSL Pass 2 — step_continuity (@workgroup_size(16, 16))
            </div>
            <pre className="max-h-72 overflow-auto rounded bg-slate-950 p-2.5 font-mono text-[10px] text-slate-300">
              {SWE_CONTINUITY_WGSL.trim()}
            </pre>
          </div>
          <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-3">
            <div className="mb-1.5 font-mono text-[11px] font-semibold text-emerald-300">
              3D WGSL Pass 1 — EOS &amp; Downward Hydrostatic PG (Track 3)
            </div>
            <pre className="max-h-72 overflow-auto rounded bg-slate-950 p-2.5 font-mono text-[10px] text-slate-300">
              {HYDRO3D_EOS_PG_WGSL.trim()}
            </pre>
          </div>
          <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-3">
            <div className="mb-1.5 font-mono text-[11px] font-semibold text-amber-300">
              3D WGSL Pass 4 — Advection + Thomas Diffusion + BG-Split + Knuth TwoSum SR
            </div>
            <pre className="max-h-72 overflow-auto rounded bg-slate-950 p-2.5 font-mono text-[10px] text-slate-300">
              {HYDRO3D_TRACERS_WGSL.trim()}
            </pre>
          </div>
        </div>
      )}
    </div>
  );
}
