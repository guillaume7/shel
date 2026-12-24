/**
 * Embedded CPU (Rust WASM f64) vs. WebGPU (f32) Side-by-Side Twin-Diff Panel.
 *
 * Lets users on ANY device (NVIDIA, AMD, Intel, Apple Silicon, or CPU-only fallback)
 * directly compare real-time throughput (`steps/s`, `Mcells/s`, `speedup ×`) AND
 * field parity (`Δ = WASM f64 − WebGPU f32`) inside Twin Diff!
 */

import { useCallback, useEffect, useRef, useState } from 'react';
import { Cpu, Download, Gauge, Pause, Play, RefreshCw, Zap } from 'lucide-react';
import initWasm, { ShelEngine, type InitOutput } from '../../wasm-pkg/shel_wasm_engine.js';
import { createDefaultScenario } from '../../contracts';
import { getColormapLUT } from '../telemetry/colormaps';
import {
  buildWebGpuBenchmarkCsv,
  triggerBlobDownload,
  type WebGpuDuelExportRecord,
} from '../telemetry/paperExport';
import {
  detectWebGpuCapabilities,
  HybridSweComputeEngine,
  type SweComputeConfig,
  type WebGpuCapabilities,
} from '../webgpu';

const GRID_OPTIONS = [128, 256, 512] as const;

function makeDuelConfig(n: number): SweComputeConfig {
  const dx = 160000 / n;
  const dt = Number((0.42 * (dx / Math.sqrt(9.81 * 100))).toFixed(2));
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

function makeWasmScenarioJson(cfg: SweComputeConfig): string {
  const base = createDefaultScenario();
  return JSON.stringify({
    ...base,
    id: `twin-cpu-gpu-${cfg.nx}`,
    name: `CPU vs WebGPU ${cfg.nx}×${cfg.nx}`,
    grid: { nx: cfg.nx, ny: cfg.ny, dx: cfg.dx, dy: cfg.dy, xOrigin: 0, yOrigin: 0 },
    time: { dt: cfg.dt, numSteps: 2000, asselinNu: 0, integrator: 'forward_backward' },
    physics: {
      ...base.physics,
      gravity: cfg.g,
      coriolis: { enabled: true, mode: 'f_plane', f0: cfg.f0, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: cfg.nu, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', r: cfg.drag, cd: 0, z0: 0.0025 },
      wind: { enabled: false, uWind: 0, vWind: 0 },
    },
    boundaryConditions: {
      ...base.boundaryConditions,
      sides: {
        north: { ...base.boundaryConditions.sides.north, kind: 'closed_freeslip' },
        south: { ...base.boundaryConditions.sides.south, kind: 'closed_freeslip' },
        east: { ...base.boundaryConditions.sides.east, kind: 'closed_freeslip' },
        west: { ...base.boundaryConditions.sides.west, kind: 'closed_freeslip' },
      },
    },
    wettingDrying: { ...base.wettingDrying, enabled: false },
    bathymetry: { preset: 'flat', params: { depth0: cfg.depth0 } },
    initialElevation: { preset: 'gaussian', params: { amp: 0.8, sigma: cfg.dx * cfg.nx * 0.08 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { ...base.tracer, enabled: false },
  });
}

function drawField2D(
  canvas: HTMLCanvasElement | null,
  data: Float32Array | null,
  nx: number,
  ny: number,
  symmetricAmp: number,
) {
  if (!canvas || !data || data.length !== nx * ny) return;
  const w = 240;
  const h = 240;
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  const ctx = canvas.getContext('2d');
  if (!ctx) return;
  const lut = getColormapLUT('RdBu').rgba8;
  const amp = Math.max(1e-4, symmetricAmp);
  const off = ctx.createImageData(nx, ny);
  for (let j = 0; j < ny; j += 1) {
    const srcRow = (ny - 1 - j) * nx;
    const dstRow = j * nx;
    for (let i = 0; i < nx; i += 1) {
      const t = Math.max(0, Math.min(1, (data[srcRow + i] + amp) / (2 * amp)));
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
}

export function CpuVsWebGpuDuelPanel() {
  const [caps, setCaps] = useState<WebGpuCapabilities | null>(null);
  const [gridN, setGridN] = useState<number>(128);
  const [running, setRunning] = useState<boolean>(false);
  const [stepCount, setStepCount] = useState<number>(0);
  const [metrics, setMetrics] = useState<{
    backendB: 'webgpu' | 'cpu_fallback';
    wasmStepsPerSec: number;
    gpuStepsPerSec: number;
    wasmMcells: number;
    gpuMcells: number;
    speedup: number;
    l2Diff: number;
  } | null>(null);

  const wasmOutRef = useRef<InitOutput | null>(null);
  const engineARef = useRef<ShelEngine | null>(null);
  const engineBRef = useRef<HybridSweComputeEngine | null>(null);
  const busyRef = useRef<boolean>(false);
  const canvasARef = useRef<HTMLCanvasElement | null>(null);
  const canvasBRef = useRef<HTMLCanvasElement | null>(null);
  const canvasDiffRef = useRef<HTMLCanvasElement | null>(null);

  useEffect(() => {
    detectWebGpuCapabilities().then(setCaps);
  }, []);

  const readWasmEta = useCallback((): Float32Array | null => {
    const eng = engineARef.current;
    const wasm = wasmOutRef.current;
    if (!eng || !wasm) return null;
    const ptr = eng.pack_field_f32(0);
    const len = eng.field_f32_len();
    const out = new Float32Array(len);
    out.set(new Float32Array(wasm.memory.buffer, ptr, len));
    return out;
  }, []);

  const renderAll = useCallback(
    (etaA: Float32Array, etaB: Float32Array, n: number) => {
      let maxAmp = 0.05;
      const diff = new Float32Array(n * n);
      let diffAmp = 1e-4;
      let s2 = 0;
      for (let k = 0; k < n * n; k += 1) {
        const a = etaA[k];
        const b = etaB[k];
        const d = a - b;
        diff[k] = d;
        s2 += d * d;
        if (Math.abs(a) > maxAmp) maxAmp = Math.abs(a);
        if (Math.abs(b) > maxAmp) maxAmp = Math.abs(b);
        if (Math.abs(d) > diffAmp) diffAmp = Math.abs(d);
      }
      drawField2D(canvasARef.current, etaA, n, n, maxAmp);
      drawField2D(canvasBRef.current, etaB, n, n, maxAmp);
      drawField2D(canvasDiffRef.current, diff, n, n, diffAmp);
      return Math.sqrt(s2 / (n * n));
    },
    [],
  );

  const initDuel = useCallback(
    async (n = gridN) => {
      setRunning(false);
      if (!wasmOutRef.current) {
        const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
        wasmOutRef.current = await initWasm({ module_or_path: wasmUrl });
      }
      engineARef.current?.free();
      engineBRef.current?.dispose();

      const cfg = makeDuelConfig(n);
      const engA = new ShelEngine(makeWasmScenarioJson(cfg));
      const engB = await HybridSweComputeEngine.create(cfg, true);
      engineARef.current = engA;
      engineBRef.current = engB;
      setStepCount(0);

      const etaA = readWasmEta();
      if (etaA) {
        const l2 = renderAll(etaA, engB.eta, n);
        setMetrics({
          backendB: engB.backend,
          wasmStepsPerSec: 0,
          gpuStepsPerSec: 0,
          wasmMcells: 0,
          gpuMcells: 0,
          speedup: 1,
          l2Diff: l2,
        });
      }
    },
    [gridN, readWasmEta, renderAll],
  );

  useEffect(() => {
    void initDuel(gridN);
    return () => {
      engineARef.current?.free();
      engineARef.current = null;
      engineBRef.current?.dispose();
      engineBRef.current = null;
    };
  }, [gridN, initDuel]);

  const stepBoth = useCallback(
    async (batch: number) => {
      const engA = engineARef.current;
      const engB = engineBRef.current;
      if (!engA || !engB || busyRef.current) return;
      busyRef.current = true;
      try {
        const tA0 = performance.now();
        engA.step_n(batch);
        const msA = Math.max(0.05, performance.now() - tA0);
        const statsB = await engB.stepN(batch);

        const etaA = readWasmEta();
        const l2 = etaA ? renderAll(etaA, engB.eta, gridN) : 0;
        const wasmSps = (batch / msA) * 1000;
        const wasmMc = (wasmSps * gridN * gridN) / 1e6;
        setStepCount((c) => c + batch);
        setMetrics({
          backendB: engB.backend,
          wasmStepsPerSec: wasmSps,
          gpuStepsPerSec: statsB.stepsPerSec,
          wasmMcells: wasmMc,
          gpuMcells: statsB.mcellsPerSec,
          speedup: statsB.stepsPerSec / Math.max(1e-6, wasmSps),
          l2Diff: l2,
        });
      } finally {
        busyRef.current = false;
      }
    },
    [gridN, readWasmEta, renderAll],
  );

  useEffect(() => {
    if (!running) return;
    let active = true;
    const tick = async () => {
      if (!active) return;
      const batch = gridN >= 512 ? 4 : gridN >= 256 ? 8 : 16;
      await stepBoth(batch);
      if (active) {
        window.requestAnimationFrame(() => {
          void tick();
        });
      }
    };
    const id = window.requestAnimationFrame(() => {
      void tick();
    });
    return () => {
      active = false;
      window.cancelAnimationFrame(id);
    };
  }, [running, gridN, stepBoth]);

  return (
    <div className="flex flex-col gap-3 rounded-xl border border-emerald-500/30 bg-slate-900/80 p-4 text-xs">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div className="flex flex-wrap items-center gap-2">
          <button
            type="button"
            onClick={() => setRunning((v) => !v)}
            className={`inline-flex items-center gap-1 rounded-lg px-3 py-1.5 font-semibold ${
              running ? 'bg-amber-500 text-slate-950' : 'bg-emerald-500 text-slate-950'
            }`}
          >
            {running ? <Pause className="h-3.5 w-3.5" /> : <Play className="h-3.5 w-3.5" />}
            {running ? 'Pause Duel' : 'Run CPU vs WebGPU'}
          </button>
          <button
            type="button"
            onClick={() => void stepBoth(gridN >= 512 ? 10 : 25)}
            className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-200 hover:bg-slate-700"
          >
            <Gauge className="h-3.5 w-3.5" /> Burst Benchmark
          </button>
          <button
            type="button"
            onClick={() => void initDuel(gridN)}
            className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-300 hover:bg-slate-700"
          >
            <RefreshCw className="h-3.5 w-3.5" /> Reset
          </button>
          <button
            type="button"
            disabled={!metrics || metrics.wasmStepsPerSec <= 0}
            onClick={() => {
              if (!metrics) return;
              const rec: WebGpuDuelExportRecord = {
                timestampIso: new Date().toISOString(),
                gridN,
                cells: gridN * gridN,
                stepsCompleted: stepCount,
                backendB: metrics.backendB,
                wasmStepsPerSec: metrics.wasmStepsPerSec,
                gpuStepsPerSec: metrics.gpuStepsPerSec,
                wasmMcellsPerSec: metrics.wasmMcells,
                gpuMcellsPerSec: metrics.gpuMcells,
                speedupX: metrics.speedup,
                l2EtaDiff: metrics.l2Diff,
                userAgent: typeof navigator !== 'undefined' ? navigator.userAgent : 'unknown',
              };
              triggerBlobDownload(
                buildWebGpuBenchmarkCsv([rec]),
                `shel-cpu-vs-webgpu-${gridN}x${gridN}.csv`,
                'text/csv;charset=utf-8',
              );
            }}
            title="Download CPU (WASM f64) vs WebGPU (f32) throughput & L2 parity CSV for publication"
            className="inline-flex items-center gap-1 rounded-lg border border-emerald-500/40 bg-emerald-950/30 px-2.5 py-1.5 text-emerald-200 hover:bg-emerald-500/20 disabled:opacity-40"
          >
            <Download className="h-3.5 w-3.5" /> Export CSV
          </button>
          <div className="flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-950 p-0.5 font-mono text-[11px]">
            {GRID_OPTIONS.map((n) => (
              <button
                key={n}
                type="button"
                onClick={() => setGridN(n)}
                className={`rounded px-2 py-0.5 ${
                  gridN === n ? 'bg-emerald-500/25 text-emerald-200' : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                {n}×{n}
              </button>
            ))}
          </div>
        </div>

        <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
          <span className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-slate-300">
            {caps?.hardwareAccelerated ? <Zap className="h-3 w-3 text-emerald-400" /> : <Cpu className="h-3 w-3 text-amber-400" />}
            {metrics?.backendB === 'webgpu'
              ? `HW WebGPU: ${caps?.adapterName ?? 'Active'}`
              : 'No HW GPU (CPU f32 Fallback)'}
          </span>
          {metrics && metrics.wasmStepsPerSec > 0 && (
            <>
              <span className="rounded border border-cyan-500/40 bg-cyan-500/10 px-2 py-0.5 text-cyan-200">
                A (WASM f64): {metrics.wasmStepsPerSec.toFixed(0)}/s ({metrics.wasmMcells.toFixed(1)} Mc/s)
              </span>
              <span className="rounded border border-emerald-500/40 bg-emerald-500/15 px-2 py-0.5 text-emerald-200">
                B ({metrics.backendB === 'webgpu' ? 'WebGPU' : 'CPU'} f32): {metrics.gpuStepsPerSec.toFixed(0)}/s ({metrics.gpuMcells.toFixed(1)} Mc/s)
              </span>
              <span className="rounded border border-amber-500/40 bg-amber-500/15 px-2 py-0.5 font-semibold text-amber-200">
                B / A: {metrics.speedup.toFixed(2)}× · Step {stepCount}
              </span>
            </>
          )}
        </div>
      </div>

      <div className="grid grid-cols-1 gap-3 md:grid-cols-3">
        {[
          { title: 'Model A: Rust/WASM CPU (f64)', ref: canvasARef, hint: 'IEEE-754 double precision reference' },
          {
            title:
              metrics?.backendB === 'webgpu'
                ? 'Model B: WebGPU Compute (f32)'
                : 'Model B: WebGPU Engine (CPU f32 Fallback)',
            ref: canvasBRef,
            hint: 'Open on a GPU-enabled device to test hardware Vulkan/Metal/D3D12 speedup',
          },
          {
            title: `Δ = A − B (L₂ = ${metrics ? metrics.l2Diff.toExponential(2) : '—'})`,
            ref: canvasDiffRef,
            hint: 'Shows f64 vs f32 & boundary stencil parity',
          },
        ].map((p) => (
          <div key={p.title} className="flex flex-col gap-1.5 rounded-xl border border-slate-800 bg-slate-950/80 p-2.5">
            <div className="text-[11px] font-semibold text-slate-200">{p.title}</div>
            <canvas ref={p.ref} className="aspect-square w-full rounded-lg border border-slate-800 bg-slate-950" />
            <div className="text-[10px] text-slate-400">{p.hint}</div>
          </div>
        ))}
      </div>
    </div>
  );
}
