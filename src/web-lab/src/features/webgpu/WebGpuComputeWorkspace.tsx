import { useCallback, useEffect, useRef, useState } from 'react';
import { Code2, Cpu, Download, Gauge, Pause, Play, RefreshCw, Zap } from 'lucide-react';
import initWasm, { ShelEngine } from '../../wasm-pkg/shel_wasm_engine.js';
import { createDefaultScenario } from '../../contracts';
import { getColormapLUT } from '../telemetry/colormaps';
import { detectWebGpuCapabilities, type WebGpuCapabilities } from './webgpuDetect';
import {
  HybridSweComputeEngine,
  type ComputeStepStats,
  type SweComputeConfig,
} from './webgpuSweEngine';
import { SWE_CONTINUITY_WGSL, SWE_MOMENTUM_WGSL } from './sweComputeWgsl';

interface HeadToHeadRow {
  gridN: number;
  gridLabel: string;
  steps: number;
  wasmF64StepsPerSec: number;
  wasmF64Mcells: number;
  cpuF32StepsPerSec: number;
  cpuF32Mcells: number;
  webgpuStepsPerSec: number | null;
  webgpuMcells: number | null;
  speedupVsWasm: number | null;
}

const GRID_SIZES = [128, 256, 512, 1024] as const;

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
      for (const n of GRID_SIZES) {
        const steps = n === 1024 ? 6 : n === 512 ? 12 : n === 256 ? 25 : 60;
        const cfg = makeComputeConfig(n);

        // 1. Rust/WASM (f64) ShelEngine
        const base = createDefaultScenario();
        const sc = {
          ...base,
          id: `bench-${n}`,
          grid: { nx: n, ny: n, dx: cfg.dx, dy: cfg.dy, xOrigin: 0, yOrigin: 0 },
          time: { dt: cfg.dt, numSteps: steps + 10, asselinNu: 0, integrator: 'forward_backward' as const },
          bathymetry: { preset: 'flat' as const, params: { depth0: 100 } },
          initialElevation: { preset: 'gaussian' as const, params: { amp: 0.5, sigma: 12000 } },
        };
        const wasmEng = new ShelEngine(JSON.stringify(sc));
        wasmEng.step_n(2); // warmup
        const tw0 = performance.now();
        wasmEng.step_n(steps);
        const twMs = Math.max(0.05, performance.now() - tw0);
        wasmEng.free();
        const wasmF64StepsPerSec = (steps / twMs) * 1000;
        const wasmF64Mcells = (wasmF64StepsPerSec * n * n) / 1e6;

        // 2. JS Typed-Array CPU (f32)
        const cpuEng = await HybridSweComputeEngine.create(cfg, false);
        await cpuEng.stepN(2); // warmup
        const cpuStats = await cpuEng.stepN(steps);
        cpuEng.dispose();

        // 3. WebGPU Compute (f32) — only when hardware WebGPU is actually available
        let webgpuStepsPerSec: number | null = null;
        let webgpuMcells: number | null = null;
        let speedupVsWasm: number | null = null;
        const gpuEng = await HybridSweComputeEngine.create(cfg, true);
        if (gpuEng.backend === 'webgpu') {
          await gpuEng.stepN(2); // warmup
          const gpuStats = await gpuEng.stepN(steps);
          webgpuStepsPerSec = gpuStats.stepsPerSec;
          webgpuMcells = gpuStats.mcellsPerSec;
          speedupVsWasm = gpuStats.stepsPerSec / Math.max(1e-6, wasmF64StepsPerSec);
        }
        gpuEng.dispose();

        rows.push({
          gridN: n,
          gridLabel: `${n}×${n}`,
          steps,
          wasmF64StepsPerSec,
          wasmF64Mcells,
          cpuF32StepsPerSec: cpuStats.stepsPerSec,
          cpuF32Mcells: cpuStats.mcellsPerSec,
          webgpuStepsPerSec,
          webgpuMcells,
          speedupVsWasm,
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
    const header = [
      'grid_n',
      'grid_label',
      'cells',
      'steps',
      'wasm_f64_steps_s',
      'wasm_f64_mcells_s',
      'cpu_f32_steps_s',
      'cpu_f32_mcells_s',
      'webgpu_f32_steps_s',
      'webgpu_f32_mcells_s',
      'speedup_gpu_vs_wasm',
      'adapter_vendor',
      'adapter_arch',
      'adapter_name',
    ].join(',');
    const lines = benchRows.map((r) =>
      [
        r.gridN,
        r.gridLabel,
        r.gridN * r.gridN,
        r.steps,
        r.wasmF64StepsPerSec.toFixed(3),
        r.wasmF64Mcells.toFixed(4),
        r.cpuF32StepsPerSec.toFixed(3),
        r.cpuF32Mcells.toFixed(4),
        r.webgpuStepsPerSec !== null ? r.webgpuStepsPerSec.toFixed(3) : '',
        r.webgpuMcells !== null ? r.webgpuMcells.toFixed(4) : '',
        r.speedupVsWasm !== null ? r.speedupVsWasm.toFixed(3) : '',
        `"${vendor}"`,
        `"${arch}"`,
        `"${adapter}"`,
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

  useEffect(() => {
    (window as unknown as { __shelRunWebGpuBenchmark?: () => Promise<HeadToHeadRow[] | undefined> }).__shelRunWebGpuBenchmark =
      runHeadToHeadBenchmark;
    return () => {
      delete (window as unknown as { __shelRunWebGpuBenchmark?: unknown }).__shelRunWebGpuBenchmark;
    };
  }, [runHeadToHeadBenchmark]);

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
            disabled={benchRunning}
            onClick={() => void runHeadToHeadBenchmark()}
            className="inline-flex items-center gap-1 rounded-lg border border-emerald-500/50 bg-emerald-500/15 px-2.5 py-1.5 font-semibold text-emerald-200 hover:bg-emerald-500/25 disabled:opacity-50"
          >
            <Gauge className="h-3.5 w-3.5" /> {benchRunning ? 'Benchmarking…' : 'Head-to-Head Benchmark'}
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
                    <th className="py-1 pr-2">Rust WASM (f64)</th>
                    <th className="py-1 pr-2">JS CPU (f32)</th>
                    <th className="py-1 pr-2">WebGPU (f32)</th>
                    <th className="py-1">GPU vs WASM</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-slate-900 text-slate-200">
                  {benchRows.map((r) => (
                    <tr key={r.gridLabel}>
                      <td className="py-1 pr-2 font-semibold text-cyan-300">{r.gridLabel}</td>
                      <td className="py-1 pr-2">
                        {r.wasmF64StepsPerSec.toFixed(0)}/s ({r.wasmF64Mcells.toFixed(1)} Mc/s)
                      </td>
                      <td className="py-1 pr-2">
                        {r.cpuF32StepsPerSec.toFixed(0)}/s ({r.cpuF32Mcells.toFixed(1)} Mc/s)
                      </td>
                      <td className="py-1 pr-2 text-emerald-300">
                        {r.webgpuStepsPerSec !== null && r.webgpuMcells !== null
                          ? `${r.webgpuStepsPerSec.toFixed(0)}/s (${r.webgpuMcells.toFixed(1)} Mc/s)`
                          : 'No HW GPU'}
                      </td>
                      <td className="py-1 font-semibold text-amber-300">
                        {r.speedupVsWasm !== null ? `${r.speedupVsWasm.toFixed(1)}×` : '—'}
                      </td>
                    </tr>
                  ))}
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
        </div>
      )}
    </div>
  );
}
