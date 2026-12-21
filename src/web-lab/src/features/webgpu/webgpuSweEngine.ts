/**
 * Hybrid WebGPU Compute / CPU-Fallback 2D Shallow-Water Runner.
 *
 * Uses native WGSL `@compute` pipelines when hardware WebGPU is available,
 * and transparently runs the exact same Forward-Backward C-grid SWE equations
 * in typed-array JS/CPU when WebGPU is absent (e.g., broken/disabled GPU laptop).
 */

import { SWE_CONTINUITY_WGSL, SWE_MOMENTUM_WGSL } from './sweComputeWgsl';

export interface SweComputeConfig {
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  dt: number;
  g: number;
  f0: number;
  drag: number;
  nu: number;
  depth0: number;
}

export interface ComputeStepStats {
  backend: 'webgpu' | 'cpu_fallback';
  stepsRun: number;
  elapsedMs: number;
  stepsPerSec: number;
  mcellsPerSec: number;
}

// Minimal structural typing for WebGPU objects so TypeScript builds without @webgpu/types
interface MinimalGpuBuffer {
  mapAsync(mode: number): Promise<void>;
  getMappedRange(): ArrayBuffer;
  unmap(): void;
  destroy(): void;
}
interface MinimalGpuDevice {
  createBuffer(desc: { size: number; usage: number }): MinimalGpuBuffer;
  createShaderModule(desc: { code: string }): unknown;
  createComputePipeline(desc: unknown): { getBindGroupLayout(idx: number): unknown };
  createBindGroup(desc: unknown): unknown;
  createCommandEncoder(): {
    beginComputePass(): {
      setPipeline(p: unknown): void;
      setBindGroup(i: number, bg: unknown): void;
      dispatchWorkgroups(x: number, y: number): void;
      end(): void;
    };
    copyBufferToBuffer(src: MinimalGpuBuffer, sOff: number, dst: MinimalGpuBuffer, dOff: number, size: number): void;
    finish(): unknown;
  };
  queue: {
    writeBuffer(buf: MinimalGpuBuffer, off: number, data: ArrayBufferView): void;
    submit(cmds: unknown[]): void;
    onSubmittedWorkDone(): Promise<void>;
  };
  destroy?: () => void;
}

const GPUBufferUsageConst = {
  MAP_READ: 0x0001,
  COPY_SRC: 0x0004,
  COPY_DST: 0x0008,
  UNIFORM: 0x0040,
  STORAGE: 0x0080,
};

export class HybridSweComputeEngine {
  readonly cfg: SweComputeConfig;
  readonly backend: 'webgpu' | 'cpu_fallback';

  // CPU fallback arrays (also used for initial state & GPU readback)
  eta: Float32Array;
  private etaNext: Float32Array;
  private u: Float32Array;
  private uNext: Float32Array;
  private v: Float32Array;
  private vNext: Float32Array;

  // Optional WebGPU handles
  private device: MinimalGpuDevice | null = null;
  private paramsBuf: MinimalGpuBuffer | null = null;
  private etaBufA: MinimalGpuBuffer | null = null;
  private etaBufB: MinimalGpuBuffer | null = null;
  private uBufA: MinimalGpuBuffer | null = null;
  private uBufB: MinimalGpuBuffer | null = null;
  private vBufA: MinimalGpuBuffer | null = null;
  private vBufB: MinimalGpuBuffer | null = null;
  private readbackBuf: MinimalGpuBuffer | null = null;
  private momPipeline: { getBindGroupLayout(i: number): unknown } | null = null;
  private contPipeline: { getBindGroupLayout(i: number): unknown } | null = null;
  private momBgAB: unknown = null;
  private momBgBA: unknown = null;
  private contBgAB: unknown = null;
  private contBgBA: unknown = null;
  private ping = 0;

  private constructor(cfg: SweComputeConfig, device: MinimalGpuDevice | null) {
    this.cfg = cfg;
    this.backend = device ? 'webgpu' : 'cpu_fallback';
    const n = cfg.nx * cfg.ny;
    this.eta = new Float32Array(n);
    this.etaNext = new Float32Array(n);
    this.u = new Float32Array(n);
    this.uNext = new Float32Array(n);
    this.v = new Float32Array(n);
    this.vNext = new Float32Array(n);
    this.seedGaussian(0.5, 0.5, 0.8);

    if (device) {
      this.device = device;
      this.initGpuResources(device);
    }
  }

  static async create(cfg: SweComputeConfig, preferWebGpu = true): Promise<HybridSweComputeEngine> {
    if (preferWebGpu && typeof navigator !== 'undefined' && 'gpu' in navigator) {
      try {
        const gpu = (navigator as unknown as { gpu?: { requestAdapter(o?: unknown): Promise<{ isFallbackAdapter?: boolean; requestDevice(): Promise<MinimalGpuDevice> } | null> } }).gpu;
        const adapter = await gpu?.requestAdapter({ powerPreference: 'high-performance' });
        if (adapter && !adapter.isFallbackAdapter) {
          const device = await adapter.requestDevice();
          return new HybridSweComputeEngine(cfg, device);
        }
      } catch {
        // Fall back cleanly to CPU
      }
    }
    return new HybridSweComputeEngine(cfg, null);
  }

  seedGaussian(cxFrac: number, cyFrac: number, amp = 0.8): void {
    const { nx, ny } = this.cfg;
    const cx = cxFrac * nx;
    const cy = cyFrac * ny;
    const sig2 = Math.pow(Math.min(nx, ny) * 0.08, 2);
    for (let j = 1; j < ny - 1; j += 1) {
      for (let i = 1; i < nx - 1; i += 1) {
        const d2 = (i - cx) * (i - cx) + (j - cy) * (j - cy);
        this.eta[j * nx + i] += amp * Math.exp(-d2 / (2 * sig2));
      }
    }
    if (this.device && this.etaBufA && this.etaBufB) {
      this.device.queue.writeBuffer(this.ping === 0 ? this.etaBufA : this.etaBufB, 0, this.eta);
    }
  }

  private initGpuResources(device: MinimalGpuDevice): void {
    const { nx, ny, dx, dy, dt, g, f0, drag, nu, depth0 } = this.cfg;
    const byteLen = nx * ny * 4;
    const storageUsage =
      GPUBufferUsageConst.STORAGE | GPUBufferUsageConst.COPY_SRC | GPUBufferUsageConst.COPY_DST;

    const paramsData = new ArrayBuffer(48);
    const dv = new DataView(paramsData);
    dv.setUint32(0, nx, true);
    dv.setUint32(4, ny, true);
    dv.setFloat32(8, dx, true);
    dv.setFloat32(12, dy, true);
    dv.setFloat32(16, dt, true);
    dv.setFloat32(20, g, true);
    dv.setFloat32(24, f0, true);
    dv.setFloat32(28, drag, true);
    dv.setFloat32(32, nu, true);
    dv.setFloat32(36, depth0, true);
    dv.setFloat32(40, 0, true);
    dv.setFloat32(44, 0, true);

    this.paramsBuf = device.createBuffer({
      size: 48,
      usage: GPUBufferUsageConst.UNIFORM | GPUBufferUsageConst.COPY_DST,
    });
    device.queue.writeBuffer(this.paramsBuf, 0, new Uint8Array(paramsData));

    this.etaBufA = device.createBuffer({ size: byteLen, usage: storageUsage });
    this.etaBufB = device.createBuffer({ size: byteLen, usage: storageUsage });
    this.uBufA = device.createBuffer({ size: byteLen, usage: storageUsage });
    this.uBufB = device.createBuffer({ size: byteLen, usage: storageUsage });
    this.vBufA = device.createBuffer({ size: byteLen, usage: storageUsage });
    this.vBufB = device.createBuffer({ size: byteLen, usage: storageUsage });
    this.readbackBuf = device.createBuffer({
      size: byteLen,
      usage: GPUBufferUsageConst.MAP_READ | GPUBufferUsageConst.COPY_DST,
    });

    device.queue.writeBuffer(this.etaBufA, 0, this.eta);
    device.queue.writeBuffer(this.uBufA, 0, this.u);
    device.queue.writeBuffer(this.vBufA, 0, this.v);

    this.momPipeline = device.createComputePipeline({
      layout: 'auto',
      compute: {
        module: device.createShaderModule({ code: SWE_MOMENTUM_WGSL }),
        entryPoint: 'step_momentum',
      },
    });
    this.contPipeline = device.createComputePipeline({
      layout: 'auto',
      compute: {
        module: device.createShaderModule({ code: SWE_CONTINUITY_WGSL }),
        entryPoint: 'step_continuity',
      },
    });

    const mLayout = this.momPipeline.getBindGroupLayout(0);
    const cLayout = this.contPipeline.getBindGroupLayout(0);

    this.momBgAB = device.createBindGroup({
      layout: mLayout,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.etaBufA } },
        { binding: 2, resource: { buffer: this.uBufA } },
        { binding: 3, resource: { buffer: this.vBufA } },
        { binding: 4, resource: { buffer: this.uBufB } },
        { binding: 5, resource: { buffer: this.vBufB } },
      ],
    });
    this.momBgBA = device.createBindGroup({
      layout: mLayout,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.etaBufB } },
        { binding: 2, resource: { buffer: this.uBufB } },
        { binding: 3, resource: { buffer: this.vBufB } },
        { binding: 4, resource: { buffer: this.uBufA } },
        { binding: 5, resource: { buffer: this.vBufA } },
      ],
    });
    this.contBgAB = device.createBindGroup({
      layout: cLayout,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.etaBufA } },
        { binding: 2, resource: { buffer: this.uBufB } },
        { binding: 3, resource: { buffer: this.vBufB } },
        { binding: 4, resource: { buffer: this.etaBufB } },
      ],
    });
    this.contBgBA = device.createBindGroup({
      layout: cLayout,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.etaBufB } },
        { binding: 2, resource: { buffer: this.uBufA } },
        { binding: 3, resource: { buffer: this.vBufA } },
        { binding: 4, resource: { buffer: this.etaBufA } },
      ],
    });
  }

  async stepN(nSteps: number): Promise<ComputeStepStats> {
    const t0 = performance.now();
    const { nx, ny } = this.cfg;

    if (this.device && this.momPipeline && this.contPipeline && this.etaBufA && this.etaBufB && this.readbackBuf) {
      const wgX = Math.ceil(nx / 16);
      const wgY = Math.ceil(ny / 16);
      const enc = this.device.createCommandEncoder();
      for (let s = 0; s < nSteps; s += 1) {
        const mPass = enc.beginComputePass();
        mPass.setPipeline(this.momPipeline);
        mPass.setBindGroup(0, this.ping === 0 ? this.momBgAB : this.momBgBA);
        mPass.dispatchWorkgroups(wgX, wgY);
        mPass.end();

        const cPass = enc.beginComputePass();
        cPass.setPipeline(this.contPipeline);
        cPass.setBindGroup(0, this.ping === 0 ? this.contBgAB : this.contBgBA);
        cPass.dispatchWorkgroups(wgX, wgY);
        cPass.end();

        this.ping = 1 - this.ping;
      }
      const activeEta = this.ping === 0 ? this.etaBufA : this.etaBufB;
      enc.copyBufferToBuffer(activeEta, 0, this.readbackBuf, 0, nx * ny * 4);
      this.device.queue.submit([enc.finish()]);
      await this.readbackBuf.mapAsync(GPUBufferUsageConst.MAP_READ);
      this.eta.set(new Float32Array(this.readbackBuf.getMappedRange()));
      this.readbackBuf.unmap();
    } else {
      for (let s = 0; s < nSteps; s += 1) {
        this.stepCpu();
      }
    }

    const elapsedMs = Math.max(0.01, performance.now() - t0);
    const stepsPerSec = (nSteps / elapsedMs) * 1000;
    const mcellsPerSec = (stepsPerSec * nx * ny) / 1e6;
    return { backend: this.backend, stepsRun: nSteps, elapsedMs, stepsPerSec, mcellsPerSec };
  }

  private stepCpu(): void {
    const { nx, ny, dx, dy, dt, g, f0, drag, nu, depth0 } = this.cfg;
    const invDx = 1 / dx;
    const invDy = 1 / dy;
    const invDx2 = invDx * invDx;
    const invDy2 = invDy * invDy;
    const damp = Math.max(0, 1 - dt * drag);
    const { eta, u, v, uNext, vNext, etaNext } = this;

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

    this.u.set(uNext);
    this.v.set(vNext);
    this.eta.set(etaNext);
  }

  dispose(): void {
    this.paramsBuf?.destroy();
    this.etaBufA?.destroy();
    this.etaBufB?.destroy();
    this.uBufA?.destroy();
    this.uBufB?.destroy();
    this.vBufA?.destroy();
    this.vBufB?.destroy();
    this.readbackBuf?.destroy();
    this.device?.destroy?.();
    this.device = null;
  }
}
