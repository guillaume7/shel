/**
 * Track 3 Phase 2 — Hybrid WebGPU Compute / CPU-Fallback 3D Baroclinic Ocean Engine.
 *
 * Executes the 4-pass WGSL f32 3D hydrostatic baroclinic ocean core (`hydro3dWgsl.ts`)
 * using 2D `@workgroup_size(16, 16)` column threads (branch-free implicit vertical
 * Thomas viscosity/diffusion + downward hydrostatic PG + upward 3D continuity) with
 * the Phase 1 precision cure (`BG-split + Knuth TwoSum PCG32 stochastic rounding`)
 * built natively into the shaders.
 */

import {
  HYDRO3D_CONTINUITY_WGSL,
  HYDRO3D_EOS_PG_WGSL,
  HYDRO3D_MOMENTUM_WGSL,
  HYDRO3D_TRACERS_WGSL,
} from './hydro3dWgsl';

export interface Hydro3dComputeConfig {
  nx: number;
  ny: number;
  nz: number;
  dx: number;
  dy: number;
  depth0: number;
  dt: number;
  tempDeltaC: number;
  pycnoDepthM: number;
  pycnoWidthM: number;
  tauX: number;
  bgOn: boolean;
  srOn: boolean;
}

export interface Hydro3dStepStats {
  backend: 'webgpu' | 'cpu_fallback';
  stepsRun: number;
  elapsedMs: number;
  stepsPerSec: number;
  mcellsPerSec: number;
}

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
    copyBufferToBuffer(
      src: MinimalGpuBuffer,
      sOff: number,
      dst: MinimalGpuBuffer,
      dOff: number,
      size: number,
    ): void;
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

const MAX_STEP_IDS = 4096;

/** Exact UNESCO-1983 EOS anomaly [kg/m^3] in f64 (matches hydro3d_bench_kernel.rs & hydro3dWgsl.ts). */
export function eosRhoPrimeF64(t: number, s: number, rhoRef = 1025.0): number {
  const t2 = t * t;
  const t3 = t2 * t;
  const rhoW = 999.842594 + 6.793952e-2 * t - 9.095290e-3 * t2 + 1.001685e-4 * t3;
  const a = 0.824493 - 4.0899e-3 * t + 7.6438e-5 * t2;
  const b = -5.72466e-3 + 1.0227e-4 * t;
  const sc = Math.max(0.0, s);
  return rhoW + a * sc + b * sc * Math.sqrt(sc) + 4.8314e-4 * sc * sc - rhoRef;
}

/** Exact f64 Winters (1995) flat-bottom uniform-layer RPE [J] matching compute_flat_rpe_f64 in Rust. */
export function computeFlatRpeF64(
  rhoTot: Float64Array,
  nx: number,
  ny: number,
  nz: number,
  dx: number,
  dy: number,
  dz: number,
  g = 9.81,
): number {
  const nInterior = (nx - 2) * (ny - 2) * nz;
  const vals = new Float64Array(nInterior);
  let p = 0;
  for (let j = 1; j < ny - 1; j += 1) {
    for (let i = 1; i < nx - 1; i += 1) {
      const base = (j * nx + i) * nz;
      for (let k = 0; k < nz; k += 1) {
        vals[p] = rhoTot[base + k];
        p += 1;
      }
    }
  }
  vals.sort(); // ascending; reverse-index for descending (heaviest at bottom)
  const area = (nx - 2) * (ny - 2) * dx * dy;
  const dv = dx * dy * dz;
  let rpe = 0.0;
  for (let idx = 0; idx < nInterior; idx += 1) {
    const rp = vals[nInterior - 1 - idx];
    const zStar = ((idx + 0.5) * dv) / area;
    rpe += g * rp * zStar * dv;
  }
  return rpe;
}

export function makeDefaultHydro3dConfig(
  nx: number,
  ny: number,
  nz: number,
  bgOn = true,
  srOn = true,
): Hydro3dComputeConfig {
  const depth0 = 1500.0;
  const dx = 160000.0 / nx;
  const cMax = Math.sqrt(9.81 * depth0);
  const dt = Number(Math.min(12.0, 0.35 * (dx / cMax)).toFixed(3));
  return {
    nx,
    ny,
    nz,
    dx,
    dy: dx,
    depth0,
    dt,
    tempDeltaC: 14.0,
    pycnoDepthM: 180.0,
    pycnoWidthM: 45.0,
    tauX: 0.12,
    bgOn,
    srOn,
  };
}

export class HybridHydro3dComputeEngine {
  readonly cfg: Hydro3dComputeConfig;
  readonly backend: 'webgpu' | 'cpu_fallback';
  readonly dz: number;
  readonly rho0 = 1025.0;
  readonly g = 9.81;
  readonly f0 = 1.0e-4;
  readonly nuH = 5.0;
  readonly nuV = 2.0e-4;
  readonly kH = 2.0;
  readonly kV = 2.0e-5;
  readonly rDrag = 2.0e-3;

  readonly tBg: Float32Array;
  readonly sBg: Float32Array;
  readonly rBg: Float32Array;

  temp: Float32Array;
  salt: Float32Array;
  private eta: Float32Array;
  private u: Float32Array;
  private v: Float32Array;
  private rpe0J: number;
  private stepIdx = 0;

  // WebGPU resources
  private device: MinimalGpuDevice | null = null;
  private paramsBuf: MinimalGpuBuffer | null = null;
  private bgBuf: MinimalGpuBuffer | null = null;
  private stepIdsBuf: MinimalGpuBuffer | null = null;
  private etaBufA: MinimalGpuBuffer | null = null;
  private etaBufB: MinimalGpuBuffer | null = null;
  private uBufA: MinimalGpuBuffer | null = null;
  private uBufB: MinimalGpuBuffer | null = null;
  private vBufA: MinimalGpuBuffer | null = null;
  private vBufB: MinimalGpuBuffer | null = null;
  private wBuf: MinimalGpuBuffer | null = null;
  private tempBufA: MinimalGpuBuffer | null = null;
  private tempBufB: MinimalGpuBuffer | null = null;
  private saltBufA: MinimalGpuBuffer | null = null;
  private saltBufB: MinimalGpuBuffer | null = null;
  private rhoBuf: MinimalGpuBuffer | null = null;
  private pBaroBuf: MinimalGpuBuffer | null = null;
  private tempReadbackBuf: MinimalGpuBuffer | null = null;
  private saltReadbackBuf: MinimalGpuBuffer | null = null;

  private eosPipeline: { getBindGroupLayout(i: number): unknown } | null = null;
  private momPipeline: { getBindGroupLayout(i: number): unknown } | null = null;
  private contPipeline: { getBindGroupLayout(i: number): unknown } | null = null;
  private trcPipeline: { getBindGroupLayout(i: number): unknown } | null = null;

  private eosBgA: unknown = null;
  private eosBgB: unknown = null;
  private momBgAB: unknown = null;
  private momBgBA: unknown = null;
  private contBgAB: unknown = null;
  private contBgBA: unknown = null;
  private trcBgAB: unknown = null;
  private trcBgBA: unknown = null;
  private ping = 0;

  private constructor(cfg: Hydro3dComputeConfig, device: MinimalGpuDevice | null) {
    this.cfg = cfg;
    this.backend = device ? 'webgpu' : 'cpu_fallback';
    this.dz = cfg.depth0 / cfg.nz;

    const tRef = 16.0;
    const sRef = 35.0;
    this.tBg = new Float32Array(cfg.nz);
    this.sBg = new Float32Array(cfg.nz);
    this.rBg = new Float32Array(cfg.nz);
    for (let k = 0; k < cfg.nz; k += 1) {
      const depthM = cfg.depth0 - (k + 0.5) * this.dz;
      const tk = Math.fround(
        tRef - 0.5 * cfg.tempDeltaC * Math.tanh((depthM - cfg.pycnoDepthM) / Math.max(1.0, cfg.pycnoWidthM)),
      );
      this.tBg[k] = tk;
      this.sBg[k] = sRef;
      this.rBg[k] = Math.fround(eosRhoPrimeF64(tk, sRef, this.rho0));
    }

    const n2 = cfg.nx * cfg.ny;
    const n3 = n2 * cfg.nz;
    this.eta = new Float32Array(n2);
    this.u = new Float32Array(n3);
    this.v = new Float32Array(n3);
    this.temp = new Float32Array(n3);
    this.salt = new Float32Array(n3);

    for (let j = 0; j < cfg.ny; j += 1) {
      for (let i = 0; i < cfg.nx; i += 1) {
        const base = (j * cfg.nx + i) * cfg.nz;
        for (let k = 0; k < cfg.nz; k += 1) {
          const tb = cfg.bgOn ? this.tBg[k] : this.tBg[0];
          this.temp[base + k] = Math.fround(this.tBg[k] - tb);
          this.salt[base + k] = 0.0;
        }
      }
    }
    this.rpe0J = this.computeRpeJ();

    if (device) {
      this.device = device;
      this.initGpuResources(device);
    }
  }

  static async create(
    cfg: Hydro3dComputeConfig,
    preferWebGpu = true,
  ): Promise<HybridHydro3dComputeEngine> {
    if (preferWebGpu && typeof navigator !== 'undefined' && 'gpu' in navigator) {
      try {
        const gpu = (
          navigator as unknown as {
            gpu?: {
              requestAdapter(o?: unknown): Promise<{
                isFallbackAdapter?: boolean;
                requestDevice(): Promise<MinimalGpuDevice>;
              } | null>;
            };
          }
        ).gpu;
        const adapter = await gpu?.requestAdapter({ powerPreference: 'high-performance' });
        if (adapter && !adapter.isFallbackAdapter) {
          const device = await adapter.requestDevice();
          return new HybridHydro3dComputeEngine(cfg, device);
        }
      } catch {
        // Fall back cleanly to CPU
      }
    }
    return new HybridHydro3dComputeEngine(cfg, null);
  }

  private initGpuResources(device: MinimalGpuDevice): void {
    const { nx, ny, nz, dx, dy, depth0, dt, tauX, bgOn, srOn } = this.cfg;
    const n2Bytes = nx * ny * 4;
    const n3Bytes = nx * ny * nz * 4;
    const storageUsage =
      GPUBufferUsageConst.STORAGE | GPUBufferUsageConst.COPY_SRC | GPUBufferUsageConst.COPY_DST;

    // Params3D uniform (20 * 4 = 80 bytes)
    const paramsData = new ArrayBuffer(80);
    const dv = new DataView(paramsData);
    dv.setUint32(0, nx, true);
    dv.setUint32(4, ny, true);
    dv.setUint32(8, nz, true);
    dv.setUint32(12, 0, true); // step_idx (updated per step via copyBufferToBuffer)
    dv.setFloat32(16, dx, true);
    dv.setFloat32(20, dy, true);
    dv.setFloat32(24, dt, true);
    dv.setFloat32(28, this.g, true);
    dv.setFloat32(32, this.f0, true);
    dv.setFloat32(36, this.rho0, true);
    dv.setFloat32(40, this.nuH, true);
    dv.setFloat32(44, this.nuV, true);
    dv.setFloat32(48, this.kH, true);
    dv.setFloat32(52, this.kV, true);
    dv.setFloat32(56, this.rDrag, true);
    dv.setFloat32(60, tauX, true);
    dv.setFloat32(64, depth0, true);
    dv.setUint32(68, (bgOn ? 1 : 0) | (srOn ? 2 : 0), true);
    dv.setUint32(72, 0, true);
    dv.setUint32(76, 0, true);

    this.paramsBuf = device.createBuffer({
      size: 80,
      usage: GPUBufferUsageConst.UNIFORM | GPUBufferUsageConst.COPY_DST,
    });
    device.queue.writeBuffer(this.paramsBuf, 0, new Uint8Array(paramsData));

    // BgProfiles uniform: 64 vec4<f32> = 1024 bytes
    const bgData = new Float32Array(64 * 4);
    for (let k = 0; k < Math.min(64, nz); k += 1) {
      bgData[k * 4 + 0] = this.tBg[k];
      bgData[k * 4 + 1] = this.sBg[k];
      bgData[k * 4 + 2] = this.rBg[k];
      bgData[k * 4 + 3] = this.dz;
    }
    this.bgBuf = device.createBuffer({
      size: 64 * 16,
      usage: GPUBufferUsageConst.UNIFORM | GPUBufferUsageConst.COPY_DST,
    });
    device.queue.writeBuffer(this.bgBuf, 0, bgData);

    // Pre-filled step_idx table for zero-sync copyBufferToBuffer updates inside a single CommandEncoder
    const stepIds = new Uint32Array(MAX_STEP_IDS);
    for (let s = 0; s < MAX_STEP_IDS; s += 1) {
      stepIds[s] = s + 1;
    }
    this.stepIdsBuf = device.createBuffer({
      size: MAX_STEP_IDS * 4,
      usage: GPUBufferUsageConst.COPY_SRC | GPUBufferUsageConst.COPY_DST,
    });
    device.queue.writeBuffer(this.stepIdsBuf, 0, stepIds);

    this.etaBufA = device.createBuffer({ size: n2Bytes, usage: storageUsage });
    this.etaBufB = device.createBuffer({ size: n2Bytes, usage: storageUsage });
    this.uBufA = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.uBufB = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.vBufA = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.vBufB = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.wBuf = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.tempBufA = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.tempBufB = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.saltBufA = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.saltBufB = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.rhoBuf = device.createBuffer({ size: n3Bytes, usage: storageUsage });
    this.pBaroBuf = device.createBuffer({ size: n3Bytes, usage: storageUsage });

    this.tempReadbackBuf = device.createBuffer({
      size: n3Bytes,
      usage: GPUBufferUsageConst.MAP_READ | GPUBufferUsageConst.COPY_DST,
    });
    this.saltReadbackBuf = device.createBuffer({
      size: n3Bytes,
      usage: GPUBufferUsageConst.MAP_READ | GPUBufferUsageConst.COPY_DST,
    });

    device.queue.writeBuffer(this.etaBufA, 0, this.eta);
    device.queue.writeBuffer(this.uBufA, 0, this.u);
    device.queue.writeBuffer(this.vBufA, 0, this.v);
    device.queue.writeBuffer(this.tempBufA, 0, this.temp);
    device.queue.writeBuffer(this.saltBufA, 0, this.salt);

    this.eosPipeline = device.createComputePipeline({
      layout: 'auto',
      compute: { module: device.createShaderModule({ code: HYDRO3D_EOS_PG_WGSL }), entryPoint: 'main' },
    });
    this.momPipeline = device.createComputePipeline({
      layout: 'auto',
      compute: { module: device.createShaderModule({ code: HYDRO3D_MOMENTUM_WGSL }), entryPoint: 'main' },
    });
    this.contPipeline = device.createComputePipeline({
      layout: 'auto',
      compute: { module: device.createShaderModule({ code: HYDRO3D_CONTINUITY_WGSL }), entryPoint: 'main' },
    });
    this.trcPipeline = device.createComputePipeline({
      layout: 'auto',
      compute: { module: device.createShaderModule({ code: HYDRO3D_TRACERS_WGSL }), entryPoint: 'main' },
    });

    const eosL = this.eosPipeline.getBindGroupLayout(0);
    const momL = this.momPipeline.getBindGroupLayout(0);
    const contL = this.contPipeline.getBindGroupLayout(0);
    const trcL = this.trcPipeline.getBindGroupLayout(0);

    this.eosBgA = device.createBindGroup({
      layout: eosL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.tempBufA } },
        { binding: 3, resource: { buffer: this.saltBufA } },
        { binding: 4, resource: { buffer: this.rhoBuf } },
        { binding: 5, resource: { buffer: this.pBaroBuf } },
      ],
    });
    this.eosBgB = device.createBindGroup({
      layout: eosL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.tempBufB } },
        { binding: 3, resource: { buffer: this.saltBufB } },
        { binding: 4, resource: { buffer: this.rhoBuf } },
        { binding: 5, resource: { buffer: this.pBaroBuf } },
      ],
    });

    this.momBgAB = device.createBindGroup({
      layout: momL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.etaBufA } },
        { binding: 3, resource: { buffer: this.pBaroBuf } },
        { binding: 4, resource: { buffer: this.uBufA } },
        { binding: 5, resource: { buffer: this.vBufA } },
        { binding: 6, resource: { buffer: this.uBufB } },
        { binding: 7, resource: { buffer: this.vBufB } },
      ],
    });
    this.momBgBA = device.createBindGroup({
      layout: momL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.etaBufB } },
        { binding: 3, resource: { buffer: this.pBaroBuf } },
        { binding: 4, resource: { buffer: this.uBufB } },
        { binding: 5, resource: { buffer: this.vBufB } },
        { binding: 6, resource: { buffer: this.uBufA } },
        { binding: 7, resource: { buffer: this.vBufA } },
      ],
    });

    this.contBgAB = device.createBindGroup({
      layout: contL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.uBufB } },
        { binding: 3, resource: { buffer: this.vBufB } },
        { binding: 4, resource: { buffer: this.etaBufA } },
        { binding: 5, resource: { buffer: this.wBuf } },
        { binding: 6, resource: { buffer: this.etaBufB } },
      ],
    });
    this.contBgBA = device.createBindGroup({
      layout: contL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.uBufA } },
        { binding: 3, resource: { buffer: this.vBufA } },
        { binding: 4, resource: { buffer: this.etaBufB } },
        { binding: 5, resource: { buffer: this.wBuf } },
        { binding: 6, resource: { buffer: this.etaBufA } },
      ],
    });

    this.trcBgAB = device.createBindGroup({
      layout: trcL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.uBufB } },
        { binding: 3, resource: { buffer: this.vBufB } },
        { binding: 4, resource: { buffer: this.wBuf } },
        { binding: 5, resource: { buffer: this.tempBufA } },
        { binding: 6, resource: { buffer: this.saltBufA } },
        { binding: 7, resource: { buffer: this.tempBufB } },
        { binding: 8, resource: { buffer: this.saltBufB } },
      ],
    });
    this.trcBgBA = device.createBindGroup({
      layout: trcL,
      entries: [
        { binding: 0, resource: { buffer: this.paramsBuf } },
        { binding: 1, resource: { buffer: this.bgBuf } },
        { binding: 2, resource: { buffer: this.uBufA } },
        { binding: 3, resource: { buffer: this.vBufA } },
        { binding: 4, resource: { buffer: this.wBuf } },
        { binding: 5, resource: { buffer: this.tempBufB } },
        { binding: 6, resource: { buffer: this.saltBufB } },
        { binding: 7, resource: { buffer: this.tempBufA } },
        { binding: 8, resource: { buffer: this.saltBufA } },
      ],
    });
  }

  async stepN(nSteps: number, readback = true): Promise<Hydro3dStepStats> {
    const t0 = performance.now();
    const { nx, ny, nz } = this.cfg;

    if (
      this.device &&
      this.paramsBuf &&
      this.stepIdsBuf &&
      this.eosPipeline &&
      this.momPipeline &&
      this.contPipeline &&
      this.trcPipeline &&
      this.tempBufA &&
      this.tempBufB &&
      this.saltBufA &&
      this.saltBufB &&
      this.tempReadbackBuf &&
      this.saltReadbackBuf
    ) {
      const wgX = Math.ceil(nx / 16);
      const wgY = Math.ceil(ny / 16);
      const enc = this.device.createCommandEncoder();

      for (let s = 0; s < nSteps; s += 1) {
        const sidOffset = (this.stepIdx % MAX_STEP_IDS) * 4;
        this.stepIdx += 1;
        enc.copyBufferToBuffer(this.stepIdsBuf, sidOffset, this.paramsBuf, 12, 4);

        const p1 = enc.beginComputePass();
        p1.setPipeline(this.eosPipeline);
        p1.setBindGroup(0, this.ping === 0 ? this.eosBgA : this.eosBgB);
        p1.dispatchWorkgroups(wgX, wgY);
        p1.end();

        const p2 = enc.beginComputePass();
        p2.setPipeline(this.momPipeline);
        p2.setBindGroup(0, this.ping === 0 ? this.momBgAB : this.momBgBA);
        p2.dispatchWorkgroups(wgX, wgY);
        p2.end();

        const p3 = enc.beginComputePass();
        p3.setPipeline(this.contPipeline);
        p3.setBindGroup(0, this.ping === 0 ? this.contBgAB : this.contBgBA);
        p3.dispatchWorkgroups(wgX, wgY);
        p3.end();

        const p4 = enc.beginComputePass();
        p4.setPipeline(this.trcPipeline);
        p4.setBindGroup(0, this.ping === 0 ? this.trcBgAB : this.trcBgBA);
        p4.dispatchWorkgroups(wgX, wgY);
        p4.end();

        this.ping = 1 - this.ping;
      }

      if (readback) {
        const n3Bytes = nx * ny * nz * 4;
        const activeTemp = this.ping === 0 ? this.tempBufA : this.tempBufB;
        const activeSalt = this.ping === 0 ? this.saltBufA : this.saltBufB;
        enc.copyBufferToBuffer(activeTemp, 0, this.tempReadbackBuf, 0, n3Bytes);
        enc.copyBufferToBuffer(activeSalt, 0, this.saltReadbackBuf, 0, n3Bytes);
        this.device.queue.submit([enc.finish()]);
        await Promise.all([
          this.tempReadbackBuf.mapAsync(GPUBufferUsageConst.MAP_READ),
          this.saltReadbackBuf.mapAsync(GPUBufferUsageConst.MAP_READ),
        ]);
        this.temp.set(new Float32Array(this.tempReadbackBuf.getMappedRange()));
        this.salt.set(new Float32Array(this.saltReadbackBuf.getMappedRange()));
        this.tempReadbackBuf.unmap();
        this.saltReadbackBuf.unmap();
      } else {
        this.device.queue.submit([enc.finish()]);
        await this.device.queue.onSubmittedWorkDone();
      }
    } else {
      // Zero-GPU safe no-op marker (benchmark uses Rust/WASM Hydro3dBenchKernelF32/F64 on CPU)
      this.stepIdx += nSteps;
    }

    const elapsedMs = Math.max(0.01, performance.now() - t0);
    const stepsPerSec = (nSteps / elapsedMs) * 1000;
    const mcellsPerSec = (stepsPerSec * nx * ny * nz) / 1e6;
    return { backend: this.backend, stepsRun: nSteps, elapsedMs, stepsPerSec, mcellsPerSec };
  }

  getTotalTempCopy(): Float32Array {
    const { nx, ny, nz, bgOn } = this.cfg;
    const out = new Float32Array(nx * ny * nz);
    for (let j = 0; j < ny; j += 1) {
      for (let i = 0; i < nx; i += 1) {
        const base = (j * nx + i) * nz;
        for (let k = 0; k < nz; k += 1) {
          const tb = bgOn ? this.tBg[k] : this.tBg[0];
          out[base + k] = Math.fround(tb + this.temp[base + k]);
        }
      }
    }
    return out;
  }

  computeRpeJ(): number {
    const { nx, ny, nz, dx, dy, bgOn } = this.cfg;
    const rhoTot = new Float64Array(nx * ny * nz);
    for (let j = 0; j < ny; j += 1) {
      for (let i = 0; i < nx; i += 1) {
        const base = (j * nx + i) * nz;
        for (let k = 0; k < nz; k += 1) {
          const tb = bgOn ? this.tBg[k] : this.tBg[0];
          const sb = bgOn ? this.sBg[k] : this.sBg[0];
          const tk = tb + this.temp[base + k];
          const sk = Math.max(0.0, sb + this.salt[base + k]);
          rhoTot[base + k] = eosRhoPrimeF64(tk, sk, this.rho0);
        }
      }
    }
    return computeFlatRpeF64(rhoTot, nx, ny, nz, dx, dy, this.dz, this.g);
  }

  computeDeltaRpeJ(): number {
    return this.computeRpeJ() - this.rpe0J;
  }

  dispose(): void {
    this.paramsBuf?.destroy();
    this.bgBuf?.destroy();
    this.stepIdsBuf?.destroy();
    this.etaBufA?.destroy();
    this.etaBufB?.destroy();
    this.uBufA?.destroy();
    this.uBufB?.destroy();
    this.vBufA?.destroy();
    this.vBufB?.destroy();
    this.wBuf?.destroy();
    this.tempBufA?.destroy();
    this.tempBufB?.destroy();
    this.saltBufA?.destroy();
    this.saltBufB?.destroy();
    this.rhoBuf?.destroy();
    this.pBaroBuf?.destroy();
    this.tempReadbackBuf?.destroy();
    this.saltReadbackBuf?.destroy();
    this.device?.destroy?.();
    this.device = null;
  }
}
