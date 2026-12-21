/**
 * Runtime WebGPU hardware capability detection with strict CPU/WASM fallback.
 * Never throws in browsers or headless/broken-GPU environments where `navigator.gpu` is absent.
 */

export interface WebGpuCapabilities {
  available: boolean;
  hardwareAccelerated: boolean;
  adapterName: string;
  vendor: string;
  architecture: string;
  maxWorkgroupSizeX: number;
  maxStorageBufferMB: number;
  reason: string;
}

interface NavigatorWithGpu extends Navigator {
  gpu?: {
    requestAdapter(options?: { powerPreference?: 'high-performance' | 'low-power' }): Promise<{
      info?: { vendor?: string; architecture?: string; device?: string; description?: string };
      isFallbackAdapter?: boolean;
      limits?: { maxComputeWorkgroupSizeX?: number; maxStorageBufferBindingSize?: number };
      requestDevice(): Promise<unknown>;
    } | null>;
  };
}

export async function detectWebGpuCapabilities(): Promise<WebGpuCapabilities> {
  if (typeof navigator === 'undefined') {
    return {
      available: false,
      hardwareAccelerated: false,
      adapterName: 'None (Non-Browser)',
      vendor: 'CPU',
      architecture: 'WASM f64',
      maxWorkgroupSizeX: 0,
      maxStorageBufferMB: 0,
      reason: 'Running outside a browser context — using Rust/WASM CPU solver.',
    };
  }

  const nav = navigator as NavigatorWithGpu;
  if (!nav.gpu) {
    return {
      available: false,
      hardwareAccelerated: false,
      adapterName: 'WebGPU API Unavailable',
      vendor: 'CPU',
      architecture: 'WASM f64',
      maxWorkgroupSizeX: 0,
      maxStorageBufferMB: 0,
      reason: 'Browser does not expose navigator.gpu — automatically using Rust/WASM CPU engine.',
    };
  }

  try {
    const adapter = await nav.gpu.requestAdapter({ powerPreference: 'high-performance' });
    if (!adapter) {
      return {
        available: false,
        hardwareAccelerated: false,
        adapterName: 'No GPU Adapter Found',
        vendor: 'CPU',
        architecture: 'WASM f64',
        maxWorkgroupSizeX: 0,
        maxStorageBufferMB: 0,
        reason: 'No active WebGPU adapter detected (e.g. disabled/broken GPU driver) — safely falling back to Rust/WASM CPU.',
      };
    }

    const info = adapter.info ?? {};
    const vendor = info.vendor || 'Unknown GPU';
    const architecture = info.architecture || 'Generic';
    const adapterName = info.description || info.device || `${vendor} (${architecture})`;
    const isSoftware =
      Boolean(adapter.isFallbackAdapter) ||
      /llvmpipe|swiftshader|software|basic render/i.test(`${adapterName} ${vendor} ${architecture}`);
    const maxWg = adapter.limits?.maxComputeWorkgroupSizeX ?? 256;
    const maxBufBytes = adapter.limits?.maxStorageBufferBindingSize ?? 128 * 1024 * 1024;

    return {
      available: true,
      hardwareAccelerated: !isSoftware,
      adapterName,
      vendor,
      architecture,
      maxWorkgroupSizeX: maxWg,
      maxStorageBufferMB: Math.round(maxBufBytes / (1024 * 1024)),
      reason: isSoftware
        ? 'Software WebGPU adapter detected — Rust/WASM CPU solver recommended for best speed.'
        : 'Hardware WebGPU Compute ready (WGSL → Vulkan / D3D12 / Metal).',
    };
  } catch (err) {
    return {
      available: false,
      hardwareAccelerated: false,
      adapterName: 'WebGPU Probe Failed',
      vendor: 'CPU',
      architecture: 'WASM f64',
      maxWorkgroupSizeX: 0,
      maxStorageBufferMB: 0,
      reason: `WebGPU probe failed (${err instanceof Error ? err.message : String(err)}) — safely using Rust/WASM CPU.`,
    };
  }
}
