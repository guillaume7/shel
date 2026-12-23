/**
 * Pure Three.js-free scientific visualization builders for 3D Hydrostatic/Baroclinic volumes:
 * - Zero-copy vertical layer slice extraction (`k = 0 .. nz - 1`)
 * - Arbitrary A->B 2D vertical cross-section sampling (`distance s x depth z`) with in-plane (u_tan, w)
 * - Ambiguity-free 6-tetrahedra Marching Tetrahedra 3D isosurfaces colored by ANY 3D property
 * - 3D vertical slice curtain mesh builder for synchronized 2D/3D cross-sections
 *
 * Coordinate convention (matching `Surface3DViewport.tsx` & `surface3DVectorHelpers.ts`):
 * - `i = 0` (West) -> `-widthX / 2`, `i = nx - 1` (East) -> `+widthX / 2`
 * - `j = 0` (South) -> `+depthZ / 2`, `j = ny - 1` (North) -> `-depthZ / 2`
 * - `k = 0` (seabed) -> `-d(j,i) * bedScale`, `k = nz - 1` (surface) -> `~0`
 */

import type { Hydro3DPropertyKey, Hydro3DVolumeSnapshot } from '../../contracts';
import type { ColormapName } from './colormaps';
import type { TransectEndpoints } from './telemetryStore';

export interface Hydro3DPropertyMeta {
  key: Hydro3DPropertyKey;
  label: string;
  shortLabel: string;
  symbol: string;
  units: string;
  defaultColormap: ColormapName;
  diverging: boolean;
  lexiconId: string;
}

export const HYDRO3D_PROPERTY_KEYS: readonly Hydro3DPropertyKey[] = [
  'temp',
  'rho_prime',
  'vorticity',
  'speed',
  'w',
  'u',
  'v',
  'salt',
  'nu_v',
] as const;

export const HYDRO3D_PROPERTY_META: Record<Hydro3DPropertyKey, Hydro3DPropertyMeta> = {
  temp: {
    key: 'temp',
    label: '3D Temperature (T)',
    shortLabel: 'T (3D)',
    symbol: 'T',
    units: '°C',
    defaultColormap: 'Thermal',
    diverging: false,
    lexiconId: 'algo-hydro3d-csr',
  },
  rho_prime: {
    key: 'rho_prime',
    label: "3D Density Anomaly (ρ')",
    shortLabel: "ρ' (3D)",
    symbol: "ρ'",
    units: 'kg/m³',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'diag-rpe-ape',
  },
  vorticity: {
    key: 'vorticity',
    label: '3D Relative Vorticity (ζ)',
    shortLabel: 'ζ (3D)',
    symbol: 'ζ = ∂v/∂x − ∂u/∂y',
    units: '1/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'diag-curl',
  },
  speed: {
    key: 'speed',
    label: '3D Horizontal Speed (|u|)',
    shortLabel: '|u| (3D)',
    symbol: '|u|',
    units: 'm/s',
    defaultColormap: 'Turbo',
    diverging: false,
    lexiconId: 'algo-hydro3d-csr',
  },
  w: {
    key: 'w',
    label: '3D Vertical Velocity (w)',
    shortLabel: 'w (3D)',
    symbol: 'w',
    units: 'm/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'algo-hydro3d-csr',
  },
  u: {
    key: 'u',
    label: '3D Zonal Velocity (u)',
    shortLabel: 'u (3D)',
    symbol: 'u',
    units: 'm/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'algo-hydro3d-csr',
  },
  v: {
    key: 'v',
    label: '3D Meridional Velocity (v)',
    shortLabel: 'v (3D)',
    symbol: 'v',
    units: 'm/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'algo-hydro3d-csr',
  },
  salt: {
    key: 'salt',
    label: '3D Salinity (S)',
    shortLabel: 'S (3D)',
    symbol: 'S',
    units: 'psu',
    defaultColormap: 'Viridis',
    diverging: false,
    lexiconId: 'algo-hydro3d-csr',
  },
  nu_v: {
    key: 'nu_v',
    label: '3D Vertical Eddy Viscosity (νᵥ)',
    shortLabel: 'νᵥ (3D)',
    symbol: 'νᵥ',
    units: 'm²/s',
    defaultColormap: 'Viridis',
    diverging: false,
    lexiconId: 'algo-ekman-vertical-mixing',
  },
};

/** Resolve a 3D property array from a `Hydro3DVolumeSnapshot` (falling back to `u`/`v`/`w` or `temp`). */
export function getHydro3DVolumeArray(
  vol: Hydro3DVolumeSnapshot | null | undefined,
  prop: Hydro3DPropertyKey,
): Float32Array | null {
  if (!vol) return null;
  if (prop === 'u') return vol.u;
  if (prop === 'v') return vol.v;
  if (prop === 'w') return vol.w;
  return vol.scalars[prop] ?? null;
}

/** Zero-copy view of horizontal layer `k` (`0 = seabed .. nz - 1 = surface`) from a `[nz][ny][nx]` volume. */
export function extractHydro3DLayerSlice(
  volume: Float32Array,
  nx: number,
  ny: number,
  nz: number,
  layerK: number,
): Float32Array {
  const nt = nx * ny;
  if (nt === 0 || nz === 0 || volume.length < nz * nt) {
    return new Float32Array(0);
  }
  const k = Math.max(0, Math.min(nz - 1, Math.round(layerK)));
  return volume.subarray(k * nt, (k + 1) * nt);
}

/** Compute finite min/max across an entire 3D volume ignoring NaN and land columns. */
export function computeHydro3DVolumeRange(
  volume: Float32Array | null,
  nx: number,
  ny: number,
  nz: number,
  staticMask: Uint8Array,
  symmetric: boolean,
): { min: number; max: number } {
  const nt = nx * ny;
  if (!volume || nt === 0 || nz === 0 || volume.length < nz * nt) {
    return { min: -1, max: 1 };
  }
  let lo = Infinity;
  let hi = -Infinity;
  for (let k = 0; k < nz; k++) {
    const base = k * nt;
    for (let it = 0; it < nt; it++) {
      if (staticMask.length > it && staticMask[it] === 0) continue;
      const v = volume[base + it];
      if (!Number.isFinite(v)) continue;
      if (v < lo) lo = v;
      if (v > hi) hi = v;
    }
  }
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) {
    return { min: -1, max: 1 };
  }
  if (symmetric) {
    const absMax = Math.max(Math.abs(lo), Math.abs(hi), 1e-12);
    return { min: -absMax, max: absMax };
  }
  if (Math.abs(hi - lo) < 1e-12) {
    const pad = Math.max(1e-6, Math.abs(lo) * 0.05);
    return { min: lo - pad, max: hi + pad };
  }
  return { min: lo, max: hi };
}

/** Normalized vertical sigma height `s_k in (0, 1)` for cell center `k = 0 (bed) .. nz - 1 (surface)`. */
export function layerSigmaFraction(k: number, nz: number): number {
  if (nz <= 1) return 0.5;
  return (k + 0.5) / nz;
}

/** Approximate physical depth `z_k <= 0` [m] for layer `k` at a reference column depth `depthM`. */
export function layerDepthMeters(
  k: number,
  nz: number,
  depthM: number,
  verticalLayers?: readonly number[],
): number {
  if (verticalLayers && verticalLayers.length === nz && nz > 0) {
    const sumL = verticalLayers.reduce((a, b) => a + (Number.isFinite(b) && b > 0 ? b : 0), 0);
    if (sumL > 0) {
      const H = Math.abs(sumL - 1.0) < 1e-3 ? Math.max(1e-3, depthM) : Math.max(sumL, depthM);
      const scale = H / sumL;
      const kc = Math.max(0, Math.min(nz - 1, Math.round(k)));
      let zLo = -H;
      for (let m = 0; m < kc; m += 1) {
        zLo += verticalLayers[m] * scale;
      }
      const zHi = zLo + verticalLayers[kc] * scale;
      return 0.5 * (zLo + zHi);
    }
  }
  const fracFromBottom = layerSigmaFraction(k, nz);
  return -depthM * (1 - fracFromBottom);
}

function bilinearSample2D(
  field: Float32Array,
  offset: number,
  nx: number,
  ny: number,
  gx: number,
  gy: number,
): number {
  const cx = Math.max(0, Math.min(nx - 1.00001, gx));
  const cy = Math.max(0, Math.min(ny - 1.00001, gy));
  const i0 = Math.floor(cx);
  const j0 = Math.floor(cy);
  const i1 = Math.min(nx - 1, i0 + 1);
  const j1 = Math.min(ny - 1, j0 + 1);
  const fx = cx - i0;
  const fy = cy - j0;
  const v00 = field[offset + j0 * nx + i0];
  const v10 = field[offset + j0 * nx + i1];
  const v01 = field[offset + j1 * nx + i0];
  const v11 = field[offset + j1 * nx + i1];
  if (!Number.isFinite(v00) || !Number.isFinite(v10) || !Number.isFinite(v01) || !Number.isFinite(v11)) {
    // Fallback to nearest finite sample near coasts/rock steps
    const ni = Math.round(cx);
    const nj = Math.round(cy);
    return field[offset + nj * nx + ni];
  }
  return (
    v00 * (1 - fx) * (1 - fy) +
    v10 * fx * (1 - fy) +
    v01 * (1 - fx) * fy +
    v11 * fx * fy
  );
}

export interface VerticalSlice2DResult {
  numSamples: number;
  nz: number;
  totalLengthMeters: number;
  endpoints: TransectEndpoints;
  /** Vertical coordinate system used by the packed 3D volume. */
  verticalGridKind: 'sigma' | 'cartesian' | 'sigma_top';
  /** Reference abyssal domain depth [m] for Cartesian z-level mapping. */
  domainDepthM: number;
  /** Sampled grid coordinates along the A->B transect. */
  gx: Float32Array;
  gy: Float32Array;
  /** Distance from A [m] for each horizontal column `s`. */
  distMeters: Float32Array;
  /** Seabed elevation `zBed = -d` [m] per column `s`. */
  zBed: Float32Array;
  /** Free surface elevation `eta` [m] per column `s`. */
  eta: Float32Array;
  /** Wet column flag (`1` = wet water, `0` = land). */
  wetCol: Uint8Array;
  /** Dense `[nz * numSamples]` scalar heatmap values (`k = 0` bed .. `nz - 1` surface), NaN on land/rock. */
  values: Float32Array;
  /** Dense `[nz * numSamples]` in-plane tangential velocity along A->B [m/s]. */
  uTan: Float32Array;
  /** Dense `[nz * numSamples]` vertical velocity `w` [m/s]. */
  wVert: Float32Array;
  minVal: number;
  maxVal: number;
  minZBed: number;
  /** Optional stretched bottom-to-top layer thicknesses [m] for Cartesian Z-level grids. */
  verticalLayers?: readonly number[];
}

/**
 * Sample a full 2D vertical cross-section (`distance s x depth z`) along an arbitrary A->B transect
 * across all `nz` layers of a 3D hydrostatic/baroclinic volume, including in-plane `(u_tan, w)` vectors.
 */
export function sampleHydro3DVerticalSlice2D(
  volume: Hydro3DVolumeSnapshot,
  propKey: Hydro3DPropertyKey,
  bathymetry: Float32Array,
  etaField: Float32Array | null | undefined,
  staticMask: Uint8Array,
  dx: number,
  dy: number,
  endpoints: TransectEndpoints,
  numSamples = 64,
  verticalLayers?: readonly number[],
): VerticalSlice2DResult {
  const { nx, ny, nz } = volume;
  const nt = nx * ny;
  const scalarVol = getHydro3DVolumeArray(volume, propKey) ?? volume.u;
  const ns = Math.max(8, Math.min(320, Math.round(numSamples)));

  const dGridX = endpoints.x1 - endpoints.x0;
  const dGridY = endpoints.y1 - endpoints.y0;
  const dPhysX = dGridX * dx;
  const dPhysY = dGridY * dy;
  const totalLengthMeters = Math.max(1e-6, Math.hypot(dPhysX, dPhysY));
  const tx = dPhysX / totalLengthMeters;
  const ty = dPhysY / totalLengthMeters;

  const gx = new Float32Array(ns);
  const gy = new Float32Array(ns);
  const distMeters = new Float32Array(ns);
  const zBed = new Float32Array(ns);
  const eta = new Float32Array(ns);
  const wetCol = new Uint8Array(ns);
  const values = new Float32Array(nz * ns);
  const uTan = new Float32Array(nz * ns);
  const wVert = new Float32Array(nz * ns);
  values.fill(Number.NaN);

  let minVal = Infinity;
  let maxVal = -Infinity;
  let minZBed = 0;

  for (let s = 0; s < ns; s++) {
    const frac = ns > 1 ? s / (ns - 1) : 0;
    const x = Math.max(0, Math.min(nx - 1, endpoints.x0 + frac * dGridX));
    const y = Math.max(0, Math.min(ny - 1, endpoints.y0 + frac * dGridY));
    gx[s] = x;
    gy[s] = y;
    distMeters[s] = frac * totalLengthMeters;

    const ni = Math.round(x);
    const nj = Math.round(y);
    const idx = nj * nx + ni;
    const isWet = staticMask.length > idx ? staticMask[idx] !== 0 : true;
    wetCol[s] = isWet ? 1 : 0;

    const dVal = bathymetry.length === nt ? bilinearSample2D(bathymetry, 0, nx, ny, x, y) : volume.domainDepthM;
    const zb = isWet && Number.isFinite(dVal) && dVal > 0 ? -dVal : 0;
    zBed[s] = zb;
    if (zb < minZBed) minZBed = zb;

    const eVal =
      isWet && etaField && etaField.length === nt ? bilinearSample2D(etaField, 0, nx, ny, x, y) : 0;
    eta[s] = Number.isFinite(eVal) ? eVal : 0;

    if (!isWet) continue;

    for (let k = 0; k < nz; k++) {
      const layerOff = k * nt;
      const val = bilinearSample2D(scalarVol, layerOff, nx, ny, x, y);
      const uVal = bilinearSample2D(volume.u, layerOff, nx, ny, x, y);
      const vVal = bilinearSample2D(volume.v, layerOff, nx, ny, x, y);
      const wVal = bilinearSample2D(volume.w, layerOff, nx, ny, x, y);
      const outIdx = k * ns + s;
      values[outIdx] = val;
      if (Number.isFinite(val)) {
        if (val < minVal) minVal = val;
        if (val > maxVal) maxVal = val;
      }
      uTan[outIdx] = Number.isFinite(uVal) && Number.isFinite(vVal) ? uVal * tx + vVal * ty : 0;
      wVert[outIdx] = Number.isFinite(wVal) ? wVal : 0;
    }
  }

  if (!Number.isFinite(minVal) || !Number.isFinite(maxVal)) {
    minVal = -1;
    maxVal = 1;
  }
  if (minZBed >= -1e-3) {
    minZBed = -Math.max(1, volume.domainDepthM);
  }

  return {
    numSamples: ns,
    nz,
    totalLengthMeters,
    endpoints,
    verticalGridKind: volume.verticalGridKind ?? 'sigma',
    domainDepthM: Math.max(1e-3, volume.domainDepthM || Math.abs(minZBed)),
    gx,
    gy,
    distMeters,
    zBed,
    eta,
    wetCol,
    values,
    uTan,
    wVert,
    minVal,
    maxVal,
    minZBed,
    verticalLayers,
  };
}

/**
 * Exact vertical elevation bounds `[zLo, zHi]` [m] (z <= 0) for global packed layer `k in [0..nz-1]`.
 * - `sigma`: stretches linearly from `zBed` to `0`.
 * - `cartesian` / `sigma_top`: fixed uniform or stretched z-levels across `[-domainDepthM, 0]`, clipped flush at `zBed`.
 */
export function layerZBoundsMeters(
  k: number,
  nz: number,
  zBed: number,
  verticalGridKind: 'sigma' | 'cartesian' | 'sigma_top' = 'sigma',
  domainDepthM = Math.max(1e-3, -zBed),
  verticalLayers?: readonly number[],
): [number, number] {
  const safeNz = Math.max(1, nz);
  if (verticalGridKind === 'cartesian' || verticalGridKind === 'sigma_top') {
    const H = Math.max(1e-3, domainDepthM);
    let rawLo: number;
    let rawHi: number;
    if (verticalLayers && verticalLayers.length === safeNz) {
      const sumL = verticalLayers.reduce((a, b) => a + (Number.isFinite(b) && b > 0 ? b : 0), 0);
      if (sumL > 0) {
        const domH = Math.abs(sumL - 1.0) < 1e-3 ? H : Math.max(sumL, H);
        const scale = domH / sumL;
        const kc = Math.max(0, Math.min(safeNz - 1, Math.round(k)));
        let zAcc = -domH;
        for (let m = 0; m < kc; m += 1) {
          zAcc += verticalLayers[m] * scale;
        }
        rawLo = zAcc;
        rawHi = zAcc + verticalLayers[kc] * scale;
      } else {
        rawLo = -H + (k / safeNz) * H;
        rawHi = -H + ((k + 1) / safeNz) * H;
      }
    } else {
      rawLo = -H + (k / safeNz) * H;
      rawHi = -H + ((k + 1) / safeNz) * H;
    }
    const zHi = Math.min(0, Math.max(zBed, rawHi));
    const zLo = Math.min(zHi, Math.max(zBed, rawLo));
    return [zLo, zHi];
  }
  const depthCol = Math.max(1e-3, -zBed);
  return [zBed + (k / safeNz) * depthCol, zBed + ((k + 1) / safeNz) * depthCol];
}

/**
 * Mid-layer physical elevation `z_mid` [m] (z <= 0) for global packed layer `k in [0..nz-1]`.
 */
export function layerZMidMeters(
  k: number,
  nz: number,
  zBed: number,
  verticalGridKind: 'sigma' | 'cartesian' | 'sigma_top' = 'sigma',
  domainDepthM = Math.max(1e-3, -zBed),
  verticalLayers?: readonly number[],
): number {
  const [zLo, zHi] = layerZBoundsMeters(k, nz, zBed, verticalGridKind, domainDepthM, verticalLayers);
  return 0.5 * (zLo + zHi);
}

export interface SliceCurtainMeshData {
  positions: Float32Array;
  normals: Float32Array;
  scalars: Float32Array;
  wets: Float32Array;
  indices: Uint32Array;
}

/**
 * Build an indexed Three.js vertical slice curtain geometry along `slice2D.endpoints`
 * spanning from seabed to free surface, colored by `slice2D.values`.
 */
export function build3DSliceCurtainMesh(
  slice2D: VerticalSlice2DResult,
  nx: number,
  ny: number,
  widthX: number,
  depthZ: number,
  bedScale: number,
): SliceCurtainMeshData {
  const { numSamples: ns, nz, gx, gy, zBed, wetCol, values, verticalGridKind, domainDepthM } = slice2D;
  const vertCount = ns * nz;
  const positions = new Float32Array(vertCount * 3);
  const normals = new Float32Array(vertCount * 3);
  const scalars = new Float32Array(vertCount);
  const wets = new Float32Array(vertCount);

  // Horizontal normal perpendicular to the A->B transect in XZ plane
  const u0 = nx > 1 ? slice2D.endpoints.x0 / (nx - 1) : 0;
  const u1 = nx > 1 ? slice2D.endpoints.x1 / (nx - 1) : 1;
  const v0 = ny > 1 ? slice2D.endpoints.y0 / (ny - 1) : 0.5;
  const v1 = ny > 1 ? slice2D.endpoints.y1 / (ny - 1) : 0.5;
  const dxW = (u1 - u0) * widthX;
  const dzW = (v0 - v1) * depthZ;
  const lenW = Math.max(1e-6, Math.hypot(dxW, dzW));
  const normX = -dzW / lenW;
  const normZ = dxW / lenW;

  for (let k = 0; k < nz; k++) {
    for (let s = 0; s < ns; s++) {
      const idx = k * ns + s;
      const ux = nx > 1 ? gx[s] / (nx - 1) : 0.5;
      const vy = ny > 1 ? gy[s] / (ny - 1) : 0.5;
      const wx = (ux - 0.5) * widthX;
      const wz = (0.5 - vy) * depthZ;
      const zPhys = layerZMidMeters(k, nz, zBed[s], verticalGridKind, domainDepthM);
      const wy = zPhys * bedScale;

      positions[idx * 3] = wx;
      positions[idx * 3 + 1] = wy;
      positions[idx * 3 + 2] = wz;

      normals[idx * 3] = normX;
      normals[idx * 3 + 1] = 0;
      normals[idx * 3 + 2] = normZ;

      const val = values[idx];
      const ok = wetCol[s] === 1 && Number.isFinite(val);
      scalars[idx] = ok ? val : 0;
      wets[idx] = ok ? 1 : 0;
    }
  }

  const quadCount = Math.max(0, (ns - 1) * (nz - 1));
  const indices = new Uint32Array(quadCount * 6);
  let ptr = 0;
  for (let k = 0; k < nz - 1; k++) {
    for (let s = 0; s < ns - 1; s++) {
      const a = k * ns + s;
      const b = k * ns + (s + 1);
      const c = (k + 1) * ns + s;
      const d = (k + 1) * ns + (s + 1);
      indices[ptr++] = a;
      indices[ptr++] = b;
      indices[ptr++] = d;
      indices[ptr++] = a;
      indices[ptr++] = d;
      indices[ptr++] = c;
    }
  }

  return { positions, normals, scalars, wets, indices };
}

export interface IsosurfaceMeshData {
  /** Non-indexed triangle vertices `[x0,y0,z0, ...]` (`vertexCount * 3`). */
  positions: Float32Array;
  /** Smooth gradient vertex normals `[nx0,ny0,nz0, ...]`. */
  normals: Float32Array;
  /** Interpolated heatmap color scalar from `colorVol` at each isosurface vertex (`vertexCount`). */
  scalars: Float32Array;
  /** Always 1.0 for active isosurface vertices (`vertexCount`). */
  wets: Float32Array;
  triangleCount: number;
}

// 6 space-filling tetrahedra decomposing the unit cube [0..7] sharing main diagonal 0 -> 6
// Cube vertex numbering:
// 0:(0,0,0), 1:(1,0,0), 2:(1,1,0), 3:(0,1,0), 4:(0,0,1), 5:(1,0,1), 6:(1,1,1), 7:(0,1,1)
const TETRA_CORNERS: ReadonlyArray<readonly [number, number, number, number]> = [
  [0, 5, 1, 6],
  [0, 1, 2, 6],
  [0, 2, 3, 6],
  [0, 3, 7, 6],
  [0, 7, 4, 6],
  [0, 4, 5, 6],
];

const CUBE_OFFSETS: ReadonlyArray<readonly [number, number, number]> = [
  [0, 0, 0],
  [1, 0, 0],
  [1, 1, 0],
  [0, 1, 0],
  [0, 0, 1],
  [1, 0, 1],
  [1, 1, 1],
  [0, 1, 1],
];

/**
 * Exact 6-tetrahedra Marching Tetrahedra 3D isosurface extractor.
 *
 * Extracts the level set `isoVol(x, y, z) == isoLevel` in Three.js world space and maps ANY
 * 3D scalar volume `colorVol` onto every generated triangle vertex so the isosurface renders
 * the live heatmap of any physical property (`T`, `ρ'`, `|u|`, `ζ`, `w`, `S`, `νᵥ`).
 */
export function build3DIsosurfaceMesh(
  isoVol: Float32Array,
  colorVol: Float32Array,
  nx: number,
  ny: number,
  nz: number,
  widthX: number,
  depthZ: number,
  bathymetry: Float32Array,
  bedScale: number,
  isoLevel: number,
  staticMask: Uint8Array,
  verticalGridKind: 'sigma' | 'cartesian' | 'sigma_top' = 'sigma',
  domainDepthM?: number,
): IsosurfaceMeshData {
  const nt = nx * ny;
  if (
    nx < 2 ||
    ny < 2 ||
    nz < 2 ||
    isoVol.length < nz * nt ||
    colorVol.length < nz * nt ||
    !Number.isFinite(isoLevel)
  ) {
    return {
      positions: new Float32Array(0),
      normals: new Float32Array(0),
      scalars: new Float32Array(0),
      wets: new Float32Array(0),
      triangleCount: 0,
    };
  }

  // Precompute central-difference gradient of isoVol for smooth Phong/Fresnel shading
  const gradX = new Float32Array(nz * nt);
  const gradY = new Float32Array(nz * nt);
  const gradZ = new Float32Array(nz * nt);
  for (let k = 0; k < nz; k++) {
    const km = Math.max(0, k - 1);
    const kp = Math.min(nz - 1, k + 1);
    for (let j = 0; j < ny; j++) {
      const jm = Math.max(0, j - 1);
      const jp = Math.min(ny - 1, j + 1);
      for (let i = 0; i < nx; i++) {
        const im = Math.max(0, i - 1);
        const ip = Math.min(nx - 1, i + 1);
        const idx = k * nt + j * nx + i;
        const vc = isoVol[idx];
        if (!Number.isFinite(vc)) continue;
        const vL = isoVol[k * nt + j * nx + im];
        const vR = isoVol[k * nt + j * nx + ip];
        const vS = isoVol[k * nt + jm * nx + i];
        const vN = isoVol[k * nt + jp * nx + i];
        const vB = isoVol[km * nt + j * nx + i];
        const vT = isoVol[kp * nt + j * nx + i];
        // World axes: +i -> +X, +j -> -Z, +k -> +Y
        const gxVal = (Number.isFinite(vR) ? vR : vc) - (Number.isFinite(vL) ? vL : vc);
        const gzVal = -((Number.isFinite(vN) ? vN : vc) - (Number.isFinite(vS) ? vS : vc));
        const gyVal = (Number.isFinite(vT) ? vT : vc) - (Number.isFinite(vB) ? vB : vc);
        const len = Math.hypot(gxVal, gyVal, gzVal);
        if (len > 1e-20) {
          gradX[idx] = gxVal / len;
          gradY[idx] = gyVal / len;
          gradZ[idx] = gzVal / len;
        } else {
          gradY[idx] = 1;
        }
      }
    }
  }

  const posOut: number[] = [];
  const normOut: number[] = [];
  const scalOut: number[] = [];

  // Reusable per-cube corner buffers (8 corners)
  const cx = new Float64Array(8);
  const cy = new Float64Array(8);
  const cz = new Float64Array(8);
  const cIso = new Float64Array(8);
  const cCol = new Float64Array(8);
  const cNx = new Float64Array(8);
  const cNy = new Float64Array(8);
  const cNz = new Float64Array(8);

  const pushInterp = (
    a: number,
    b: number,
    outP: [number, number, number],
    outN: [number, number, number],
  ): number => {
    const va = cIso[a];
    const vb = cIso[b];
    const denom = vb - va;
    const t = Math.abs(denom) > 1e-20 ? Math.max(0, Math.min(1, (isoLevel - va) / denom)) : 0.5;
    outP[0] = cx[a] + t * (cx[b] - cx[a]);
    outP[1] = cy[a] + t * (cy[b] - cy[a]);
    outP[2] = cz[a] + t * (cz[b] - cz[a]);
    let nX = cNx[a] + t * (cNx[b] - cNx[a]);
    let nY = cNy[a] + t * (cNy[b] - cNy[a]);
    let nZ = cNz[a] + t * (cNz[b] - cNz[a]);
    const nLen = Math.hypot(nX, nY, nZ);
    if (nLen > 1e-12) {
      nX /= nLen;
      nY /= nLen;
      nZ /= nLen;
    } else {
      nX = 0;
      nY = 1;
      nZ = 0;
    }
    outN[0] = nX;
    outN[1] = nY;
    outN[2] = nZ;
    return cCol[a] + t * (cCol[b] - cCol[a]);
  };

  const p0: [number, number, number] = [0, 0, 0];
  const p1: [number, number, number] = [0, 0, 0];
  const p2: [number, number, number] = [0, 0, 0];
  const p3: [number, number, number] = [0, 0, 0];
  const n0: [number, number, number] = [0, 1, 0];
  const n1: [number, number, number] = [0, 1, 0];
  const n2: [number, number, number] = [0, 1, 0];
  const n3: [number, number, number] = [0, 1, 0];

  const emitTri = (
    pa: [number, number, number],
    na: [number, number, number],
    sa: number,
    pb: [number, number, number],
    nb: [number, number, number],
    sb: number,
    pc: [number, number, number],
    nc: [number, number, number],
    sc: number,
  ) => {
    posOut.push(pa[0], pa[1], pa[2], pb[0], pb[1], pb[2], pc[0], pc[1], pc[2]);
    normOut.push(na[0], na[1], na[2], nb[0], nb[1], nb[2], nc[0], nc[1], nc[2]);
    scalOut.push(sa, sb, sc);
  };

  const invNx1 = 1 / Math.max(1, nx - 1);
  const invNy1 = 1 / Math.max(1, ny - 1);

  for (let k = 0; k < nz - 1; k++) {
    for (let j = 0; j < ny - 1; j++) {
      for (let i = 0; i < nx - 1; i++) {
        let allValid = true;
        let belowCount = 0;
        for (let c = 0; c < 8; c++) {
          const [di, dj, dk] = CUBE_OFFSETS[c];
          const ii = i + di;
          const jj = j + dj;
          const kk = k + dk;
          const it = jj * nx + ii;
          if (staticMask.length > it && staticMask[it] === 0) {
            allValid = false;
            break;
          }
          const idx = kk * nt + it;
          const vIso = isoVol[idx];
          const vCol = colorVol[idx];
          if (!Number.isFinite(vIso)) {
            allValid = false;
            break;
          }
          if (vIso < isoLevel) belowCount++;
          const dVal = bathymetry.length === nt && Number.isFinite(bathymetry[it]) && bathymetry[it] > 0
            ? bathymetry[it]
            : (domainDepthM ?? 80);
          const zPhys = layerZMidMeters(kk, nz, -dVal, verticalGridKind, domainDepthM ?? dVal);
          cx[c] = (ii * invNx1 - 0.5) * widthX;
          cy[c] = zPhys * bedScale;
          cz[c] = (0.5 - jj * invNy1) * depthZ;
          cIso[c] = vIso;
          cCol[c] = Number.isFinite(vCol) ? vCol : vIso;
          cNx[c] = gradX[idx];
          cNy[c] = gradY[idx];
          cNz[c] = gradZ[idx];
        }
        // Quick reject empty voxels (all corners strictly on same side of isoLevel)
        if (!allValid || belowCount === 0 || belowCount === 8) continue;

        for (let tIdx = 0; tIdx < 6; tIdx++) {
          const tet = TETRA_CORNERS[tIdx];
          const ins: number[] = [];
          const outs: number[] = [];
          for (let m = 0; m < 4; m++) {
            const vId = tet[m];
            if (cIso[vId] >= isoLevel) ins.push(vId);
            else outs.push(vId);
          }
          if (ins.length === 0 || outs.length === 0) continue;

          if (ins.length === 1) {
            const a = ins[0];
            const s0 = pushInterp(a, outs[0], p0, n0);
            const s1 = pushInterp(a, outs[1], p1, n1);
            const s2 = pushInterp(a, outs[2], p2, n2);
            emitTri(p0, n0, s0, p1, n1, s1, p2, n2, s2);
          } else if (outs.length === 1) {
            const a = outs[0];
            const s0 = pushInterp(a, ins[0], p0, n0);
            const s1 = pushInterp(a, ins[2], p1, n1);
            const s2 = pushInterp(a, ins[1], p2, n2);
            emitTri(p0, n0, s0, p1, n1, s1, p2, n2, s2);
          } else {
            // 2 inside, 2 outside -> 2 triangles forming a quad
            const i0 = ins[0];
            const i1 = ins[1];
            const o0 = outs[0];
            const o1 = outs[1];
            const s0 = pushInterp(i0, o0, p0, n0);
            const s1 = pushInterp(i0, o1, p1, n1);
            const s2 = pushInterp(i1, o1, p2, n2);
            const s3 = pushInterp(i1, o0, p3, n3);
            emitTri(p0, n0, s0, p1, n1, s1, p2, n2, s2);
            emitTri(p0, n0, s0, p2, n2, s2, p3, n3, s3);
          }
        }
      }
    }
  }

  const vertexCount = scalOut.length;
  const wets = new Float32Array(vertexCount);
  wets.fill(1.0);
  return {
    positions: new Float32Array(posOut),
    normals: new Float32Array(normOut),
    scalars: new Float32Array(scalOut),
    wets,
    triangleCount: Math.floor(vertexCount / 3),
  };
}
