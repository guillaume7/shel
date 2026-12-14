/**
 * Pure Three.js-free geometry builders for 3D velocity quivers (UV vectors) and
 * RK2 streamlines draped over displaced 3D water / pycnocline surfaces.
 *
 * Coordinate convention (matching `Surface3DViewport.tsx`):
 * - `i = 0` (West) -> `-widthX / 2`, `i = nx - 1` (East) -> `+widthX / 2` (`+u` -> `+X`)
 * - `j = 0` (South) -> `+depthZ / 2`, `j = ny - 1` (North) -> `-depthZ / 2` (`+v` -> `-Z`)
 */

export interface VectorField3DInput {
  nx: number;
  ny: number;
  widthX: number;
  depthZ: number;
  surfaceY: Float32Array;
  uField: Float32Array;
  vField: Float32Array;
  staticMask: Uint8Array;
  wetMask?: Float32Array | null;
  yOffset?: number;
}

function isCellWet(
  idx: number,
  staticMask: Uint8Array,
  wetMask?: Float32Array | null,
): boolean {
  if (staticMask.length > idx && staticMask[idx] === 0) return false;
  if (wetMask && wetMask.length > idx && wetMask[idx] < 0.5) return false;
  return true;
}

function sampleGridBilinear(
  field: Float32Array,
  nx: number,
  ny: number,
  gx: number,
  gy: number,
): number {
  const cx = Math.max(0, Math.min(nx - 1.0001, gx));
  const cy = Math.max(0, Math.min(ny - 1.0001, gy));
  const i0 = Math.floor(cx);
  const j0 = Math.floor(cy);
  const i1 = Math.min(nx - 1, i0 + 1);
  const j1 = Math.min(ny - 1, j0 + 1);
  const fx = cx - i0;
  const fy = cy - j0;
  const v00 = field[j0 * nx + i0] ?? 0;
  const v10 = field[j0 * nx + i1] ?? 0;
  const v01 = field[j1 * nx + i0] ?? 0;
  const v11 = field[j1 * nx + i1] ?? 0;
  return (
    v00 * (1 - fx) * (1 - fy) +
    v10 * fx * (1 - fy) +
    v01 * (1 - fx) * fy +
    v11 * fx * fy
  );
}

function gridToWorldXZ(
  gx: number,
  gy: number,
  nx: number,
  ny: number,
  widthX: number,
  depthZ: number,
): [number, number] {
  const u = nx > 1 ? gx / (nx - 1) : 0.5;
  const v = ny > 1 ? gy / (ny - 1) : 0.5;
  return [(u - 0.5) * widthX, (0.5 - v) * depthZ];
}

/**
 * Build flat `Float32Array` line-segment vertex triplets `[x0,y0,z0, x1,y1,z1, ...]`
 * representing 3D velocity quiver shafts + arrowheads draped on `surfaceY + yOffset`.
 */
export function build3DQuiverSegments(
  input: VectorField3DInput,
  targetDensity = 16,
): Float32Array {
  const { nx, ny, widthX, depthZ, surfaceY, uField, vField, staticMask, wetMask, yOffset = 0.045 } =
    input;
  const count = nx * ny;
  if (
    nx < 2 ||
    ny < 2 ||
    surfaceY.length !== count ||
    uField.length !== count ||
    vField.length !== count
  ) {
    return new Float32Array(0);
  }

  let maxSpeed = 0;
  for (let idx = 0; idx < count; idx++) {
    if (!isCellWet(idx, staticMask, wetMask)) continue;
    const u = uField[idx];
    const v = vField[idx];
    if (!Number.isFinite(u) || !Number.isFinite(v)) continue;
    const sp = Math.hypot(u, v);
    if (sp > maxSpeed) maxSpeed = sp;
  }
  if (maxSpeed < 1e-12) return new Float32Array(0);

  const stepX = Math.max(1, Math.round(nx / targetDensity));
  const stepY = Math.max(1, Math.round(ny / Math.max(6, Math.round((targetDensity * depthZ) / Math.max(1e-6, widthX)))));
  const cellWorldX = widthX / Math.max(1, nx - 1);
  const cellWorldZ = depthZ / Math.max(1, ny - 1);
  const maxArrowLen = Math.min(cellWorldX * stepX, cellWorldZ * stepY) * 0.85;

  const verts: number[] = [];

  for (let j = Math.floor(stepY / 2); j < ny; j += stepY) {
    for (let i = Math.floor(stepX / 2); i < nx; i += stepX) {
      const idx = j * nx + i;
      if (!isCellWet(idx, staticMask, wetMask)) continue;
      const u = uField[idx];
      const v = vField[idx];
      if (!Number.isFinite(u) || !Number.isFinite(v)) continue;
      const sp = Math.hypot(u, v);
      if (sp < maxSpeed * 0.025) continue;

      const frac = Math.min(1, sp / maxSpeed);
      const len = maxArrowLen * (0.22 + 0.78 * frac);
      // World direction: +u -> +X, +v -> -Z
      const dirX = u / sp;
      const dirZ = -v / sp;

      const [x0, z0] = gridToWorldXZ(i, j, nx, ny, widthX, depthZ);
      const y0 = surfaceY[idx] + yOffset;

      const x1 = x0 + dirX * len;
      const z1 = z0 + dirZ * len;
      const tipGx = i + (dirX * len) / Math.max(1e-6, cellWorldX);
      const tipGy = j - (dirZ * len) / Math.max(1e-6, cellWorldZ);
      const y1 = sampleGridBilinear(surfaceY, nx, ny, tipGx, tipGy) + yOffset;

      // Shaft
      verts.push(x0, y0, z0, x1, y1, z1);

      // Arrowhead wings (in horizontal tangent plane at tip height)
      const headLen = len * 0.3;
      const perpX = -dirZ;
      const perpZ = dirX;
      const wx1 = x1 - dirX * headLen + perpX * (headLen * 0.55);
      const wz1 = z1 - dirZ * headLen + perpZ * (headLen * 0.55);
      const wx2 = x1 - dirX * headLen - perpX * (headLen * 0.55);
      const wz2 = z1 - dirZ * headLen - perpZ * (headLen * 0.55);

      verts.push(x1, y1, z1, wx1, y1, wz1);
      verts.push(x1, y1, z1, wx2, y1, wz2);
    }
  }

  return new Float32Array(verts);
}

/**
 * Build flat `Float32Array` line-segment vertex triplets `[x0,y0,z0, x1,y1,z1, ...]`
 * representing RK2 streamlines draped smoothly onto `surfaceY + yOffset`.
 */
export function build3DStreamlineSegments(
  input: VectorField3DInput,
  seedCount = 11,
  stepsPerDirection = 16,
): Float32Array {
  const { nx, ny, widthX, depthZ, surfaceY, uField, vField, staticMask, wetMask, yOffset = 0.055 } =
    input;
  const count = nx * ny;
  if (
    nx < 2 ||
    ny < 2 ||
    surfaceY.length !== count ||
    uField.length !== count ||
    vField.length !== count
  ) {
    return new Float32Array(0);
  }

  let maxSpeed = 0;
  for (let idx = 0; idx < count; idx++) {
    if (!isCellWet(idx, staticMask, wetMask)) continue;
    const sp = Math.hypot(uField[idx], vField[idx]);
    if (Number.isFinite(sp) && sp > maxSpeed) maxSpeed = sp;
  }
  if (maxSpeed < 1e-12) return new Float32Array(0);

  const verts: number[] = [];
  const stepCells = 0.65;
  const seedRows = Math.max(4, Math.round((seedCount * depthZ) / Math.max(1e-6, widthX)));

  const trace = (startGx: number, startGy: number, sign: 1 | -1) => {
    let gx = startGx;
    let gy = startGy;
    for (let s = 0; s < stepsPerDirection; s++) {
      const i0 = Math.round(gx);
      const j0 = Math.round(gy);
      if (i0 < 0 || i0 >= nx || j0 < 0 || j0 >= ny) break;
      if (!isCellWet(j0 * nx + i0, staticMask, wetMask)) break;

      const u1 = sampleGridBilinear(uField, nx, ny, gx, gy);
      const v1 = sampleGridBilinear(vField, nx, ny, gx, gy);
      const sp1 = Math.hypot(u1, v1);
      if (!Number.isFinite(sp1) || sp1 < maxSpeed * 0.02) break;

      // RK2 midpoint in normalized grid-index space
      const dx1 = (sign * (u1 / sp1)) * stepCells;
      const dy1 = (sign * (v1 / sp1)) * stepCells;
      const midGx = gx + 0.5 * dx1;
      const midGy = gy + 0.5 * dy1;
      if (midGx < 0 || midGx > nx - 1 || midGy < 0 || midGy > ny - 1) break;

      const u2 = sampleGridBilinear(uField, nx, ny, midGx, midGy);
      const v2 = sampleGridBilinear(vField, nx, ny, midGx, midGy);
      const sp2 = Math.hypot(u2, v2);
      if (!Number.isFinite(sp2) || sp2 < maxSpeed * 0.02) break;

      const nextGx = gx + (sign * (u2 / sp2)) * stepCells;
      const nextGy = gy + (sign * (v2 / sp2)) * stepCells;
      if (nextGx < 0 || nextGx > nx - 1 || nextGy < 0 || nextGy > ny - 1) break;

      const ni = Math.round(nextGx);
      const nj = Math.round(nextGy);
      if (!isCellWet(nj * nx + ni, staticMask, wetMask)) break;

      const [x0, z0] = gridToWorldXZ(gx, gy, nx, ny, widthX, depthZ);
      const y0 = sampleGridBilinear(surfaceY, nx, ny, gx, gy) + yOffset;
      const [x1, z1] = gridToWorldXZ(nextGx, nextGy, nx, ny, widthX, depthZ);
      const y1 = sampleGridBilinear(surfaceY, nx, ny, nextGx, nextGy) + yOffset;

      verts.push(x0, y0, z0, x1, y1, z1);
      gx = nextGx;
      gy = nextGy;
    }
  };

  for (let r = 0; r < seedRows; r++) {
    const gy = ((r + 0.5) / seedRows) * (ny - 1);
    for (let c = 0; c < seedCount; c++) {
      const gx = ((c + 0.5) / seedCount) * (nx - 1);
      trace(gx, gy, 1);
      trace(gx, gy, -1);
    }
  }

  return new Float32Array(verts);
}

export interface VolumeVector3DInput {
  nx: number;
  ny: number;
  nz: number;
  widthX: number;
  depthZ: number;
  bathymetry: Float32Array;
  bedScale: number;
  uVol: Float32Array;
  vVol: Float32Array;
  wVol: Float32Array;
  staticMask: Uint8Array;
  /** Which vertical layers `k in [0..nz-1]` to seed arrows/streamlines on. */
  layerIndices: number[];
  /** Exaggeration applied to vertical velocity `w` relative to horizontal `(u, v)`. */
  wVerticalBoost?: number;
}

function sampleVolumeTrilinear(
  vol: Float32Array,
  nx: number,
  ny: number,
  nz: number,
  gx: number,
  gy: number,
  gk: number,
): number {
  const nt = nx * ny;
  const cx = Math.max(0, Math.min(nx - 1.0001, gx));
  const cy = Math.max(0, Math.min(ny - 1.0001, gy));
  const ck = Math.max(0, Math.min(nz - 1.0001, gk));
  const i0 = Math.floor(cx);
  const j0 = Math.floor(cy);
  const k0 = Math.floor(ck);
  const i1 = Math.min(nx - 1, i0 + 1);
  const j1 = Math.min(ny - 1, j0 + 1);
  const k1 = Math.min(nz - 1, k0 + 1);
  const fx = cx - i0;
  const fy = cy - j0;
  const fk = ck - k0;

  const sampleLayer = (k: number) => {
    const off = k * nt;
    const v00 = vol[off + j0 * nx + i0];
    const v10 = vol[off + j0 * nx + i1];
    const v01 = vol[off + j1 * nx + i0];
    const v11 = vol[off + j1 * nx + i1];
    const s =
      (Number.isFinite(v00) ? v00 : 0) * (1 - fx) * (1 - fy) +
      (Number.isFinite(v10) ? v10 : 0) * fx * (1 - fy) +
      (Number.isFinite(v01) ? v01 : 0) * (1 - fx) * fy +
      (Number.isFinite(v11) ? v11 : 0) * fx * fy;
    return s;
  };
  return sampleLayer(k0) * (1 - fk) + sampleLayer(k1) * fk;
}

function volumeGridToWorldXYZ(
  gx: number,
  gy: number,
  gk: number,
  nx: number,
  ny: number,
  nz: number,
  widthX: number,
  depthZ: number,
  bathymetry: Float32Array,
  bedScale: number,
): [number, number, number] {
  const [wx, wz] = gridToWorldXZ(gx, gy, nx, ny, widthX, depthZ);
  const dVal =
    bathymetry.length === nx * ny ? sampleGridBilinear(bathymetry, nx, ny, gx, gy) : 80;
  const yBed = -Math.max(1, Number.isFinite(dVal) ? dVal : 80) * bedScale;
  const fracK = nz > 1 ? Math.max(0, Math.min(1, gk / (nz - 1))) : 0.5;
  const wy = yBed + fracK * (0 - yBed);
  return [wx, wy, wz];
}

/**
 * Build 3D volumetric velocity quiver arrows `(u, v, w)` across one or more selected vertical layers `k`.
 */
export function build3DVolumeQuiverSegments(
  input: VolumeVector3DInput,
  targetDensity = 13,
): Float32Array {
  const {
    nx,
    ny,
    nz,
    widthX,
    depthZ,
    bathymetry,
    bedScale,
    uVol,
    vVol,
    wVol,
    staticMask,
    layerIndices,
    wVerticalBoost = 25,
  } = input;
  const nt = nx * ny;
  if (
    nx < 2 ||
    ny < 2 ||
    nz < 1 ||
    layerIndices.length === 0 ||
    uVol.length < nz * nt ||
    vVol.length < nz * nt
  ) {
    return new Float32Array(0);
  }

  let maxSpeed = 0;
  for (const rawK of layerIndices) {
    const k = Math.max(0, Math.min(nz - 1, Math.round(rawK)));
    const off = k * nt;
    for (let it = 0; it < nt; it++) {
      if (staticMask.length > it && staticMask[it] === 0) continue;
      const u = uVol[off + it];
      const v = vVol[off + it];
      if (!Number.isFinite(u) || !Number.isFinite(v)) continue;
      const sp = Math.hypot(u, v);
      if (sp > maxSpeed) maxSpeed = sp;
    }
  }
  if (maxSpeed < 1e-12) return new Float32Array(0);

  const stepX = Math.max(1, Math.round(nx / targetDensity));
  const stepY = Math.max(
    1,
    Math.round(ny / Math.max(5, Math.round((targetDensity * depthZ) / Math.max(1e-6, widthX)))),
  );
  const cellWorldX = widthX / Math.max(1, nx - 1);
  const cellWorldZ = depthZ / Math.max(1, ny - 1);
  const maxArrowLen = Math.min(cellWorldX * stepX, cellWorldZ * stepY) * 0.82;

  const verts: number[] = [];
  for (const rawK of layerIndices) {
    const k = Math.max(0, Math.min(nz - 1, Math.round(rawK)));
    const off = k * nt;
    for (let j = Math.floor(stepY / 2); j < ny; j += stepY) {
      for (let i = Math.floor(stepX / 2); i < nx; i += stepX) {
        const it = j * nx + i;
        if (staticMask.length > it && staticMask[it] === 0) continue;
        const u = uVol[off + it];
        const v = vVol[off + it];
        const w = wVol.length >= nz * nt ? wVol[off + it] : 0;
        if (!Number.isFinite(u) || !Number.isFinite(v)) continue;
        const wScaled = Number.isFinite(w) ? w * wVerticalBoost : 0;
        const sp3 = Math.hypot(u, v, wScaled);
        if (sp3 < maxSpeed * 0.025) continue;

        const frac = Math.min(1, Math.hypot(u, v) / maxSpeed);
        const len = maxArrowLen * (0.24 + 0.76 * frac);
        const dirX = u / sp3;
        const dirY = wScaled / sp3;
        const dirZ = -v / sp3;

        const [x0, y0, z0] = volumeGridToWorldXYZ(i, j, k, nx, ny, nz, widthX, depthZ, bathymetry, bedScale);
        const x1 = x0 + dirX * len;
        const y1 = y0 + dirY * len * 0.45;
        const z1 = z0 + dirZ * len;

        verts.push(x0, y0, z0, x1, y1, z1);

        const headLen = len * 0.3;
        const hNorm = Math.max(1e-6, Math.hypot(dirX, dirZ));
        const perpX = -dirZ / hNorm;
        const perpZ = dirX / hNorm;
        const bx = x1 - dirX * headLen;
        const by = y1 - dirY * headLen * 0.45;
        const bz = z1 - dirZ * headLen;
        verts.push(x1, y1, z1, bx + perpX * headLen * 0.52, by, bz + perpZ * headLen * 0.52);
        verts.push(x1, y1, z1, bx - perpX * headLen * 0.52, by, bz - perpZ * headLen * 0.52);
      }
    }
  }
  return new Float32Array(verts);
}

/**
 * Build true 3D RK2 streamlines integrating through `(u, v, w)` in 3D grid space `(gx, gy, gk)`,
 * seeded across the requested vertical layer indices `layerIndices`.
 */
export function build3DVolumeStreamlineSegments(
  input: VolumeVector3DInput,
  seedCount = 9,
  stepsPerDirection = 16,
): Float32Array {
  const {
    nx,
    ny,
    nz,
    widthX,
    depthZ,
    bathymetry,
    bedScale,
    uVol,
    vVol,
    wVol,
    staticMask,
    layerIndices,
    wVerticalBoost = 25,
  } = input;
  const nt = nx * ny;
  if (
    nx < 2 ||
    ny < 2 ||
    nz < 1 ||
    layerIndices.length === 0 ||
    uVol.length < nz * nt ||
    vVol.length < nz * nt
  ) {
    return new Float32Array(0);
  }

  let maxSpeed = 0;
  for (let idx = 0; idx < nz * nt; idx++) {
    const u = uVol[idx];
    const v = vVol[idx];
    if (!Number.isFinite(u) || !Number.isFinite(v)) continue;
    const sp = Math.hypot(u, v);
    if (sp > maxSpeed) maxSpeed = sp;
  }
  if (maxSpeed < 1e-12) return new Float32Array(0);

  const verts: number[] = [];
  const stepCells = 0.65;
  const seedRows = Math.max(4, Math.round((seedCount * depthZ) / Math.max(1e-6, widthX)));
  const kStepRatio = nz > 1 ? 0.35 : 0;

  const trace = (startGx: number, startGy: number, startGk: number, sign: 1 | -1) => {
    let gx = startGx;
    let gy = startGy;
    let gk = startGk;
    for (let s = 0; s < stepsPerDirection; s++) {
      const i0 = Math.round(gx);
      const j0 = Math.round(gy);
      if (i0 < 0 || i0 >= nx || j0 < 0 || j0 >= ny) break;
      if (staticMask.length > j0 * nx + i0 && staticMask[j0 * nx + i0] === 0) break;

      const u1 = sampleVolumeTrilinear(uVol, nx, ny, nz, gx, gy, gk);
      const v1 = sampleVolumeTrilinear(vVol, nx, ny, nz, gx, gy, gk);
      const w1 = (wVol.length >= nz * nt ? sampleVolumeTrilinear(wVol, nx, ny, nz, gx, gy, gk) : 0) * wVerticalBoost;
      const sp1 = Math.hypot(u1, v1, w1);
      if (!Number.isFinite(sp1) || sp1 < maxSpeed * 0.02) break;

      const midGx = gx + 0.5 * sign * (u1 / sp1) * stepCells;
      const midGy = gy + 0.5 * sign * (v1 / sp1) * stepCells;
      const midGk = Math.max(0, Math.min(nz - 1, gk + 0.5 * sign * (w1 / sp1) * stepCells * kStepRatio));
      if (midGx < 0 || midGx > nx - 1 || midGy < 0 || midGy > ny - 1) break;

      const u2 = sampleVolumeTrilinear(uVol, nx, ny, nz, midGx, midGy, midGk);
      const v2 = sampleVolumeTrilinear(vVol, nx, ny, nz, midGx, midGy, midGk);
      const w2 = (wVol.length >= nz * nt ? sampleVolumeTrilinear(wVol, nx, ny, nz, midGx, midGy, midGk) : 0) * wVerticalBoost;
      const sp2 = Math.hypot(u2, v2, w2);
      if (!Number.isFinite(sp2) || sp2 < maxSpeed * 0.02) break;

      const nextGx = gx + sign * (u2 / sp2) * stepCells;
      const nextGy = gy + sign * (v2 / sp2) * stepCells;
      const nextGk = Math.max(0, Math.min(nz - 1, gk + sign * (w2 / sp2) * stepCells * kStepRatio));
      if (nextGx < 0 || nextGx > nx - 1 || nextGy < 0 || nextGy > ny - 1) break;

      const ni = Math.round(nextGx);
      const nj = Math.round(nextGy);
      if (staticMask.length > nj * nx + ni && staticMask[nj * nx + ni] === 0) break;

      const [x0, y0, z0] = volumeGridToWorldXYZ(gx, gy, gk, nx, ny, nz, widthX, depthZ, bathymetry, bedScale);
      const [x1, y1, z1] = volumeGridToWorldXYZ(nextGx, nextGy, nextGk, nx, ny, nz, widthX, depthZ, bathymetry, bedScale);
      verts.push(x0, y0, z0, x1, y1, z1);

      gx = nextGx;
      gy = nextGy;
      gk = nextGk;
    }
  };

  for (const rawK of layerIndices) {
    const gk = Math.max(0, Math.min(nz - 1, rawK));
    for (let r = 0; r < seedRows; r++) {
      const gy = ((r + 0.5) / seedRows) * (ny - 1);
      for (let c = 0; c < seedCount; c++) {
        const gx = ((c + 0.5) / seedCount) * (nx - 1);
        trace(gx, gy, gk, 1);
        trace(gx, gy, gk, -1);
      }
    }
  }

  return new Float32Array(verts);
}
