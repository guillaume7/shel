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
