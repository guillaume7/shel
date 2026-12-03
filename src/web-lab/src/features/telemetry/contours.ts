/**
 * Lightweight Marching Squares isoline generator for crisp bathymetry contours
 * (including a distinct shoreline d = 0 contour).
 */

export interface ContourSegment {
  x0: number; // grid cell coordinate in [0, nx - 1]
  y0: number; // grid cell coordinate in [0, ny - 1]
  x1: number;
  y1: number;
}

export interface ContourLevel {
  level: number;
  isShoreline: boolean;
  segments: ContourSegment[];
}

function interpEdge(v0: number, v1: number, level: number): number {
  const denom = v1 - v0;
  if (Math.abs(denom) < 1e-12) return 0.5;
  return Math.max(0, Math.min(1, (level - v0) / denom));
}

// Marching squares lookup: edges 0=bottom(0-1), 1=right(1-2), 2=top(2-3), 3=left(3-0)
// Corners: 0=(i,j), 1=(i+1,j), 2=(i+1,j+1), 3=(i,j+1)
const MS_TABLE: number[][][] = [
  [], // 0
  [[3, 0]], // 1
  [[0, 1]], // 2
  [[3, 1]], // 3
  [[1, 2]], // 4
  [[3, 2], [0, 1]], // 5
  [[0, 2]], // 6
  [[3, 2]], // 7
  [[2, 3]], // 8
  [[2, 0]], // 9
  [[0, 3], [1, 2]], // 10
  [[1, 2]], // 11
  [[1, 3]], // 12
  [[1, 0]], // 13
  [[0, 3]], // 14
  [], // 15
];

export function extractBathymetryContours(
  bathymetry: Float32Array,
  nx: number,
  ny: number,
  numLevels = 7,
): ContourLevel[] {
  if (nx < 2 || ny < 2 || bathymetry.length < nx * ny) return [];

  let minD = Infinity;
  let maxD = -Infinity;
  for (let i = 0; i < bathymetry.length; i++) {
    const v = bathymetry[i];
    if (!Number.isFinite(v) || v <= -90) continue; // skip -99 static land sentinel
    if (v < minD) minD = v;
    if (v > maxD) maxD = v;
  }

  if (!Number.isFinite(minD) || !Number.isFinite(maxD) || maxD - minD < 1e-3) {
    return [];
  }

  const levels: number[] = [];
  const step = (maxD - minD) / (numLevels + 1);
  for (let k = 1; k <= numLevels; k++) {
    levels.push(minD + k * step);
  }
  if (minD < 0 && maxD > 0 && !levels.some((lv) => Math.abs(lv) < step * 0.25)) {
    levels.push(0);
  }
  levels.sort((a, b) => a - b);

  const results: ContourLevel[] = [];

  for (const level of levels) {
    const segments: ContourSegment[] = [];
    for (let j = 0; j < ny - 1; j++) {
      for (let i = 0; i < nx - 1; i++) {
        const v0 = bathymetry[j * nx + i];
        const v1 = bathymetry[j * nx + (i + 1)];
        const v2 = bathymetry[(j + 1) * nx + (i + 1)];
        const v3 = bathymetry[(j + 1) * nx + i];

        let code = 0;
        if (v0 >= level) code |= 1;
        if (v1 >= level) code |= 2;
        if (v2 >= level) code |= 4;
        if (v3 >= level) code |= 8;

        const pairs = MS_TABLE[code];
        if (pairs.length === 0) continue;

        const edgePoint = (edge: number): [number, number] => {
          switch (edge) {
            case 0:
              return [i + interpEdge(v0, v1, level), j];
            case 1:
              return [i + 1, j + interpEdge(v1, v2, level)];
            case 2:
              return [i + 1 - interpEdge(v2, v3, level), j + 1];
            default:
              return [i, j + 1 - interpEdge(v3, v0, level)];
          }
        };

        for (const [eA, eB] of pairs) {
          const [x0, y0] = edgePoint(eA);
          const [x1, y1] = edgePoint(eB);
          segments.push({ x0, y0, x1, y1 });
        }
      }
    }

    if (segments.length > 0) {
      results.push({
        level,
        isShoreline: Math.abs(level) < 1e-6,
        segments,
      });
    }
  }

  return results;
}
