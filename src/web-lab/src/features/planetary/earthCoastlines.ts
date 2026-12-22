import * as THREE from 'three';
import type { PlanetaryConfigV4 } from '../../contracts';

/**
 * Closed continental & major island land polygons in `(lonDeg, latDeg)` coordinates.
 * Used to render crisp, recognizable Earth land polygons and coastlines across both
 * 2D equirectangular maps (`Map2DViewport`) and the 3D Planetary Globe (`Globe3DViewport`,
 * both WebGL Three.js and Canvas2D fallback).
 */
export const EARTH_LAND_POLYGONS: readonly (readonly [number, number][])[] = [
  // North & Central America
  [
    [-168, 66], [-162, 70], [-141, 70], [-125, 70], [-110, 69], [-95, 70],
    [-82, 66], [-78, 62], [-79, 55], [-82, 52], [-78, 56], [-72, 61],
    [-64, 59], [-56, 52], [-53, 47], [-60, 46], [-66, 44], [-70, 42],
    [-75, 36], [-80, 32], [-80, 25], [-82, 26], [-84, 30], [-90, 29],
    [-97, 26], [-96, 19], [-91, 19], [-87, 21], [-88, 16], [-83, 15],
    [-83, 10], [-78, 8], [-82, 8], [-86, 11], [-92, 15], [-100, 17],
    [-105, 20], [-109, 24], [-113, 29], [-110, 24], [-115, 29], [-117, 33],
    [-122, 37], [-124, 42], [-125, 49], [-131, 54], [-139, 59], [-149, 60],
    [-156, 57], [-162, 55], [-166, 60], [-163, 63], [-166, 65],
  ],
  // Baffin / Canadian Arctic Island
  [
    [-82, 73], [-72, 71], [-63, 66], [-68, 63], [-77, 65], [-85, 70],
  ],
  // Greenland
  [
    [-44, 60], [-36, 66], [-22, 70], [-18, 76], [-20, 82], [-42, 83],
    [-62, 81], [-72, 77], [-56, 70], [-52, 64],
  ],
  // Cuba
  [
    [-85, 22], [-80, 23], [-74, 20], [-77, 20], [-82, 22],
  ],
  // South America
  [
    [-78, 9], [-72, 11], [-62, 10], [-52, 4], [-49, 0], [-41, -3],
    [-35, -6], [-35, -10], [-39, -18], [-42, -23], [-48, -26], [-53, -34],
    [-58, -38], [-65, -42], [-66, -47], [-68, -54], [-73, -53], [-74, -46],
    [-72, -37], [-71, -24], [-71, -18], [-77, -12], [-81, -5], [-79, 2],
  ],
  // Eurasia (Europe + Asia)
  [
    [-9, 37], [-9, 43], [-2, 44], [-5, 48], [2, 51], [8, 54],
    [10, 57], [5, 61], [11, 65], [18, 69], [28, 71], [40, 68],
    [44, 66], [58, 69], [72, 72], [90, 74], [108, 77], [128, 73],
    [148, 72], [170, 69], [179, 66], [170, 60], [162, 56], [156, 51],
    [160, 58], [148, 59], [140, 54], [136, 44], [129, 35], [126, 38],
    [122, 40], [118, 39], [122, 37], [120, 32], [122, 28], [117, 23],
    [110, 20], [106, 20], [109, 13], [105, 9], [100, 13], [103, 2],
    [100, 6], [97, 16], [92, 22], [87, 21], [80, 13], [77, 8],
    [73, 19], [68, 23], [60, 25], [56, 27], [49, 30], [51, 25],
    [59, 22], [53, 16], [44, 13], [39, 21], [35, 29], [35, 36],
    [27, 37], [26, 40], [23, 38], [20, 40], [14, 45], [16, 40],
    [12, 42], [9, 44], [4, 43], [-1, 37], [-6, 36],
  ],
  // Great Britain & Ireland
  [
    [-5, 50], [1, 51], [1, 53], [-2, 56], [-5, 58], [-6, 56], [-4, 53],
  ],
  [
    [-10, 52], [-6, 52], [-6, 55], [-9, 54],
  ],
  // Iceland
  [
    [-24, 64], [-14, 64], [-15, 66], [-23, 66],
  ],
  // Africa
  [
    [-17, 15], [-16, 21], [-10, 32], [-6, 36], [3, 37], [10, 37],
    [12, 33], [20, 32], [32, 31], [35, 25], [40, 16], [44, 12],
    [51, 11], [48, 5], [41, -2], [40, -11], [35, -20], [33, -26],
    [28, -33], [19, -35], [15, -26], [12, -16], [12, -6], [9, 4],
    [2, 6], [-8, 5], [-14, 10],
  ],
  // Madagascar
  [
    [44, -25], [47, -25], [50, -13], [46, -16],
  ],
  // Sri Lanka
  [
    [80, 6], [82, 7], [81, 10], [80, 9],
  ],
  // Japan (Honshu + Hokkaido simplified)
  [
    [131, 33], [136, 34], [141, 36], [141, 41], [145, 44], [141, 44],
    [139, 39], [134, 35],
  ],
  // Sumatra, Java, Borneo, New Guinea
  [
    [95, 5], [100, 1], [106, -6], [103, -5], [98, 1],
  ],
  [
    [106, -6], [114, -8], [114, -9], [106, -7],
  ],
  [
    [109, 1], [117, 6], [119, 1], [115, -3], [110, -2],
  ],
  [
    [131, -2], [141, -3], [150, -10], [143, -9], [136, -5],
  ],
  // Australia
  [
    [114, -22], [122, -17], [131, -12], [136, -15], [142, -11], [146, -19],
    [153, -27], [150, -37], [141, -38], [135, -34], [124, -33], [115, -34],
    [113, -26],
  ],
  // New Zealand
  [
    [167, -46], [171, -44], [174, -41], [178, -37], [174, -35], [172, -40],
    [168, -44],
  ],
  // Antarctica (closed ring along south pole edge for 2D & 3D)
  [
    [-180, -72], [-150, -75], [-120, -73], [-90, -72], [-63, -64], [-56, -64],
    [-60, -72], [-30, -75], [0, -70], [30, -69], [60, -67], [90, -66],
    [120, -67], [150, -68], [170, -72], [180, -72],
  ],
];

/** Returns true if the planetary scenario represents Earth (not Jupiter or an exoplanet). */
export function isEarthPlanetaryScenario(planetary?: PlanetaryConfigV4): boolean {
  if (!planetary?.enabled) return false;
  const p = (planetary.preset ?? '').toLowerCase();
  if (p.includes('jupiter') || p.includes('exoplanet') || p.includes('tidally_locked')) {
    return false;
  }
  return true;
}

/**
 * Draw crisp Earth continental land polygons onto a 2D equirectangular map canvas
 * (`lon in [-180°, 180°]`, `lat in [-90°, 90°]`).
 */
export function drawEarthLandPolygons2D(
  ctx: CanvasRenderingContext2D,
  width: number,
  height: number,
  options: { fillLand: boolean },
): void {
  const toX = (lon: number) => ((lon + 180) / 360) * width;
  const toY = (lat: number) => ((90 - lat) / 180) * height;

  ctx.save();
  for (let pIdx = 0; pIdx < EARTH_LAND_POLYGONS.length; pIdx += 1) {
    const poly = EARTH_LAND_POLYGONS[pIdx];
    if (poly.length < 3) continue;
    const isAntarctica = pIdx === EARTH_LAND_POLYGONS.length - 1;

    ctx.beginPath();
    ctx.moveTo(toX(poly[0][0]), toY(poly[0][1]));
    for (let k = 1; k < poly.length; k += 1) {
      ctx.lineTo(toX(poly[k][0]), toY(poly[k][1]));
    }
    if (isAntarctica) {
      // Close Antarctica smoothly along the bottom (-90°S) edge of the equirectangular map
      ctx.lineTo(width, height);
      ctx.lineTo(0, height);
      ctx.closePath();
    } else {
      ctx.closePath();
    }

    if (options.fillLand) {
      ctx.fillStyle = isAntarctica
        ? 'rgba(203, 213, 225, 0.34)'
        : 'rgba(51, 74, 59, 0.36)';
      ctx.fill();
    }
    ctx.strokeStyle = options.fillLand
      ? 'rgba(241, 245, 249, 0.82)'
      : 'rgba(248, 250, 252, 0.72)';
    ctx.lineWidth = options.fillLand ? 1.25 : 1.05;
    ctx.lineJoin = 'round';
    ctx.stroke();
  }
  ctx.restore();
}

/** Subdivided unit-sphere coastline segments `[x0, y0, z0, x1, y1, z1]` in planetary XYZ coords. */
let cachedUnitSegments: Float32Array | null = null;

function getUnitSphereCoastSegments(): Float32Array {
  if (cachedUnitSegments) return cachedUnitSegments;
  const segs: number[] = [];
  const toXYZ = (lonDeg: number, latDeg: number): [number, number, number] => {
    const lon = (lonDeg * Math.PI) / 180;
    const lat = (latDeg * Math.PI) / 180;
    const clat = Math.cos(lat);
    return [clat * Math.cos(lon), clat * Math.sin(lon), Math.sin(lat)];
  };

  for (let pIdx = 0; pIdx < EARTH_LAND_POLYGONS.length; pIdx += 1) {
    const poly = EARTH_LAND_POLYGONS[pIdx];
    const isAntarctica = pIdx === EARTH_LAND_POLYGONS.length - 1;
    const nEdges = isAntarctica ? poly.length - 1 : poly.length;
    for (let k = 0; k < nEdges; k += 1) {
      const a = poly[k];
      const b = poly[(k + 1) % poly.length];
      const dLon = b[0] - a[0];
      const dLat = b[1] - a[1];
      const steps = Math.max(1, Math.ceil(Math.hypot(dLon, dLat) / 3.0));
      let prev = toXYZ(a[0], a[1]);
      for (let s = 1; s <= steps; s += 1) {
        const t = s / steps;
        const cur = toXYZ(a[0] + dLon * t, a[1] + dLat * t);
        segs.push(prev[0], prev[1], prev[2], cur[0], cur[1], cur[2]);
        prev = cur;
      }
    }
  }
  cachedUnitSegments = new Float32Array(segs);
  return cachedUnitSegments;
}

/**
 * Build a Three.js `BufferGeometry` for `THREE.LineSegments` representing crisp Earth
 * continental coastline polygons lifted slightly above the unit sphere (`radius = 1.005`).
 */
export function buildEarthCoastlineGeometry3D(radius = 1.005): THREE.BufferGeometry {
  const unit = getUnitSphereCoastSegments();
  const pos = new Float32Array(unit.length);
  for (let i = 0; i < unit.length; i += 3) {
    const gx = unit[i];
    const gy = unit[i + 1];
    const gz = unit[i + 2];
    // Proper SO(3) map matching `panelXiEtaToThreeXYZ`: planetary (gx, gy, gz) -> Three.js (gx, gz, -gy)
    pos[i] = gx * radius;
    pos[i + 1] = gz * radius;
    pos[i + 2] = -gy * radius;
  }
  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  return geom;
}

/**
 * Draw crisp Earth continental coastline polygons onto the Canvas2D orthographic 3D globe.
 */
export function drawEarthCoastlinesCanvas2D(
  ctx: CanvasRenderingContext2D,
  cx: number,
  cy: number,
  rad: number,
  lon0Rad: number,
  lat0Rad: number,
): void {
  const unit = getUnitSphereCoastSegments();
  const clon0 = Math.cos(lon0Rad);
  const slon0 = Math.sin(lon0Rad);
  const clat0 = Math.cos(lat0Rad);
  const slat0 = Math.sin(lat0Rad);

  const fx = clat0 * clon0;
  const fy = clat0 * slon0;
  const fz = slat0;
  const rx = -slon0;
  const ry = clon0;
  const rz = 0;
  const ux = -slat0 * clon0;
  const uy = -slat0 * slon0;
  const uz = clat0;

  ctx.save();
  ctx.strokeStyle = 'rgba(248, 250, 252, 0.78)';
  ctx.lineWidth = 1.15;
  ctx.beginPath();
  for (let i = 0; i < unit.length; i += 6) {
    const x0 = unit[i];
    const y0 = unit[i + 1];
    const z0 = unit[i + 2];
    const x1 = unit[i + 3];
    const y1 = unit[i + 4];
    const z1 = unit[i + 5];

    const nz0 = x0 * fx + y0 * fy + z0 * fz;
    const nz1 = x1 * fx + y1 * fy + z1 * fz;
    if (nz0 <= 0.02 || nz1 <= 0.02) continue;

    const nx0 = x0 * rx + y0 * ry + z0 * rz;
    const ny0 = x0 * ux + y0 * uy + z0 * uz;
    const nx1 = x1 * rx + y1 * ry + z1 * rz;
    const ny1 = x1 * ux + y1 * uy + z1 * uz;

    ctx.moveTo(cx + nx0 * rad, cy - ny0 * rad);
    ctx.lineTo(cx + nx1 * rad, cy - ny1 * rad);
  }
  ctx.stroke();
  ctx.restore();
}
