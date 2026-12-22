import * as THREE from 'three';
import type { PlanetaryConfigV4 } from '../../contracts';
import { NATURAL_EARTH_110M_LAND } from './naturalEarth110mData';

/**
 * Genuine public-domain Natural Earth 110m Land polygons (`ne_110m_land.geojson`, 127 polygons,
 * 4,943 vertices at 0.1° resolution). Used for crisp publication-grade Earth cartography across
 * both 2D equirectangular maps (`Map2DViewport`) and the 3D Planetary Globe (`Globe3DViewport`,
 * WebGL Three.js and CPU Canvas2D fallback).
 */
export const EARTH_LAND_POLYGONS: readonly (readonly [number, number][])[] =
  NATURAL_EARTH_110M_LAND;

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
 * Draw crisp Natural Earth 110m continental & island land polygons onto a 2D equirectangular
 * map canvas (`lon in [-180°, 180°]`, `lat in [-90°, 90°]`).
 */
export function drawEarthLandPolygons2D(
  ctx: CanvasRenderingContext2D,
  width: number,
  height: number,
  options: { fillLand: boolean; strokeColor?: string; lineWidth?: number },
): void {
  const toX = (lon: number) => ((lon + 180) / 360) * width;
  const toY = (lat: number) => ((90 - lat) / 180) * height;

  ctx.save();
  ctx.lineJoin = 'round';
  ctx.lineCap = 'round';

  for (let pIdx = 0; pIdx < EARTH_LAND_POLYGONS.length; pIdx += 1) {
    const poly = EARTH_LAND_POLYGONS[pIdx];
    if (poly.length < 3) continue;

    // Detect Antarctica ring (all latitudes < -60°)
    const isAntarctica = poly[0][1] < -60 && poly[Math.floor(poly.length / 2)][1] < -60;

    if (options.fillLand) {
      ctx.beginPath();
      ctx.moveTo(toX(poly[0][0]), toY(poly[0][1]));
      for (let k = 1; k < poly.length; k += 1) {
        ctx.lineTo(toX(poly[k][0]), toY(poly[k][1]));
      }
      ctx.closePath();
      ctx.fillStyle = isAntarctica
        ? 'rgba(203, 213, 225, 0.88)'
        : 'rgba(44, 65, 52, 0.94)';
      ctx.fill();
    }

    // Stroke perimeter while breaking across any anti-meridian jump (|dLon| > 180°)
    ctx.beginPath();
    ctx.moveTo(toX(poly[0][0]), toY(poly[0][1]));
    for (let k = 1; k <= poly.length; k += 1) {
      const prev = poly[k - 1];
      const cur = poly[k % poly.length];
      if (Math.abs(cur[0] - prev[0]) > 180 || (isAntarctica && Math.abs(cur[1] + 90) < 0.2 && Math.abs(prev[1] + 90) < 0.2)) {
        ctx.moveTo(toX(cur[0]), toY(cur[1]));
      } else {
        ctx.lineTo(toX(cur[0]), toY(cur[1]));
      }
    }
    ctx.strokeStyle =
      options.strokeColor ??
      (options.fillLand ? 'rgba(241, 245, 249, 0.86)' : 'rgba(248, 250, 252, 0.78)');
    ctx.lineWidth = options.lineWidth ?? (options.fillLand ? 1.15 : 1.0);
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
    const nEdges = poly.length;
    for (let k = 0; k < nEdges; k += 1) {
      const a = poly[k];
      const b = poly[(k + 1) % nEdges];
      // Skip artificial south-pole closure edges along lat = -90°
      if (a[1] <= -89.5 && b[1] <= -89.5) continue;
      // Shortest longitude delta across the ±180° antimeridian
      let dLon = b[0] - a[0];
      if (dLon > 180) dLon -= 360;
      if (dLon < -180) dLon += 360;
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
 * Build a Three.js `BufferGeometry` for `THREE.LineSegments` representing crisp Natural Earth 110m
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
 * Draw crisp Natural Earth 110m continental coastline polygons onto the Canvas2D orthographic 3D globe.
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
  ctx.strokeStyle = 'rgba(248, 250, 252, 0.84)';
  ctx.lineWidth = 1.1;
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
