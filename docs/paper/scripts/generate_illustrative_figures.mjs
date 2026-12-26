#!/usr/bin/env node
/**
 * Generate publication-grade illustrative vector SVG figures for Track 1 & Track 2:
 *   1. fig0_iberian_bathymetry_vcoords.svg — Real Tagus, Gibraltar & Nazaré bathymetry maps +
 *      side-by-side σ, lopped z-level (hFacMin), and MOHID hybrid sigma_top vertical-coordinate schematics.
 *   2. fig0_shel_architecture_cubedsphere.svg — SHEL v5.4 Rust/WASM+WebGPU architecture diagram +
 *      equiangular gnomonic cubed-sphere (C_N × 6) 12-edge flux-matching topology.
 */
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(__dirname, '../../..');
const bathyDir = path.join(repoRoot, 'src/web-lab/public/samples/bathymetry');
const outDir = process.argv[2] ? path.resolve(process.argv[2]) : path.join(repoRoot, 'docs/paper/figures');
fs.mkdirSync(outDir, { recursive: true });

function parseAsc(filePath) {
  const lines = fs.readFileSync(filePath, 'utf8').trim().split(/\r?\n/);
  const hdr = {};
  let idx = 0;
  while (idx < lines.length && /^[a-zA-Z]/.test(lines[idx].trim())) {
    const [k, v] = lines[idx].trim().split(/\s+/);
    hdr[k.toLowerCase()] = Number(v);
    idx += 1;
  }
  const vals = [];
  for (; idx < lines.length; idx += 1) {
    const parts = lines[idx].trim().split(/\s+/).map(Number);
    vals.push(...parts);
  }
  let maxDepth = 0;
  for (const v of vals) {
    if (Number.isFinite(v) && v !== hdr.nodata_value && v > maxDepth) maxDepth = v;
  }
  return {
    ncols: hdr.ncols,
    nrows: hdr.nrows,
    xll: hdr.xllcorner,
    yll: hdr.yllcorner,
    cs: hdr.cellsize,
    nodata: hdr.nodata_value ?? -9999,
    maxDepth,
    vals,
  };
}

function bathyColor(depth, maxDepth) {
  if (!Number.isFinite(depth) || depth <= 0) return '#b8b29e'; // muted cartographic land
  // Power-stretched scientific ocean bathymetry palette: shallow cyan -> teal -> cobalt -> deep abyssal navy
  const t = Math.pow(Math.max(0, Math.min(1, depth / Math.max(1, maxDepth))), 0.55);
  const stops = [
    [0.0, [196, 238, 245]],
    [0.25, [92, 194, 214]],
    [0.55, [29, 118, 178]],
    [0.82, [16, 62, 128]],
    [1.0, [9, 24, 68]],
  ];
  for (let i = 0; i < stops.length - 1; i += 1) {
    const [t0, c0] = stops[i];
    const [t1, c1] = stops[i + 1];
    if (t >= t0 && t <= t1) {
      const f = (t - t0) / (t1 - t0);
      const r = Math.round(c0[0] + f * (c1[0] - c0[0]));
      const g = Math.round(c0[1] + f * (c1[1] - c0[1]));
      const b = Math.round(c0[2] + f * (c1[2] - c0[2]));
      return `rgb(${r},${g},${b})`;
    }
  }
  return 'rgb(9,24,68)';
}

// =========================================================================
// FIGURE 0A: Real Iberian Bathymetry Maps + Vertical Coordinate Schematics
// =========================================================================
{
  const sites = [
    {
      file: 'tagus-estuary-shelf.asc',
      title: '(a) Tagus Estuary &amp; Lisbon Shelf',
      sub: 'H_bathy = 337 m (grid 338 m) · M₂ + 350 m³/s river',
      tag: 'Mar da Palha',
      tagPos: [0.68, 0.36],
    },
    {
      file: 'gibraltar-strait.asc',
      title: '(b) Strait of Gibraltar &amp; Camarinal Sill',
      sub: 'H_bathy = 930 m (grid 935 m) · Atlantic ↔ Med',
      tag: 'Camarinal Sill',
      tagPos: [0.46, 0.54],
    },
    {
      file: 'nazare-canyon.asc',
      title: '(c) Nazaré Submarine Canyon',
      sub: 'H_bathy = 1,500 m (grid 1,505 m) · V-shaped gorge',
      tag: 'Canyon Axis',
      tagPos: [0.38, 0.52],
    },
  ];

  const W = 900;
  const H = 540;
  let mapsSvg = '';
  const mapW = 252;
  const mapH = 180;
  const startX = 36;
  const gapX = 36;
  const topY = 58;

  sites.forEach((s, idx) => {
    const g = parseAsc(path.join(bathyDir, s.file));
    const ox = startX + idx * (mapW + gapX);
    const oy = topY;
    const cw = mapW / g.ncols;
    const ch = mapH / g.nrows;

    mapsSvg += `<text x="${ox + mapW / 2}" y="${oy - 18}" text-anchor="middle" font-size="11.5" font-weight="700" fill="#0f172a">${s.title}</text>`;
    mapsSvg += `<text x="${ox + mapW / 2}" y="${oy - 5}" text-anchor="middle" font-size="8.8" fill="#475569">${s.sub}</text>`;

    for (let r = 0; r < g.nrows; r += 1) {
      for (let c = 0; c < g.ncols; c += 1) {
        const v = g.vals[r * g.ncols + c];
        const fill = bathyColor(v, g.maxDepth);
        mapsSvg += `<rect x="${(ox + c * cw).toFixed(2)}" y="${(oy + r * ch).toFixed(2)}" width="${(cw + 0.35).toFixed(2)}" height="${(ch + 0.35).toFixed(2)}" fill="${fill}"/>`;
      }
    }

    // Subtle 8x6 mesh overlay to illustrate C-grid discretization
    for (let i = 1; i < 8; i += 1) {
      const gx = ox + (i / 8) * mapW;
      mapsSvg += `<line x1="${gx.toFixed(1)}" y1="${oy}" x2="${gx.toFixed(1)}" y2="${oy + mapH}" stroke="rgba(255,255,255,0.14)" stroke-width="0.6"/>`;
    }
    for (let j = 1; j < 6; j += 1) {
      const gy = oy + (j / 6) * mapH;
      mapsSvg += `<line x1="${ox}" y1="${gy.toFixed(1)}" x2="${ox + mapW}" y2="${gy.toFixed(1)}" stroke="rgba(255,255,255,0.14)" stroke-width="0.6"/>`;
    }

    // Feature label + geo bounds
    const lx = ox + s.tagPos[0] * mapW;
    const ly = oy + s.tagPos[1] * mapH;
    mapsSvg += `<rect x="${(lx - 38).toFixed(1)}" y="${(ly - 9).toFixed(1)}" width="76" height="14" rx="3" fill="rgba(15,23,42,0.72)"/>`;
    mapsSvg += `<text x="${lx.toFixed(1)}" y="${(ly + 1.5).toFixed(1)}" text-anchor="middle" font-size="8.2" font-weight="600" fill="#f8fafc">${s.tag}</text>`;

    mapsSvg += `<rect x="${ox}" y="${oy}" width="${mapW}" height="${mapH}" fill="none" stroke="#334155" stroke-width="1.1"/>`;
    const lonMin = g.xll.toFixed(2);
    const lonMax = (g.xll + g.ncols * g.cs).toFixed(2);
    const latMin = g.yll.toFixed(2);
    const latMax = (g.yll + g.nrows * g.cs).toFixed(2);
    mapsSvg += `<text x="${ox}" y="${oy + mapH + 12}" font-size="8.2" fill="#475569">${lonMin}°E</text>`;
    mapsSvg += `<text x="${ox + mapW}" y="${oy + mapH + 12}" text-anchor="end" font-size="8.2" fill="#475569">${lonMax}°E</text>`;
    mapsSvg += `<text x="${ox - 4}" y="${oy + 8}" text-anchor="end" font-size="8" fill="#475569">${latMax}°N</text>`;
    mapsSvg += `<text x="${ox - 4}" y="${oy + mapH}" text-anchor="end" font-size="8" fill="#475569">${latMin}°N</text>`;
  });

  // Bottom Row: Vertical Coordinate Cross-Section Schematics (d, e, f)
  const botY = 308;
  const schW = 252;
  const schH = 175;
  const bedH = (xFrac) => {
    // Smooth shelf -> steep canyon wall -> abyssal floor (normalized 0..1 depth)
    return 0.14 + 0.80 * (0.5 * (1 + Math.tanh((xFrac - 0.45) / 0.14)));
  };

  function bedPoly(ox, oy, w, h) {
    const pts = [];
    for (let i = 0; i <= 40; i += 1) {
      const f = i / 40;
      pts.push(`${(ox + f * w).toFixed(1)},${(oy + bedH(f) * h).toFixed(1)}`);
    }
    pts.push(`${(ox + w).toFixed(1)},${(oy + h).toFixed(1)}`);
    pts.push(`${ox.toFixed(1)},${(oy + h).toFixed(1)}`);
    return pts.join(' ');
  }

  let vcoordSvg = '';
  const schSpecs = [
    {
      title: '(d) Terrain-Following σ (Cubic-Spline PG)',
      sub: '100% dense storage · Steep σ-slope HPGE risk',
      kind: 'sigma',
    },
    {
      title: '(e) Stretched Lopped z-Level (hFacMin = 0.25)',
      sub: 'Low partial-step HPGE · CSR prunes rock cells (up to 2× faster)',
      kind: 'zlevel',
    },
    {
      title: '(f) MOHID Hybrid sigma_top (n_σ = 3)',
      sub: 'Smooth estuarine σ-top + horizontal z-levels at depth',
      kind: 'sigma_top',
    },
  ];

  const zFracs = [0.06, 0.14, 0.25, 0.39, 0.55, 0.72, 0.87, 1.0];

  schSpecs.forEach((sp, idx) => {
    const ox = startX + idx * (schW + gapX);
    const oy = botY;
    vcoordSvg += `<text x="${ox + schW / 2}" y="${oy - 18}" text-anchor="middle" font-size="11.2" font-weight="700" fill="#0f172a">${sp.title}</text>`;
    vcoordSvg += `<text x="${ox + schW / 2}" y="${oy - 5}" text-anchor="middle" font-size="8.6" fill="#475569">${sp.sub}</text>`;

    // Water background
    vcoordSvg += `<rect x="${ox}" y="${oy}" width="${schW}" height="${schH}" fill="#e0f2fe"/>`;

    // Vertical columns (12 columns)
    const nCol = 12;
    for (let c = 1; c < nCol; c += 1) {
      const cx = ox + (c / nCol) * schW;
      vcoordSvg += `<line x1="${cx.toFixed(1)}" y1="${oy}" x2="${cx.toFixed(1)}" y2="${oy + schH}" stroke="#94a3b8" stroke-width="0.6" stroke-dasharray="2,2"/>`;
    }

    if (sp.kind === 'sigma') {
      for (let k = 1; k < 8; k += 1) {
        const s = k / 8;
        const pts = [];
        for (let i = 0; i <= 40; i += 1) {
          const f = i / 40;
          pts.push(`${(ox + f * schW).toFixed(1)},${(oy + s * bedH(f) * schH).toFixed(1)}`);
        }
        vcoordSvg += `<polyline points="${pts.join(' ')}" fill="none" stroke="#2563eb" stroke-width="1.25"/>`;
      }
    } else if (sp.kind === 'zlevel') {
      for (const zf of zFracs) {
        const zy = oy + zf * schH;
        vcoordSvg += `<line x1="${ox}" y1="${zy.toFixed(1)}" x2="${ox + schW}" y2="${zy.toFixed(1)}" stroke="#0284c7" stroke-width="1.25"/>`;
      }
    } else {
      // MOHID sigma_top: top 3 layers stretch above z_split = min(bedH, 0.32), horizontal z below 0.32
      const zSplit = 0.34;
      for (let k = 1; k <= 3; k += 1) {
        const s = k / 3;
        const pts = [];
        for (let i = 0; i <= 40; i += 1) {
          const f = i / 40;
          const zBot = Math.min(bedH(f), zSplit);
          pts.push(`${(ox + f * schW).toFixed(1)},${(oy + s * zBot * schH).toFixed(1)}`);
        }
        vcoordSvg += `<polyline points="${pts.join(' ')}" fill="none" stroke="${k === 3 ? '#d97706' : '#7c3aed'}" stroke-width="${k === 3 ? '1.8' : '1.25'}"/>`;
      }
      for (const zf of [0.48, 0.64, 0.80, 0.94]) {
        const zy = oy + zf * schH;
        vcoordSvg += `<line x1="${ox}" y1="${zy.toFixed(1)}" x2="${ox + schW}" y2="${zy.toFixed(1)}" stroke="#0284c7" stroke-width="1.25"/>`;
      }
      vcoordSvg += `<text x="${ox + schW - 5}" y="${(oy + zSplit * schH - 4).toFixed(1)}" text-anchor="end" font-size="8.2" font-weight="700" fill="#b45309">z_split</text>`;
    }

    // Seabed polygon (pruned CSR rock)
    vcoordSvg += `<polygon points="${bedPoly(ox, oy, schW, schH)}" fill="${sp.kind === 'sigma' ? '#78716c' : 'url(#rockHatch)'}" stroke="#44403c" stroke-width="1.4"/>`;
    if (sp.kind !== 'sigma') {
      vcoordSvg += `<text x="${ox + 48}" y="${oy + schH - 18}" text-anchor="middle" font-size="8.2" font-weight="700" fill="#292524">CSR-Pruned</text>`;
      vcoordSvg += `<text x="${ox + 48}" y="${oy + schH - 7}" text-anchor="middle" font-size="7.8" fill="#44403c">(0 bytes stored)</text>`;
    }
    vcoordSvg += `<rect x="${ox}" y="${oy}" width="${schW}" height="${schH}" fill="none" stroke="#334155" stroke-width="1.1"/>`;
    vcoordSvg += `<text x="${ox + 2}" y="${oy + schH + 12}" font-size="8" font-weight="600" fill="#1e293b">← Shallow Shelf</text>`;
    vcoordSvg += `<text x="${ox + schW - 2}" y="${oy + schH + 12}" text-anchor="end" font-size="8" font-weight="600" fill="#1e293b">Deep Canyon / Abyss →</text>`;
  });

  const svg0a = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#ffffff;font-family:system-ui,-apple-system,sans-serif">
  <defs>
    <pattern id="rockHatch" width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
      <rect width="8" height="8" fill="#d6d3d1"/>
      <line x1="0" y1="0" x2="0" y2="8" stroke="#78716c" stroke-width="1.4"/>
    </pattern>
    <linearGradient id="bathyBar" x1="0%" y1="0%" x2="100%" y2="0%">
      <stop offset="0%" stop-color="rgb(196,238,245)"/>
      <stop offset="25%" stop-color="rgb(92,194,214)"/>
      <stop offset="55%" stop-color="rgb(29,118,178)"/>
      <stop offset="82%" stop-color="rgb(16,62,128)"/>
      <stop offset="100%" stop-color="rgb(9,24,68)"/>
    </linearGradient>
  </defs>
  <text x="${W / 2}" y="22" text-anchor="middle" font-size="14" font-weight="700" fill="#0f172a">Iberian Steep-Margin Domains (Real Bathymetry) and CSR Vertical Coordinate Discretizations</text>
  ${mapsSvg}
  <!-- Normalized bathymetry depth colorbar -->
  <rect x="270" y="256" width="16" height="10" fill="#b8b29e" stroke="#475569" stroke-width="0.7"/>
  <text x="291" y="264" font-size="8.4" fill="#334155">Land</text>
  <text x="338" y="264" text-anchor="end" font-size="8.4" fill="#334155">0 m</text>
  <rect x="344" y="256" width="210" height="10" fill="url(#bathyBar)" stroke="#475569" stroke-width="0.7"/>
  <text x="560" y="264" font-size="8.4" fill="#334155">H_max (normalized per panel: 337 / 930 / 1,500 m)</text>
  ${vcoordSvg}
  <text x="${W / 2}" y="${H - 8}" text-anchor="middle" font-size="9" fill="#475569">Top: Real bathymetry grids (C-grid overlay). Bottom: σ vs. lopped z-level (hFacMin = 0.25) vs. MOHID hybrid sigma_top.</text>
</svg>
`;
  fs.writeFileSync(path.join(outDir, 'fig0_iberian_bathymetry_vcoords.svg'), svg0a, 'utf8');
  console.log('[generate_illustrative_figures] Wrote fig0_iberian_bathymetry_vcoords.svg');
}

// =========================================================================
// FIGURE 0B: SHEL v5.4 Architecture + Unfolded & 3D Volume Cubed-Sphere
// =========================================================================
{
  const W = 940;
  const H = 450;

  // Panel (b) Top-Right: Compact Unfolded 6-panel Cubed-Sphere Net
  const csX = 500;
  const csY = 74;
  const fSize = 46;
  const faces = [
    { id: 'F4 (N)', gx: 1, gy: 0, fill: '#dbeafe', stroke: '#1d4ed8' },
    { id: 'F3', gx: 0, gy: 1, fill: '#e0f2fe', stroke: '#0369a1' },
    { id: 'F0', gx: 1, gy: 1, fill: '#ccfbf1', stroke: '#0f766e' },
    { id: 'F1', gx: 2, gy: 1, fill: '#e0f2fe', stroke: '#0369a1' },
    { id: 'F2', gx: 3, gy: 1, fill: '#e0f2fe', stroke: '#0369a1' },
    { id: 'F5 (S)', gx: 1, gy: 2, fill: '#dbeafe', stroke: '#1d4ed8' },
  ];

  let csSvg = '';
  for (const f of faces) {
    const fx = csX + f.gx * fSize;
    const fy = csY + f.gy * fSize;
    csSvg += `<rect x="${fx}" y="${fy}" width="${fSize}" height="${fSize}" fill="${f.fill}" stroke="${f.stroke}" stroke-width="1.3"/>`;
    for (let k = 1; k < 4; k += 1) {
      const p = (k / 4) * fSize;
      csSvg += `<line x1="${(fx + p).toFixed(1)}" y1="${fy}" x2="${(fx + p).toFixed(1)}" y2="${fy + fSize}" stroke="${f.stroke}" stroke-opacity="0.28" stroke-width="0.6"/>`;
      csSvg += `<line x1="${fx}" y1="${(fy + p).toFixed(1)}" x2="${fx + fSize}" y2="${(fy + p).toFixed(1)}" stroke="${f.stroke}" stroke-opacity="0.28" stroke-width="0.6"/>`;
    }
    csSvg += `<text x="${fx + fSize / 2}" y="${fy + fSize / 2 + 3}" text-anchor="middle" font-size="8.2" font-weight="700" fill="#0f172a">${f.id}</text>`;
  }
  const arrowEdges = [
    [csX + fSize, csY + 1.5 * fSize],
    [csX + 2 * fSize, csY + 1.5 * fSize],
    [csX + 3 * fSize, csY + 1.5 * fSize],
    [csX + 1.5 * fSize, csY + fSize],
    [csX + 1.5 * fSize, csY + 2 * fSize],
  ];
  for (const [ax, ay] of arrowEdges) {
    csSvg += `<circle cx="${ax}" cy="${ay}" r="3.4" fill="#dc2626" stroke="#ffffff" stroke-width="1"/>`;
  }

  // Panel (c) Bottom-Right: Exact 3D Equiangular Gnomonic Cubed-Sphere Volume Globe
  const gCx = 788;
  const gCy = 250;
  const gR = 98;
  const yaw = -0.58;   // -33 deg longitude rotation
  const pitch = 0.44;  // +25 deg latitude tilt
  const cosY = Math.cos(yaw), sinY = Math.sin(yaw);
  const cosP = Math.cos(pitch), sinP = Math.sin(pitch);

  function project3D(x, y, z, rScale = 1.0) {
    // Rotate around Z (yaw), then around X (pitch) so Z is up.
    // Right-handed exterior view looking from +Y1 toward origin:
    // screen right (east) = -X1 so F0 (+X) -> F1 (+Y) -> F2 (-X) runs west-to-east with F4 (+Z) on top.
    const x1 = x * cosY - y * sinY;
    const y1 = x * sinY + y * cosY;
    const z1 = z;
    const depth = y1 * cosP + z1 * sinP;
    const sx = gCx - x1 * gR * rScale;
    const sy = gCy - (z1 * cosP - y1 * sinP) * gR * rScale;
    return { sx, sy, depth };
  }

  function cubeFacePoint(faceIdx, u, v) {
    // Equiangular gnomonic mapping: alpha, beta in [-pi/4, pi/4]
    const a = Math.tan((u * Math.PI) / 4);
    const b = Math.tan((v * Math.PI) / 4);
    let x = 0, y = 0, z = 0;
    if (faceIdx === 0) { x = 1; y = a; z = b; }       // +X
    else if (faceIdx === 1) { x = -a; y = 1; z = b; } // +Y
    else if (faceIdx === 2) { x = -1; y = -a; z = b; }// -X
    else if (faceIdx === 3) { x = a; y = -1; z = b; } // -Y
    else if (faceIdx === 4) { x = -b; y = a; z = 1; } // +Z (North Pole)
    else { x = b; y = a; z = -1; }                    // -Z (South Pole)
    const inv = 1 / Math.hypot(x, y, z);
    return [x * inv, y * inv, z * inv];
  }

  let globeSvg = '';
  // Outer 3D concentric baroclinic atmosphere/ocean shell rings (depth levels z_1..z_Nz)
  globeSvg += `<circle cx="${gCx}" cy="${gCy}" r="${(gR * 1.11).toFixed(1)}" fill="none" stroke="#93c5fd" stroke-width="1.2" stroke-dasharray="3,2"/>`;
  globeSvg += `<circle cx="${gCx}" cy="${gCy}" r="${(gR * 1.055).toFixed(1)}" fill="none" stroke="#38bdf8" stroke-width="1.0" stroke-opacity="0.7"/>`;
  globeSvg += `<circle cx="${gCx}" cy="${gCy}" r="${gR}" fill="url(#globeGrad)" stroke="#0f172a" stroke-width="1.5"/>`;

  // Draw visible equiangular gnomonic cubed-sphere grid lines & bold face boundaries
  const faceColors = ['#0f766e', '#0369a1', '#0369a1', '#0369a1', '#1d4ed8', '#1d4ed8'];
  for (let fi = 0; fi < 6; fi += 1) {
    const N = 6;
    for (let k = 0; k <= N; k += 1) {
      const val = -1 + (2 * k) / N;
      const isEdge = k === 0 || k === N;
      // Constant u lines and constant v lines
      for (const dir of [0, 1]) {
        let seg = [];
        const flush = () => {
          if (seg.length >= 2) {
            globeSvg += `<polyline points="${seg.join(' ')}" fill="none" stroke="${isEdge ? faceColors[fi] : '#ffffff'}" stroke-opacity="${isEdge ? '0.95' : '0.42'}" stroke-width="${isEdge ? '1.6' : '0.75'}"/>`;
          }
          seg = [];
        };
        for (let s = 0; s <= 24; s += 1) {
          const t = -1 + (2 * s) / 24;
          const [x, y, z] = dir === 0 ? cubeFacePoint(fi, val, t) : cubeFacePoint(fi, t, val);
          const p = project3D(x, y, z);
          if (p.depth >= -0.02) {
            seg.push(`${p.sx.toFixed(1)},${p.sy.toFixed(1)}`);
          } else {
            flush();
          }
        }
        flush();
      }
    }
    // Face center label if visible on front hemisphere
    const [cx, cy, cz] = cubeFacePoint(fi, 0, 0);
    const cp = project3D(cx, cy, cz);
    if (cp.depth > 0.25) {
      const lbl = fi === 4 ? 'F4 (N)' : `F${fi}`;
      globeSvg += `<rect x="${(cp.sx - 18).toFixed(1)}" y="${(cp.sy - 7).toFixed(1)}" width="36" height="13" rx="3" fill="rgba(15,23,42,0.72)"/>`;
      globeSvg += `<text x="${cp.sx.toFixed(1)}" y="${(cp.sy + 2.5).toFixed(1)}" text-anchor="middle" font-size="8.2" font-weight="700" fill="#f8fafc">${lbl}</text>`;
    }
  }
  // Radial 3D depth shells callout
  globeSvg += `<line x1="${gCx + gR * 0.72}" y1="${gCy - gR * 0.72}" x2="${gCx + gR * 1.02}" y2="${gCy - gR * 1.02}" stroke="#0284c7" stroke-width="1.2"/>`;
  globeSvg += `<text x="${gCx + gR * 0.92}" y="${gCy - gR * 1.06}" text-anchor="middle" font-size="7.8" font-weight="700" fill="#0369a1">N_z 3D shells</text>`;

  const svg0b = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#ffffff;font-family:system-ui,-apple-system,sans-serif">
  <defs>
    <radialGradient id="globeGrad" cx="38%" cy="32%" r="65%">
      <stop offset="0%" stop-color="#38bdf8"/>
      <stop offset="48%" stop-color="#0284c7"/>
      <stop offset="85%" stop-color="#1e3a8a"/>
      <stop offset="100%" stop-color="#0f172a"/>
    </radialGradient>
  </defs>
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="14" font-weight="700" fill="#0f172a">SHEL v5.4 Unified Browser-Native Architecture and Spherical Cubed-Sphere (C_N × 6 × N_z) Volume Mesh</text>

  <!-- Panel (a): Architecture -->
  <text x="238" y="48" text-anchor="middle" font-size="11.2" font-weight="700" fill="#1e293b">(a) Single Rust Core → WASM / WebGPU Multi-Tier Engine</text>
  <rect x="20" y="58" width="436" height="362" rx="8" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.2"/>

  <!-- Layer 1: Rust Core -->
  <rect x="38" y="74" width="400" height="60" rx="6" fill="#1e293b"/>
  <text x="238" y="94" text-anchor="middle" font-size="11" font-weight="700" fill="#f8fafc">Single Memory-Safe Rust Core (shel-wasm-engine)</text>
  <text x="238" y="110" text-anchor="middle" font-size="9.2" fill="#cbd5e1">BulkFloat trait (mixed_f64_f32 vs. strict_f64) · CSR Active-Water 3D Packing</text>
  <text x="238" y="124" text-anchor="middle" font-size="8.8" fill="#94a3b8">UNESCO-1983 EOS · GOTM k–ε · Beckers U1–MP5 · Exact f64 Winters RPE</text>

  <!-- Arrow: Rust Core -> WebAssembly (compiled); WebGPU is hand-written WGSL -->
  <line x1="137" y1="134" x2="137" y2="156" stroke="#2563eb" stroke-width="1.8"/>
  <line x1="344" y1="134" x2="344" y2="156" stroke="#059669" stroke-width="1.2" stroke-dasharray="3,2"/>

  <!-- Layer 2: Execution Backends -->
  <rect x="38" y="156" width="198" height="46" rx="6" fill="#dbeafe" stroke="#2563eb" stroke-width="1.3"/>
  <text x="137" y="175" text-anchor="middle" font-size="10.0" font-weight="700" fill="#1e3a8a">WebAssembly (WASM CPU)</text>
  <text x="137" y="190" text-anchor="middle" font-size="8.2" fill="#1e40af">Powers Tiers 1–4 · Deterministic f64/f32</text>

  <rect x="250" y="156" width="188" height="46" rx="6" fill="#d1fae5" stroke="#059669" stroke-width="1.3"/>
  <text x="344" y="175" text-anchor="middle" font-size="10.0" font-weight="700" fill="#065f46">WebGPU Compute (WGSL f32)</text>
  <text x="344" y="190" text-anchor="middle" font-size="8.0" fill="#047857">Hand-written · Tier 1 2D SWE only</text>

  <!-- Explicit Routing: WASM -> Tiers 1-4 (blue bus); WebGPU -> Tier 1 ONLY (green) -->
  <path d="M 137 202 L 137 210 L 342 210 L 342 218 M 110 210 L 110 218 M 238 210 L 238 279 L 134 279 L 134 284 M 238 279 L 342 279 L 342 284" fill="none" stroke="#2563eb" stroke-width="1.4"/>
  <path d="M 310 202 L 310 206 L 195 206 L 195 218" fill="none" stroke="#059669" stroke-width="1.7"/>

  <!-- Layer 3: Four Physics Tiers -->
  <rect x="38" y="218" width="192" height="56" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="134" y="236" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">1. Regional 2D SWE (WASM+GPU)</text>
  <text x="134" y="250" text-anchor="middle" font-size="8.2" fill="#475569">C-grid, ADI, MUSCL-HLL</text>
  <text x="134" y="263" text-anchor="middle" font-size="8.2" fill="#475569">Linearized WGSL f32 · 1.57 Gc/s</text>

  <rect x="246" y="218" width="192" height="56" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="342" y="236" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">2. 3D Baroclinic (hydro3d, WASM)</text>
  <text x="342" y="250" text-anchor="middle" font-size="8.2" fill="#475569">σ, Lopped z, MOHID σ-top</text>
  <text x="342" y="263" text-anchor="middle" font-size="8.2" fill="#475569">Hydrostatic + Exact f64 RPE</text>

  <rect x="38" y="284" width="192" height="56" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="134" y="302" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">3. Planetary C_N × 6 (WASM)</text>
  <text x="134" y="316" text-anchor="middle" font-size="8.2" fill="#475569">2D Spherical SWE + 3D OGCM</text>
  <text x="134" y="329" text-anchor="middle" font-size="8.2" fill="#475569">3D Atm GCM (Held-Suarez)</text>

  <rect x="246" y="284" width="192" height="56" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="342" y="302" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">4. EnKF &amp; Exact Adjoint</text>
  <text x="342" y="316" text-anchor="middle" font-size="8.2" fill="#475569">Gaspari-Cohn EnKF (34.2% RMSE↓)</text>
  <text x="342" y="329" text-anchor="middle" font-size="8.2" fill="#475569">Exact M^T (ε_adj = 1.89×10⁻¹⁵)</text>

  <!-- Layer 4: Reproducibility & Twin-Diff -->
  <rect x="38" y="354" width="400" height="48" rx="6" fill="#fef3c7" stroke="#d97706" stroke-width="1.2"/>
  <text x="238" y="373" text-anchor="middle" font-size="9.8" font-weight="700" fill="#92400e">Lock-Step A/B Twin-Diff · 2D/3D Live Canvas · 1-Click Paper Export</text>
  <text x="238" y="389" text-anchor="middle" font-size="8.4" fill="#b45309">shel-paper-export/v1 (CSV + JSON provenance) · Zero-Install URL Sharing</text>

  <!-- Panel (b) & (c): Unfolded Net + 3D Volume Cubed-Sphere -->
  <text x="698" y="48" text-anchor="middle" font-size="11.2" font-weight="700" fill="#1e293b">(b) Unfolded 6-Panel Net &amp; (c) 3D Volume Cubed-Sphere</text>
  <rect x="476" y="58" width="444" height="362" rx="8" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.2"/>

  ${csSvg}
  <text x="592" y="226" text-anchor="middle" font-size="8.6" font-weight="700" fill="#0f172a">(b) Unfolded 6-Panel Net</text>
  <text x="592" y="239" text-anchor="middle" font-size="8" fill="#475569">Red dots = 12-edge flux match</text>
  <text x="592" y="251" text-anchor="middle" font-size="8" fill="#475569">(ΔM / M₀ ~ 10⁻¹⁵)</text>

  <!-- Curved mapping arrow from unfolded net to 3D sphere -->
  <path d="M 632 268 Q 662 292 686 280" fill="none" stroke="#0f766e" stroke-width="1.6" stroke-dasharray="3,2"/>
  <polygon points="688,279 681,276 683,283" fill="#0f766e"/>
  <text x="646" y="302" text-anchor="middle" font-size="7.8" font-weight="600" fill="#0f766e">Gnomonic (ξ, η)</text>

  ${globeSvg}
  <text x="788" y="376" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0f172a">(c) 3D Volume Sphere (C_N × 6 × N_z)</text>
  <text x="788" y="390" text-anchor="middle" font-size="8" fill="#475569">Curvilinear gnomonic faces + radial shells</text>
  <text x="788" y="403" text-anchor="middle" font-size="8" fill="#475569">No polar singularity · Christoffel-free momentum</text>
</svg>
`;
  fs.writeFileSync(path.join(outDir, 'fig0_shel_architecture_cubedsphere.svg'), svg0b, 'utf8');
  console.log('[generate_illustrative_figures] Wrote fig0_shel_architecture_cubedsphere.svg');
}
