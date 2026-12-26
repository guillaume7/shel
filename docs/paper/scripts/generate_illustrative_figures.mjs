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
      sub: 'H_max = 337 m · 56× depth jump · M₂ + 350 m³/s river',
      tag: 'Mar da Palha',
      tagPos: [0.68, 0.36],
    },
    {
      file: 'gibraltar-strait.asc',
      title: '(b) Strait of Gibraltar &amp; Camarinal Sill',
      sub: 'H_max = 930 m · Sill ~280 m · Atlantic ↔ Med exchange',
      tag: 'Camarinal Sill',
      tagPos: [0.46, 0.54],
    },
    {
      file: 'nazare-canyon.asc',
      title: '(c) Nazaré Submarine Canyon',
      sub: 'H_max = 1,500 m · 250× jump · V-shaped gorge',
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
      sub: 'Zero slope HPGE · CSR prunes rock cells (2× faster)',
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
    vcoordSvg += `<text x="${ox + 5}" y="${oy + 11}" font-size="8" fill="#1e293b">Shallow Shelf</text>`;
    vcoordSvg += `<text x="${ox + schW - 5}" y="${oy + 11}" text-anchor="end" font-size="8" fill="#1e293b">Deep Canyon / Abyss</text>`;
  });

  const svg0a = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#ffffff;font-family:system-ui,-apple-system,sans-serif">
  <defs>
    <pattern id="rockHatch" width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
      <rect width="8" height="8" fill="#d6d3d1"/>
      <line x1="0" y1="0" x2="0" y2="8" stroke="#78716c" stroke-width="1.4"/>
    </pattern>
  </defs>
  <text x="${W / 2}" y="22" text-anchor="middle" font-size="14" font-weight="700" fill="#0f172a">Iberian Steep-Margin Domains (Real Bathymetry) and CSR Vertical Coordinate Discretizations</text>
  ${mapsSvg}
  ${vcoordSvg}
  <text x="${W / 2}" y="${H - 12}" text-anchor="middle" font-size="9.2" fill="#475569">Top: Real bathymetry grids (beige = land, light cyan = shallow shelf, deep navy = abyssal floor). Bottom: σ vs. lopped z-level vs. MOHID hybrid sigma_top.</text>
</svg>
`;
  fs.writeFileSync(path.join(outDir, 'fig0_iberian_bathymetry_vcoords.svg'), svg0a, 'utf8');
  console.log('[generate_illustrative_figures] Wrote fig0_iberian_bathymetry_vcoords.svg');
}

// =========================================================================
// FIGURE 0B: SHEL v5.4 Architecture & Equiangular Cubed-Sphere Topology
// =========================================================================
{
  const W = 900;
  const H = 430;

  // Right panel: Unfolded 6-panel Cubed-Sphere (F0..F3 equatorial, F4 N-Pole, F5 S-Pole)
  const csX = 505;
  const csY = 82;
  const fSize = 84;
  const faces = [
    { id: 'F4 (North Pole)', gx: 1, gy: 0, fill: '#dbeafe', stroke: '#1d4ed8' },
    { id: 'F3 (270°E)', gx: 0, gy: 1, fill: '#e0f2fe', stroke: '#0369a1' },
    { id: 'F0 (0°E)', gx: 1, gy: 1, fill: '#ccfbf1', stroke: '#0f766e' },
    { id: 'F1 (90°E)', gx: 2, gy: 1, fill: '#e0f2fe', stroke: '#0369a1' },
    { id: 'F2 (180°E)', gx: 3, gy: 1, fill: '#e0f2fe', stroke: '#0369a1' },
    { id: 'F5 (South Pole)', gx: 1, gy: 2, fill: '#dbeafe', stroke: '#1d4ed8' },
  ];

  let csSvg = '';
  for (const f of faces) {
    const fx = csX + f.gx * fSize;
    const fy = csY + f.gy * fSize;
    csSvg += `<rect x="${fx}" y="${fy}" width="${fSize}" height="${fSize}" fill="${f.fill}" stroke="${f.stroke}" stroke-width="1.6"/>`;
    // 6x6 internal equiangular gnomonic grid lines
    for (let k = 1; k < 6; k += 1) {
      const p = (k / 6) * fSize;
      csSvg += `<line x1="${(fx + p).toFixed(1)}" y1="${fy}" x2="${(fx + p).toFixed(1)}" y2="${fy + fSize}" stroke="${f.stroke}" stroke-opacity="0.28" stroke-width="0.7"/>`;
      csSvg += `<line x1="${fx}" y1="${(fy + p).toFixed(1)}" x2="${fx + fSize}" y2="${(fy + p).toFixed(1)}" stroke="${f.stroke}" stroke-opacity="0.28" stroke-width="0.7"/>`;
    }
    csSvg += `<text x="${fx + fSize / 2}" y="${fy + fSize / 2 + 3}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">${f.id}</text>`;
  }

  // Highlight exact 12-edge flux-matching arrows between panels
  const arrowEdges = [
    [csX + fSize, csY + 1.5 * fSize],
    [csX + 2 * fSize, csY + 1.5 * fSize],
    [csX + 3 * fSize, csY + 1.5 * fSize],
    [csX + 1.5 * fSize, csY + fSize],
    [csX + 1.5 * fSize, csY + 2 * fSize],
  ];
  for (const [ax, ay] of arrowEdges) {
    csSvg += `<circle cx="${ax}" cy="${ay}" r="4.5" fill="#dc2626" stroke="#ffffff" stroke-width="1.2"/>`;
  }

  const svg0b = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#ffffff;font-family:system-ui,-apple-system,sans-serif">
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="14" font-weight="700" fill="#0f172a">SHEL v5.4 Unified Browser-Native Architecture and Spherical Cubed-Sphere (C_N × 6) Mesh</text>

  <!-- Panel (a): Architecture -->
  <text x="238" y="48" text-anchor="middle" font-size="11.5" font-weight="700" fill="#1e293b">(a) Single Rust Core → WASM / WebGPU Multi-Tier Engine</text>
  <rect x="24" y="60" width="430" height="335" rx="8" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.2"/>

  <!-- Layer 1: Rust Core -->
  <rect x="42" y="76" width="394" height="58" rx="6" fill="#1e293b"/>
  <text x="239" y="96" text-anchor="middle" font-size="11" font-weight="700" fill="#f8fafc">Single Memory-Safe Rust Core (shel-wasm-engine)</text>
  <text x="239" y="112" text-anchor="middle" font-size="9.2" fill="#cbd5e1">BulkFloat trait (mixed_f64_f32 vs. strict_f64) · CSR Active-Water 3D Packing</text>
  <text x="239" y="125" text-anchor="middle" font-size="8.8" fill="#94a3b8">UNESCO-1983 EOS · GOTM k–ε · Beckers U1–MP5 · Exact f64 Winters RPE</text>

  <!-- Arrows down to WASM & WebGPU -->
  <line x1="145" y1="134" x2="145" y2="154" stroke="#475569" stroke-width="1.6"/>
  <line x1="335" y1="134" x2="335" y2="154" stroke="#059669" stroke-width="1.6"/>

  <!-- Layer 2: Execution Backends -->
  <rect x="42" y="154" width="196" height="44" rx="6" fill="#dbeafe" stroke="#2563eb" stroke-width="1.3"/>
  <text x="140" y="173" text-anchor="middle" font-size="10.2" font-weight="700" fill="#1e3a8a">WebAssembly (WASM CPU)</text>
  <text x="140" y="188" text-anchor="middle" font-size="8.5" fill="#1e40af">Deterministic f64 / mixed f64/f32</text>

  <rect x="252" y="154" width="184" height="44" rx="6" fill="#d1fae5" stroke="#059669" stroke-width="1.3"/>
  <text x="344" y="173" text-anchor="middle" font-size="10.2" font-weight="700" fill="#065f46">WebGPU Compute (WGSL f32)</text>
  <text x="344" y="188" text-anchor="middle" font-size="8.5" fill="#047857">16×16 workgroups · Vulkan/D3D12/Metal</text>

  <!-- Layer 3: Four Physics Tiers -->
  <rect x="42" y="214" width="190" height="52" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="137" y="231" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">1. Regional 2D SWE</text>
  <text x="137" y="245" text-anchor="middle" font-size="8.2" fill="#475569">C-grid, ADI, MUSCL-HLL</text>
  <text x="137" y="257" text-anchor="middle" font-size="8.2" fill="#475569">Wetting/Drying + Open-Meteo</text>

  <rect x="246" y="214" width="190" height="52" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="341" y="231" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">2. 3D Baroclinic (hydro3d)</text>
  <text x="341" y="245" text-anchor="middle" font-size="8.2" fill="#475569">σ, Lopped z, MOHID σ-top</text>
  <text x="341" y="257" text-anchor="middle" font-size="8.2" fill="#475569">Non-Hydrostatic + Winters RPE</text>

  <rect x="42" y="276" width="190" height="52" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="137" y="293" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">3. Planetary C_N × 6 GCM</text>
  <text x="137" y="307" text-anchor="middle" font-size="8.2" fill="#475569">3D Thermohaline OGCM (ETOPO1)</text>
  <text x="137" y="319" text-anchor="middle" font-size="8.2" fill="#475569">3D Atm GCM (Held-Suarez)</text>

  <rect x="246" y="276" width="190" height="52" rx="5" fill="#ffffff" stroke="#64748b"/>
  <text x="341" y="293" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f172a">4. EnKF &amp; Exact Adjoint</text>
  <text x="341" y="307" text-anchor="middle" font-size="8.2" fill="#475569">Gaspari-Cohn EnKF (34% RMSE↓)</text>
  <text x="341" y="319" text-anchor="middle" font-size="8.2" fill="#475569">Exact M^T (ε_adj = 1.89×10⁻¹⁵)</text>

  <!-- Layer 4: Reproducibility & Twin-Diff -->
  <rect x="42" y="340" width="394" height="42" rx="6" fill="#fef3c7" stroke="#d97706" stroke-width="1.2"/>
  <text x="239" y="358" text-anchor="middle" font-size="9.8" font-weight="700" fill="#92400e">Lock-Step A/B Twin-Diff · 2D/3D Live Canvas · 1-Click Paper Export</text>
  <text x="239" y="372" text-anchor="middle" font-size="8.4" fill="#b45309">shel-paper-export/v1 (CSV + JSON provenance) · Zero-Install URL Sharing</text>

  <!-- Panel (b): Cubed-Sphere -->
  <text x="675" y="48" text-anchor="middle" font-size="11.5" font-weight="700" fill="#1e293b">(b) Equiangular Cubed-Sphere (C_N × 6) Net</text>
  <rect x="478" y="60" width="398" height="335" rx="8" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.2"/>
  ${csSvg}
  <text x="677" y="362" text-anchor="middle" font-size="9.3" font-weight="700" fill="#0f172a">Red dots = Exact 12-Edge Pairwise Flux Matching</text>
  <text x="677" y="377" text-anchor="middle" font-size="8.6" fill="#475569">Christoffel-free covariant momentum · ΔM / M₀ ~ 10⁻¹⁵ (no polar singularity)</text>
</svg>
`;
  fs.writeFileSync(path.join(outDir, 'fig0_shel_architecture_cubedsphere.svg'), svg0b, 'utf8');
  console.log('[generate_illustrative_figures] Wrote fig0_shel_architecture_cubedsphere.svg');
}
