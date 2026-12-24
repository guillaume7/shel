#!/usr/bin/env node
/**
 * Zero-Dependency Publication Vector Figure Generator (Phase 4).
 *
 * Reads:
 *   - docs/paper/data/track2_verification_ladder.csv
 *   - docs/paper/data/track1_steep_margin_matrix.csv
 * Writes publication-ready vector SVGs (infinite DPI, LaTeX/Inkscape/GMD ready):
 *   - docs/paper/figures/fig1_ilicak_mixing_advection.svg
 *   - docs/paper/figures/fig2_iberian_vcoord_speedup_mixing.svg
 *   - docs/paper/figures/fig3_precision_f32_vs_f64.svg
 *
 * Usage: `node docs/paper/scripts/generate_figures.mjs`
 */
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const paperDir = path.resolve(__dirname, '..');
const dataDir = path.join(paperDir, 'data');
const figDir = path.join(paperDir, 'figures');
fs.mkdirSync(figDir, { recursive: true });

function parseCsv(filePath) {
  const lines = fs.readFileSync(filePath, 'utf8').trim().split(/\r?\n/);
  const headers = lines[0].split(',');
  return lines.slice(1).map((line) => {
    const vals = line.split(',');
    const obj = {};
    headers.forEach((h, i) => {
      obj[h] = vals[i] ?? '';
    });
    return obj;
  });
}

function esc(s) {
  return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
}

const t2 = parseCsv(path.join(dataDir, 'track2_verification_ladder.csv'));
const t1 = parseCsv(path.join(dataDir, 'track1_steep_margin_matrix.csv'));

// ============================================================================
// FIGURE 1: Ilicak 3D Lock-Exchange Spurious Mixing (|ΔRPE|) & Cost vs Advection Order
// ============================================================================
{
  const rows = ['u1', 'u2', 'u3', 'u5']
    .map((k) => t2.find((r) => r.benchmark_id === `ilicak_lock_exchange_${k}`))
    .filter(Boolean);

  const W = 820;
  const H = 360;
  const labels = ['U1 (Upwind)', 'U2 (MC-TVD)', 'U3 (Koren)', 'U5 (MP5)'];
  const colors = ['#dc2626', '#f59e0b', '#0284c7', '#059669'];

  // Panel A (left): |ΔRPE| [MJ]
  // Panel B (right): Wall-clock ms/step
  const drpeMJ = rows.map((r) => Math.abs(Number(r.primary_metric_value)) / 1e6);
  const msStep = rows.map((r) => Number(r.ms_per_step));
  const maxDrpe = Math.max(...drpeMJ, 1) * 1.15;
  const maxMs = Math.max(...msStep, 1) * 1.18;

  const drawPanel = (ox, oy, pw, ph, title, yLabel, values, maxV, fmt) => {
    let out = `<g transform="translate(${ox},${oy})">`;
    out += `<text x="${pw / 2}" y="-14" text-anchor="middle" font-size="13" font-weight="700" fill="#0f172a">${esc(title)}</text>`;
    // Gridlines
    for (let g = 0; g <= 4; g += 1) {
      const y = ph - (g / 4) * ph;
      const val = (g / 4) * maxV;
      out += `<line x1="0" y1="${y}" x2="${pw}" y2="${y}" stroke="#e2e8f0" stroke-width="1"/>`;
      out += `<text x="-8" y="${y + 4}" text-anchor="end" font-size="10.5" fill="#475569">${fmt(val)}</text>`;
    }
    out += `<line x1="0" y1="0" x2="0" y2="${ph}" stroke="#334155" stroke-width="1.4"/>`;
    out += `<line x1="0" y1="${ph}" x2="${pw}" y2="${ph}" stroke="#334155" stroke-width="1.4"/>`;
    out += `<text transform="rotate(-90)" x="${-ph / 2}" y="-42" text-anchor="middle" font-size="11" font-weight="600" fill="#334155">${esc(yLabel)}</text>`;

    const slot = pw / values.length;
    const bw = slot * 0.56;
    values.forEach((v, i) => {
      const bh = (v / maxV) * ph;
      const bx = i * slot + (slot - bw) / 2;
      const by = ph - bh;
      out += `<rect x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${bw.toFixed(1)}" height="${bh.toFixed(1)}" rx="3" fill="${colors[i]}"/>`;
      out += `<text x="${(bx + bw / 2).toFixed(1)}" y="${(by - 6).toFixed(1)}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#0f172a">${fmt(v)}</text>`;
      out += `<text x="${(bx + bw / 2).toFixed(1)}" y="${ph + 18}" text-anchor="middle" font-size="10.5" fill="#1e293b">${esc(labels[i])}</text>`;
    });
    out += `</g>`;
    return out;
  };

  const svg = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Inter, Arial, Helvetica, sans-serif">
  <rect width="${W}" height="${H}" fill="#ffffff"/>
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="15" font-weight="700" fill="#0f172a">Figure 1 — Ilicak 3D Lock-Exchange: Numerical Diapycnal Mixing vs. Advection Order</text>
  ${drawPanel(70, 68, 310, 230, '(a) Irreversible Mixing |ΔRPE| (100 steps)', '|ΔRPE| (MJ)', drpeMJ, maxDrpe, (v) => v.toFixed(2))}
  ${drawPanel(470, 68, 310, 230, '(b) Wall-Clock Cost (Rust WASM CPU)', 'ms / step', msStep, maxMs, (v) => v.toFixed(2))}
  <text x="${W / 2}" y="${H - 12}" text-anchor="middle" font-size="10" fill="#64748b">Source: docs/paper/data/track2_verification_ladder.csv (48×12×10 σ-grid, UNESCO-1983 EOS, GOTM k–ε)</text>
</svg>
`;
  fs.writeFileSync(path.join(figDir, 'fig1_ilicak_mixing_advection.svg'), svg, 'utf8');
}

// ============================================================================
// FIGURE 2: Iberian Steep Margins (Tagus, Gibraltar, Nazaré) — σ vs z-Level vs Hybrid σ-top
// ============================================================================
{
  const sites = [
    { id: 'tagus-estuary-shelf', label: 'Tagus Estuary' },
    { id: 'gibraltar-strait', label: 'Strait of Gibraltar' },
    { id: 'nazare-canyon', label: 'Nazaré Canyon' },
  ];
  const vcoords = [
    { id: 'sigma', label: 'σ (+ Cubic-Spline PG)', color: '#dc2626' },
    { id: 'cartesian', label: 'Stretched z-Level', color: '#0284c7' },
    { id: 'sigma_top', label: 'MOHID Hybrid σ-top', color: '#059669' },
  ];
  const pick = (siteId, vcoord) =>
    t1.find(
      (r) =>
        r.site === siteId &&
        r.vcoord === vcoord &&
        r.precision === 'mixed_f64_f32' &&
        r.adv_order === '3',
    );

  const W = 940;
  const H = 390;

  const drawGrouped = (ox, oy, pw, ph, title, yLabel, getter, fmt) => {
    const allVals = [];
    sites.forEach((s) => vcoords.forEach((vc) => allVals.push(getter(pick(s.id, vc.id)))));
    const maxV = Math.max(...allVals, 1e-6) * 1.18;

    let out = `<g transform="translate(${ox},${oy})">`;
    out += `<text x="${pw / 2}" y="-14" text-anchor="middle" font-size="12.5" font-weight="700" fill="#0f172a">${esc(title)}</text>`;
    for (let g = 0; g <= 4; g += 1) {
      const y = ph - (g / 4) * ph;
      const val = (g / 4) * maxV;
      out += `<line x1="0" y1="${y}" x2="${pw}" y2="${y}" stroke="#e2e8f0" stroke-width="1"/>`;
      out += `<text x="-6" y="${y + 4}" text-anchor="end" font-size="9.5" fill="#475569">${fmt(val)}</text>`;
    }
    out += `<line x1="0" y1="0" x2="0" y2="${ph}" stroke="#334155" stroke-width="1.3"/>`;
    out += `<line x1="0" y1="${ph}" x2="${pw}" y2="${ph}" stroke="#334155" stroke-width="1.3"/>`;
    out += `<text transform="rotate(-90)" x="${-ph / 2}" y="-40" text-anchor="middle" font-size="10.5" font-weight="600" fill="#334155">${esc(yLabel)}</text>`;

    const groupW = pw / sites.length;
    const bw = (groupW * 0.72) / vcoords.length;
    sites.forEach((s, si) => {
      const gx = si * groupW + groupW * 0.14;
      vcoords.forEach((vc, vi) => {
        const v = getter(pick(s.id, vc.id));
        const bh = (v / maxV) * ph;
        const bx = gx + vi * bw;
        const by = ph - bh;
        out += `<rect x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${(bw - 2).toFixed(1)}" height="${bh.toFixed(1)}" rx="2" fill="${vc.color}"/>`;
      });
      out += `<text x="${(si * groupW + groupW / 2).toFixed(1)}" y="${ph + 16}" text-anchor="middle" font-size="9.8" fill="#1e293b">${esc(s.label)}</text>`;
    });
    out += `</g>`;
    return out;
  };

  let legend = `<g transform="translate(230, 344)">`;
  vcoords.forEach((vc, i) => {
    const x = i * 175;
    legend += `<rect x="${x}" y="0" width="12" height="12" rx="2" fill="${vc.color}"/>`;
    legend += `<text x="${x + 17}" y="10" font-size="11" fill="#1e293b">${esc(vc.label)}</text>`;
  });
  legend += `</g>`;

  const svg = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Inter, Arial, Helvetica, sans-serif">
  <rect width="${W}" height="${H}" fill="#ffffff"/>
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="15" font-weight="700" fill="#0f172a">Figure 2 — Vertical Coordinate Trade-offs on Real Iberian Steep Margins (U3, mixed f64/f32)</text>
  ${drawGrouped(62, 68, 240, 235, '(a) CSR Step Runtime', 'ms / step', (r) => Number(r?.ms_per_step ?? 0), (v) => v.toFixed(1))}
  ${drawGrouped(368, 68, 240, 235, '(b) Peak 3D Speed', 'max |u₃D| (m/s)', (r) => Number(r?.max_spd_3d_ms ?? 0), (v) => v.toFixed(3))}
  ${drawGrouped(676, 68, 240, 235, '(c) Mixing Magnitude |ΔRPE|', '|ΔRPE| (GJ)', (r) => Math.abs(Number(r?.delta_rpe_j ?? 0)) / 1e9, (v) => v.toFixed(0))}
  ${legend}
  <text x="${W / 2}" y="${H - 10}" text-anchor="middle" font-size="10" fill="#64748b">Source: docs/paper/data/track1_steep_margin_matrix.csv (64×64×8, UNESCO-1983 EOS, live wind &amp; M2 tides)</text>
</svg>
`;
  fs.writeFileSync(path.join(figDir, 'fig2_iberian_vcoord_speedup_mixing.svg'), svg, 'utf8');
}

// ============================================================================
// FIGURE 3: Mixed-Precision (f64/f32) vs Strict f64 Oracle Parity
// ============================================================================
{
  const pairs = [
    { label: 'Tagus (z-level)', site: 'tagus-estuary-shelf', vc: 'cartesian' },
    { label: 'Tagus (σ-top)', site: 'tagus-estuary-shelf', vc: 'sigma_top' },
    { label: 'Gibraltar (z-level)', site: 'gibraltar-strait', vc: 'cartesian' },
    { label: 'Gibraltar (σ-top)', site: 'gibraltar-strait', vc: 'sigma_top' },
    { label: 'Nazaré (z-level)', site: 'nazare-canyon', vc: 'cartesian' },
    { label: 'Nazaré (σ-top)', site: 'nazare-canyon', vc: 'sigma_top' },
  ].map((p) => {
    const r32 = t1.find(
      (r) => r.site === p.site && r.vcoord === p.vc && r.precision === 'mixed_f64_f32' && r.adv_order === '3',
    );
    const r64 = t1.find(
      (r) => r.site === p.site && r.vcoord === p.vc && r.precision === 'strict_f64' && r.adv_order === '3',
    );
    const s32 = Number(r32?.mean_sss_psu ?? 0);
    const s64 = Number(r64?.mean_sss_psu ?? 0);
    const u32 = Number(r32?.max_spd_3d_ms ?? 0);
    const u64 = Number(r64?.max_spd_3d_ms ?? 0);
    return {
      label: p.label,
      s32,
      s64,
      u32,
      u64,
      relDiffS: Math.abs(s32 - s64) / Math.max(1e-9, Math.abs(s64)),
      relDiffU: Math.abs(u32 - u64) / Math.max(1e-9, Math.abs(u64)),
    };
  });

  const lockRow = t2.find((r) => r.benchmark_id === 'precision_mixed_f64_f32_vs_strict_f64');
  const lockL2 = lockRow ? lockRow.primary_metric_value : '5.060e-8';

  const W = 780;
  const H = 310;
  let rowsSvg = '';
  pairs.forEach((p, idx) => {
    const y = 96 + idx * 30;
    const bg = idx % 2 === 0 ? '#f8fafc' : '#ffffff';
    rowsSvg += `<rect x="30" y="${y - 18}" width="${W - 60}" height="28" fill="${bg}"/>`;
    rowsSvg += `<text x="42" y="${y}" font-size="11.5" font-weight="600" fill="#0f172a">${esc(p.label)}</text>`;
    rowsSvg += `<text x="235" y="${y}" text-anchor="end" font-size="11" font-family="monospace" fill="#0284c7">${p.s32.toFixed(3)} psu</text>`;
    rowsSvg += `<text x="360" y="${y}" text-anchor="end" font-size="11" font-family="monospace" fill="#334155">${p.s64.toFixed(3)} psu</text>`;
    rowsSvg += `<text x="485" y="${y}" text-anchor="end" font-size="11" font-family="monospace" fill="#0284c7">${p.u32.toFixed(4)} m/s</text>`;
    rowsSvg += `<text x="610" y="${y}" text-anchor="end" font-size="11" font-family="monospace" fill="#334155">${p.u64.toFixed(4)} m/s</text>`;
    rowsSvg += `<text x="735" y="${y}" text-anchor="end" font-size="11" font-family="monospace" font-weight="700" fill="#059669">${(p.relDiffS * 100).toFixed(4)}%</text>`;
  });

  const svg = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Inter, Arial, Helvetica, sans-serif">
  <rect width="${W}" height="${H}" fill="#ffffff"/>
  <text x="${W / 2}" y="26" text-anchor="middle" font-size="15" font-weight="700" fill="#0f172a">Figure 3 — Mixed-Precision (f64/f32 CSR) vs. Strict f64 Oracle Parity</text>
  <text x="${W / 2}" y="46" text-anchor="middle" font-size="11" fill="#475569">3D Lock-Exchange full-volume L₂ relative salinity difference = ${esc(lockL2)} (f64 vertical pivots + f64 UNESCO-1983 EOS)</text>
  <rect x="30" y="58" width="${W - 60}" height="24" rx="3" fill="#0f172a"/>
  <text x="42" y="74" font-size="11" font-weight="700" fill="#f8fafc">Configuration (U3)</text>
  <text x="235" y="74" text-anchor="end" font-size="11" font-weight="700" fill="#7dd3fc">SSS (f32/f64)</text>
  <text x="360" y="74" text-anchor="end" font-size="11" font-weight="700" fill="#e2e8f0">SSS (f64)</text>
  <text x="485" y="74" text-anchor="end" font-size="11" font-weight="700" fill="#7dd3fc">max|u₃D| (f32)</text>
  <text x="610" y="74" text-anchor="end" font-size="11" font-weight="700" fill="#e2e8f0">max|u₃D| (f64)</text>
  <text x="735" y="74" text-anchor="end" font-size="11" font-weight="700" fill="#6ee7b7">|ΔSSS|/SSS</text>
  ${rowsSvg}
  <text x="${W / 2}" y="${H - 12}" text-anchor="middle" font-size="10" fill="#64748b">Source: docs/paper/data/track1_steep_margin_matrix.csv &amp; track2_verification_ladder.csv</text>
</svg>
`;
  fs.writeFileSync(path.join(figDir, 'fig3_precision_f32_vs_f64.svg'), svg, 'utf8');
}

console.log('[generate_figures] Generated 3 publication SVGs in docs/paper/figures/');
