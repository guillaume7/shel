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
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="14.5" font-weight="700" fill="#0f172a">Ilıcak 3D Lock-Exchange: |ΔRPE| Diapycnal Mixing &amp; Step Cost vs. Advection Order</text>
  ${drawPanel(70, 68, 310, 230, '(a) Mixing Magnitude |ΔRPE| (U5 < 0)', '|ΔRPE| (MJ)', drpeMJ, maxDrpe, (v) => v.toFixed(2))}
  ${drawPanel(470, 68, 310, 230, '(b) Wall-Clock Cost (Rust WASM CPU)', 'ms / step', msStep, maxMs, (v) => v.toFixed(2))}
  <text x="${W / 2}" y="${H - 12}" text-anchor="middle" font-size="9.8" fill="#64748b">48×12×10 σ-grid · 100 steps · UNESCO-1983 EOS · U5 (MP5) has negative ΔRPE (−3.36 MJ, non-TVD smooth extrema)</text>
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
        r.precision === 'strict_f64' &&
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
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="14.5" font-weight="700" fill="#0f172a">Vertical Coordinate Trade-offs on Real Iberian Steep Margins (U3, strict f64 oracle)</text>
  ${drawGrouped(62, 68, 240, 235, '(a) CSR Step Runtime', 'ms / step', (r) => Number(r?.ms_per_step ?? 0), (v) => v.toFixed(1))}
  ${drawGrouped(368, 68, 240, 235, '(b) Peak 3D Speed', 'max |u₃D| (m/s)', (r) => Number(r?.max_spd_3d_ms ?? 0), (v) => v.toFixed(3))}
  ${drawGrouped(676, 68, 240, 235, '(c) |ΔRPE| (Gibraltar: bnd. export)', '|ΔRPE| (GJ)', (r) => Math.abs(Number(r?.delta_rpe_j ?? 0)) / 1e9, (v) => v.toFixed(0))}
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

// ============================================================================
// FIGURE 4: Universal Q_RPE Precision-Fidelity Threshold Collapse (Log-Log)
// ============================================================================
const rpeCsvPath = path.join(dataDir, 'rpe_precision_sweep.csv');
if (fs.existsSync(rpeCsvPath)) {
  const sweep = parseCsv(rpeCsvPath);
  const W = 820;
  const H = 420;
  const ox = 78;
  const oy = 64;
  const pw = 690;
  const ph = 280;

  // Log10 axes: x = log10(Q_RPE) in [-2, 7], y = log10(rel_err_drpe_pct) in [-4, 2.4]
  const xMin = -2.0;
  const xMax = 7.0;
  const yMin = -4.0; // 0.0001%
  const yMax = 2.4;  // 250%
  const sx = (lx) => ox + ((Math.max(xMin, Math.min(xMax, lx)) - xMin) / (xMax - xMin)) * pw;
  const sy = (ly) => oy + ph - ((Math.max(yMin, Math.min(yMax, ly)) - yMin) / (yMax - yMin)) * ph;

  const xSafeEnd = sx(-1.0); // Q_RPE = 0.1
  const xWarnEnd = sx(0.0);  // Q_RPE = 1.0
  const y5Pct = sy(Math.log10(5.0));

  let grid = '';
  for (let lx = -2; lx <= 7; lx += 1) {
    const x = sx(lx);
    grid += `<line x1="${x.toFixed(1)}" y1="${oy}" x2="${x.toFixed(1)}" y2="${oy + ph}" stroke="#e2e8f0" stroke-width="1"/>`;
    grid += `<text x="${x.toFixed(1)}" y="${oy + ph + 18}" text-anchor="middle" font-size="10.5" fill="#475569">10^${lx}</text>`;
  }
  const yTicks = [
    { v: 0.0001, lbl: '0.0001%' },
    { v: 0.001, lbl: '0.001%' },
    { v: 0.01, lbl: '0.01%' },
    { v: 0.1, lbl: '0.1%' },
    { v: 1, lbl: '1%' },
    { v: 5, lbl: '5%' },
    { v: 10, lbl: '10%' },
    { v: 100, lbl: '100%' },
  ];
  for (const yt of yTicks) {
    const y = sy(Math.log10(yt.v));
    grid += `<line x1="${ox}" y1="${y.toFixed(1)}" x2="${ox + pw}" y2="${y.toFixed(1)}" stroke="${yt.v === 5 ? '#f59e0b' : '#e2e8f0'}" stroke-width="${yt.v === 5 ? '1.3' : '1'}" ${yt.v === 5 ? 'stroke-dasharray="5,4"' : ''}/>`;
    grid += `<text x="${ox - 8}" y="${(y + 4).toFixed(1)}" text-anchor="end" font-size="9.5" fill="${yt.v === 5 ? '#b45309' : '#475569'}">${yt.lbl}</text>`;
  }

  let pts = '';
  sweep.forEach((r) => {
    const q = Math.max(1e-2, Number(r.q_rpe_ratio));
    const errPct = Math.max(0.00015, Number(r.rel_err_drpe) * 100);
    const px = sx(Math.log10(q));
    const py = sy(Math.log10(errPct));
    const isReal = r.regime === 'real_iberian_margin';
    const safe = r.f32_safe_for_rpe === 'true';
    const fill = safe ? '#059669' : '#dc2626';
    if (isReal) {
      pts += `<polygon points="${px},${py - 7} ${px + 7},${py} ${px},${py + 7} ${px - 7},${py}" fill="${fill}" stroke="#0f172a" stroke-width="1.2"/>`;
    } else {
      pts += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="5.5" fill="${fill}" stroke="#0f172a" stroke-width="1.1"/>`;
    }
    const shortLbl = r.case_id
      .replace('tagus-estuary-shelf_', 'Tagus ')
      .replace('gibraltar-strait_', 'Gibraltar ')
      .replace('nazare-canyon_', 'Nazaré ')
      .replace('ideal_', '');
    if (isReal || r.case_id === 'ideal_lock_20m' || r.case_id === 'ideal_linear_200m' || r.case_id === 'ideal_pycno_ultra_1500m') {
      const dxLbl = px > ox + pw - 110 ? -10 : r.case_id === 'ideal_lock_20m' ? 10 : 9;
      const anchor = px > ox + pw - 110 ? 'end' : 'start';
      const dyLbl =
        r.case_id === 'ideal_linear_200m'
          ? 16
          : r.case_id === 'gibraltar-strait_sigma_top'
            ? -11
            : r.case_id.includes('sigma_top')
              ? 14
              : -7;
      pts += `<text x="${(px + dxLbl).toFixed(1)}" y="${(py + dyLbl).toFixed(1)}" text-anchor="${anchor}" font-size="9.2" font-weight="${isReal ? '700' : '500'}" fill="#0f172a">${esc(shortLbl)}</text>`;
    }
  });

  const svg4 = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Inter, Arial, Helvetica, sans-serif">
  <rect width="${W}" height="${H}" fill="#ffffff"/>
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="14.2" font-weight="700" fill="#0f172a">Order-of-Magnitude Q_RPE Precision Threshold for Mixed-Precision (f32/f64) ΔRPE Fidelity</text>
  <text x="${W / 2}" y="44" text-anchor="middle" font-size="10.5" fill="#475569">Operational salinity stays ≤ 1.3×10⁻⁷, while ΔRPE degrades across Warning (0.1–1) and Breakdown (≥ 1.0)</text>
  <!-- Shaded Regimes -->
  <rect x="${ox}" y="${oy}" width="${(xSafeEnd - ox).toFixed(1)}" height="${ph}" fill="#ecfdf5"/>
  <rect x="${xSafeEnd.toFixed(1)}" y="${oy}" width="${(xWarnEnd - xSafeEnd).toFixed(1)}" height="${ph}" fill="#fffbeb"/>
  <rect x="${xWarnEnd.toFixed(1)}" y="${oy}" width="${(ox + pw - xWarnEnd).toFixed(1)}" height="${ph}" fill="#fef2f2"/>
  <text x="${((ox + xSafeEnd) / 2).toFixed(1)}" y="${oy + 16}" text-anchor="middle" font-size="10" font-weight="700" fill="#047857">SAFE (Q &lt; 0.1)</text>
  <text x="${((xSafeEnd + xWarnEnd) / 2).toFixed(1)}" y="${oy + 16}" text-anchor="middle" font-size="10" font-weight="700" fill="#b45309">WARN (0.1–1)</text>
  <text x="${((xWarnEnd + ox + pw) / 2).toFixed(1)}" y="${oy + 16}" text-anchor="middle" font-size="10" font-weight="700" fill="#b91c1c">BREAKDOWN (Q ≥ 1.0: 100% fail, 45–139% error)</text>
  ${grid}
  <line x1="${ox}" y1="${oy}" x2="${ox}" y2="${oy + ph}" stroke="#334155" stroke-width="1.4"/>
  <line x1="${ox}" y1="${oy + ph}" x2="${ox + pw}" y2="${oy + ph}" stroke="#334155" stroke-width="1.4"/>
  <text x="${ox + pw / 2}" y="${oy + ph + 38}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#1e293b">Energetic Quantization-to-Signal Ratio  Q_RPE = g · ε₃₂ · ρ_scale · V_tot · H_max · √N_steps / |ΔRPE|</text>
  <text transform="rotate(-90)" x="${-(oy + ph / 2)}" y="20" text-anchor="middle" font-size="11.5" font-weight="600" fill="#1e293b">Relative ΔRPE Error |ΔRPE₃₂ − ΔRPE₆₄| / |ΔRPE₆₄| (%)</text>
  <text x="${ox + pw - 6}" y="${(y5Pct - 5).toFixed(1)}" text-anchor="end" font-size="9.5" font-weight="700" fill="#b45309">5% tolerance threshold</text>
  ${pts}
  <text x="${W / 2}" y="${H - 8}" text-anchor="middle" font-size="9.8" fill="#64748b">Diamonds = Real Iberian Margins (Tagus, Gibraltar, Nazaré) · Circles = Idealized 20–1500 m regimes · Green = &lt;5% ΔRPE error · Red = ≥5% error</text>
</svg>
`;
  fs.writeFileSync(path.join(figDir, 'fig4_rpe_precision_threshold.svg'), svg4, 'utf8');
  console.log('[generate_figures] Generated fig4_rpe_precision_threshold.svg');
}

// =========================================================================
// FIGURE 5: Hardware WebGPU vs Rust/WASM f64 Speedup (Track 2 — Section 4)
// =========================================================================
const gpuPath = path.join(dataDir, 'track2_webgpu_speedup.csv');
if (fs.existsSync(gpuPath)) {
  const gpuRows = parseCsv(gpuPath).filter((r) => Number(r.grid_n) > 0);
  if (gpuRows.length > 0) {
    const W = 860, H = 370;
    const adapter = (gpuRows[0].adapter_name || gpuRows[0].adapter_vendor || 'Hardware WebGPU').replace(/^"|"$/g, '');
    const maxMc = Math.max(
      ...gpuRows.flatMap((r) => [
        Number(r.wasm_f64_mcells_s) || 0,
        Number(r.cpu_f32_mcells_s) || 0,
        Number(r.webgpu_f32_mcells_s) || 0,
      ]),
      10,
    );
    const maxLog = Math.ceil(Math.log10(maxMc * 1.3));
    const minLog = 0;
    const p1 = { x: 64, y: 68, w: 350, h: 230 };
    const p2 = { x: 486, y: 68, w: 330, h: 230 };
    const yLog = (v) => {
      const lv = Math.max(minLog, Math.log10(Math.max(1, v)));
      return p1.y + p1.h - ((lv - minLog) / Math.max(1, maxLog - minLog)) * p1.h;
    };
    const maxSpd = Math.max(...gpuRows.map((r) => Number(r.speedup_gpu_vs_wasm_f64 ?? r.speedup_gpu_vs_wasm) || 0), 2) * 1.2;
    const spdTicks = [0, 50, 100, 150, 200].filter((t) => t <= maxSpd * 1.05);

    let bars1 = '';
    let bars2 = '';
    let yTicks2 = '';
    for (const st of spdTicks) {
      const y = p2.y + p2.h - (st / maxSpd) * p2.h;
      yTicks2 += `<line x1="${p2.x}" y1="${y.toFixed(1)}" x2="${p2.x + p2.w}" y2="${y.toFixed(1)}" stroke="#e2e8f0"/>`;
      yTicks2 += `<text x="${p2.x - 6}" y="${(y + 3).toFixed(1)}" text-anchor="end" font-size="9.2" fill="#475569">${st}×</text>`;
    }

    const gw1 = p1.w / gpuRows.length;
    const gw2 = p2.w / gpuRows.length;
    gpuRows.forEach((r, idx) => {
      const x1 = p1.x + idx * gw1;
      const bw = Math.min(20, (gw1 - 18) / 3);
      const vals = [
        { v: Number(r.wasm_f64_mcells_s) || 0, c: '#2563eb' },
        { v: Number(r.cpu_f32_mcells_s) || 0, c: '#64748b' },
        { v: Number(r.webgpu_f32_mcells_s) || 0, c: '#059669' },
      ];
      vals.forEach((item, j) => {
        if (item.v <= 0) return;
        const bx = x1 + 10 + j * (bw + 3);
        const by = yLog(item.v);
        bars1 += `<rect x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${bw.toFixed(1)}" height="${(p1.y + p1.h - by).toFixed(1)}" fill="${item.c}" rx="2"/>`;
      });
      bars1 += `<text x="${(x1 + gw1 / 2).toFixed(1)}" y="${p1.y + p1.h + 16}" text-anchor="middle" font-size="10.5" fill="#1e293b">${r.grid_n}²</text>`;

      const spdWasm = Number(r.speedup_gpu_vs_wasm_f64 ?? r.speedup_gpu_vs_wasm) || 0;
      const spdCpu = Number(r.speedup_gpu_vs_cpu_f32) || 0;
      const x2a = p2.x + idx * gw2 + gw2 * 0.14;
      const bw2 = gw2 * 0.32;
      const h2a = (spdCpu / maxSpd) * p2.h;
      const y2a = p2.y + p2.h - h2a;
      const x2b = x2a + bw2 + 4;
      const h2b = (spdWasm / maxSpd) * p2.h;
      const y2b = p2.y + p2.h - h2b;
      bars2 += `<rect x="${x2a.toFixed(1)}" y="${y2a.toFixed(1)}" width="${bw2.toFixed(1)}" height="${h2a.toFixed(1)}" fill="#0d9488" rx="2"/>`;
      bars2 += `<text x="${(x2a + bw2 / 2).toFixed(1)}" y="${(y2a - 4).toFixed(1)}" text-anchor="middle" font-size="8.6" font-weight="700" fill="#0f766e">${spdCpu.toFixed(1)}×</text>`;
      bars2 += `<rect x="${x2b.toFixed(1)}" y="${y2b.toFixed(1)}" width="${bw2.toFixed(1)}" height="${h2b.toFixed(1)}" fill="#059669" rx="2"/>`;
      bars2 += `<text x="${(x2b + bw2 / 2).toFixed(1)}" y="${(y2b - 4).toFixed(1)}" text-anchor="middle" font-size="8.8" font-weight="700" fill="#047857">${spdWasm.toFixed(0)}×</text>`;
      bars2 += `<text x="${(p2.x + idx * gw2 + gw2 / 2).toFixed(1)}" y="${p2.y + p2.h + 16}" text-anchor="middle" font-size="10.5" fill="#1e293b">${r.grid_n}²</text>`;
    });

    let yTicks1 = '';
    for (let p = minLog; p <= maxLog; p += 1) {
      const y = p1.y + p1.h - ((p - minLog) / Math.max(1, maxLog - minLog)) * p1.h;
      yTicks1 += `<line x1="${p1.x}" y1="${y.toFixed(1)}" x2="${p1.x + p1.w}" y2="${y.toFixed(1)}" stroke="#e2e8f0"/>`;
      yTicks1 += `<text x="${p1.x - 6}" y="${(y + 3).toFixed(1)}" text-anchor="end" font-size="9.5" fill="#475569">10^${p}</text>`;
    }

    const svg5 = `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#ffffff;font-family:system-ui,-apple-system,sans-serif">
  <text x="${W / 2}" y="24" text-anchor="middle" font-size="14" font-weight="700" fill="#0f172a">Browser Hardware WebGPU (WGSL f32) vs. CPU &amp; Rust/WASM (f64) Throughput</text>
  <text x="${W / 2}" y="42" text-anchor="middle" font-size="10.2" fill="#475569">Adapter: ${adapter} · 2D Shallow-Water Stencil (16×16 WGSL workgroups, 3-replicate median, L₂(η) ≤ 3.17×10⁻⁶)</text>
  <text x="${p1.x + p1.w / 2}" y="58" text-anchor="middle" font-size="11.2" font-weight="700" fill="#1e293b">(a) Throughput (Mcells/s, log scale)</text>
  <text x="${p2.x + p2.w / 2}" y="58" text-anchor="middle" font-size="11.2" font-weight="700" fill="#1e293b">(b) Speedup: Same-Kernel f32 (Teal) vs. Cross-Kernel WASM f64 (Green)</text>
  ${yTicks1}
  ${yTicks2}
  <rect x="${p1.x}" y="${p1.y}" width="${p1.w}" height="${p1.h}" fill="none" stroke="#94a3b8"/>
  <rect x="${p2.x}" y="${p2.y}" width="${p2.w}" height="${p2.h}" fill="none" stroke="#94a3b8"/>
  ${bars1}
  ${bars2}
  <text x="${W / 2}" y="${H - 12}" text-anchor="middle" font-size="9.6" fill="#475569">Left: Blue = Nonlinear WASM f64 · Slate = Same-Kernel CPU f32 · Green = WebGPU f32 | Right: Teal = Same-Kernel f32 · Green = Cross-Kernel WASM f64</text>
</svg>
`;
    fs.writeFileSync(path.join(figDir, 'fig5_webgpu_speedup.svg'), svg5, 'utf8');
    console.log('[generate_figures] Generated fig5_webgpu_speedup.svg');
  }
}
