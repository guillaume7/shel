/**
 * Model-Agnostic Experiment Setup Sheet Renderers:
 *   - Markdown (`.md`) — GitHub-Flavored Markdown tables
 *   - HTML (`.html`)   — Self-contained, print/PDF-ready academic setup sheet
 *   - LaTeX (`.tex`)   — Publication-grade `booktabs` table (fragment or standalone PDF-ready doc)
 *   - PDF              — Browser print-to-PDF helper (CLI uses `pdflatex` on standalone `.tex`)
 *
 * Supports both:
 *   - `variant: 'baseline'`   (complete univocal contract of all parameters)
 *   - `variant: 'simplified'` (only non-default parameters relative to the mode baseline)
 */

import {
  EXPERIMENT_SECTION_LABELS,
  EXPERIMENT_SECTION_ORDER,
  type ExperimentParameterRow,
  type ExperimentSectionId,
  type ExperimentSetupContract,
  type ScenarioConfig,
  type SheetFormat,
  type SheetRenderOptions,
} from '../../contracts';
import { buildExperimentContract } from './contractBuilder';

function resolveContract(
  input: ExperimentSetupContract | ScenarioConfig,
): ExperimentSetupContract {
  if ('schemaVersion' in input && input.schemaVersion === 'shel-experiment-contract/v1') {
    return input;
  }
  return buildExperimentContract(input as ScenarioConfig);
}

function selectRows(
  contract: ExperimentSetupContract,
  variant: SheetRenderOptions['variant'],
): ExperimentParameterRow[] {
  if (variant === 'simplified') {
    return contract.parameters.filter((p) => !p.isDefault);
  }
  return contract.parameters;
}

function groupBySection(
  rows: readonly ExperimentParameterRow[],
): Array<{ section: ExperimentSectionId; label: string; rows: ExperimentParameterRow[] }> {
  const out: Array<{ section: ExperimentSectionId; label: string; rows: ExperimentParameterRow[] }> =
    [];
  for (const sec of EXPERIMENT_SECTION_ORDER) {
    const secRows = rows.filter((r) => r.section === sec);
    if (secRows.length > 0) {
      out.push({ section: sec, label: EXPERIMENT_SECTION_LABELS[sec], rows: secRows });
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// Escaping Helpers
// ---------------------------------------------------------------------------

function escapeMd(text: string): string {
  return text.replace(/\|/g, '\\|').replace(/\r?\n/g, ' ');
}

function escapeHtml(text: string): string {
  return text
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

export function escapeLatex(text: string): string {
  const map: Record<string, string> = {
    '°': '$^\\circ$',
    '⁰': '$^0$',
    '¹': '$^1$',
    '²': '$^2$',
    '³': '$^3$',
    '⁴': '$^4$',
    '⁵': '$^5$',
    '⁶': '$^6$',
    '⁷': '$^7$',
    '⁸': '$^8$',
    '⁹': '$^9$',
    '⁻¹': '$^{-1}$',
    '⁻': '$^{-}$',
    '⁺': '$^{+}$',
    '·': '$\\cdot$',
    '×': '$\\times$',
    '±': '$\\pm$',
    '≈': '$\\approx$',
    '≤': '$\\le$',
    '≥': '$\\ge$',
    '→': '$\\rightarrow$',
    '↔': '$\\leftrightarrow$',
    '∞': '$\\infty$',
    '√': '$\\sqrt{}$',
    '–': '--',
    '—': '---',
    '−': '-',
    'Δ': '$\\Delta$',
    'Ω': '$\\Omega$',
    'α': '$\\alpha$',
    'β': '$\\beta$',
    'γ': '$\\gamma$',
    'δ': '$\\delta$',
    'ε': '$\\varepsilon$',
    'ζ': '$\\zeta$',
    'η': '$\\eta$',
    'θ': '$\\theta$',
    'κ': '$\\kappa$',
    'λ': '$\\lambda$',
    'μ': '$\\mu$',
    'ν': '$\\nu$',
    'ξ': '$\\xi$',
    'π': '$\\pi$',
    'ρ': '$\\rho$',
    'σ': '$\\sigma$',
    'τ': '$\\tau$',
    'φ': '$\\phi$',
    'χ': '$\\chi$',
    'ψ': '$\\psi$',
    'ω': '$\\omega$',
    '₀': '$_0$',
    '₁': '$_1$',
    '₂': '$_2$',
    '₃': '$_3$',
    '₄': '$_4$',
    '₅': '$_5$',
    '₆': '$_6$',
    '₇': '$_7$',
    '₈': '$_8$',
    '₉': '$_9$',
    'ₓ': '$_x$',
    'ᵧ': '$_y$',
    '\u0304': '',
  };

  let out = text
    .replace(/\\/g, '\\textbackslash{}')
    .replace(/([&%$#_{}])/g, '\\$1')
    .replace(/~/g, '\\textasciitilde{}')
    .replace(/\^/g, '\\textasciicircum{}')
    .replace(/⁻([0-9⁰¹²³⁴⁵⁶⁷⁸⁹]+)/g, (_m, exp: string) => {
      const ascii = exp.replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]/g, (d) => '0123456789'['⁰¹²³⁴⁵⁶⁷⁸⁹'.indexOf(d)]);
      return `$^{-${ascii}}$`;
    });

  for (const [ch, rep] of Object.entries(map)) {
    if (ch !== '⁻¹' && out.includes(ch)) {
      out = out.split(ch).join(rep);
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// 1. Markdown Renderer
// ---------------------------------------------------------------------------

export function renderExperimentSheetMarkdown(
  input: ExperimentSetupContract | ScenarioConfig,
  options: Partial<SheetRenderOptions> = {},
): string {
  const contract = resolveContract(input);
  const variant = options.variant ?? 'baseline';
  const includeDerived = options.includeDerivedScales ?? true;
  const includeCrosswalk = options.includeModelCrosswalk ?? variant === 'baseline';
  const rows = selectRows(contract, variant);
  const groups = groupBySection(rows);
  const title = options.titleOverride ?? contract.title;
  const variantLabel =
    variant === 'simplified'
      ? 'Simplified Setup Sheet (Non-Default Parameters Only)'
      : 'Baseline Setup Sheet (Full Univocal Contract)';

  const lines: string[] = [];
  lines.push(`# ${title}`);
  lines.push('');
  lines.push(`> **${variantLabel}** · Schema \`${contract.schemaVersion}\` · Fingerprint \`${contract.fingerprint}\``);
  lines.push('');
  lines.push('| Field | Value |');
  lines.push('| :--- | :--- |');
  lines.push(`| **Experiment ID** | \`${escapeMd(contract.experimentId)}\` |`);
  lines.push(`| **Canonical Mode** | ${escapeMd(contract.modeMeta.label)} (\`${contract.mode}\`) |`);
  lines.push(`| **Governing Equations** | ${escapeMd(contract.modeMeta.governingEquations)} |`);
  lines.push(`| **Coordinate System** | ${escapeMd(contract.modeMeta.coordinateSystem)} |`);
  lines.push(
    `| **Parameters** | ${
      variant === 'simplified'
        ? `${rows.length} modified of ${contract.totalParameters} mode parameters (inherits \`${contract.mode}\` baseline defaults)`
        : `${contract.totalParameters} total (${contract.modifiedParameters} non-default)`
    } |`,
  );
  lines.push(
    `| **Reference Models** | ${escapeMd(contract.modeMeta.referenceModels.join(', '))} |`,
  );
  lines.push('');

  if (contract.description) {
    lines.push(contract.description);
    lines.push('');
  }

  if (rows.length === 0) {
    lines.push(
      `_All ${contract.totalParameters} parameters match the canonical \`${contract.mode}\` mode baseline defaults._`,
    );
    lines.push('');
  } else {
    for (const group of groups) {
      lines.push(`## ${group.label}`);
      lines.push('');
      if (variant === 'simplified') {
        lines.push('| Parameter | Symbol | Value | Mode Default | Units |');
        lines.push('| :--- | :---: | :--- | :--- | :---: |');
        for (const r of group.rows) {
          lines.push(
            `| ${escapeMd(r.label)} | ${escapeMd(r.symbol ?? '—')} | **${escapeMd(r.formattedValue)}** | ${escapeMd(r.formattedDefault)} | ${escapeMd(r.units)} |`,
          );
        }
      } else {
        lines.push('| Parameter | Symbol | Value | Default | Units | Status |');
        lines.push('| :--- | :---: | :--- | :--- | :---: | :---: |');
        for (const r of group.rows) {
          const valCell = r.isDefault
            ? escapeMd(r.formattedValue)
            : `**${escapeMd(r.formattedValue)}**`;
          const status = r.isDefault ? 'Default' : 'Modified';
          lines.push(
            `| ${escapeMd(r.label)} | ${escapeMd(r.symbol ?? '—')} | ${valCell} | ${escapeMd(r.formattedDefault)} | ${escapeMd(r.units)} | ${status} |`,
          );
        }
      }
      lines.push('');
    }
  }

  if (includeDerived && contract.derivedScales.length > 0) {
    lines.push('## Derived Physical Scales');
    lines.push('');
    lines.push('| Scale | Symbol | Value | Units |');
    lines.push('| :--- | :---: | :--- | :---: |');
    for (const s of contract.derivedScales) {
      lines.push(
        `| ${escapeMd(s.label)} | ${escapeMd(s.symbol ?? '—')} | ${escapeMd(s.value)} | ${escapeMd(s.units)} |`,
      );
    }
    lines.push('');
  }

  if (includeCrosswalk && contract.modelCrosswalk.length > 0) {
    lines.push('## Model-Agnostic Crosswalk (ROMS / MOHID / NEMO)');
    lines.push('');
    lines.push('| Concept | SHEL | ROMS | MOHID | NEMO |');
    lines.push('| :--- | :--- | :--- | :--- | :--- |');
    for (const m of contract.modelCrosswalk) {
      lines.push(
        `| ${escapeMd(m.concept)} | ${escapeMd(m.shel)} | ${escapeMd(m.roms)} | ${escapeMd(m.mohid)} | ${escapeMd(m.nemo)} |`,
      );
    }
    lines.push('');
  }

  lines.push(
    `---\n_Generated by SHEL Experiment Contract Exporter (\`${contract.schemaVersion}\`, \`${contract.fingerprint}\`)._`,
  );
  lines.push('');
  return lines.join('\n');
}

// ---------------------------------------------------------------------------
// 2. HTML Renderer (Self-Contained, Print/PDF-Ready)
// ---------------------------------------------------------------------------

export function renderExperimentSheetHtml(
  input: ExperimentSetupContract | ScenarioConfig,
  options: Partial<SheetRenderOptions> = {},
): string {
  const contract = resolveContract(input);
  const variant = options.variant ?? 'baseline';
  const includeDerived = options.includeDerivedScales ?? true;
  const includeCrosswalk = options.includeModelCrosswalk ?? variant === 'baseline';
  const rows = selectRows(contract, variant);
  const groups = groupBySection(rows);
  const title = options.titleOverride ?? contract.title;
  const variantLabel =
    variant === 'simplified'
      ? 'Simplified Setup Sheet (Non-Default Parameters Only)'
      : 'Baseline Setup Sheet (Full Univocal Contract)';

  const sectionHtml =
    rows.length === 0
      ? `<p class="empty-note">All ${contract.totalParameters} parameters match the canonical <code>${escapeHtml(contract.mode)}</code> mode baseline defaults.</p>`
      : groups
          .map((group) => {
            const trs = group.rows
              .map((r) => {
                const rowClass = r.isDefault ? 'row-default' : 'row-modified';
                if (variant === 'simplified') {
                  return `<tr class="${rowClass}">
            <td>${escapeHtml(r.label)}</td>
            <td class="sym">${escapeHtml(r.symbol ?? '—')}</td>
            <td class="val"><strong>${escapeHtml(r.formattedValue)}</strong></td>
            <td class="def">${escapeHtml(r.formattedDefault)}</td>
            <td class="unit">${escapeHtml(r.units)}</td>
          </tr>`;
                }
                return `<tr class="${rowClass}">
            <td>${escapeHtml(r.label)}</td>
            <td class="sym">${escapeHtml(r.symbol ?? '—')}</td>
            <td class="val">${r.isDefault ? escapeHtml(r.formattedValue) : `<strong>${escapeHtml(r.formattedValue)}</strong>`}</td>
            <td class="def">${escapeHtml(r.formattedDefault)}</td>
            <td class="unit">${escapeHtml(r.units)}</td>
            <td class="status"><span class="badge ${r.isDefault ? 'badge-def' : 'badge-mod'}">${r.isDefault ? 'Default' : 'Modified'}</span></td>
          </tr>`;
              })
              .join('\n');

            const head =
              variant === 'simplified'
                ? '<tr><th>Parameter</th><th class="sym">Symbol</th><th>Value</th><th>Mode Default</th><th class="unit">Units</th></tr>'
                : '<tr><th>Parameter</th><th class="sym">Symbol</th><th>Value</th><th>Default</th><th class="unit">Units</th><th class="status">Status</th></tr>';

            return `<section class="sheet-section">
        <h2>${escapeHtml(group.label)}</h2>
        <table>
          <thead>${head}</thead>
          <tbody>${trs}</tbody>
        </table>
      </section>`;
          })
          .join('\n');

  const derivedHtml =
    includeDerived && contract.derivedScales.length > 0
      ? `<section class="sheet-section">
        <h2>Derived Physical Scales</h2>
        <table>
          <thead><tr><th>Scale</th><th class="sym">Symbol</th><th>Value</th><th class="unit">Units</th></tr></thead>
          <tbody>
            ${contract.derivedScales
              .map(
                (s) =>
                  `<tr><td>${escapeHtml(s.label)}</td><td class="sym">${escapeHtml(s.symbol ?? '—')}</td><td class="val">${escapeHtml(s.value)}</td><td class="unit">${escapeHtml(s.units)}</td></tr>`,
              )
              .join('\n')}
          </tbody>
        </table>
      </section>`
      : '';

  const crosswalkHtml =
    includeCrosswalk && contract.modelCrosswalk.length > 0
      ? `<section class="sheet-section">
        <h2>Model-Agnostic Crosswalk (ROMS / MOHID / NEMO)</h2>
        <table>
          <thead><tr><th>Concept</th><th>SHEL</th><th>ROMS</th><th>MOHID</th><th>NEMO</th></tr></thead>
          <tbody>
            ${contract.modelCrosswalk
              .map(
                (m) =>
                  `<tr><td><strong>${escapeHtml(m.concept)}</strong></td><td>${escapeHtml(m.shel)}</td><td>${escapeHtml(m.roms)}</td><td>${escapeHtml(m.mohid)}</td><td>${escapeHtml(m.nemo)}</td></tr>`,
              )
              .join('\n')}
          </tbody>
        </table>
      </section>`
      : '';

  return `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>${escapeHtml(title)} — SHEL Experiment Setup Sheet</title>
<style>
  :root {
    --ink: #0f172a;
    --muted: #475569;
    --border: #cbd5e1;
    --surface: #f8fafc;
    --accent: #0369a1;
    --mod-bg: #f0f9ff;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    padding: 28px 34px;
    font-family: "Inter", "Segoe UI", system-ui, -apple-system, sans-serif;
    font-size: 13px;
    line-height: 1.48;
    color: var(--ink);
    background: #ffffff;
  }
  .sheet { max-width: 960px; margin: 0 auto; }
  header.sheet-header {
    border-bottom: 2px solid var(--ink);
    padding-bottom: 12px;
    margin-bottom: 16px;
  }
  .kicker {
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    align-items: center;
    font-size: 11px;
    font-weight: 600;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--accent);
    margin-bottom: 6px;
  }
  .pill {
    display: inline-block;
    padding: 2px 7px;
    border-radius: 4px;
    background: #e0f2fe;
    color: #0c4a6e;
    font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
    font-size: 10.5px;
    text-transform: none;
  }
  h1 { margin: 0 0 6px; font-size: 20px; line-height: 1.25; }
  .desc { margin: 6px 0 0; color: var(--muted); font-size: 12.5px; }
  .meta-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
    gap: 8px 16px;
    padding: 10px 12px;
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 6px;
    margin-bottom: 18px;
    font-size: 12px;
  }
  .meta-grid dt { font-size: 10px; text-transform: uppercase; letter-spacing: 0.05em; color: var(--muted); }
  .meta-grid dd { margin: 2px 0 0; font-weight: 600; }
  .sheet-section { margin-bottom: 18px; break-inside: avoid; }
  h2 {
    font-size: 13.5px;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: var(--ink);
    border-bottom: 1px solid var(--border);
    padding-bottom: 4px;
    margin: 0 0 8px;
  }
  table { width: 100%; border-collapse: collapse; font-size: 12px; }
  th, td {
    padding: 5px 8px;
    border-bottom: 1px solid #e2e8f0;
    text-align: left;
    vertical-align: top;
  }
  thead th {
    background: var(--surface);
    border-top: 1.5px solid var(--ink);
    border-bottom: 1.5px solid var(--ink);
    font-size: 11px;
    text-transform: uppercase;
    letter-spacing: 0.03em;
    color: var(--muted);
  }
  tr.row-modified { background: var(--mod-bg); }
  td.sym, th.sym, td.unit, th.unit, td.status, th.status { text-align: center; white-space: nowrap; }
  td.val, td.def { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 11.5px; }
  .badge {
    display: inline-block;
    padding: 1px 6px;
    border-radius: 3px;
    font-size: 10px;
    font-weight: 600;
  }
  .badge-def { background: #f1f5f9; color: #475569; }
  .badge-mod { background: #0284c7; color: #ffffff; }
  .empty-note {
    padding: 12px;
    background: var(--surface);
    border: 1px dashed var(--border);
    border-radius: 6px;
    color: var(--muted);
    font-style: italic;
  }
  footer.sheet-footer {
    margin-top: 22px;
    padding-top: 10px;
    border-top: 1px solid var(--border);
    font-size: 11px;
    color: var(--muted);
    display: flex;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 8px;
  }
  @page { size: A4 portrait; margin: 14mm; }
  @media print {
    body { padding: 0; font-size: 11px; }
    .sheet { max-width: none; }
    tr.row-modified { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
    .badge-mod { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  }
</style>
</head>
<body>
  <article class="sheet" data-schema="${escapeHtml(contract.schemaVersion)}" data-fingerprint="${escapeHtml(contract.fingerprint)}">
    <header class="sheet-header">
      <div class="kicker">
        <span>${escapeHtml(variantLabel)}</span>
        <span class="pill">${escapeHtml(contract.modeMeta.label)} (${escapeHtml(contract.mode)})</span>
        <span class="pill">${escapeHtml(contract.fingerprint)}</span>
      </div>
      <h1>${escapeHtml(title)}</h1>
      ${contract.description ? `<p class="desc">${escapeHtml(contract.description)}</p>` : ''}
    </header>

    <dl class="meta-grid">
      <div><dt>Experiment ID</dt><dd><code>${escapeHtml(contract.experimentId)}</code></dd></div>
      <div><dt>Governing Equations</dt><dd>${escapeHtml(contract.modeMeta.governingEquations)}</dd></div>
      <div><dt>Coordinate System</dt><dd>${escapeHtml(contract.modeMeta.coordinateSystem)}</dd></div>
      <div><dt>Parameters</dt><dd>${
        variant === 'simplified'
          ? `${rows.length} modified / ${contract.totalParameters} total (inherits ${escapeHtml(contract.mode)} baseline)`
          : `${contract.totalParameters} total (${contract.modifiedParameters} modified)`
      }</dd></div>
      <div><dt>Cross-Model Targets</dt><dd>${escapeHtml(contract.modeMeta.referenceModels.join(', '))}</dd></div>
    </dl>

    ${sectionHtml}
    ${derivedHtml}
    ${crosswalkHtml}

    <footer class="sheet-footer">
      <span>SHEL Model-Agnostic Experiment Contract (<code>${escapeHtml(contract.schemaVersion)}</code>)</span>
      <span>Fingerprint: <code>${escapeHtml(contract.fingerprint)}</code></span>
    </footer>
  </article>
</body>
</html>
`;
}

// ---------------------------------------------------------------------------
// 3. LaTeX Renderer (`booktabs` / `longtable` fragment or standalone PDF doc)
// ---------------------------------------------------------------------------

export function renderExperimentSheetLatex(
  input: ExperimentSetupContract | ScenarioConfig,
  options: Partial<SheetRenderOptions> = {},
): string {
  const contract = resolveContract(input);
  const variant = options.variant ?? 'baseline';
  const includeDerived = options.includeDerivedScales ?? true;
  const includeCrosswalk = options.includeModelCrosswalk ?? variant === 'baseline';
  const standalone = options.standaloneLatex ?? false;
  const rows = selectRows(contract, variant);
  const groups = groupBySection(rows);
  const title = options.titleOverride ?? contract.title;
  const variantLabel =
    variant === 'simplified'
      ? 'Simplified Setup Sheet (Non-Default Parameters)'
      : 'Baseline Setup Sheet (Full Univocal Contract)';

  const safeLabel = `tab:shel-${contract.experimentId.replace(/[^a-zA-Z0-9_-]/g, '-')}-${variant}`;

  const bodyLines: string[] = [];
  bodyLines.push(`% SHEL Experiment Setup Contract (${contract.schemaVersion})`);
  bodyLines.push(`% Mode: ${contract.mode} | Fingerprint: ${contract.fingerprint}`);
  bodyLines.push(`% Requires: \\usepackage{booktabs,longtable,array}`);
  bodyLines.push('');

  const colSpec = variant === 'simplified' ? 'lcllc' : 'lcllcc';
  const numCols = variant === 'simplified' ? 5 : 6;
  const headerRow =
    variant === 'simplified'
      ? '\\textbf{Parameter} & \\textbf{Symbol} & \\textbf{Value} & \\textbf{Mode Default} & \\textbf{Units} \\\\'
      : '\\textbf{Parameter} & \\textbf{Symbol} & \\textbf{Value} & \\textbf{Default} & \\textbf{Units} & \\textbf{Status} \\\\';

  bodyLines.push(`\\begin{longtable}{${colSpec}}`);
  bodyLines.push(
    `\\caption{${escapeLatex(title)} --- ${escapeLatex(variantLabel)} (Mode: \\texttt{${escapeLatex(contract.mode)}}, Fingerprint: \\texttt{${escapeLatex(contract.fingerprint)}}).}\\label{${safeLabel}} \\\\`,
  );
  bodyLines.push('\\toprule');
  bodyLines.push(headerRow);
  bodyLines.push('\\midrule');
  bodyLines.push('\\endfirsthead');
  bodyLines.push('\\toprule');
  bodyLines.push(headerRow);
  bodyLines.push('\\midrule');
  bodyLines.push('\\endhead');
  bodyLines.push('\\midrule');
  bodyLines.push(`\\multicolumn{${numCols}}{r}{\\footnotesize\\emph{Continued on next page}} \\\\`);
  bodyLines.push('\\endfoot');
  bodyLines.push('\\bottomrule');
  bodyLines.push('\\endlastfoot');

  if (rows.length === 0) {
    bodyLines.push(
      `\\multicolumn{${numCols}}{l}{\\emph{All ${contract.totalParameters} parameters match the canonical \\texttt{${escapeLatex(contract.mode)}} mode baseline defaults.}} \\\\`,
    );
  } else {
    groups.forEach((group, gi) => {
      if (gi > 0) bodyLines.push('\\midrule');
      bodyLines.push(
        `\\multicolumn{${numCols}}{l}{\\textbf{\\textit{${escapeLatex(group.label)}}}} \\\\`,
      );
      for (const r of group.rows) {
        const sym = r.symbolLatex ? `$${r.symbolLatex}$` : r.symbol ? escapeLatex(r.symbol) : '---';
        const val = r.isDefault
          ? escapeLatex(r.formattedValue)
          : `\\textbf{${escapeLatex(r.formattedValue)}}`;
        const def = escapeLatex(r.formattedDefault);
        const unit = escapeLatex(r.units);
        if (variant === 'simplified') {
          bodyLines.push(`${escapeLatex(r.label)} & ${sym} & ${val} & ${def} & ${unit} \\\\`);
        } else {
          const st = r.isDefault ? 'Default' : '\\textbf{Mod.}';
          bodyLines.push(
            `${escapeLatex(r.label)} & ${sym} & ${val} & ${def} & ${unit} & ${st} \\\\`,
          );
        }
      }
    });
  }

  if (includeDerived && contract.derivedScales.length > 0) {
    bodyLines.push('\\midrule');
    bodyLines.push(`\\multicolumn{${numCols}}{l}{\\textbf{\\textit{Derived Physical Scales}}} \\\\`);
    for (const s of contract.derivedScales) {
      const sym = s.symbolLatex ? `$${s.symbolLatex}$` : s.symbol ? escapeLatex(s.symbol) : '---';
      if (variant === 'simplified') {
        bodyLines.push(
          `${escapeLatex(s.label)} & ${sym} & ${escapeLatex(s.value)} & --- & ${escapeLatex(s.units)} \\\\`,
        );
      } else {
        bodyLines.push(
          `${escapeLatex(s.label)} & ${sym} & ${escapeLatex(s.value)} & --- & ${escapeLatex(s.units)} & Derived \\\\`,
        );
      }
    }
  }

  bodyLines.push('\\end{longtable}');

  if (includeCrosswalk && contract.modelCrosswalk.length > 0) {
    bodyLines.push('');
    bodyLines.push('\\begin{table}[htbp]');
    bodyLines.push('\\centering');
    bodyLines.push('\\footnotesize');
    bodyLines.push(
      `\\caption{Model-agnostic equivalence crosswalk for \\texttt{${escapeLatex(contract.mode)}} across SHEL, ROMS, MOHID, and NEMO.}`,
    );
    bodyLines.push('\\begin{tabular}{lllll}');
    bodyLines.push('\\toprule');
    bodyLines.push('\\textbf{Concept} & \\textbf{SHEL} & \\textbf{ROMS} & \\textbf{MOHID} & \\textbf{NEMO} \\\\');
    bodyLines.push('\\midrule');
    for (const m of contract.modelCrosswalk) {
      bodyLines.push(
        `${escapeLatex(m.concept)} & ${escapeLatex(m.shel)} & ${escapeLatex(m.roms)} & ${escapeLatex(m.mohid)} & ${escapeLatex(m.nemo)} \\\\`,
      );
    }
    bodyLines.push('\\bottomrule');
    bodyLines.push('\\end{tabular}');
    bodyLines.push('\\end{table}');
  }

  const fragment = bodyLines.join('\n') + '\n';
  if (!standalone) return fragment;

  return [
    '\\documentclass[10pt,a4paper]{article}',
    '\\usepackage[utf8]{inputenc}',
    '\\usepackage[T1]{fontenc}',
    '\\usepackage[margin=16mm]{geometry}',
    '\\usepackage{booktabs}',
    '\\usepackage{longtable}',
    '\\usepackage{array}',
    '\\usepackage{amsmath}',
    '\\usepackage{hyperref}',
    '\\title{SHEL Experiment Setup Sheet: ' + escapeLatex(title) + '}',
    '\\author{SHEL Model-Agnostic Experiment Contract (\\texttt{' +
      escapeLatex(contract.schemaVersion) +
      '})}',
    '\\date{\\texttt{' + escapeLatex(contract.fingerprint) + '}}',
    '\\begin{document}',
    '\\maketitle',
    '\\noindent\\textbf{Mode:} ' +
      escapeLatex(contract.modeMeta.label) +
      ' (\\texttt{' +
      escapeLatex(contract.mode) +
      '}) \\\\',
    '\\noindent\\textbf{Governing Equations:} $' + contract.modeMeta.governingEquationsLatex + '$ \\\\',
    '\\noindent\\textbf{Coordinate System:} ' + escapeLatex(contract.modeMeta.coordinateSystem) + ' \\\\',
    contract.description
      ? '\\par\\smallskip\\noindent ' + escapeLatex(contract.description) + '\\par\\medskip'
      : '',
    '\\footnotesize',
    fragment,
    '\\end{document}',
    '',
  ].join('\n');
}

// ---------------------------------------------------------------------------
// Unified Export & Browser Download / Print-to-PDF Helpers
// ---------------------------------------------------------------------------

export function renderExperimentSheet(
  input: ExperimentSetupContract | ScenarioConfig,
  format: SheetFormat,
  options: Partial<SheetRenderOptions> = {},
): string {
  switch (format) {
    case 'markdown':
      return renderExperimentSheetMarkdown(input, options);
    case 'html':
      return renderExperimentSheetHtml(input, options);
    case 'latex':
      return renderExperimentSheetLatex(input, options);
  }
}

export function buildExperimentSheetFile(
  input: ExperimentSetupContract | ScenarioConfig,
  format: SheetFormat,
  options: Partial<SheetRenderOptions> = {},
): { filename: string; mimeType: string; content: string } {
  const contract = resolveContract(input);
  const variant = options.variant ?? 'baseline';
  const slug = (contract.experimentId || 'shel-experiment').replace(/[^a-zA-Z0-9._-]+/g, '-');
  const ext = format === 'markdown' ? 'md' : format === 'html' ? 'html' : 'tex';
  const mimeType =
    format === 'markdown'
      ? 'text/markdown;charset=utf-8'
      : format === 'html'
        ? 'text/html;charset=utf-8'
        : 'application/x-tex;charset=utf-8';
  return {
    filename: `${slug}.${variant}.sheet.${ext}`,
    mimeType,
    content: renderExperimentSheet(contract, format, options),
  };
}

export function downloadExperimentSheet(
  input: ExperimentSetupContract | ScenarioConfig,
  format: SheetFormat,
  options: Partial<SheetRenderOptions> = {},
): { filename: string } {
  const file = buildExperimentSheetFile(input, format, options);
  if (typeof document !== 'undefined' && typeof URL !== 'undefined') {
    const blob = new Blob([file.content], { type: file.mimeType });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = file.filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  return { filename: file.filename };
}

/**
 * Open a clean print-ready HTML setup sheet and trigger the browser's Print / Save as PDF dialog.
 */
export function printExperimentSheetPdf(
  input: ExperimentSetupContract | ScenarioConfig,
  options: Partial<SheetRenderOptions> = {},
): boolean {
  if (typeof window === 'undefined' || typeof document === 'undefined') return false;
  const html = renderExperimentSheetHtml(input, options);
  const popup = window.open('', '_blank', 'width=980,height=780');
  if (popup) {
    popup.document.open();
    popup.document.write(html);
    popup.document.close();
    popup.focus();
    setTimeout(() => popup.print(), 150);
    return true;
  }
  // Fallback if popups are blocked: hidden iframe print
  const iframe = document.createElement('iframe');
  iframe.style.position = 'fixed';
  iframe.style.width = '0';
  iframe.style.height = '0';
  iframe.style.border = '0';
  document.body.appendChild(iframe);
  const doc = iframe.contentWindow?.document;
  if (!doc) {
    document.body.removeChild(iframe);
    return false;
  }
  doc.open();
  doc.write(html);
  doc.close();
  setTimeout(() => {
    iframe.contentWindow?.focus();
    iframe.contentWindow?.print();
    setTimeout(() => document.body.removeChild(iframe), 1000);
  }, 150);
  return true;
}
