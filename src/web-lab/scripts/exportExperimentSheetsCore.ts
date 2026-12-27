/**
 * Local CLI Batch Exporter for SHEL Model-Agnostic Experiment Setup Sheets.
 *
 * Exports Baseline (full univocal contract) and Simplified (non-default only) sheets
 * in Markdown (.md), HTML (.html), LaTeX (.tex), and PDF (.pdf via local `pdflatex`)
 * for inclusion in Zenodo DOI artefacts and peer-reviewed manuscripts.
 */

import { execFileSync } from 'node:child_process';
import { mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import path from 'node:path';
import {
  ALL_EXPERIMENT_MODES,
  type ExperimentSetupContract,
  type ScenarioConfig,
  type SheetFormat,
  type SheetVariant,
} from '../src/contracts';
import {
  buildExperimentContract,
  buildExperimentSheetFile,
  buildModeBaselineContract,
  renderExperimentSheetLatex,
} from '../src/features/experiment-sheets';
import { SCENARIO_PRESETS } from '../src/features/builder/presets';
import { parseScenarioJson } from '../src/features/builder/serialization';
import { BAROCLINIC_PRESETS } from '../src/features/baroclinic/baroclinicPresets';
import { FV_PRESETS } from '../src/features/fv-controls/fvPresets';
import { PLANETARY_FLAGSHIP_PRESETS } from '../src/features/planetary/planetaryPresets';
import {
  GFD_STRATIFIED_3D_PRESETS,
  GFD_WAVES_VORTICES_PRESETS,
} from '../src/features/presets-gfd/gfdAtlasPresets';
import { GFD_PRESETS } from '../src/features/presets-gfd/gfdPresets';
import { HYDRO3D_PRESETS } from '../src/features/presets-gfd/hydro3dPresets';

interface CliOptions {
  baselines: boolean;
  experiments: string[];
  inputPath?: string;
  variants: SheetVariant[];
  formats: Array<SheetFormat | 'pdf'>;
  outDir: string;
  standaloneLatex: boolean;
  help: boolean;
}

function parseArgs(argv: string[]): CliOptions {
  const opts: CliOptions = {
    baselines: false,
    experiments: [],
    variants: ['baseline', 'simplified'],
    formats: ['markdown', 'html', 'latex'],
    outDir: path.resolve(process.cwd(), '../../output/experiment-sheets'),
    standaloneLatex: false,
    help: false,
  };

  for (let i = 0; i < argv.length; i++) {
    const arg = argv[i];
    if (arg === '--help' || arg === '-h') {
      opts.help = true;
    } else if (arg === '--baselines') {
      opts.baselines = true;
    } else if (arg === '--standalone-latex') {
      opts.standaloneLatex = true;
    } else if (arg === '--experiment' && argv[i + 1]) {
      opts.experiments.push(
        ...argv[++i]
          .split(',')
          .map((s) => s.trim())
          .filter(Boolean),
      );
    } else if (arg === '--input' && argv[i + 1]) {
      opts.inputPath = path.resolve(process.cwd(), argv[++i]);
    } else if (arg === '--variant' && argv[i + 1]) {
      const v = argv[++i].trim().toLowerCase();
      if (v === 'both') opts.variants = ['baseline', 'simplified'];
      else if (v === 'baseline' || v === 'simplified') opts.variants = [v];
      else throw new Error(`Invalid --variant "${v}". Expected baseline | simplified | both.`);
    } else if (arg === '--format' && argv[i + 1]) {
      const raw = argv[++i]
        .split(',')
        .map((s) => s.trim().toLowerCase())
        .filter(Boolean);
      const mapped: Array<SheetFormat | 'pdf'> = [];
      for (const f of raw) {
        if (f === 'md' || f === 'markdown') mapped.push('markdown');
        else if (f === 'html') mapped.push('html');
        else if (f === 'tex' || f === 'latex') mapped.push('latex');
        else if (f === 'pdf') mapped.push('pdf');
        else throw new Error(`Invalid --format "${f}". Expected markdown, html, latex, pdf.`);
      }
      opts.formats = Array.from(new Set(mapped));
    } else if (arg === '--out' && argv[i + 1]) {
      opts.outDir = path.resolve(process.cwd(), argv[++i]);
    }
  }

  if (!opts.baselines && opts.experiments.length === 0 && !opts.inputPath) {
    // Sensible default: export all 6 mode baselines
    opts.baselines = true;
  }

  return opts;
}

function listAllBuiltInExperiments(): ScenarioConfig[] {
  const byId = new Map<string, ScenarioConfig>();
  const all: ScenarioConfig[] = [
    ...SCENARIO_PRESETS.map((p) => p.create()),
    ...FV_PRESETS,
    ...GFD_PRESETS,
    ...BAROCLINIC_PRESETS,
    ...HYDRO3D_PRESETS,
    ...GFD_WAVES_VORTICES_PRESETS,
    ...GFD_STRATIFIED_3D_PRESETS,
    ...PLANETARY_FLAGSHIP_PRESETS,
  ];
  for (const sc of all) {
    if (!byId.has(sc.id)) byId.set(sc.id, sc);
  }
  return Array.from(byId.values());
}

function compilePdfWithPdflatex(texContent: string, outPdfPath: string): void {
  const dir = path.dirname(outPdfPath);
  const base = path.basename(outPdfPath, '.pdf');
  const tmpTex = path.join(dir, `${base}.__tmp__.tex`);
  writeFileSync(tmpTex, texContent, 'utf8');
  try {
    execFileSync(
      'pdflatex',
      ['-interaction=nonstopmode', '-halt-on-error', `-output-directory=${dir}`, tmpTex],
      { stdio: 'pipe' },
    );
    // Second pass for longtable column widths
    execFileSync(
      'pdflatex',
      ['-interaction=nonstopmode', '-halt-on-error', `-output-directory=${dir}`, tmpTex],
      { stdio: 'pipe' },
    );
    const producedPdf = path.join(dir, `${base}.__tmp__.pdf`);
    writeFileSync(outPdfPath, readFileSync(producedPdf));
  } finally {
    for (const ext of ['.tex', '.pdf', '.aux', '.log', '.out']) {
      rmSync(path.join(dir, `${base}.__tmp__${ext}`), { force: true });
    }
  }
}

function printHelp(): void {
  console.log(`SHEL Experiment Setup Sheet Exporter

Usage:
  npm run export:sheets -- [options]

Options:
  --baselines                  Export the 6 canonical mode baseline reference sheets
  --experiment <id1,id2|all>   Export built-in experiment(s) by ID, or "all"
  --input <path/to/file.json>  Export a custom shel-scenario/v1 JSON experiment
  --variant <baseline|simplified|both>
                               Sheet variant (default: both)
  --format <md,html,tex,pdf>   Comma-separated output formats (default: markdown,html,latex)
  --standalone-latex           Emit standalone compilable .tex documents
  --out <directory>            Output directory (default: ../../output/experiment-sheets)
  -h, --help                   Show this help message
`);
}

function main(): void {
  const opts = parseArgs(process.argv.slice(2));
  if (opts.help) {
    printHelp();
    return;
  }

  mkdirSync(opts.outDir, { recursive: true });

  const targets: Array<{ contract: ExperimentSetupContract; variants: SheetVariant[] }> = [];

  if (opts.baselines) {
    for (const mode of ALL_EXPERIMENT_MODES) {
      targets.push({
        contract: buildModeBaselineContract(mode),
        variants: ['baseline'],
      });
    }
  }

  if (opts.experiments.length > 0) {
    const catalog = listAllBuiltInExperiments();
    const byId = new Map(catalog.map((c) => [c.id, c]));
    const selected = opts.experiments.includes('all')
      ? catalog
      : opts.experiments.map((id) => {
          const found = byId.get(id);
          if (!found) {
            throw new Error(
              `Unknown experiment ID "${id}". Available IDs: ${catalog.map((c) => c.id).slice(0, 10).join(', ')} ... (${catalog.length} total)`,
            );
          }
          return found;
        });
    for (const sc of selected) {
      targets.push({
        contract: buildExperimentContract(sc),
        variants: opts.variants,
      });
    }
  }

  if (opts.inputPath) {
    const raw = readFileSync(opts.inputPath, 'utf8');
    const parsed = parseScenarioJson(raw);
    if (!parsed.ok) {
      throw new Error(`Failed to parse ${opts.inputPath}: ${parsed.error}`);
    }
    targets.push({
      contract: buildExperimentContract(parsed.scenario),
      variants: opts.variants,
    });
  }

  const manifestEntries: Array<{
    experimentId: string;
    title: string;
    mode: string;
    fingerprint: string;
    totalParameters: number;
    modifiedParameters: number;
    files: string[];
  }> = [];

  for (const target of targets) {
    const { contract, variants } = target;
    const files: string[] = [];

    for (const variant of variants) {
      for (const fmt of opts.formats) {
        if (fmt === 'pdf') {
          const slug = contract.experimentId.replace(/[^a-zA-Z0-9._-]+/g, '-');
          const filename = `${slug}.${variant}.sheet.pdf`;
          const outPath = path.join(opts.outDir, filename);
          const standaloneTex = renderExperimentSheetLatex(contract, {
            variant,
            standaloneLatex: true,
          });
          compilePdfWithPdflatex(standaloneTex, outPath);
          files.push(filename);
        } else {
          const built = buildExperimentSheetFile(contract, fmt, {
            variant,
            standaloneLatex: fmt === 'latex' ? opts.standaloneLatex : false,
          });
          const outPath = path.join(opts.outDir, built.filename);
          writeFileSync(outPath, built.content, 'utf8');
          files.push(built.filename);
        }
      }
    }

    manifestEntries.push({
      experimentId: contract.experimentId,
      title: contract.title,
      mode: contract.mode,
      fingerprint: contract.fingerprint,
      totalParameters: contract.totalParameters,
      modifiedParameters: contract.modifiedParameters,
      files,
    });
  }

  const manifestPath = path.join(opts.outDir, 'manifest.json');
  writeFileSync(
    manifestPath,
    JSON.stringify(
      {
        schemaVersion: 'shel-experiment-contract/v1',
        exportedAtIso: new Date().toISOString(),
        count: manifestEntries.length,
        experiments: manifestEntries,
      },
      null,
      2,
    ) + '\n',
    'utf8',
  );

  console.log(
    `Exported ${manifestEntries.length} experiment contract(s) (${manifestEntries.reduce((n, e) => n + e.files.length, 0)} files) -> ${opts.outDir}`,
  );
}

main();
