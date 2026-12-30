import { useMemo, useState } from 'react';
import {
  Check,
  Copy,
  Download,
  FileCode2,
  FileSpreadsheet,
  FileText,
  Printer,
  X,
} from 'lucide-react';
import {
  ALL_EXPERIMENT_MODES,
  EXPERIMENT_MODE_META,
  type ExperimentMode,
  type ScenarioConfig,
  type SheetFormat,
  type SheetVariant,
} from '../../contracts';
import { buildExperimentContract, buildModeBaselineContract } from './contractBuilder';
import {
  downloadExperimentSheet,
  printExperimentSheetPdf,
  renderExperimentSheet,
} from './sheetRenderers';
import { trackToolUsed } from '../../telemetry/analytics';

export interface ExperimentSheetModalProps {
  open: boolean;
  scenario: ScenarioConfig;
  onClose: () => void;
}

type SheetScope = 'experiment' | 'mode_baseline';

export function ExperimentSheetModal({ open, scenario, onClose }: ExperimentSheetModalProps) {
  const [scope, setScope] = useState<SheetScope>('experiment');
  const [variant, setVariant] = useState<SheetVariant>('simplified');
  const [format, setFormat] = useState<SheetFormat>('html');
  const [includeDerived, setIncludeDerived] = useState(true);
  const [includeCrosswalk, setIncludeCrosswalk] = useState(true);
  const [standaloneLatex, setStandaloneLatex] = useState(false);
  const [baselineModeOverride, setBaselineModeOverride] = useState<ExperimentMode | null>(null);
  const [copied, setCopied] = useState(false);
  const [statusMsg, setStatusMsg] = useState<string | null>(null);

  const experimentContract = useMemo(() => buildExperimentContract(scenario), [scenario]);
  const activeMode = baselineModeOverride ?? experimentContract.mode;

  const activeContract = useMemo(() => {
    if (scope === 'mode_baseline') {
      return buildModeBaselineContract(activeMode, {
        generatedAtIso: experimentContract.generatedAtIso,
      });
    }
    return experimentContract;
  }, [scope, activeMode, experimentContract]);

  const effectiveVariant: SheetVariant = scope === 'mode_baseline' ? 'baseline' : variant;

  const renderOpts = useMemo(
    () => ({
      variant: effectiveVariant,
      includeDerivedScales: includeDerived,
      includeModelCrosswalk: includeCrosswalk,
      standaloneLatex,
    }),
    [effectiveVariant, includeDerived, includeCrosswalk, standaloneLatex],
  );

  const renderedOutput = useMemo(
    () => renderExperimentSheet(activeContract, format, renderOpts),
    [activeContract, format, renderOpts],
  );

  if (!open) return null;

  const flash = (msg: string) => {
    setStatusMsg(msg);
    setTimeout(() => setStatusMsg(null), 2600);
  };

  const handleCopy = async () => {
    try {
      await navigator.clipboard.writeText(renderedOutput);
      setCopied(true);
      setTimeout(() => setCopied(false), 2000);
      flash(`Copied ${format.toUpperCase()} setup sheet to clipboard`);
      trackToolUsed('export', 'setup_sheet_copy', {
        format,
        use_case_id: scenario.id,
      });
    } catch {
      flash('Clipboard unavailable in this browser context');
    }
  };

  const handleDownload = (fmt: SheetFormat) => {
    const out = downloadExperimentSheet(activeContract, fmt, renderOpts);
    flash(`Downloaded ${out.filename}`);
    trackToolUsed('export', `setup_sheet_${fmt}`, {
      format: fmt,
      use_case_id: scenario.id,
    });
  };

  const handlePrintPdf = () => {
    const ok = printExperimentSheetPdf(activeContract, renderOpts);
    flash(ok ? 'Opened print dialog — choose "Save as PDF"' : 'Unable to open print preview');
    trackToolUsed('export', 'setup_sheet_pdf', {
      use_case_id: scenario.id,
      ok,
    });
  };

  return (
    <div
      className="fixed inset-0 z-50 flex items-center justify-center bg-slate-950/80 p-3 backdrop-blur-sm sm:p-5"
      role="dialog"
      aria-modal="true"
      aria-label="Experiment Setup Sheet Exporter"
      data-testid="experiment-sheet-modal"
      onClick={(e) => {
        if (e.target === e.currentTarget) onClose();
      }}
    >
      <div className="flex h-[88vh] w-full max-w-5xl flex-col overflow-hidden rounded-2xl border border-slate-700/80 bg-slate-900 shadow-2xl">
        {/* Header */}
        <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 bg-slate-950/90 px-4 py-3">
          <div className="min-w-0">
            <div className="flex flex-wrap items-center gap-2">
              <FileSpreadsheet className="h-4 w-4 text-cyan-400" />
              <h2 className="truncate text-sm font-bold text-slate-100">
                Experiment Setup Sheet — {activeContract.title}
              </h2>
              <span className="rounded border border-cyan-500/40 bg-cyan-950/70 px-1.5 py-0.5 font-mono text-[10px] font-semibold text-cyan-300">
                {activeContract.modeMeta.label}
              </span>
              <span
                className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 font-mono text-[10px] text-slate-400"
                title="Deterministic canonical contract fingerprint for Zenodo DOI provenance"
              >
                {activeContract.fingerprint}
              </span>
            </div>
            <p className="mt-0.5 text-[11px] text-slate-400">
              Model-agnostic contract ({activeContract.schemaVersion}) ·{' '}
              <span className="text-slate-200 font-medium">
                {activeContract.modifiedParameters} non-default
              </span>{' '}
              of {activeContract.totalParameters} parameters · Targets:{' '}
              {activeContract.modeMeta.referenceModels.join(', ')}
            </p>
          </div>
          <button
            type="button"
            onClick={onClose}
            aria-label="Close setup sheet modal"
            data-testid="experiment-sheet-close-btn"
            className="rounded-lg border border-slate-700 bg-slate-800 p-1.5 text-slate-300 hover:bg-slate-700 hover:text-white"
          >
            <X className="h-4 w-4" />
          </button>
        </div>

        {/* Controls Strip */}
        <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 bg-slate-900/90 px-4 py-2.5 text-xs">
          {/* Scope & Variant */}
          <div className="flex flex-wrap items-center gap-2">
            <div className="inline-flex rounded-lg border border-slate-700 bg-slate-950 p-0.5">
              <button
                type="button"
                data-testid="sheet-variant-simplified"
                onClick={() => {
                  setScope('experiment');
                  setVariant('simplified');
                }}
                className={`rounded-md px-2.5 py-1 text-[11px] font-semibold transition ${
                  scope === 'experiment' && variant === 'simplified'
                    ? 'bg-cyan-600 text-white'
                    : 'text-slate-300 hover:text-white'
                }`}
              >
                Simplified ({experimentContract.modifiedParameters} non-default)
              </button>
              <button
                type="button"
                data-testid="sheet-variant-baseline"
                onClick={() => {
                  setScope('experiment');
                  setVariant('baseline');
                }}
                className={`rounded-md px-2.5 py-1 text-[11px] font-semibold transition ${
                  scope === 'experiment' && variant === 'baseline'
                    ? 'bg-cyan-600 text-white'
                    : 'text-slate-300 hover:text-white'
                }`}
              >
                Baseline (All {experimentContract.totalParameters})
              </button>
              <button
                type="button"
                data-testid="sheet-scope-mode-baseline"
                onClick={() => setScope('mode_baseline')}
                className={`rounded-md px-2.5 py-1 text-[11px] font-semibold transition ${
                  scope === 'mode_baseline'
                    ? 'bg-indigo-600 text-white'
                    : 'text-slate-300 hover:text-white'
                }`}
              >
                Mode Defaults
              </button>
            </div>

            {scope === 'mode_baseline' && (
              <select
                value={activeMode}
                onChange={(e) => setBaselineModeOverride(e.target.value as ExperimentMode)}
                aria-label="Select canonical mode baseline"
                data-testid="sheet-mode-select"
                className="rounded-lg border border-slate-700 bg-slate-950 px-2 py-1 text-[11px] text-slate-200 focus:border-cyan-500 focus:outline-none"
              >
                {ALL_EXPERIMENT_MODES.map((m) => (
                  <option key={m} value={m}>
                    {EXPERIMENT_MODE_META[m].label} ({m})
                  </option>
                ))}
              </select>
            )}
          </div>

          {/* Format Tabs */}
          <div className="flex flex-wrap items-center gap-2">
            <div className="inline-flex rounded-lg border border-slate-700 bg-slate-950 p-0.5">
              {(
                [
                  { id: 'html', label: 'HTML Preview', icon: <FileSpreadsheet className="h-3 w-3" /> },
                  { id: 'markdown', label: 'Markdown', icon: <FileText className="h-3 w-3" /> },
                  { id: 'latex', label: 'LaTeX', icon: <FileCode2 className="h-3 w-3" /> },
                ] as const
              ).map((tab) => (
                <button
                  key={tab.id}
                  type="button"
                  data-testid={`sheet-format-${tab.id}`}
                  onClick={() => setFormat(tab.id)}
                  className={`inline-flex items-center gap-1 rounded-md px-2.5 py-1 text-[11px] font-semibold transition ${
                    format === tab.id
                      ? 'bg-slate-700 text-white'
                      : 'text-slate-400 hover:text-slate-200'
                  }`}
                >
                  {tab.icon}
                  {tab.label}
                </button>
              ))}
            </div>
          </div>
        </div>

        {/* Secondary Options Strip */}
        <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800/80 bg-slate-950/50 px-4 py-1.5 text-[11px] text-slate-300">
          <div className="flex flex-wrap items-center gap-4">
            <label className="inline-flex cursor-pointer items-center gap-1.5">
              <input
                type="checkbox"
                checked={includeDerived}
                onChange={(e) => setIncludeDerived(e.target.checked)}
                className="accent-cyan-500"
              />
              Derived physical scales
            </label>
            <label className="inline-flex cursor-pointer items-center gap-1.5">
              <input
                type="checkbox"
                checked={includeCrosswalk}
                onChange={(e) => setIncludeCrosswalk(e.target.checked)}
                className="accent-cyan-500"
              />
              ROMS / MOHID / NEMO crosswalk
            </label>
            {format === 'latex' && (
              <label className="inline-flex cursor-pointer items-center gap-1.5">
                <input
                  type="checkbox"
                  checked={standaloneLatex}
                  onChange={(e) => setStandaloneLatex(e.target.checked)}
                  className="accent-cyan-500"
                />
                Standalone PDF-ready LaTeX document
              </label>
            )}
          </div>
          {statusMsg && <span className="font-medium text-emerald-300">{statusMsg}</span>}
        </div>

        {/* Body Preview */}
        <div className="min-h-0 flex-1 overflow-hidden bg-slate-950">
          {format === 'html' ? (
            <iframe
              title="Experiment Setup Sheet HTML Preview"
              srcDoc={renderedOutput}
              className="h-full w-full border-0 bg-white"
              data-testid="sheet-html-preview"
            />
          ) : (
            <pre
              className="h-full w-full overflow-auto p-4 font-mono text-xs leading-relaxed text-slate-200"
              data-testid="sheet-code-preview"
            >
              {renderedOutput}
            </pre>
          )}
        </div>

        {/* Footer Export Actions */}
        <div className="flex flex-wrap items-center justify-between gap-2 border-t border-slate-800 bg-slate-950/90 px-4 py-2.5">
          <button
            type="button"
            onClick={handleCopy}
            data-testid="sheet-copy-btn"
            className="inline-flex items-center gap-1.5 rounded-lg border border-slate-700 bg-slate-800 px-3 py-1.5 text-xs font-medium text-slate-200 hover:bg-slate-700"
          >
            {copied ? <Check className="h-3.5 w-3.5 text-emerald-400" /> : <Copy className="h-3.5 w-3.5 text-cyan-400" />}
            Copy {format.toUpperCase()}
          </button>

          <div className="flex flex-wrap items-center gap-1.5">
            <button
              type="button"
              onClick={() => handleDownload('markdown')}
              data-testid="sheet-download-md-btn"
              className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-xs font-medium text-slate-200 hover:border-cyan-500/50 hover:bg-slate-700"
            >
              <Download className="h-3.5 w-3.5 text-cyan-400" />
              .md
            </button>
            <button
              type="button"
              onClick={() => handleDownload('html')}
              data-testid="sheet-download-html-btn"
              className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-xs font-medium text-slate-200 hover:border-cyan-500/50 hover:bg-slate-700"
            >
              <Download className="h-3.5 w-3.5 text-emerald-400" />
              .html
            </button>
            <button
              type="button"
              onClick={() => handleDownload('latex')}
              data-testid="sheet-download-tex-btn"
              className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-xs font-medium text-slate-200 hover:border-cyan-500/50 hover:bg-slate-700"
            >
              <Download className="h-3.5 w-3.5 text-amber-400" />
              .tex
            </button>
            <button
              type="button"
              onClick={handlePrintPdf}
              data-testid="sheet-export-pdf-btn"
              className="inline-flex items-center gap-1.5 rounded-lg bg-cyan-600 px-3 py-1.5 text-xs font-bold text-white shadow hover:bg-cyan-500"
            >
              <Printer className="h-3.5 w-3.5" />
              Export PDF
            </button>
          </div>
        </div>
      </div>
    </div>
  );
}
