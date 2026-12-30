import { useRef, useState } from 'react';
import {
  ArrowRight,
  Check,
  ChevronDown,
  ChevronRight,
  Copy,
  Download,
  FileArchive,
  GraduationCap,
  LayoutGrid,
  Link2,
  Search,
  Sparkles,
  Upload,
  X,
} from 'lucide-react';
import type { ScenarioConfig } from '../../contracts';
import { SCENARIO_PRESETS, type PresetCategory, type ScenarioPresetMeta } from './presets';
import { labExtensionRegistry } from '../../app/labExtensionRegistry';
import { MohidImporterPanel } from '../mohid-import';
import {
  decodeScenarioFromUrlToken,
  encodeScenarioToUrlToken,
  parseScenarioJson,
  serializeScenarioJson,
} from './serialization';
import { trackLabFeatureUsed, trackToolUsed } from '../../telemetry/analytics';

export interface PresetGalleryProps {
  scenario: ScenarioConfig;
  onSelectScenario: (next: ScenarioConfig) => void;
  onOpenAtlas?: () => void;
  variant?: 'bar' | 'grid';
}

const CATEGORY_META: Record<PresetCategory, { label: string; badge: string }> = {
  benchmark: {
    label: 'SHEL Benchmark',
    badge: 'border-emerald-500/40 bg-emerald-500/15 text-emerald-300',
  },
  gfd: {
    label: 'GFD Process',
    badge: 'border-cyan-500/40 bg-cyan-500/15 text-cyan-300',
  },
  coastal: {
    label: 'Coastal / Wet-Dry',
    badge: 'border-amber-500/40 bg-amber-500/15 text-amber-300',
  },
};

export function PresetGallery({
  scenario,
  onSelectScenario,
  onOpenAtlas,
  variant = 'grid',
}: PresetGalleryProps) {
  const [statusMsg, setStatusMsg] = useState<string | null>(null);
  const [errorMsg, setErrorMsg] = useState<string | null>(null);
  const [importOpen, setImportOpen] = useState(false);
  const [mohidImportOpen, setMohidImportOpen] = useState(false);
  const [importText, setImportText] = useState('');
  const [quickFilter, setQuickFilter] = useState('');
  const [quickListOpen, setQuickListOpen] = useState(false);
  const [copiedKey, setCopiedKey] = useState<'json' | 'url' | null>(null);
  const fileInputRef = useRef<HTMLInputElement | null>(null);

  const flashStatus = (msg: string) => {
    setErrorMsg(null);
    setStatusMsg(msg);
    setTimeout(() => setStatusMsg(null), 3500);
  };

  const handleLoadPreset = (preset: ScenarioPresetMeta) => {
    onSelectScenario(preset.create());
    flashStatus(`Loaded preset: ${preset.code} — ${preset.title}`);
  };

  const handleDownloadJson = () => {
    const json = serializeScenarioJson(scenario);
    const blob = new Blob([json], { type: 'application/json' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `${scenario.id || 'shel-scenario'}.json`;
    a.click();
    URL.revokeObjectURL(url);
    flashStatus(`Exported ${a.download}`);
    trackLabFeatureUsed('scenario_exported_json', { use_case_id: scenario.id });
    trackToolUsed('export', 'scenario_json_download', { use_case_id: scenario.id });
  };

  const handleCopyJson = async () => {
    try {
      await navigator.clipboard.writeText(serializeScenarioJson(scenario));
      setCopiedKey('json');
      setTimeout(() => setCopiedKey(null), 2000);
      flashStatus('Copied ScenarioConfig v1 JSON to clipboard');
      trackToolUsed('export', 'scenario_json_copy', { use_case_id: scenario.id });
    } catch {
      setErrorMsg('Clipboard unavailable in this browser context.');
    }
  };

  const handleShareUrl = async () => {
    const { token, strippedCustomArrays } = encodeScenarioToUrlToken(scenario);
    const baseUrl =
      typeof window !== 'undefined' ? `${window.location.origin}${window.location.pathname}` : '';
    const shareUrl = `${baseUrl}#scenario=${token}`;
    try {
      if (typeof window !== 'undefined' && window.history?.replaceState) {
        window.history.replaceState(null, '', `#scenario=${token}`);
      }
      await navigator.clipboard.writeText(shareUrl);
      setCopiedKey('url');
      setTimeout(() => setCopiedKey(null), 2200);
      flashStatus(
        strippedCustomArrays
          ? 'Share URL copied (large custom arrays omitted; use Export JSON for full painted grids).'
          : 'Shareable scenario URL copied to clipboard!'
      );
      trackToolUsed('export', 'share_url', {
        use_case_id: scenario.id,
        copied: true,
        stripped_custom_arrays: strippedCustomArrays,
      });
    } catch {
      flashStatus(`URL hash updated (#scenario=...)`);
      trackToolUsed('export', 'share_url', {
        use_case_id: scenario.id,
        copied: false,
        stripped_custom_arrays: strippedCustomArrays,
      });
    }
  };

  const handleImportSubmit = () => {
    const trimmed = importText.trim();
    if (!trimmed) return;
    const isJson = trimmed.startsWith('{') || trimmed.startsWith('[');
    const res = isJson
      ? parseScenarioJson(trimmed)
      : decodeScenarioFromUrlToken(trimmed);
    if (!res.ok) {
      setErrorMsg(res.error);
      return;
    }
    onSelectScenario(res.scenario);
    setImportOpen(false);
    setImportText('');
    flashStatus(`Imported scenario: ${res.scenario.name}`);
    trackLabFeatureUsed('scenario_imported_json', { use_case_id: res.scenario.id, source: isJson ? 'paste_json' : 'url_token' });
    trackToolUsed('import', isJson ? 'scenario_json_paste' : 'scenario_url_token', {
      use_case_id: res.scenario.id,
    });
  };

  const handleFileChange = (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = () => {
      const text = String(reader.result ?? '');
      const res = parseScenarioJson(text);
      if (!res.ok) {
        setErrorMsg(res.error);
      } else {
        onSelectScenario(res.scenario);
        flashStatus(`Imported ${file.name}`);
        trackLabFeatureUsed('scenario_imported_json', { use_case_id: res.scenario.id, source: 'file' });
        trackToolUsed('import', 'scenario_json_file', { use_case_id: res.scenario.id });
      }
    };
    reader.readAsText(file);
    e.target.value = '';
  };

  if (variant === 'bar') {
    return (
      <div className="flex flex-wrap items-center gap-1.5">
        <span className="inline-flex items-center gap-1 text-[11px] font-semibold uppercase tracking-wider text-slate-400">
          <Sparkles className="h-3.5 w-3.5 text-cyan-400" />
          Presets
        </span>
        <div className="flex flex-wrap items-center gap-1">
          {SCENARIO_PRESETS.map((p) => {
            const active = scenario.id === p.id;
            return (
              <button
                key={p.id}
                type="button"
                onClick={() => handleLoadPreset(p)}
                title={`${p.title} — ${p.subtitle}`}
                className={`rounded-md border px-2 py-1 text-[11px] font-medium transition ${
                  active
                    ? 'border-cyan-400 bg-cyan-600/30 text-cyan-100 shadow-sm'
                    : 'border-slate-700/80 bg-slate-900/70 text-slate-300 hover:border-slate-600 hover:bg-slate-800 hover:text-white'
                }`}
              >
                <span className="font-mono font-bold text-cyan-300">{p.code}</span>{' '}
                <span className="hidden xl:inline">{p.title.split(' ').slice(0, 2).join(' ')}</span>
              </button>
            );
          })}
        </div>
      </div>
    );
  }

  return (
    <div className="space-y-4">
      {/* Export / Import / Share Utility Bar */}
      <div className="rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div>
            <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Scenario I/O & Sharing
            </h3>
            <p className="text-[11px] text-slate-400">
              Export or import frozen <code className="text-cyan-300">shel-scenario/v1</code> JSON, or copy a
              shareable URL hash.
            </p>
          </div>
          <div className="flex flex-wrap items-center gap-1.5">
            <button
              type="button"
              onClick={handleDownloadJson}
              className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-800 px-2.5 py-1 text-[11px] font-medium text-slate-200 hover:bg-slate-700"
            >
              <Download className="h-3.5 w-3.5 text-cyan-400" />
              Export JSON
            </button>
            <button
              type="button"
              onClick={handleCopyJson}
              className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-800 px-2.5 py-1 text-[11px] font-medium text-slate-200 hover:bg-slate-700"
            >
              {copiedKey === 'json' ? (
                <Check className="h-3.5 w-3.5 text-emerald-400" />
              ) : (
                <Copy className="h-3.5 w-3.5 text-slate-400" />
              )}
              Copy JSON
            </button>
            <button
              type="button"
              onClick={() => setMohidImportOpen((v) => !v)}
              className="inline-flex items-center gap-1 rounded border border-amber-500/40 bg-amber-500/15 px-2.5 py-1 text-[11px] font-medium text-amber-200 hover:bg-amber-500/25"
            >
              <FileArchive className="h-3.5 w-3.5 text-amber-400" />
              Import MOHID .zip
            </button>
            <button
              type="button"
              onClick={() => setImportOpen((v) => !v)}
              className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-800 px-2.5 py-1 text-[11px] font-medium text-slate-200 hover:bg-slate-700"
            >
              <Upload className="h-3.5 w-3.5 text-amber-400" />
              Import JSON / URL
            </button>
            <button
              type="button"
              onClick={() => fileInputRef.current?.click()}
              className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-800 px-2.5 py-1 text-[11px] font-medium text-slate-200 hover:bg-slate-700"
            >
              Load File
            </button>
            <input
              ref={fileInputRef}
              type="file"
              accept=".json,application/json"
              onChange={handleFileChange}
              className="hidden"
            />
            <button
              type="button"
              onClick={handleShareUrl}
              className="inline-flex items-center gap-1 rounded border border-cyan-500/40 bg-cyan-500/15 px-2.5 py-1 text-[11px] font-medium text-cyan-200 hover:bg-cyan-500/25"
            >
              {copiedKey === 'url' ? (
                <Check className="h-3.5 w-3.5 text-emerald-400" />
              ) : (
                <Link2 className="h-3.5 w-3.5 text-cyan-300" />
              )}
              Share URL
            </button>
          </div>
        </div>

        {statusMsg && (
          <div className="mt-2 rounded border border-emerald-500/30 bg-emerald-950/40 px-2.5 py-1 text-[11px] text-emerald-300">
            {statusMsg}
          </div>
        )}
        {errorMsg && (
          <div className="mt-2 rounded border border-rose-500/40 bg-rose-950/40 px-2.5 py-1 text-[11px] text-rose-300">
            {errorMsg}
          </div>
        )}

        {mohidImportOpen && (
          <div className="mt-3 border-t border-slate-800 pt-2.5">
            <MohidImporterPanel
              scenario={scenario}
              onApplyScenario={(next) => {
                onSelectScenario(next);
                flashStatus(`Imported MOHID scenario: ${next.name}`);
              }}
            />
          </div>
        )}

        {importOpen && (
          <div className="mt-3 space-y-2 border-t border-slate-800 pt-2.5">
            <div className="flex items-center justify-between">
              <span className="text-[11px] font-medium text-slate-300">
                Paste ScenarioConfig JSON or a <code className="text-cyan-300">#scenario=...</code> share link:
              </span>
              <button
                type="button"
                onClick={() => setImportOpen(false)}
                className="text-slate-400 hover:text-white"
              >
                <X className="h-3.5 w-3.5" />
              </button>
            </div>
            <textarea
              value={importText}
              onChange={(e) => setImportText(e.target.value)}
              rows={5}
              placeholder='{"schemaVersion": "shel-scenario/v1", ...} or https://...#scenario=...'
              className="w-full rounded border border-slate-700 bg-slate-900 p-2 font-mono text-[11px] text-slate-200 focus:border-cyan-500 focus:outline-none"
            />
            <div className="flex justify-end gap-2">
              <button
                type="button"
                onClick={() => setImportOpen(false)}
                className="rounded px-2.5 py-1 text-[11px] text-slate-400 hover:text-white"
              >
                Cancel
              </button>
              <button
                type="button"
                onClick={handleImportSubmit}
                className="rounded bg-cyan-600 px-3 py-1 text-[11px] font-semibold text-white hover:bg-cyan-500"
              >
                Apply Imported Scenario
              </button>
            </div>
          </div>
        )}
      </div>

      {/* Active Experiment Summary + Experiment Atlas Discovery CTA */}
      <div className="rounded-lg border border-cyan-500/30 bg-gradient-to-br from-cyan-950/35 via-slate-900/90 to-slate-950 p-3.5">
        <div className="flex flex-wrap items-start justify-between gap-2">
          <div className="min-w-0 flex-1">
            <div className="text-[10px] font-bold uppercase tracking-wider text-cyan-300">
              Active Experiment
            </div>
            <div className="mt-0.5 text-sm font-semibold text-white">{scenario.name}</div>
            {scenario.teaches && (
              <p className="mt-1.5 text-[11px] leading-relaxed text-slate-300">
                <span className="inline-flex items-center gap-1 font-semibold text-cyan-300">
                  <GraduationCap className="h-3 w-3 shrink-0" />
                  Teaches:
                </span>{' '}
                {scenario.teaches}
              </p>
            )}
          </div>
          {onOpenAtlas && (
            <button
              type="button"
              onClick={onOpenAtlas}
              className="inline-flex shrink-0 items-center gap-1.5 rounded-lg bg-cyan-600 px-3 py-1.5 text-xs font-bold text-white shadow transition hover:bg-cyan-500"
            >
              <LayoutGrid className="h-3.5 w-3.5" />
              Browse Visual Atlas
              <ArrowRight className="h-3.5 w-3.5" />
            </button>
          )}
        </div>
      </div>

      {/* Compact Collapsible Quick-Switch Preset List */}
      <div className="rounded-lg border border-slate-800 bg-slate-950/50">
        <button
          type="button"
          onClick={() => setQuickListOpen((v) => !v)}
          className="flex w-full items-center justify-between px-3 py-2 text-left text-xs font-semibold text-slate-200 hover:bg-slate-900/70"
        >
          <span className="inline-flex items-center gap-1.5">
            {quickListOpen ? (
              <ChevronDown className="h-3.5 w-3.5 text-cyan-400" />
            ) : (
              <ChevronRight className="h-3.5 w-3.5 text-slate-400" />
            )}
            Quick-Switch Presets Inside Builder
          </span>
          <span className="font-mono text-[10px] text-slate-400">
            {SCENARIO_PRESETS.length +
              labExtensionRegistry
                .listPresetPacks()
                .reduce((s, p) => s + p.presets.length, 0)}{' '}
            presets
          </span>
        </button>

        {quickListOpen && (
          <div className="space-y-3 border-t border-slate-800 p-3">
            <div className="relative">
              <Search className="pointer-events-none absolute left-2.5 top-1/2 h-3.5 w-3.5 -translate-y-1/2 text-slate-500" />
              <input
                type="text"
                value={quickFilter}
                onChange={(e) => setQuickFilter(e.target.value)}
                placeholder="Filter curated flagship presets..."
                className="w-full rounded border border-slate-700 bg-slate-900 py-1 pl-8 pr-2 text-xs text-slate-200 placeholder:text-slate-500 focus:border-cyan-500 focus:outline-none"
              />
            </div>

            {/* Core Flagship Presets */}
            <div className="space-y-1.5">
              <div className="text-[10px] font-semibold uppercase tracking-wider text-slate-400">
                Core SHEL Benchmarks
              </div>
              <div className="grid grid-cols-1 gap-1.5">
                {SCENARIO_PRESETS.filter(
                  (p) =>
                    !quickFilter.trim() ||
                    `${p.code} ${p.title} ${p.teaches}`.toLowerCase().includes(quickFilter.toLowerCase()),
                ).map((p) => {
                  const isSelected = scenario.id === p.id;
                  const cat = CATEGORY_META[p.category];
                  return (
                    <button
                      key={p.id}
                      type="button"
                      onClick={() => handleLoadPreset(p)}
                      data-testid={`preset-card-${p.id}`}
                      className={`flex items-center justify-between gap-2 rounded-md border px-2.5 py-1.5 text-left transition ${
                        isSelected
                          ? 'border-cyan-400 bg-cyan-950/40 text-white'
                          : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-slate-600 hover:text-white'
                      }`}
                    >
                      <div className="min-w-0">
                        <span className="mr-1.5 font-mono text-[10px] font-bold text-cyan-300">{p.code}</span>
                        <span className="text-xs font-medium">{p.title}</span>
                      </div>
                      <span className={`shrink-0 rounded border px-1.5 py-0.5 text-[9.5px] ${cat.badge}`}>
                        {cat.label}
                      </span>
                    </button>
                  );
                })}
              </div>
            </div>

            {/* Extension Packs (All Presets) */}
            {labExtensionRegistry.listPresetPacks().map((pack) => {
              const matching = pack.presets.filter(
                (p) =>
                  !quickFilter.trim() ||
                  `${p.name} ${p.teaches ?? ''} ${p.description}`
                    .toLowerCase()
                    .includes(quickFilter.toLowerCase()),
              );
              if (matching.length === 0) return null;
              return (
                <div key={pack.id} className="space-y-1.5 pt-1">
                  <div className="text-[10px] font-semibold uppercase tracking-wider text-amber-300">
                    {pack.label}
                  </div>
                  <div className="grid grid-cols-1 gap-1.5">
                    {matching.map((p) => {
                      const isSelected = scenario.id === p.id;
                      const dimLabel = p.stage2?.enabled
                        ? '3D'
                        : p.twoLayer?.enabled
                          ? '2.5D'
                          : '2D';
                      return (
                        <button
                          key={p.id}
                          type="button"
                          onClick={() => {
                            onSelectScenario(structuredClone(p));
                            flashStatus(`Loaded preset: ${p.name}`);
                          }}
                          data-testid={`preset-card-${p.id}`}
                          className={`flex items-center justify-between gap-2 rounded-md border px-2.5 py-1.5 text-left transition ${
                            isSelected
                              ? 'border-amber-400 bg-amber-950/35 text-white'
                              : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-amber-500/50 hover:text-white'
                          }`}
                        >
                          <span className="truncate text-xs font-medium">{p.name}</span>
                          <span className="shrink-0 rounded bg-slate-950 px-1.5 py-0.5 font-mono text-[9.5px] text-cyan-300">
                            {dimLabel}
                          </span>
                        </button>
                      );
                    })}
                  </div>
                </div>
              );
            })}
          </div>
        )}
      </div>
    </div>
  );
}
