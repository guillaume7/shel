import { useRef, useState } from 'react';
import { Check, Copy, Download, FileArchive, GraduationCap, Link2, Sparkles, Upload, X } from 'lucide-react';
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

export interface PresetGalleryProps {
  scenario: ScenarioConfig;
  onSelectScenario: (next: ScenarioConfig) => void;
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

export function PresetGallery({ scenario, onSelectScenario, variant = 'grid' }: PresetGalleryProps) {
  const [statusMsg, setStatusMsg] = useState<string | null>(null);
  const [errorMsg, setErrorMsg] = useState<string | null>(null);
  const [importOpen, setImportOpen] = useState(false);
  const [mohidImportOpen, setMohidImportOpen] = useState(false);
  const [importText, setImportText] = useState('');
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
  };

  const handleCopyJson = async () => {
    try {
      await navigator.clipboard.writeText(serializeScenarioJson(scenario));
      setCopiedKey('json');
      setTimeout(() => setCopiedKey(null), 2000);
      flashStatus('Copied ScenarioConfig v1 JSON to clipboard');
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
    } catch {
      flashStatus(`URL hash updated (#scenario=...)`);
    }
  };

  const handleImportSubmit = () => {
    const trimmed = importText.trim();
    if (!trimmed) return;
    const res =
      trimmed.startsWith('{') || trimmed.startsWith('[')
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

      {/* Curated Core Preset Gallery */}
      <div className="grid grid-cols-1 gap-2.5 sm:grid-cols-2">
        {SCENARIO_PRESETS.map((p) => {
          const isSelected = scenario.id === p.id;
          const cat = CATEGORY_META[p.category];
          return (
            <button
              key={p.id}
              type="button"
              onClick={() => handleLoadPreset(p)}
              className={`group flex flex-col justify-between rounded-lg border p-3 text-left transition ${
                isSelected
                  ? 'border-cyan-400 bg-cyan-950/35 shadow-md shadow-cyan-950/40'
                  : 'border-slate-800 bg-slate-900/70 hover:border-slate-600 hover:bg-slate-800/80'
              }`}
              data-testid={`preset-card-${p.id}`}
            >
              <div>
                <div className="flex items-center justify-between gap-2">
                  <span className="font-mono text-xs font-bold text-cyan-300">{p.code}</span>
                  <span className={`rounded border px-1.5 py-0.5 text-[10px] font-medium ${cat.badge}`}>
                    {cat.label}
                  </span>
                </div>
                <div className="mt-1 text-sm font-semibold text-slate-100 group-hover:text-white">
                  {p.title}
                </div>
                <p className="mt-1 text-[11px] leading-relaxed text-slate-400">{p.subtitle}</p>
                {p.teaches && (
                  <div className="mt-2 rounded border border-cyan-500/20 bg-slate-950/70 px-2 py-1.5 text-[10.5px] leading-relaxed text-slate-300">
                    <span className="inline-flex items-center gap-1 font-semibold text-cyan-300">
                      <GraduationCap className="h-3 w-3 shrink-0" />
                      Teaches:
                    </span>{' '}
                    {p.teaches}
                  </div>
                )}
              </div>
              <div className="mt-2.5 flex flex-wrap gap-1">
                {p.highlights.map((tag) => (
                  <span
                    key={tag}
                    className="rounded bg-slate-950/80 px-1.5 py-0.5 font-mono text-[10px] text-slate-300"
                  >
                    {tag}
                  </span>
                ))}
              </div>
            </button>
          );
        })}
      </div>

      {/* Extension Preset Packs (GFD, Finite Volume, 2.5D Baroclinic, 3D Hydrostatic) */}
      {labExtensionRegistry.listPresetPacks().map((pack) => (
        <div key={pack.id} className="space-y-2 pt-2">
          <div className="flex items-center justify-between">
            <h4 className="text-[11px] font-semibold uppercase tracking-wider text-amber-300">
              {pack.label}
            </h4>
            <span className="font-mono text-[10px] text-slate-500">
              {pack.presets.length} presets
            </span>
          </div>
          <div className="grid grid-cols-1 gap-2.5 sm:grid-cols-2">
            {pack.presets.map((p) => {
              const isSelected = scenario.id === p.id;
              const packBadge = p.stage2?.enabled
                ? {
                    label: '3D Hydrostatic',
                    cls: 'border-cyan-500/40 bg-cyan-500/15 text-cyan-300',
                  }
                : p.twoLayer?.enabled
                  ? {
                      label: '2.5D Baroclinic',
                      cls: 'border-violet-500/40 bg-violet-500/15 text-violet-300',
                    }
                  : p.time.integrator === 'fv_hll' || p.time.integrator === 'fv_rusanov'
                    ? {
                        label: 'Finite Volume',
                        cls: 'border-amber-500/40 bg-amber-500/15 text-amber-300',
                      }
                    : {
                        label: 'GFD Process',
                        cls: 'border-emerald-500/40 bg-emerald-500/15 text-emerald-300',
                      };
              return (
                <button
                  key={p.id}
                  type="button"
                  onClick={() => {
                    onSelectScenario(structuredClone(p));
                    flashStatus(`Loaded preset: ${p.name}`);
                  }}
                  className={`group flex flex-col justify-between rounded-lg border p-3 text-left transition ${
                    isSelected
                      ? 'border-amber-400 bg-amber-950/30 shadow-md shadow-amber-950/40'
                      : 'border-slate-800 bg-slate-900/70 hover:border-amber-500/50 hover:bg-slate-800/80'
                  }`}
                  data-testid={`preset-card-${p.id}`}
                >
                  <div>
                    <div className="flex items-center justify-between gap-2">
                      <span className="font-mono text-xs font-bold text-amber-300">
                        {p.stage2?.enabled
                          ? `3D CSR · n=${p.stage2.advectionOrder3d ?? 3}`
                          : p.twoLayer?.enabled
                            ? '2-LAYER SSP-RK3'
                            : p.time.integrator.toUpperCase()}
                      </span>
                      <span className={`rounded border px-1.5 py-0.5 text-[10px] font-medium ${packBadge.cls}`}>
                        {packBadge.label}
                      </span>
                    </div>
                    <div className="mt-1 text-sm font-semibold text-slate-100 group-hover:text-white">
                      {p.name}
                    </div>
                    <p className="mt-1 text-[11px] leading-relaxed text-slate-400">
                      {p.description}
                    </p>
                    {p.teaches && (
                      <div className="mt-2 rounded border border-cyan-500/20 bg-slate-950/70 px-2 py-1.5 text-[10.5px] leading-relaxed text-slate-300">
                        <span className="inline-flex items-center gap-1 font-semibold text-cyan-300">
                          <GraduationCap className="h-3 w-3 shrink-0" />
                          Teaches:
                        </span>{' '}
                        {p.teaches}
                      </div>
                    )}
                  </div>
                </button>
              );
            })}
          </div>
        </div>
      ))}
    </div>
  );
}
