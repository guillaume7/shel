import { useEffect, useMemo, useState } from 'react';
import {
  Bookmark,
  Clock,
  Compass,
  Cpu,
  Download,
  FileSpreadsheet,
  GraduationCap,
  Grid3X3,
  Pencil,
  Play,
  Search,
  Sliders,
  Sparkles,
  Trash2,
  X,
} from 'lucide-react';
import type { ScenarioConfig } from '../../contracts';
import { downloadMohidProjectZip } from '../mohid-import/mohidExporter';
import { ExperimentSheetModal } from '../experiment-sheets';
import { trackToolUsed } from '../../telemetry/analytics';
import {
  DIMENSION_FILTERS,
  listAtlasEntries,
  TOPIC_FILTERS,
  type AtlasDimension,
  type AtlasEntry,
  type AtlasTopic,
} from './atlasCatalog';
import { PresetThumbnail } from './PresetThumbnail';
import { LiveOceanBanner } from '../bathy-import/LiveOceanBanner';
import { SavePresetModal } from './SavePresetModal';
import {
  deleteUserPreset,
  subscribeUserPresets,
  type UserSavedPreset,
} from './userPresetsStore';

export interface ExperimentAtlasWorkspaceProps {
  activeScenarioId: string;
  onLaunchLive: (scenario: ScenarioConfig) => void;
  onCustomizeInBuilder: (scenario: ScenarioConfig) => void;
}

const DIM_BADGE_CLASS: Record<AtlasEntry['dimension'], string> = {
  '1D': 'border-sky-500/45 bg-sky-950/85 text-sky-300',
  '2D': 'border-cyan-500/45 bg-cyan-950/85 text-cyan-300',
  '2.5D': 'border-violet-500/45 bg-violet-950/85 text-violet-300',
  '3D': 'border-emerald-500/45 bg-emerald-950/85 text-emerald-300',
  Planetary: 'border-amber-500/50 bg-amber-950/85 text-amber-300',
};

const TOPIC_LABELS: Record<Exclude<AtlasTopic, 'all'>, string> = {
  'waves-rotation': 'Waves & Rotation',
  'vortices-instability': 'Vortices & Instability',
  'coastal-tides': 'Coastal & Tides',
  'stratified-mixing': 'Stratified & Mixing',
  'shocks-solitons': 'Shocks & Solitons',
  planetary: 'Planetary & Global',
};

export function ExperimentAtlasWorkspace({
  activeScenarioId,
  onLaunchLive,
  onCustomizeInBuilder,
}: ExperimentAtlasWorkspaceProps) {
  const [userVersion, setUserVersion] = useState(0);
  useEffect(() => subscribeUserPresets(() => setUserVersion((v) => v + 1)), []);

  const entries = useMemo(() => listAtlasEntries(), [userVersion]);
  const [dimension, setDimension] = useState<AtlasDimension>('all');
  const [topic, setTopic] = useState<AtlasTopic>('all');
  const [onlyNew, setOnlyNew] = useState(false);
  const [onlySaved, setOnlySaved] = useState(false);
  const [query, setQuery] = useState('');
  const [editingPreset, setEditingPreset] = useState<UserSavedPreset | null>(null);
  const [sheetScenario, setSheetScenario] = useState<ScenarioConfig | null>(null);
  const [exportFlash, setExportFlash] = useState<string | null>(null);
  const [selectedId, setSelectedId] = useState<string>(() => {
    const match = entries.find((e) => e.id === activeScenarioId);
    return match ? match.id : (entries[0]?.id ?? '');
  });

  const filtered = useMemo(() => {
    const q = query.trim().toLowerCase();
    return entries.filter((e) => {
      if (dimension !== 'all' && e.dimension !== dimension) return false;
      if (topic !== 'all' && e.topic !== topic) return false;
      if (onlyNew && !e.isNewV4) return false;
      if (onlySaved && !e.isUserSaved) return false;
      if (!q) return true;
      return (
        e.title.toLowerCase().includes(q) ||
        e.code.toLowerCase().includes(q) ||
        e.teaches.toLowerCase().includes(q) ||
        e.description.toLowerCase().includes(q) ||
        e.solverLabel.toLowerCase().includes(q) ||
        e.tags.some((t) => t.toLowerCase().includes(q))
      );
    });
  }, [entries, dimension, topic, onlyNew, onlySaved, query]);

  const selectedEntry: AtlasEntry | undefined = useMemo(() => {
    return (
      filtered.find((e) => e.id === selectedId) ??
      entries.find((e) => e.id === selectedId) ??
      filtered[0] ??
      entries[0]
    );
  }, [filtered, entries, selectedId]);

  const newCount = useMemo(() => entries.filter((e) => e.isNewV4).length, [entries]);
  const savedCount = useMemo(() => entries.filter((e) => e.isUserSaved).length, [entries]);

  const handleExportMohid = (entry: AtlasEntry) => {
    const out = downloadMohidProjectZip(entry.create(), { projectSlug: entry.id });
    setExportFlash(`Exported ${out.filename}`);
    setTimeout(() => setExportFlash(null), 2600);
    trackToolUsed('export', 'mohid_zip', { use_case_id: entry.id, source: 'atlas' });
  };

  return (
    <div
      className="flex h-full flex-col gap-3 p-3 sm:p-4"
      data-testid="experiment-atlas-workspace"
      data-shel-handle="atlas.workspace"
    >
      {/* Compact Top Discovery Header + Faceted Filter Bar */}
      <div className="rounded-xl border border-slate-800 bg-slate-900/85 px-4 py-3 shadow-sm">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div className="flex items-center gap-2.5">
            <div className="flex h-8 w-8 items-center justify-center rounded-lg bg-cyan-500/15 ring-1 ring-cyan-500/40">
              <Compass className="h-4 w-4 text-cyan-300" />
            </div>
            <div>
              <div className="flex items-center gap-2">
                <h2 className="text-sm font-bold tracking-wide text-slate-100">
                  GFD Experiment Atlas
                </h2>
                <span className="rounded-full bg-slate-800 px-2 py-0.5 font-mono text-[10px] font-semibold text-cyan-300">
                  {filtered.length} / {entries.length} presets
                </span>
              </div>
              <p className="text-[11px] text-slate-400">
                Explore curated 1D, 2D, 2.5D &amp; 3D geophysical fluid dynamics benchmarks — preview
                what each experiment teaches, then launch live.
              </p>
            </div>
          </div>

          {/* Search Input */}
          <div className="relative w-full sm:w-72">
            <Search className="pointer-events-none absolute left-2.5 top-1/2 h-3.5 w-3.5 -translate-y-1/2 text-slate-500" />
            <input
              type="text"
              value={query}
              onChange={(e) => setQuery(e.target.value)}
              placeholder="Search Rossby, Kelvin, Ekman, KdV, RPE..."
              aria-label="Search experiments"
              data-testid="atlas-search-input"
              className="w-full rounded-lg border border-slate-700/80 bg-slate-950/90 py-1.5 pl-8 pr-7 text-xs text-slate-100 placeholder:text-slate-500 focus:border-cyan-500 focus:outline-none"
            />
            {query && (
              <button
                type="button"
                onClick={() => setQuery('')}
                aria-label="Clear search"
                className="absolute right-2 top-1/2 -translate-y-1/2 text-slate-500 hover:text-slate-200"
              >
                <X className="h-3.5 w-3.5" />
              </button>
            )}
          </div>
        </div>

        {/* Dimension + Topic Filter Chips */}
        <div className="mt-3 flex flex-wrap items-center justify-between gap-2 border-t border-slate-800/80 pt-2.5">
          <div className="flex flex-wrap items-center gap-1" role="group" aria-label="Filter by dimension">
            {DIMENSION_FILTERS.map((d) => {
              const active = dimension === d.id;
              return (
                <button
                  key={d.id}
                  type="button"
                  data-testid={`atlas-dim-${d.id}`}
                  onClick={() => setDimension(d.id)}
                  className={`rounded-md px-2.5 py-1 text-[11px] font-medium transition ${
                    active
                      ? 'bg-cyan-600 text-white shadow-sm'
                      : 'bg-slate-950/70 text-slate-300 ring-1 ring-slate-800 hover:bg-slate-800 hover:text-white'
                  }`}
                >
                  {d.label}
                </button>
              );
            })}
          </div>

          <div className="flex flex-wrap items-center gap-1" role="group" aria-label="Filter by topic">
            {TOPIC_FILTERS.map((t) => {
              const active = topic === t.id;
              return (
                <button
                  key={t.id}
                  type="button"
                  data-testid={`atlas-topic-${t.id}`}
                  onClick={() => setTopic(t.id)}
                  className={`rounded-full px-2.5 py-0.5 text-[10.5px] font-medium transition ${
                    active
                      ? 'bg-indigo-600 text-white'
                      : 'bg-slate-950/60 text-slate-400 ring-1 ring-slate-800 hover:text-slate-200'
                  }`}
                >
                  {t.label}
                </button>
              );
            })}
            <button
              type="button"
              data-testid="atlas-filter-new"
              onClick={() => {
                setOnlyNew((v) => !v);
                setOnlySaved(false);
              }}
              className={`inline-flex items-center gap-1 rounded-full px-2.5 py-0.5 text-[10.5px] font-semibold transition ${
                onlyNew
                  ? 'bg-amber-500 text-slate-950 shadow-sm'
                  : 'bg-amber-500/10 text-amber-300 ring-1 ring-amber-500/35 hover:bg-amber-500/20'
              }`}
            >
              <Sparkles className="h-3 w-3" />
              New in v4.0 ({newCount})
            </button>
            <button
              type="button"
              data-testid="atlas-filter-saved"
              onClick={() => {
                setOnlySaved((v) => !v);
                setOnlyNew(false);
              }}
              className={`inline-flex items-center gap-1 rounded-full px-2.5 py-0.5 text-[10.5px] font-semibold transition ${
                onlySaved
                  ? 'bg-cyan-500 text-slate-950 shadow-sm'
                  : 'bg-cyan-500/10 text-cyan-300 ring-1 ring-cyan-500/35 hover:bg-cyan-500/20'
              }`}
            >
              <Bookmark className="h-3 w-3" />
              My Saved ({savedCount})
            </button>
          </div>
        </div>
      </div>

      {/* Live Real-Ocean Coupled Scenarios (Open-Meteo + Real Bathymetry) */}
      <LiveOceanBanner onLaunchScenario={onLaunchLive} />

      {/* Main Two-Column Discovery Studio: Cards Grid + Sticky Spotlight */}
      <div className="grid min-h-0 flex-1 grid-cols-1 gap-3 lg:grid-cols-12">
        {/* Left: Visual Experiment Card Grid */}
        <div className="min-h-0 overflow-y-auto pr-1 lg:col-span-7 xl:col-span-8">
          {filtered.length === 0 ? (
            <div className="flex h-64 flex-col items-center justify-center rounded-xl border border-dashed border-slate-800 bg-slate-900/40 p-6 text-center">
              <p className="text-sm font-medium text-slate-300">No experiments match these filters.</p>
              <button
                type="button"
                onClick={() => {
                  setDimension('all');
                  setTopic('all');
                  setOnlyNew(false);
                  setOnlySaved(false);
                  setQuery('');
                }}
                className="mt-2 rounded-md bg-slate-800 px-3 py-1 text-xs font-medium text-cyan-300 hover:bg-slate-700"
              >
                Reset filters
              </button>
            </div>
          ) : (
            <div className="grid grid-cols-1 gap-3 sm:grid-cols-2 2xl:grid-cols-3">
              {filtered.map((entry) => {
                const isSelected = selectedEntry?.id === entry.id;
                const isLoaded = activeScenarioId === entry.id;
                return (
                  <div
                    key={entry.id}
                    role="button"
                    tabIndex={0}
                    data-testid={`atlas-card-${entry.id}`}
                    onClick={() => setSelectedId(entry.id)}
                    onDoubleClick={() => onLaunchLive(entry.create())}
                    onKeyDown={(e) => {
                      if (e.key === 'Enter' || e.key === ' ') {
                        e.preventDefault();
                        setSelectedId(entry.id);
                      }
                    }}
                    className={`group flex cursor-pointer flex-col overflow-hidden rounded-xl border text-left transition ${
                      isSelected
                        ? 'border-cyan-400 bg-slate-900 shadow-lg shadow-cyan-950/50 ring-1 ring-cyan-400/40'
                        : 'border-slate-800 bg-slate-900/70 hover:border-slate-600 hover:bg-slate-900'
                    }`}
                  >
                    {/* Scientific Preview Thumbnail (Captured Live PNG or Procedural SVG) */}
                    <div className="relative aspect-[2/1] w-full overflow-hidden border-b border-slate-800/90 bg-slate-950">
                      {entry.thumbnailDataUrl ? (
                        <img
                          src={entry.thumbnailDataUrl}
                          alt={`${entry.title} captured preview`}
                          className="block h-full w-full object-contain bg-[#07111e]"
                        />
                      ) : (
                        <PresetThumbnail kind={entry.visualKind} dimension={entry.dimension} />
                      )}
                      <div className="absolute left-2 top-2 flex items-center gap-1">
                        <span
                          className={`rounded border px-1.5 py-0.5 font-mono text-[9.5px] font-bold backdrop-blur-sm ${DIM_BADGE_CLASS[entry.dimension]}`}
                        >
                          {entry.dimension}
                        </span>
                        <span className="rounded border border-slate-700/80 bg-slate-950/80 px-1.5 py-0.5 font-mono text-[9.5px] font-semibold text-slate-300 backdrop-blur-sm">
                          {entry.code}
                        </span>
                      </div>
                      <div className="absolute right-2 top-2 flex items-center gap-1">
                        {entry.isUserSaved && (
                          <span className="rounded bg-cyan-400/95 px-1.5 py-0.5 font-mono text-[9px] font-bold text-slate-950 shadow">
                            SAVED
                          </span>
                        )}
                        {entry.isNewV4 && (
                          <span className="rounded bg-amber-500/90 px-1.5 py-0.5 font-mono text-[9px] font-bold text-slate-950 shadow">
                            NEW
                          </span>
                        )}
                        {isLoaded && (
                          <span className="rounded bg-emerald-500/90 px-1.5 py-0.5 font-mono text-[9px] font-bold text-slate-950 shadow">
                            ACTIVE
                          </span>
                        )}
                      </div>
                      {/* Quick Hover Play Button */}
                      <button
                        type="button"
                        onClick={(e) => {
                          e.stopPropagation();
                          onLaunchLive(entry.create());
                        }}
                        title={`Launch ${entry.title} live in Lab`}
                        className="absolute bottom-2 right-2 inline-flex items-center gap-1 rounded-md bg-cyan-600/95 px-2 py-1 text-[10.5px] font-bold text-white opacity-0 shadow-md transition hover:bg-cyan-500 group-hover:opacity-100 focus:opacity-100"
                      >
                        <Play className="h-3 w-3 fill-current" />
                        Run
                      </button>
                    </div>

                    {/* Card Body */}
                    <div className="flex flex-1 flex-col justify-between p-3">
                      <div>
                        <h3 className="line-clamp-2 text-[13px] font-semibold leading-snug text-slate-100 group-hover:text-white">
                          {entry.title}
                        </h3>
                        <p className="mt-1.5 line-clamp-3 text-[11px] leading-relaxed text-slate-400">
                          <span className="font-semibold text-cyan-300">Teaches:</span>{' '}
                          {entry.teaches}
                        </p>
                      </div>
                      <div className="mt-2.5 flex items-center justify-between gap-2 border-t border-slate-800/70 pt-2">
                        <span className="truncate font-mono text-[10px] text-slate-400">
                          {entry.solverLabel}
                        </span>
                        <span className="shrink-0 font-mono text-[10px] text-slate-500">
                          {entry.durationLabel}
                        </span>
                      </div>
                    </div>
                  </div>
                );
              })}
            </div>
          )}
        </div>

        {/* Right: Sticky Experiment Spotlight Inspector */}
        {selectedEntry && (
          <aside
            data-testid="atlas-spotlight"
            className="flex min-h-0 flex-col overflow-hidden rounded-xl border border-slate-800 bg-slate-900/90 lg:col-span-5 xl:col-span-4"
          >
            {/* Enlarged Thumbnail Header */}
            <div className="relative aspect-[2/1] w-full shrink-0 border-b border-slate-800 bg-slate-950">
              {selectedEntry.thumbnailDataUrl ? (
                <img
                  src={selectedEntry.thumbnailDataUrl}
                  alt={`${selectedEntry.title} live preview`}
                  data-testid="atlas-spotlight-png"
                  className="block h-full w-full object-contain bg-[#07111e]"
                />
              ) : (
                <PresetThumbnail
                  kind={selectedEntry.visualKind}
                  dimension={selectedEntry.dimension}
                />
              )}
              <div className="absolute inset-x-0 bottom-0 bg-gradient-to-t from-slate-950 via-slate-950/70 to-transparent px-4 pb-3 pt-8">
                <div className="flex flex-wrap items-center gap-1.5">
                  <span
                    className={`rounded border px-1.5 py-0.5 font-mono text-[10px] font-bold ${DIM_BADGE_CLASS[selectedEntry.dimension]}`}
                  >
                    {selectedEntry.dimension}
                  </span>
                  <span className="rounded border border-indigo-500/40 bg-indigo-950/80 px-1.5 py-0.5 text-[10px] font-medium text-indigo-200">
                    {TOPIC_LABELS[selectedEntry.topic]}
                  </span>
                  {selectedEntry.isUserSaved && (
                    <span className="rounded bg-cyan-400 px-1.5 py-0.5 font-mono text-[9.5px] font-bold text-slate-950">
                      MY SAVED PRESET
                    </span>
                  )}
                  {selectedEntry.isNewV4 && (
                    <span className="rounded bg-amber-500 px-1.5 py-0.5 font-mono text-[9.5px] font-bold text-slate-950">
                      NEW IN v4.0
                    </span>
                  )}
                </div>
                <h3 className="mt-1.5 text-base font-bold leading-snug text-white">
                  {selectedEntry.title}
                </h3>
              </div>
            </div>

            {/* Scrollable Pedagogical & Technical Details */}
            <div className="min-h-0 flex-1 space-y-3.5 overflow-y-auto p-4">
              {/* Prominent "What This Teaches" Callout */}
              <div className="rounded-lg border border-cyan-500/35 bg-cyan-950/25 p-3">
                <div className="flex items-center gap-1.5 text-[11px] font-bold uppercase tracking-wider text-cyan-300">
                  <GraduationCap className="h-4 w-4 shrink-0" />
                  What This Experiment Teaches
                </div>
                <p className="mt-1.5 text-xs leading-relaxed text-slate-100">
                  {selectedEntry.teaches}
                </p>
              </div>

              {/* Compact Spec Grid */}
              <div className="grid grid-cols-1 gap-2 rounded-lg border border-slate-800 bg-slate-950/70 p-2.5 text-[11px]">
                <div className="flex items-center justify-between gap-2">
                  <span className="inline-flex items-center gap-1.5 text-slate-400">
                    <Cpu className="h-3.5 w-3.5 text-cyan-400" />
                    Solver
                  </span>
                  <span className="font-mono font-medium text-slate-200">
                    {selectedEntry.solverLabel}
                  </span>
                </div>
                <div className="flex items-center justify-between gap-2 border-t border-slate-800/70 pt-1.5">
                  <span className="inline-flex items-center gap-1.5 text-slate-400">
                    <Grid3X3 className="h-3.5 w-3.5 text-emerald-400" />
                    Grid
                  </span>
                  <span className="font-mono text-slate-200">{selectedEntry.gridSummary}</span>
                </div>
                <div className="flex items-center justify-between gap-2 border-t border-slate-800/70 pt-1.5">
                  <span className="inline-flex items-center gap-1.5 text-slate-400">
                    <Clock className="h-3.5 w-3.5 text-amber-400" />
                    Horizon
                  </span>
                  <span className="font-mono text-slate-200">{selectedEntry.durationLabel}</span>
                </div>
              </div>

              {/* Full Scientific Setup Description */}
              <div>
                <h4 className="text-[10.5px] font-semibold uppercase tracking-wider text-slate-400">
                  Experimental Setup &amp; Benchmark Notes
                </h4>
                <p className="mt-1 text-xs leading-relaxed text-slate-300">
                  {selectedEntry.description}
                </p>
              </div>

              {/* Tags */}
              {selectedEntry.tags.length > 0 && (
                <div className="flex flex-wrap gap-1.5">
                  {selectedEntry.tags.map((tag) => (
                    <span
                      key={tag}
                      className="rounded-md border border-slate-800 bg-slate-950 px-2 py-0.5 font-mono text-[10px] text-slate-300"
                    >
                      {tag}
                    </span>
                  ))}
                </div>
              )}
            </div>

            {/* Sticky Bottom CTAs */}
            <div className="shrink-0 space-y-2 border-t border-slate-800 bg-slate-950/90 p-3.5">
              <button
                type="button"
                data-testid="atlas-launch-live-btn"
                data-shel-handle="atlas.launch-live"
                onClick={() => onLaunchLive(selectedEntry.create())}
                className="flex w-full items-center justify-center gap-2 rounded-lg bg-cyan-600 px-4 py-2.5 text-xs font-bold tracking-wide text-white shadow-md shadow-cyan-950/50 transition hover:bg-cyan-500"
              >
                <Play className="h-4 w-4 fill-current" />
                Run Live in Laboratory
              </button>
              <button
                type="button"
                data-testid="atlas-customize-builder-btn"
                data-shel-handle="atlas.customize-builder"
                onClick={() => onCustomizeInBuilder(selectedEntry.create())}
                className="flex w-full items-center justify-center gap-2 rounded-lg border border-slate-700 bg-slate-900 px-4 py-2 text-xs font-semibold text-slate-200 transition hover:border-cyan-500/60 hover:bg-slate-800 hover:text-white"
              >
                <Sliders className="h-3.5 w-3.5 text-cyan-400" />
                Customize in Model Builder
              </button>

              <div className="flex flex-wrap items-center gap-1.5">
                <button
                  type="button"
                  data-testid="atlas-setup-sheet-btn"
                  onClick={() => setSheetScenario(selectedEntry.create())}
                  className="flex flex-1 items-center justify-center gap-1.5 rounded-lg border border-cyan-500/40 bg-cyan-950/35 px-3 py-1.5 text-[11px] font-semibold text-cyan-200 transition hover:bg-cyan-900/50"
                  title="Preview & export model-agnostic Experiment Setup Sheet (.md, .html, .tex, PDF)"
                >
                  <FileSpreadsheet className="h-3.5 w-3.5" />
                  Setup Sheet
                </button>
                <button
                  type="button"
                  data-testid="atlas-export-mohid-btn"
                  onClick={() => handleExportMohid(selectedEntry)}
                  className="flex flex-1 items-center justify-center gap-1.5 rounded-lg border border-emerald-500/40 bg-emerald-950/35 px-3 py-1.5 text-[11px] font-semibold text-emerald-200 transition hover:bg-emerald-900/50"
                  title="Download this experiment as a runnable MOHID Water project ZIP"
                >
                  <Download className="h-3.5 w-3.5" />
                  {exportFlash ? exportFlash : 'Export MOHID .zip'}
                </button>
                {selectedEntry.isUserSaved && selectedEntry.userPreset && (
                  <>
                    <button
                      type="button"
                      data-testid="atlas-edit-saved-btn"
                      onClick={() => setEditingPreset(selectedEntry.userPreset!)}
                      className="inline-flex items-center gap-1 rounded-lg border border-cyan-500/40 bg-cyan-950/40 px-2.5 py-1.5 text-[11px] font-semibold text-cyan-200 hover:bg-cyan-900/60"
                      title="Edit title, tags, description, and What This Experiment Teaches"
                    >
                      <Pencil className="h-3 w-3" />
                      Edit
                    </button>
                    <button
                      type="button"
                      data-testid="atlas-delete-saved-btn"
                      onClick={() => {
                        deleteUserPreset(selectedEntry.id);
                      }}
                      className="inline-flex items-center gap-1 rounded-lg border border-rose-500/40 bg-rose-950/35 px-2.5 py-1.5 text-[11px] font-semibold text-rose-200 hover:bg-rose-900/55"
                      title="Remove this saved preset from your library"
                    >
                      <Trash2 className="h-3 w-3" />
                    </button>
                  </>
                )}
              </div>
            </div>
          </aside>
        )}
      </div>

      {editingPreset && (
        <SavePresetModal
          open={Boolean(editingPreset)}
          scenario={editingPreset.scenario}
          editingPreset={editingPreset}
          onSaved={(saved) => setSelectedId(saved.id)}
          onClose={() => setEditingPreset(null)}
        />
      )}
      {sheetScenario && (
        <ExperimentSheetModal
          open={Boolean(sheetScenario)}
          scenario={sheetScenario}
          onClose={() => setSheetScenario(null)}
        />
      )}
    </div>
  );
}

export default ExperimentAtlasWorkspace;
