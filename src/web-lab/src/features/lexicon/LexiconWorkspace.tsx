import { useEffect, useMemo, useRef, useState } from 'react';
import { BookOpen, Search, X } from 'lucide-react';
import type { LexiconCategory, LexiconEntry, LexiconStencilLink } from '../../contracts';
import { trackLexiconEntryOpened } from '../../telemetry/analytics';
import { KatexMath } from './KatexMath';
import { LexiconEntryDetail } from './LexiconEntryDetail';
import {
  LEXICON_CATEGORY_META,
  LEXICON_ENTRIES,
  resolveLexiconEntry,
  STAGGER_BADGE_META,
} from './lexiconData';

export interface LexiconWorkspaceProps {
  selectedId?: string | null;
  onOpenStencil: (preset: LexiconStencilLink) => void;
}

const CATEGORY_ORDER: LexiconCategory[] = [
  'equation',
  'variable',
  'algorithm',
  'boundary_condition',
  'diagnostic',
  'secret_recipe',
];

type StaggerFilter = 'all' | NonNullable<LexiconEntry['staggerLocation']>;

const STAGGER_OPTIONS: Array<{ id: StaggerFilter; label: string }> = [
  { id: 'all', label: 'All Grids' },
  { id: 'T', label: 'T-cell' },
  { id: 'U', label: 'U-face' },
  { id: 'V', label: 'V-face' },
  { id: 'W', label: 'W-corner' },
  { id: 'scalar', label: 'Scalar' },
];

export function LexiconWorkspace({ selectedId, onOpenStencil }: LexiconWorkspaceProps) {
  const [search, setSearch] = useState('');
  const [category, setCategory] = useState<'all' | LexiconCategory>('all');
  const [stagger, setStagger] = useState<StaggerFilter>('all');
  const [activeId, setActiveId] = useState<string>(
    () => resolveLexiconEntry(selectedId)?.id ?? LEXICON_ENTRIES[0]?.id ?? '',
  );

  useEffect(() => {
    const resolved = resolveLexiconEntry(selectedId);
    if (resolved) {
      setActiveId(resolved.id);
    }
  }, [selectedId]);

  const categoryCounts = useMemo(() => {
    const counts: Record<LexiconCategory, number> = {
      equation: 0,
      variable: 0,
      algorithm: 0,
      boundary_condition: 0,
      diagnostic: 0,
      secret_recipe: 0,
    };
    for (const entry of LEXICON_ENTRIES) {
      counts[entry.category] += 1;
    }
    return counts;
  }, []);

  const filteredEntries = useMemo(() => {
    const q = search.trim().toLowerCase();
    return LEXICON_ENTRIES.filter((entry) => {
      if (category !== 'all' && entry.category !== category) return false;
      if (stagger !== 'all' && entry.staggerLocation !== stagger) return false;
      if (!q) return true;
      return (
        entry.title.toLowerCase().includes(q) ||
        entry.id.toLowerCase().includes(q) ||
        entry.summary.toLowerCase().includes(q) ||
        (entry.symbolLatex?.toLowerCase().includes(q) ?? false) ||
        entry.numericalNotes.some((n) => n.toLowerCase().includes(q)) ||
        entry.codeRefs.some((r) => r.toLowerCase().includes(q))
      );
    });
  }, [search, category, stagger]);

  const activeEntry = useMemo(
    () =>
      filteredEntries.find((e) => e.id === activeId) ??
      resolveLexiconEntry(activeId) ??
      filteredEntries[0] ??
      LEXICON_ENTRIES[0] ??
      null,
    [filteredEntries, activeId],
  );

  const lastTrackedIdRef = useRef<string | null>(null);
  const nextSourceRef = useRef<'workspace' | 'workspace_crossref'>('workspace');

  useEffect(() => {
    if (!activeEntry) return;
    if (lastTrackedIdRef.current === activeEntry.id) return;
    lastTrackedIdRef.current = activeEntry.id;
    const source = nextSourceRef.current;
    nextSourceRef.current = 'workspace';
    trackLexiconEntryOpened(activeEntry.id, source, {
      entryTitle: activeEntry.title,
      entryCategory: activeEntry.category,
      staggerLocation: activeEntry.staggerLocation,
    });
  }, [activeEntry]);

  const handleSelectEntry = (id: string) => {
    nextSourceRef.current = 'workspace_crossref';
    setActiveId(id);
    const target = resolveLexiconEntry(id);
    if (target && !filteredEntries.some((e) => e.id === id)) {
      setSearch('');
      setCategory('all');
      setStagger('all');
    }
  };

  return (
    <div className="flex h-full min-h-0 flex-col bg-slate-950 text-slate-100">
      {/* Top search and filter toolbar */}
      <div className="space-y-3 border-b border-slate-800 bg-slate-900/70 px-5 py-3.5">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div className="flex items-center gap-2.5">
            <BookOpen className="h-5 w-5 text-amber-400" />
            <div>
              <h2 className="text-sm font-semibold tracking-wide text-slate-100">
                Embedded Geophysics &amp; Numerical Methods Lexicon
              </h2>
              <p className="text-xs text-slate-400">
                {LEXICON_ENTRIES.length} KaTeX-typeset references &middot; Governing PDEs, C-Grid
                stencils, OBC recipes &amp; SHEL invariants
              </p>
            </div>
          </div>

          <div data-shel-handle="lexicon.search" className="relative w-full max-w-sm">
            <Search className="pointer-events-none absolute top-1/2 left-3 h-4 w-4 -translate-y-1/2 text-slate-500" />
            <input
              type="text"
              value={search}
              onChange={(e) => setSearch(e.target.value)}
              placeholder="Search equations, variables, Flather, Asselin, PV..."
              aria-label="Search lexicon entries"
              className="w-full rounded-lg border border-slate-700 bg-slate-950 py-1.5 pr-8 pl-9 text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-500 focus:outline-none"
            />
            {search && (
              <button
                type="button"
                onClick={() => setSearch('')}
                aria-label="Clear search"
                className="absolute top-1/2 right-2.5 -translate-y-1/2 text-slate-400 hover:text-white"
              >
                <X className="h-3.5 w-3.5" />
              </button>
            )}
          </div>
        </div>

        {/* Category pills + Stagger location filter */}
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div data-shel-handle="lexicon.categories" className="flex flex-wrap items-center gap-1.5">
            <button
              type="button"
              onClick={() => setCategory('all')}
              className={`rounded-full border px-2.5 py-1 text-xs font-medium transition ${
                category === 'all'
                  ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                  : 'border-slate-800 bg-slate-900 text-slate-400 hover:border-slate-700 hover:text-slate-200'
              }`}
            >
              All ({LEXICON_ENTRIES.length})
            </button>
            {CATEGORY_ORDER.map((cat) => {
              const meta = LEXICON_CATEGORY_META[cat];
              const active = category === cat;
              return (
                <button
                  key={cat}
                  type="button"
                  onClick={() => setCategory(cat)}
                  className={`inline-flex items-center gap-1.5 rounded-full border px-2.5 py-1 text-xs font-medium transition ${
                    active
                      ? meta.badgeClass
                      : 'border-slate-800 bg-slate-900 text-slate-400 hover:border-slate-700 hover:text-slate-200'
                  }`}
                >
                  <span className={`h-1.5 w-1.5 rounded-full ${meta.dotClass}`} />
                  {meta.label} ({categoryCounts[cat]})
                </button>
              );
            })}
          </div>

          <div className="flex items-center gap-1 rounded-lg border border-slate-800 bg-slate-950 p-0.5">
            {STAGGER_OPTIONS.map((opt) => (
              <button
                key={opt.id}
                type="button"
                onClick={() => setStagger(opt.id)}
                className={`rounded-md px-2 py-0.5 font-mono text-[11px] transition ${
                  stagger === opt.id
                    ? 'bg-slate-800 text-cyan-200'
                    : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                {opt.label}
              </button>
            ))}
          </div>
        </div>
      </div>

      {/* Master-Detail split pane */}
      <div className="grid min-h-0 flex-1 grid-cols-1 lg:grid-cols-12">
        {/* Left index list */}
        <aside className="min-h-0 overflow-y-auto border-b border-slate-800 bg-slate-950/80 lg:col-span-4 lg:border-r lg:border-b-0">
          <div className="divide-y divide-slate-800/70">
            {filteredEntries.length === 0 ? (
              <div className="p-6 text-center text-xs text-slate-400">
                No lexicon entries match &ldquo;{search}&rdquo;.
              </div>
            ) : (
              filteredEntries.map((entry) => {
                const isSelected = activeEntry?.id === entry.id;
                const catMeta = LEXICON_CATEGORY_META[entry.category];
                const staggerMeta = entry.staggerLocation
                  ? STAGGER_BADGE_META[entry.staggerLocation]
                  : null;
                return (
                  <button
                    key={entry.id}
                    type="button"
                    onClick={() => setActiveId(entry.id)}
                    className={`w-full px-4 py-3 text-left transition ${
                      isSelected
                        ? 'border-l-2 border-cyan-400 bg-slate-900'
                        : 'border-l-2 border-transparent hover:bg-slate-900/50'
                    }`}
                  >
                    <div className="flex items-center justify-between gap-2">
                      <span className="inline-flex items-center gap-1.5 text-[11px] font-medium text-slate-400">
                        <span className={`h-1.5 w-1.5 rounded-full ${catMeta.dotClass}`} />
                        {catMeta.shortLabel}
                      </span>
                      <div className="flex items-center gap-1.5">
                        {staggerMeta && (
                          <span
                            className={`rounded border px-1.5 py-0.5 font-mono text-[10px] ${staggerMeta.badgeClass}`}
                          >
                            {entry.staggerLocation}
                          </span>
                        )}
                        {entry.units && (
                          <span className="font-mono text-[10px] text-slate-500">
                            {entry.units}
                          </span>
                        )}
                      </div>
                    </div>
                    <div className="mt-1 text-xs font-semibold text-slate-100">{entry.title}</div>
                    {entry.symbolLatex && (
                      <div className="mt-1 truncate text-xs text-cyan-300/90">
                        <KatexMath latex={entry.symbolLatex} />
                      </div>
                    )}
                  </button>
                );
              })
            )}
          </div>
        </aside>

        {/* Right detail reader */}
        <section data-shel-handle="lexicon.entry" className="min-h-0 overflow-y-auto bg-slate-950 p-6 lg:col-span-8">
          {activeEntry ? (
            <div className="mx-auto max-w-3xl">
              <LexiconEntryDetail
                entry={activeEntry}
                onSelectEntry={handleSelectEntry}
                onOpenStencil={onOpenStencil}
              />
            </div>
          ) : (
            <div className="p-8 text-center text-sm text-slate-400">
              Select a lexicon entry to inspect its equations and numerical notes.
            </div>
          )}
        </section>
      </div>
    </div>
  );
}
