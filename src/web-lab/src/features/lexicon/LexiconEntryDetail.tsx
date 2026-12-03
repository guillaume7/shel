import { ArrowRight, BookOpen, Code2, Compass, Layers, Sparkles } from 'lucide-react';
import type { LexiconEntry, LexiconStencilLink } from '../../contracts';
import { KatexMath } from './KatexMath';
import {
  LEXICON_BY_ID,
  LEXICON_CATEGORY_META,
  STAGGER_BADGE_META,
} from './lexiconData';

export interface LexiconEntryDetailProps {
  entry: LexiconEntry;
  onSelectEntry: (entryId: string) => void;
  onOpenStencil: (preset: LexiconStencilLink) => void;
  compact?: boolean;
}

export function LexiconEntryDetail({
  entry,
  onSelectEntry,
  onOpenStencil,
  compact = false,
}: LexiconEntryDetailProps) {
  const catMeta = LEXICON_CATEGORY_META[entry.category];
  const staggerMeta = entry.staggerLocation
    ? STAGGER_BADGE_META[entry.staggerLocation]
    : null;

  return (
    <div className={compact ? 'space-y-4' : 'space-y-6'}>
      {/* Header metadata & title */}
      <div className="space-y-2.5 border-b border-slate-800 pb-4">
        <div className="flex flex-wrap items-center gap-2">
          <span
            className={`inline-flex items-center gap-1.5 rounded-full border px-2.5 py-0.5 text-[11px] font-medium ${catMeta.badgeClass}`}
          >
            <span className={`h-1.5 w-1.5 rounded-full ${catMeta.dotClass}`} />
            {catMeta.label}
          </span>
          {staggerMeta && (
            <span
              className={`inline-flex items-center gap-1 rounded border px-2 py-0.5 font-mono text-[11px] font-semibold ${staggerMeta.badgeClass}`}
            >
              <Layers className="h-3 w-3" />
              {staggerMeta.label}
            </span>
          )}
          {entry.units && (
            <span className="rounded border border-slate-700 bg-slate-800/80 px-2 py-0.5 font-mono text-[11px] text-slate-300">
              [{entry.units}]
            </span>
          )}
          <span className="ml-auto font-mono text-[11px] text-slate-500">
            #{entry.id}
          </span>
        </div>

        <h2
          className={`${compact ? 'text-lg' : 'text-2xl'} font-semibold tracking-tight text-slate-100`}
        >
          {entry.title}
        </h2>

        {entry.symbolLatex && (
          <div className="inline-block rounded-lg border border-slate-800 bg-slate-900/90 px-3 py-1.5 text-sm text-cyan-200">
            <KatexMath latex={entry.symbolLatex} />
          </div>
        )}

        {entry.stencilPreset && (
          <div className="pt-1">
            <button
              type="button"
              onClick={() => onOpenStencil(entry.stencilPreset!)}
              className="inline-flex items-center gap-2 rounded-md border border-violet-500/40 bg-violet-500/15 px-3 py-1.5 text-xs font-medium text-violet-200 transition hover:border-violet-400 hover:bg-violet-500/25 hover:text-white"
            >
              <Compass className="h-3.5 w-3.5" />
              Open in Stencil Lab
              <ArrowRight className="h-3.5 w-3.5" />
            </button>
          </div>
        )}
      </div>

      {/* Summary */}
      <p className="text-sm leading-relaxed text-slate-300">{entry.summary}</p>

      {/* Equations */}
      {entry.equationsLatex.length > 0 && (
        <section className="space-y-2">
          <h3 className="flex items-center gap-1.5 text-xs font-semibold tracking-wider text-slate-400 uppercase">
            <BookOpen className="h-3.5 w-3.5 text-cyan-400" />
            Governing &amp; Discrete Formulas
          </h3>
          <div className="space-y-2">
            {entry.equationsLatex.map((eq, idx) => (
              <div
                key={idx}
                className="rounded-lg border border-slate-800 bg-slate-900/95 px-4 py-3 shadow-inner"
              >
                <KatexMath latex={eq} display />
              </div>
            ))}
          </div>
        </section>
      )}

      {/* Numerical notes */}
      {entry.numericalNotes.length > 0 && (
        <section className="space-y-2">
          <h3 className="flex items-center gap-1.5 text-xs font-semibold tracking-wider text-slate-400 uppercase">
            <Sparkles className="h-3.5 w-3.5 text-amber-400" />
            {entry.category === 'secret_recipe'
              ? 'Critical SHEL Implementation Traps'
              : 'Numerical & Implementation Notes'}
          </h3>
          <ul className="space-y-2 rounded-lg border border-slate-800 bg-slate-900/60 p-3.5 text-xs leading-relaxed text-slate-300">
            {entry.numericalNotes.map((note, idx) => (
              <li key={idx} className="flex gap-2.5">
                <span className="mt-1.5 h-1.5 w-1.5 shrink-0 rounded-full bg-cyan-400/80" />
                <span>{note}</span>
              </li>
            ))}
          </ul>
        </section>
      )}

      {/* Code references */}
      {entry.codeRefs.length > 0 && (
        <section className="space-y-2">
          <h3 className="flex items-center gap-1.5 text-xs font-semibold tracking-wider text-slate-400 uppercase">
            <Code2 className="h-3.5 w-3.5 text-emerald-400" />
            Canonical Code References
          </h3>
          <div className="flex flex-wrap gap-1.5">
            {entry.codeRefs.map((refPath) => (
              <code
                key={refPath}
                className="rounded border border-slate-800 bg-slate-900 px-2 py-1 font-mono text-[11px] text-emerald-300"
              >
                {refPath}
              </code>
            ))}
          </div>
        </section>
      )}

      {/* Related entries */}
      {entry.relatedIds.length > 0 && (
        <section className="space-y-2">
          <h3 className="text-xs font-semibold tracking-wider text-slate-400 uppercase">
            Related Lexicon Entries
          </h3>
          <div className="flex flex-wrap gap-2">
            {entry.relatedIds.map((relId) => {
              const target = LEXICON_BY_ID.get(relId);
              if (!target) return null;
              const relCat = LEXICON_CATEGORY_META[target.category];
              return (
                <button
                  key={relId}
                  type="button"
                  onClick={() => onSelectEntry(relId)}
                  className="inline-flex items-center gap-1.5 rounded-md border border-slate-700 bg-slate-900 px-2.5 py-1 text-xs text-slate-200 transition hover:border-cyan-500/60 hover:bg-slate-800 hover:text-cyan-200"
                >
                  <span className={`h-1.5 w-1.5 rounded-full ${relCat.dotClass}`} />
                  <span>{target.title}</span>
                </button>
              );
            })}
          </div>
        </section>
      )}
    </div>
  );
}
