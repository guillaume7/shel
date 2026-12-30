import { useEffect, useState } from 'react';
import { ArrowLeft, BookOpen, X } from 'lucide-react';
import type { LexiconStencilLink } from '../../contracts';
import { LexiconEntryDetail } from './LexiconEntryDetail';
import { LEXICON_ENTRIES, resolveLexiconEntry } from './lexiconData';
import { trackLexiconEntryOpened } from '../../telemetry/analytics';

export interface LexiconDrawerProps {
  entryId: string | null;
  onClose: () => void;
  onOpenStencil: (preset: LexiconStencilLink) => void;
}

/**
 * Contextual slide-over reference drawer opened whenever a '?' button is clicked
 * anywhere in Builder, Telemetry, or Stencil Lab. Supports internal cross-reference navigation.
 */
export function LexiconDrawer({ entryId, onClose, onOpenStencil }: LexiconDrawerProps) {
  const [history, setHistory] = useState<string[]>([]);

  useEffect(() => {
    if (entryId) {
      setHistory([entryId]);
    } else {
      setHistory([]);
    }
  }, [entryId]);

  useEffect(() => {
    if (!entryId) return;
    const handleKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') onClose();
    };
    window.addEventListener('keydown', handleKey);
    return () => window.removeEventListener('keydown', handleKey);
  }, [entryId, onClose]);

  if (!entryId) return null;

  const currentId = history[history.length - 1] ?? entryId;
  const entry = resolveLexiconEntry(currentId);

  const handleNavigate = (nextId: string) => {
    setHistory((prev) => [...prev, nextId]);
    const target = resolveLexiconEntry(nextId);
    trackLexiconEntryOpened(target?.id ?? nextId, 'drawer_crossref', {
      entryTitle: target?.title,
      entryCategory: target?.category,
      staggerLocation: target?.staggerLocation,
    });
  };

  const handleBack = () => {
    setHistory((prev) => (prev.length > 1 ? prev.slice(0, -1) : prev));
  };

  const handleJumpToStencil = (preset: LexiconStencilLink) => {
    onClose();
    onOpenStencil(preset);
  };

  return (
    <div className="fixed inset-0 z-50 flex justify-end" role="dialog" aria-modal="true">
      {/* Backdrop */}
      <div
        className="fixed inset-0 bg-slate-950/60 backdrop-blur-[2px]"
        onClick={onClose}
        aria-hidden="true"
      />

      {/* Slide-over panel */}
      <aside className="relative z-10 flex h-full w-full max-w-lg flex-col border-l border-slate-800 bg-slate-950 shadow-2xl">
        <header className="flex items-center justify-between border-b border-slate-800 bg-slate-900/90 px-4 py-3">
          <div className="flex items-center gap-2">
            {history.length > 1 ? (
              <button
                type="button"
                onClick={handleBack}
                className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-800 px-2 py-1 text-xs text-slate-200 hover:border-cyan-500 hover:text-white"
              >
                <ArrowLeft className="h-3.5 w-3.5" />
                Back
              </button>
            ) : (
              <BookOpen className="h-4 w-4 text-amber-400" />
            )}
            <span className="text-xs font-semibold tracking-wide text-slate-200">
              SHEL Quick Reference
            </span>
          </div>
          <button
            type="button"
            onClick={onClose}
            aria-label="Close lexicon drawer"
            className="rounded-md p-1 text-slate-400 transition hover:bg-slate-800 hover:text-white"
          >
            <X className="h-4 w-4" />
          </button>
        </header>

        <div className="min-h-0 flex-1 overflow-y-auto p-5">
          {entry ? (
            <LexiconEntryDetail
              entry={entry}
              onSelectEntry={handleNavigate}
              onOpenStencil={handleJumpToStencil}
              compact
            />
          ) : (
            <div className="space-y-4">
              <div className="rounded-lg border border-amber-500/30 bg-amber-500/10 p-3 text-xs text-amber-200">
                No exact lexicon entry found for <code className="font-mono">{currentId}</code>.
                Choose a related reference below:
              </div>
              <div className="space-y-1.5">
                {LEXICON_ENTRIES.slice(0, 8).map((candidate) => (
                  <button
                    key={candidate.id}
                    type="button"
                    onClick={() => handleNavigate(candidate.id)}
                    className="block w-full rounded-md border border-slate-800 bg-slate-900 px-3 py-2 text-left text-xs text-slate-200 hover:border-cyan-500/50 hover:bg-slate-800"
                  >
                    <div className="font-medium">{candidate.title}</div>
                    <div className="font-mono text-[10px] text-slate-500">{candidate.id}</div>
                  </button>
                ))}
              </div>
            </div>
          )}
        </div>
      </aside>
    </div>
  );
}
