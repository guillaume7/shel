import { Fragment, useCallback, useEffect, useMemo, useRef, useState } from 'react';
import type { ChangeEvent, ReactNode } from 'react';
import {
  ArrowLeft,
  BookMarked,
  Brain,
  Download,
  Edit3,
  ExternalLink,
  FileJson,
  Link2,
  Pin,
  Plus,
  RotateCcw,
  Save,
  Search,
  Sparkles,
  Tag,
  Trash2,
  Upload,
  X,
} from 'lucide-react';
import type {
  BrainNote,
  BrainNoteCategory,
  BrainSearchHit,
  SecondBrainStore,
} from '../../contracts';
import { KatexMath } from '../lexicon/KatexMath';
import { combineObsidianMarkdownArchive } from './indexedDbStore';
import { normalizeNoteSlug, parseWikilinkToken, slugifyNoteTitle } from './wikilinks';
import { trackToolUsed } from '../../telemetry/analytics';

export interface SecondBrainExplorerProps {
  store: SecondBrainStore;
  /** Optional initial note ID to open */
  initialNoteId?: string | null;
  /** Callback invoked when the user clicks "Load Linked #scenario=" on a note */
  onLoadScenarioHash?: (scenarioHash: string) => void;
  /** Optional callback to ask the AI Assistant about the currently open note */
  onAskAssistantAboutNote?: (note: BrainNote) => void;
  className?: string;
}

type CategoryFilter = 'all' | BrainNoteCategory;

const CATEGORY_META: Record<
  BrainNoteCategory,
  { label: string; shortLabel: string; badgeClass: string; dotClass: string }
> = {
  tutorial: {
    label: 'Tutorials',
    shortLabel: 'Tutorial',
    badgeClass: 'border-cyan-500/35 bg-cyan-500/15 text-cyan-200',
    dotClass: 'bg-cyan-400',
  },
  science: {
    label: 'Science',
    shortLabel: 'Science',
    badgeClass: 'border-emerald-500/35 bg-emerald-500/15 text-emerald-200',
    dotClass: 'bg-emerald-400',
  },
  numerics: {
    label: 'Numerics',
    shortLabel: 'Numerics',
    badgeClass: 'border-violet-500/35 bg-violet-500/15 text-violet-200',
    dotClass: 'bg-violet-400',
  },
  experiment: {
    label: 'My Experiments',
    shortLabel: 'Experiment',
    badgeClass: 'border-amber-500/35 bg-amber-500/15 text-amber-200',
    dotClass: 'bg-amber-400',
  },
  user_note: {
    label: 'My Notes',
    shortLabel: 'Note',
    badgeClass: 'border-sky-500/35 bg-sky-500/15 text-sky-200',
    dotClass: 'bg-sky-400',
  },
};

const CATEGORY_ORDER: BrainNoteCategory[] = [
  'tutorial',
  'science',
  'numerics',
  'experiment',
  'user_note',
];

function triggerDownload(filename: string, content: string, mimeType: string) {
  if (typeof document === 'undefined' || typeof URL === 'undefined' || !URL.createObjectURL) {
    return;
  }
  const blob = new Blob([content], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  a.style.display = 'none';
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

/**
 * Render inline Markdown tokens: inline code, [[wikilinks]], $KaTeX$, **bold**, *italic*.
 */
function renderInlineMarkdown(
  text: string,
  knownNoteIds: ReadonlySet<string>,
  onNavigateNote: (id: string) => void,
  keyPrefix: string,
): ReactNode[] {
  const tokenPattern =
    /(`[^`\n]+`|\[\[[^\[\]\n]+\]\]|\$[^$\n]+?\$|\*\*[^*\n]+?\*\*|\*[^*\n]+?\*)/g;

  const nodes: ReactNode[] = [];
  let lastIndex = 0;
  let match: RegExpExecArray | null = tokenPattern.exec(text);
  let idx = 0;

  while (match !== null) {
    if (match.index > lastIndex) {
      nodes.push(text.slice(lastIndex, match.index));
    }

    const token = match[0];
    const key = `${keyPrefix}-${idx++}`;

    if (token.startsWith('`') && token.endsWith('`')) {
      nodes.push(
        <code
          key={key}
          className="rounded border border-slate-700/80 bg-slate-900 px-1 py-0.5 font-mono text-[11px] text-cyan-300"
        >
          {token.slice(1, -1)}
        </code>,
      );
    } else if (token.startsWith('[[') && token.endsWith(']]')) {
      const parsed = parseWikilinkToken(token.slice(2, -2));
      const exists = knownNoteIds.has(parsed.targetId);
      nodes.push(
        <button
          key={key}
          type="button"
          onClick={() => onNavigateNote(parsed.targetId)}
          title={exists ? `Open note: ${parsed.targetId}` : `Note not found: ${parsed.targetId}`}
          className={`inline-flex items-center gap-1 rounded-md border px-1.5 py-0.5 text-[11px] font-medium transition ${
            exists
              ? 'border-cyan-500/40 bg-cyan-500/15 text-cyan-200 hover:border-cyan-400 hover:bg-cyan-500/25'
              : 'border-rose-500/40 bg-rose-500/10 text-rose-300 hover:bg-rose-500/20'
          }`}
        >
          <Link2 className="h-2.5 w-2.5 shrink-0" />
          <span>{parsed.label}</span>
        </button>,
      );
    } else if (token.startsWith('$') && token.endsWith('$')) {
      nodes.push(<KatexMath key={key} latex={token.slice(1, -1)} />);
    } else if (token.startsWith('**') && token.endsWith('**')) {
      nodes.push(
        <strong key={key} className="font-semibold text-slate-100">
          {renderInlineMarkdown(token.slice(2, -2), knownNoteIds, onNavigateNote, `${key}-b`)}
        </strong>,
      );
    } else if (token.startsWith('*') && token.endsWith('*')) {
      nodes.push(
        <em key={key} className="italic text-slate-200">
          {renderInlineMarkdown(token.slice(1, -1), knownNoteIds, onNavigateNote, `${key}-i`)}
        </em>,
      );
    } else {
      nodes.push(token);
    }

    lastIndex = match.index + token.length;
    match = tokenPattern.exec(text);
  }

  if (lastIndex < text.length) {
    nodes.push(text.slice(lastIndex));
  }

  return nodes;
}

interface MarkdownNoteBodyProps {
  markdown: string;
  knownNoteIds: ReadonlySet<string>;
  onNavigateNote: (id: string) => void;
}

function MarkdownNoteBody({
  markdown,
  knownNoteIds,
  onNavigateNote,
}: MarkdownNoteBodyProps) {
  const blocks = useMemo(() => {
    const lines = markdown.replace(/\r\n/g, '\n').split('\n');
    const elements: ReactNode[] = [];
    let i = 0;

    while (i < lines.length) {
      const line = lines[i] ?? '';
      const trimmed = line.trim();

      if (!trimmed) {
        i += 1;
        continue;
      }

      // Fenced code block
      if (trimmed.startsWith('```')) {
        const codeLines: string[] = [];
        const startIdx = i;
        i += 1;
        while (i < lines.length && !(lines[i] ?? '').trim().startsWith('```')) {
          codeLines.push(lines[i] ?? '');
          i += 1;
        }
        i += 1; // closing fence
        elements.push(
          <pre
            key={`code-${startIdx}`}
            className="overflow-x-auto rounded-lg border border-slate-800 bg-slate-900/90 p-3 font-mono text-[11px] leading-relaxed text-slate-200"
          >
            <code>{codeLines.join('\n')}</code>
          </pre>,
        );
        continue;
      }

      // Display math block ($$...$$ single line or multi-line)
      if (trimmed.startsWith('$$')) {
        const startIdx = i;
        if (trimmed.length > 4 && trimmed.endsWith('$$')) {
          elements.push(
            <div
              key={`math-${startIdx}`}
              className="my-2 rounded-lg border border-slate-800/80 bg-slate-900/50 px-3 py-2"
            >
              <KatexMath display latex={trimmed.slice(2, -2).trim()} />
            </div>,
          );
          i += 1;
          continue;
        }
        const mathLines: string[] = [trimmed.slice(2)];
        i += 1;
        while (i < lines.length && !(lines[i] ?? '').trim().endsWith('$$')) {
          mathLines.push(lines[i] ?? '');
          i += 1;
        }
        if (i < lines.length) {
          const endLine = (lines[i] ?? '').trim();
          mathLines.push(endLine.slice(0, -2));
          i += 1;
        }
        elements.push(
          <div
            key={`math-${startIdx}`}
            className="my-2 rounded-lg border border-slate-800/80 bg-slate-900/50 px-3 py-2"
          >
            <KatexMath display latex={mathLines.join('\n').trim()} />
          </div>,
        );
        continue;
      }

      // Headings
      const headingMatch = /^(#{1,4})\s+(.+)$/.exec(trimmed);
      if (headingMatch) {
        const level = (headingMatch[1] ?? '#').length;
        const content = headingMatch[2] ?? '';
        const headingClass =
          level === 1
            ? 'mt-1 mb-2 text-base font-bold tracking-tight text-white'
            : level === 2
              ? 'mt-4 mb-1.5 border-b border-slate-800 pb-1 text-sm font-semibold text-cyan-200'
              : 'mt-3 mb-1 text-xs font-semibold uppercase tracking-wide text-slate-200';
        elements.push(
          <div key={`h-${i}`} className={headingClass}>
            {renderInlineMarkdown(content, knownNoteIds, onNavigateNote, `h-${i}`)}
          </div>,
        );
        i += 1;
        continue;
      }

      // Blockquote
      if (trimmed.startsWith('>')) {
        const startIdx = i;
        const quoteLines: string[] = [];
        while (i < lines.length && (lines[i] ?? '').trim().startsWith('>')) {
          quoteLines.push((lines[i] ?? '').trim().replace(/^>\s?/, ''));
          i += 1;
        }
        elements.push(
          <blockquote
            key={`q-${startIdx}`}
            className="my-2 rounded-r-lg border-l-2 border-amber-400/80 bg-amber-500/10 px-3 py-2 text-xs leading-relaxed text-amber-100"
          >
            {renderInlineMarkdown(quoteLines.join(' '), knownNoteIds, onNavigateNote, `q-${startIdx}`)}
          </blockquote>,
        );
        continue;
      }

      // Markdown table
      if (
        trimmed.startsWith('|') &&
        i + 1 < lines.length &&
        /^\|[\s:|-]+\|?$/.test((lines[i + 1] ?? '').trim())
      ) {
        const startIdx = i;
        const splitRow = (row: string) =>
          row
            .trim()
            .replace(/^\|/, '')
            .replace(/\|$/, '')
            .split('|')
            .map((cell) => cell.trim());

        const headers = splitRow(line);
        i += 2; // skip header + separator
        const bodyRows: string[][] = [];
        while (i < lines.length && (lines[i] ?? '').trim().startsWith('|')) {
          bodyRows.push(splitRow(lines[i] ?? ''));
          i += 1;
        }
        elements.push(
          <div key={`tbl-${startIdx}`} className="my-2 overflow-x-auto rounded-lg border border-slate-800">
            <table className="w-full border-collapse text-left text-xs">
              <thead className="bg-slate-900/90 text-slate-300">
                <tr>
                  {headers.map((h, hIdx) => (
                    <th key={hIdx} className="border-b border-slate-800 px-2.5 py-1.5 font-semibold">
                      {renderInlineMarkdown(h, knownNoteIds, onNavigateNote, `th-${startIdx}-${hIdx}`)}
                    </th>
                  ))}
                </tr>
              </thead>
              <tbody className="divide-y divide-slate-800/70 bg-slate-950/60 text-slate-300">
                {bodyRows.map((row, rIdx) => (
                  <tr key={rIdx}>
                    {row.map((cell, cIdx) => (
                      <td key={cIdx} className="px-2.5 py-1.5 align-top">
                        {renderInlineMarkdown(
                          cell,
                          knownNoteIds,
                          onNavigateNote,
                          `td-${startIdx}-${rIdx}-${cIdx}`,
                        )}
                      </td>
                    ))}
                  </tr>
                ))}
              </tbody>
            </table>
          </div>,
        );
        continue;
      }

      // Unordered / checklist list
      if (/^[-*]\s+/.test(trimmed)) {
        const startIdx = i;
        const items: string[] = [];
        while (i < lines.length && /^[-*]\s+/.test((lines[i] ?? '').trim())) {
          items.push((lines[i] ?? '').trim().replace(/^[-*]\s+/, ''));
          i += 1;
        }
        elements.push(
          <ul key={`ul-${startIdx}`} className="my-1.5 space-y-1 pl-4 text-xs leading-relaxed text-slate-300 list-disc">
            {items.map((item, itemIdx) => {
              const checkMatch = /^\[( |x|X)\]\s+(.*)$/.exec(item);
              if (checkMatch) {
                const checked = checkMatch[1]?.toLowerCase() === 'x';
                return (
                  <li key={itemIdx} className="list-none -ml-4 flex items-start gap-2">
                    <span
                      className={`mt-0.5 inline-flex h-3.5 w-3.5 shrink-0 items-center justify-center rounded border text-[10px] ${
                        checked
                          ? 'border-emerald-400 bg-emerald-500/20 text-emerald-300'
                          : 'border-slate-600 bg-slate-900 text-transparent'
                      }`}
                    >
                      ✓
                    </span>
                    <span>
                      {renderInlineMarkdown(
                        checkMatch[2] ?? '',
                        knownNoteIds,
                        onNavigateNote,
                        `chk-${startIdx}-${itemIdx}`,
                      )}
                    </span>
                  </li>
                );
              }
              return (
                <li key={itemIdx}>
                  {renderInlineMarkdown(item, knownNoteIds, onNavigateNote, `li-${startIdx}-${itemIdx}`)}
                </li>
              );
            })}
          </ul>,
        );
        continue;
      }

      // Ordered list
      if (/^\d+\.\s+/.test(trimmed)) {
        const startIdx = i;
        const items: string[] = [];
        while (i < lines.length && /^\d+\.\s+/.test((lines[i] ?? '').trim())) {
          items.push((lines[i] ?? '').trim().replace(/^\d+\.\s+/, ''));
          i += 1;
        }
        elements.push(
          <ol
            key={`ol-${startIdx}`}
            className="my-1.5 space-y-1 pl-5 text-xs leading-relaxed text-slate-300 list-decimal"
          >
            {items.map((item, itemIdx) => (
              <li key={itemIdx}>
                {renderInlineMarkdown(item, knownNoteIds, onNavigateNote, `oli-${startIdx}-${itemIdx}`)}
              </li>
            ))}
          </ol>,
        );
        continue;
      }

      // Paragraph (accumulate consecutive plain lines)
      const startIdx = i;
      const paraLines: string[] = [];
      while (i < lines.length) {
        const curr = (lines[i] ?? '').trim();
        if (
          !curr ||
          curr.startsWith('#') ||
          curr.startsWith('```') ||
          curr.startsWith('$$') ||
          curr.startsWith('>') ||
          curr.startsWith('|') ||
          /^[-*]\s+/.test(curr) ||
          /^\d+\.\s+/.test(curr)
        ) {
          break;
        }
        paraLines.push(curr);
        i += 1;
      }
      elements.push(
        <p key={`p-${startIdx}`} className="my-1.5 text-xs leading-relaxed text-slate-300">
          {renderInlineMarkdown(paraLines.join(' '), knownNoteIds, onNavigateNote, `p-${startIdx}`)}
        </p>,
      );
    }

    return elements;
  }, [markdown, knownNoteIds, onNavigateNote]);

  return <div className="space-y-1">{blocks}</div>;
}

interface EditorDraft {
  isNew: boolean;
  id: string;
  idTouched: boolean;
  title: string;
  category: BrainNoteCategory;
  tagsText: string;
  scenarioHash: string;
  pinned: boolean;
  bodyMarkdown: string;
}

/**
 * Interactive Client-Side Second Brain Explorer UI.
 * Mounts inside the AI Assistant Drawer or as a standalone knowledge workspace.
 */
export function SecondBrainExplorer({
  store,
  initialNoteId,
  onLoadScenarioHash,
  onAskAssistantAboutNote,
  className = '',
}: SecondBrainExplorerProps) {
  const [notes, setNotes] = useState<BrainNote[]>([]);
  const [loading, setLoading] = useState(true);
  const [searchQuery, setSearchQuery] = useState('');
  const [searchHits, setSearchHits] = useState<BrainSearchHit[]>([]);
  const [categoryFilter, setCategoryFilter] = useState<CategoryFilter>('all');
  const [activeNoteId, setActiveNoteId] = useState<string | null>(initialNoteId ?? null);
  const [backlinks, setBacklinks] = useState<BrainNote[]>([]);
  const [editor, setEditor] = useState<EditorDraft | null>(null);
  const [editorTab, setEditorTab] = useState<'write' | 'preview'>('write');
  const [confirmDeleteId, setConfirmDeleteId] = useState<string | null>(null);
  const [statusMessage, setStatusMessage] = useState<string | null>(null);
  const [mobileView, setMobileView] = useState<'list' | 'detail'>('list');

  const fileInputRef = useRef<HTMLInputElement | null>(null);

  const flashStatus = useCallback((msg: string) => {
    setStatusMessage(msg);
    setTimeout(() => {
      setStatusMessage((prev) => (prev === msg ? null : prev));
    }, 3500);
  }, []);

  const refreshNotes = useCallback(
    async (selectId?: string | null) => {
      await store.init();
      const all = await store.listNotes();
      setNotes(all);
      setLoading(false);
      if (selectId !== undefined) {
        setActiveNoteId(selectId);
      } else {
        setActiveNoteId((prev) => {
          if (prev && all.some((n) => n.id === prev)) return prev;
          return all[0]?.id ?? null;
        });
      }
    },
    [store],
  );

  useEffect(() => {
    void refreshNotes(initialNoteId ?? undefined);
  }, [refreshNotes, initialNoteId]);

  useEffect(() => {
    let cancelled = false;
    const trimmed = searchQuery.trim();
    if (!trimmed) {
      setSearchHits([]);
      return;
    }
    void store.search(trimmed, 30).then((hits) => {
      if (!cancelled) setSearchHits(hits);
    });
    return () => {
      cancelled = true;
    };
  }, [store, searchQuery, notes]);

  const knownNoteIds = useMemo(() => new Set(notes.map((n) => n.id)), [notes]);

  const categoryCounts = useMemo(() => {
    const counts: Record<BrainNoteCategory, number> = {
      tutorial: 0,
      science: 0,
      numerics: 0,
      experiment: 0,
      user_note: 0,
    };
    for (const n of notes) {
      counts[n.category] += 1;
    }
    return counts;
  }, [notes]);

  const visibleEntries = useMemo(() => {
    const trimmed = searchQuery.trim();
    if (trimmed) {
      return searchHits
        .filter((h) => categoryFilter === 'all' || h.note.category === categoryFilter)
        .map((hit) => ({ note: hit.note, hit }));
    }
    return notes
      .filter((n) => categoryFilter === 'all' || n.category === categoryFilter)
      .map((note) => ({ note, hit: null as BrainSearchHit | null }));
  }, [notes, searchQuery, searchHits, categoryFilter]);

  const activeNote = useMemo(
    () => notes.find((n) => n.id === activeNoteId) ?? visibleEntries[0]?.note ?? null,
    [notes, activeNoteId, visibleEntries],
  );

  useEffect(() => {
    let cancelled = false;
    if (!activeNote) {
      setBacklinks([]);
      return;
    }
    void store.getBacklinks(activeNote.id).then((links) => {
      if (!cancelled) setBacklinks(links);
    });
    return () => {
      cancelled = true;
    };
  }, [store, activeNote, notes]);

  const handleSelectNote = useCallback(
    (rawId: string) => {
      const id = normalizeNoteSlug(rawId);
      setEditor(null);
      setConfirmDeleteId(null);
      if (knownNoteIds.has(id)) {
        setActiveNoteId(id);
        setMobileView('detail');
      } else {
        flashStatus(`Note "${id}" does not exist yet — click New Note to create it.`);
      }
    },
    [knownNoteIds, flashStatus],
  );

  const handleStartNewNote = () => {
    setConfirmDeleteId(null);
    setEditorTab('write');
    setEditor({
      isNew: true,
      id: '',
      idTouched: false,
      title: '',
      category: categoryFilter !== 'all' ? categoryFilter : 'user_note',
      tagsText: '',
      scenarioHash: '',
      pinned: false,
      bodyMarkdown: '# New Research Note\n\nWrite observations, equations like $R_d = \\sqrt{gH}/|f|$, and links like [[tutorial/live-lab-space]].',
    });
    setMobileView('detail');
  };

  const handleStartEditNote = (note: BrainNote) => {
    setConfirmDeleteId(null);
    setEditorTab('write');
    setEditor({
      isNew: false,
      id: note.id,
      idTouched: true,
      title: note.title,
      category: note.category,
      tagsText: note.tags.join(', '),
      scenarioHash: note.scenarioHash ?? '',
      pinned: Boolean(note.pinned),
      bodyMarkdown: note.bodyMarkdown,
    });
    setMobileView('detail');
  };

  const handleSaveEditor = async () => {
    if (!editor) return;
    const title = editor.title.trim();
    if (!title) {
      flashStatus('Please enter a title before saving.');
      return;
    }
    const id = editor.id.trim()
      ? normalizeNoteSlug(editor.id)
      : slugifyNoteTitle(title, editor.category);
    const tags = editor.tagsText
      .split(',')
      .map((t) => t.trim().toLowerCase())
      .filter(Boolean);

    const saved = await store.upsertNote({
      id,
      title,
      category: editor.category,
      tags,
      source: 'user',
      pinned: editor.pinned,
      scenarioHash: editor.scenarioHash.trim() || undefined,
      bodyMarkdown: editor.bodyMarkdown,
    });

    setEditor(null);
    await refreshNotes(saved.id);
    flashStatus(`Saved "${saved.title}".`);
  };

  const handleDeleteNote = async (note: BrainNote) => {
    if (confirmDeleteId !== note.id) {
      setConfirmDeleteId(note.id);
      return;
    }
    await store.deleteNote(note.id);
    setConfirmDeleteId(null);
    await refreshNotes(null);
    setMobileView('list');
    flashStatus(`Deleted "${note.title}".`);
  };

  const handleExportObsidian = async () => {
    const files = await store.exportObsidianMarkdownFiles();
    const archive = combineObsidianMarkdownArchive(files);
    const stamp = new Date().toISOString().slice(0, 10);
    triggerDownload(`shel-second-brain-obsidian-${stamp}.md`, archive, 'text/markdown;charset=utf-8');
    flashStatus(`Exported ${files.length} Obsidian Markdown notes.`);
    trackToolUsed('export', 'second_brain_obsidian', { note_count: files.length });
  };

  const handleExportJson = async () => {
    const json = await store.exportBundleJson();
    const stamp = new Date().toISOString().slice(0, 10);
    triggerDownload(`shel-second-brain-${stamp}.json`, json, 'application/json');
    flashStatus('Exported Second Brain JSON backup.');
    trackToolUsed('export', 'second_brain_json');
  };

  const handleImportFiles = async (e: ChangeEvent<HTMLInputElement>) => {
    const fileList = e.target.files;
    if (!fileList || fileList.length === 0) return;
    trackToolUsed('import', 'second_brain_import', { file_count: fileList.length });

    let totalImported = 0;
    const mdFiles: Array<{ path: string; content: string }> = [];

    for (const file of Array.from(fileList)) {
      const content = await file.text();
      if (file.name.toLowerCase().endsWith('.json')) {
        const res = await store.importBundle(content);
        totalImported += res.imported;
      } else if (
        content.includes('<!-- SHEL-NOTE-SEPARATOR -->') ||
        content.includes('<!-- SHEL-NOTE-FILE:')
      ) {
        const res = await store.importBundle(content);
        totalImported += res.imported;
      } else {
        mdFiles.push({ path: file.name, content });
      }
    }

    if (mdFiles.length > 0) {
      const res = await store.importBundle(mdFiles);
      totalImported += res.imported;
    }

    e.target.value = '';
    await refreshNotes();
    flashStatus(`Imported ${totalImported} note${totalImported === 1 ? '' : 's'}.`);
  };

  const handleResetSeedNotes = async () => {
    await store.resetSeedNotes();
    await refreshNotes();
    flashStatus('Restored default tutorials & science notes (your personal notes were preserved).');
  };

  const handleLoadScenario = (scenarioHash: string) => {
    if (onLoadScenarioHash) {
      onLoadScenarioHash(scenarioHash);
      return;
    }
    if (typeof window !== 'undefined') {
      window.location.hash = scenarioHash.startsWith('#')
        ? scenarioHash
        : `#scenario=${scenarioHash}`;
    }
  };

  return (
    <div
      className={`flex h-full min-h-0 flex-col bg-slate-950 text-slate-100 ${className}`}
      data-shel-handle="brain.explorer"
    >
      {/* Top Toolbar */}
      <div className="space-y-2.5 border-b border-slate-800 bg-slate-900/75 px-3.5 py-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <Brain className="h-4 w-4 text-cyan-400" />
            <div>
              <h2 className="text-xs font-semibold tracking-wide text-slate-100">
                SHEL Second Brain
              </h2>
              <p className="text-[11px] text-slate-400">
                {notes.length} persistent notes · IndexedDB · Obsidian Markdown ready
              </p>
            </div>
          </div>

          <div className="flex flex-wrap items-center gap-1">
            <button
              type="button"
              onClick={handleStartNewNote}
              data-shel-handle="brain.new-note"
              className="inline-flex items-center gap-1 rounded-md border border-cyan-500/40 bg-cyan-500/15 px-2 py-1 text-[11px] font-medium text-cyan-200 transition hover:border-cyan-400 hover:bg-cyan-500/25"
            >
              <Plus className="h-3 w-3" />
              New
            </button>
            <button
              type="button"
              onClick={() => void handleExportObsidian()}
              data-shel-handle="brain.export"
              title="Export Obsidian YAML+Markdown bundle"
              className="inline-flex items-center gap-1 rounded-md border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-slate-300 transition hover:border-slate-600 hover:text-white"
            >
              <Download className="h-3 w-3" />
              Obsidian
            </button>
            <button
              type="button"
              onClick={() => void handleExportJson()}
              title="Export JSON backup"
              className="inline-flex items-center gap-1 rounded-md border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-slate-300 transition hover:border-slate-600 hover:text-white"
            >
              <FileJson className="h-3 w-3" />
              JSON
            </button>
            <button
              type="button"
              onClick={() => fileInputRef.current?.click()}
              title="Import JSON backup or Obsidian .md files"
              className="inline-flex items-center gap-1 rounded-md border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-slate-300 transition hover:border-slate-600 hover:text-white"
            >
              <Upload className="h-3 w-3" />
              Import
            </button>
            <button
              type="button"
              onClick={() => void handleResetSeedNotes()}
              title="Restore built-in tutorials and science seed notes (keeps your notes)"
              className="inline-flex items-center gap-1 rounded-md border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-slate-300 transition hover:border-amber-500/50 hover:text-amber-200"
            >
              <RotateCcw className="h-3 w-3" />
              Restore Seeds
            </button>
            <input
              ref={fileInputRef}
              type="file"
              accept=".json,.md,.markdown"
              multiple
              className="hidden"
              onChange={(e) => void handleImportFiles(e)}
            />
          </div>
        </div>

        {/* BM25 Search Input */}
        <div className="relative" data-shel-handle="brain.search">
          <Search className="pointer-events-none absolute top-1/2 left-2.5 h-3.5 w-3.5 -translate-y-1/2 text-slate-500" />
          <input
            type="text"
            value={searchQuery}
            onChange={(e) => setSearchQuery(e.target.value)}
            placeholder="BM25 search tutorials, Flather, Rossby, probes, experiments..."
            aria-label="Search Second Brain notes"
            className="w-full rounded-lg border border-slate-700 bg-slate-950 py-1.5 pr-7 pl-8 text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-500 focus:outline-none"
          />
          {searchQuery && (
            <button
              type="button"
              onClick={() => setSearchQuery('')}
              aria-label="Clear search"
              className="absolute top-1/2 right-2 -translate-y-1/2 text-slate-400 hover:text-white"
            >
              <X className="h-3.5 w-3.5" />
            </button>
          )}
        </div>

        {/* Category Filter Pills */}
        <div className="flex flex-wrap items-center gap-1" data-shel-handle="brain.categories">
          <button
            type="button"
            onClick={() => setCategoryFilter('all')}
            className={`rounded-full border px-2 py-0.5 text-[11px] font-medium transition ${
              categoryFilter === 'all'
                ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                : 'border-slate-800 bg-slate-900 text-slate-400 hover:border-slate-700 hover:text-slate-200'
            }`}
          >
            All ({notes.length})
          </button>
          {CATEGORY_ORDER.map((cat) => {
            const meta = CATEGORY_META[cat];
            const active = categoryFilter === cat;
            return (
              <button
                key={cat}
                type="button"
                onClick={() => setCategoryFilter(cat)}
                className={`inline-flex items-center gap-1 rounded-full border px-2 py-0.5 text-[11px] font-medium transition ${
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

        {statusMessage && (
          <div className="rounded-md border border-cyan-500/35 bg-cyan-500/10 px-2.5 py-1 text-[11px] text-cyan-200">
            {statusMessage}
          </div>
        )}
      </div>

      {/* Main Split Workspace */}
      <div className="grid min-h-0 flex-1 grid-cols-1 md:grid-cols-[240px_1fr]">
        {/* Left Note List */}
        <div
          className={`min-h-0 overflow-y-auto border-r border-slate-800 bg-slate-950/70 ${
            mobileView === 'detail' ? 'hidden md:block' : 'block'
          }`}
        >
          {loading ? (
            <div className="p-4 text-xs text-slate-500">Loading Second Brain…</div>
          ) : visibleEntries.length === 0 ? (
            <div className="p-4 text-xs text-slate-500">
              No matching notes found. Try another query or click <strong>New</strong>.
            </div>
          ) : (
            <ul className="divide-y divide-slate-800/70">
              {visibleEntries.map(({ note, hit }) => {
                const isSelected = !editor && activeNote?.id === note.id;
                const meta = CATEGORY_META[note.category];
                return (
                  <li key={note.id}>
                    <button
                      type="button"
                      onClick={() => {
                        setEditor(null);
                        setConfirmDeleteId(null);
                        setActiveNoteId(note.id);
                        setMobileView('detail');
                      }}
                      className={`w-full px-3 py-2.5 text-left transition ${
                        isSelected
                          ? 'bg-cyan-500/12 border-l-2 border-l-cyan-400'
                          : 'hover:bg-slate-900/70 border-l-2 border-l-transparent'
                      }`}
                    >
                      <div className="flex items-start justify-between gap-1.5">
                        <span className="line-clamp-2 text-xs font-medium text-slate-100">
                          {note.pinned && (
                            <Pin className="mr-1 inline h-3 w-3 text-amber-400" />
                          )}
                          {note.title}
                        </span>
                        {hit && (
                          <span className="shrink-0 rounded bg-slate-800 px-1 py-0.5 font-mono text-[10px] text-cyan-300">
                            {hit.score.toFixed(1)}
                          </span>
                        )}
                      </div>

                      <div className="mt-1 flex flex-wrap items-center gap-1">
                        <span
                          className={`rounded border px-1.5 py-0 text-[10px] ${meta.badgeClass}`}
                        >
                          {meta.shortLabel}
                        </span>
                        {note.tags.includes('curriculum') && (
                          <span className="rounded border border-emerald-500/30 bg-emerald-500/10 px-1 py-0 text-[10px] text-emerald-300">
                            lesson
                          </span>
                        )}
                        {note.scenarioHash && (
                          <span className="rounded border border-amber-500/30 bg-amber-500/10 px-1 py-0 text-[10px] text-amber-200">
                            #scenario
                          </span>
                        )}
                      </div>

                      {hit && (
                        <p className="mt-1.5 line-clamp-2 text-[11px] leading-snug text-slate-400">
                          {hit.snippet}
                        </p>
                      )}
                    </button>
                  </li>
                );
              })}
            </ul>
          )}
        </div>

        {/* Right Detail Reader / Editor */}
        <div
          className={`min-h-0 overflow-y-auto bg-slate-950 px-4 py-3 ${
            mobileView === 'list' ? 'hidden md:block' : 'block'
          }`}
          data-shel-handle="brain.note-viewer"
        >
          {/* Mobile Back Button */}
          <button
            type="button"
            onClick={() => setMobileView('list')}
            className="mb-2 inline-flex items-center gap-1 text-xs text-cyan-300 hover:text-cyan-200 md:hidden"
          >
            <ArrowLeft className="h-3.5 w-3.5" />
            Back to Notes
          </button>

          {editor ? (
            <div className="space-y-3">
              <div className="flex items-center justify-between border-b border-slate-800 pb-2">
                <h3 className="text-xs font-semibold uppercase tracking-wide text-cyan-300">
                  {editor.isNew ? 'Create Note' : `Edit Note: ${editor.id}`}
                </h3>
                <div className="flex items-center gap-1.5">
                  <button
                    type="button"
                    onClick={() => setEditor(null)}
                    className="rounded-md border border-slate-700 px-2 py-1 text-[11px] text-slate-300 hover:text-white"
                  >
                    Cancel
                  </button>
                  <button
                    type="button"
                    onClick={() => void handleSaveEditor()}
                    className="inline-flex items-center gap-1 rounded-md border border-emerald-500/50 bg-emerald-500/20 px-2.5 py-1 text-[11px] font-medium text-emerald-200 hover:bg-emerald-500/30"
                  >
                    <Save className="h-3 w-3" />
                    Save Note
                  </button>
                </div>
              </div>

              <div className="grid grid-cols-1 gap-2.5 sm:grid-cols-2">
                <label className="block space-y-1 text-[11px] text-slate-400">
                  <span>Title</span>
                  <input
                    type="text"
                    value={editor.title}
                    onChange={(e) => {
                      const nextTitle = e.target.value;
                      setEditor((prev) =>
                        prev
                          ? {
                              ...prev,
                              title: nextTitle,
                              id:
                                prev.isNew && !prev.idTouched
                                  ? slugifyNoteTitle(nextTitle, prev.category)
                                  : prev.id,
                            }
                          : null,
                      );
                    }}
                    placeholder="e.g. Seamount Eddy Sensitivity Run"
                    className="w-full rounded-md border border-slate-700 bg-slate-900 px-2.5 py-1.5 text-xs text-slate-100 focus:border-cyan-500 focus:outline-none"
                  />
                </label>

                <label className="block space-y-1 text-[11px] text-slate-400">
                  <span>Slug ID</span>
                  <input
                    type="text"
                    value={editor.id}
                    disabled={!editor.isNew}
                    onChange={(e) =>
                      setEditor((prev) =>
                        prev ? { ...prev, id: e.target.value, idTouched: true } : null,
                      )
                    }
                    placeholder="user/seamount-eddy-run"
                    className="w-full rounded-md border border-slate-700 bg-slate-900 px-2.5 py-1.5 font-mono text-xs text-slate-200 disabled:opacity-60 focus:border-cyan-500 focus:outline-none"
                  />
                </label>

                <label className="block space-y-1 text-[11px] text-slate-400">
                  <span>Category</span>
                  <select
                    value={editor.category}
                    onChange={(e) =>
                      setEditor((prev) =>
                        prev
                          ? { ...prev, category: e.target.value as BrainNoteCategory }
                          : null,
                      )
                    }
                    className="w-full rounded-md border border-slate-700 bg-slate-900 px-2.5 py-1.5 text-xs text-slate-100 focus:border-cyan-500 focus:outline-none"
                  >
                    {CATEGORY_ORDER.map((cat) => (
                      <option key={cat} value={cat}>
                        {CATEGORY_META[cat].label}
                      </option>
                    ))}
                  </select>
                </label>

                <label className="block space-y-1 text-[11px] text-slate-400">
                  <span>Tags (comma-separated)</span>
                  <input
                    type="text"
                    value={editor.tagsText}
                    onChange={(e) =>
                      setEditor((prev) => (prev ? { ...prev, tagsText: e.target.value } : null))
                    }
                    placeholder="geostrophic, flather, seamount"
                    className="w-full rounded-md border border-slate-700 bg-slate-900 px-2.5 py-1.5 text-xs text-slate-100 focus:border-cyan-500 focus:outline-none"
                  />
                </label>
              </div>

              <div className="flex flex-wrap items-center gap-3">
                <label className="flex-1 space-y-1 text-[11px] text-slate-400">
                  <span>Linked #scenario= Token (optional)</span>
                  <input
                    type="text"
                    value={editor.scenarioHash}
                    onChange={(e) =>
                      setEditor((prev) =>
                        prev ? { ...prev, scenarioHash: e.target.value } : null,
                      )
                    }
                    placeholder="#scenario=eyJ..."
                    className="w-full rounded-md border border-slate-700 bg-slate-900 px-2.5 py-1.5 font-mono text-xs text-slate-200 focus:border-cyan-500 focus:outline-none"
                  />
                </label>

                <label className="mt-4 inline-flex cursor-pointer items-center gap-1.5 text-xs text-slate-300">
                  <input
                    type="checkbox"
                    checked={editor.pinned}
                    onChange={(e) =>
                      setEditor((prev) => (prev ? { ...prev, pinned: e.target.checked } : null))
                    }
                    className="rounded border-slate-700 bg-slate-900 text-cyan-500"
                  />
                  Pinned
                </label>
              </div>

              {/* Write / Preview Toggle */}
              <div className="space-y-1.5">
                <div className="flex items-center gap-1">
                  <button
                    type="button"
                    onClick={() => setEditorTab('write')}
                    className={`rounded-md px-2.5 py-1 text-[11px] font-medium ${
                      editorTab === 'write'
                        ? 'bg-slate-800 text-cyan-200'
                        : 'text-slate-400 hover:text-slate-200'
                    }`}
                  >
                    Markdown
                  </button>
                  <button
                    type="button"
                    onClick={() => setEditorTab('preview')}
                    className={`rounded-md px-2.5 py-1 text-[11px] font-medium ${
                      editorTab === 'preview'
                        ? 'bg-slate-800 text-cyan-200'
                        : 'text-slate-400 hover:text-slate-200'
                    }`}
                  >
                    KaTeX Preview
                  </button>
                </div>

                {editorTab === 'write' ? (
                  <textarea
                    rows={12}
                    value={editor.bodyMarkdown}
                    onChange={(e) =>
                      setEditor((prev) =>
                        prev ? { ...prev, bodyMarkdown: e.target.value } : null,
                      )
                    }
                    className="w-full rounded-lg border border-slate-700 bg-slate-900 p-3 font-mono text-xs leading-relaxed text-slate-100 focus:border-cyan-500 focus:outline-none"
                  />
                ) : (
                  <div className="min-h-[220px] rounded-lg border border-slate-800 bg-slate-900/50 p-3">
                    <MarkdownNoteBody
                      markdown={editor.bodyMarkdown}
                      knownNoteIds={knownNoteIds}
                      onNavigateNote={handleSelectNote}
                    />
                  </div>
                )}
              </div>
            </div>
          ) : activeNote ? (
            <article className="space-y-4">
              {/* Note Header */}
              <header className="space-y-2 border-b border-slate-800 pb-3">
                <div className="flex flex-wrap items-start justify-between gap-2">
                  <div className="space-y-1">
                    <div className="flex flex-wrap items-center gap-1.5">
                      <span
                        className={`rounded-full border px-2 py-0.5 text-[10px] font-medium ${
                          CATEGORY_META[activeNote.category].badgeClass
                        }`}
                      >
                        {CATEGORY_META[activeNote.category].label}
                      </span>
                      <span className="font-mono text-[10px] text-slate-500">
                        {activeNote.id}
                      </span>
                      <span className="rounded bg-slate-900 px-1.5 py-0.5 text-[10px] text-slate-400">
                        {activeNote.source}
                      </span>
                    </div>
                    <h1 className="text-sm font-bold text-white">{activeNote.title}</h1>
                  </div>

                  <div className="flex flex-wrap items-center gap-1">
                    {activeNote.scenarioHash && (
                      <button
                        type="button"
                        onClick={() => handleLoadScenario(activeNote.scenarioHash!)}
                        className="inline-flex items-center gap-1 rounded-md border border-amber-500/40 bg-amber-500/15 px-2 py-1 text-[11px] font-medium text-amber-200 hover:bg-amber-500/25"
                      >
                        <ExternalLink className="h-3 w-3" />
                        Load Linked Scenario
                      </button>
                    )}
                    {onAskAssistantAboutNote && (
                      <button
                        type="button"
                        onClick={() => onAskAssistantAboutNote(activeNote)}
                        className="inline-flex items-center gap-1 rounded-md border border-violet-500/40 bg-violet-500/15 px-2 py-1 text-[11px] font-medium text-violet-200 hover:bg-violet-500/25"
                      >
                        <Sparkles className="h-3 w-3" />
                        Ask AI
                      </button>
                    )}
                    <button
                      type="button"
                      onClick={() => handleStartEditNote(activeNote)}
                      className="inline-flex items-center gap-1 rounded-md border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-slate-300 hover:border-cyan-500/50 hover:text-white"
                    >
                      <Edit3 className="h-3 w-3" />
                      Edit
                    </button>
                    <button
                      type="button"
                      onClick={() => void handleDeleteNote(activeNote)}
                      className={`inline-flex items-center gap-1 rounded-md border px-2 py-1 text-[11px] transition ${
                        confirmDeleteId === activeNote.id
                          ? 'border-rose-500 bg-rose-500/25 text-rose-100'
                          : 'border-slate-700 bg-slate-900 text-slate-400 hover:border-rose-500/50 hover:text-rose-200'
                      }`}
                    >
                      <Trash2 className="h-3 w-3" />
                      {confirmDeleteId === activeNote.id ? 'Confirm Delete' : 'Delete'}
                    </button>
                  </div>
                </div>

                {activeNote.tags.length > 0 && (
                  <div className="flex flex-wrap items-center gap-1">
                    <Tag className="h-3 w-3 text-slate-500" />
                    {activeNote.tags.map((tag) => (
                      <button
                        key={tag}
                        type="button"
                        onClick={() => setSearchQuery(tag)}
                        className="rounded bg-slate-900 px-1.5 py-0.5 text-[10px] text-slate-400 hover:bg-slate-800 hover:text-cyan-200"
                      >
                        #{tag}
                      </button>
                    ))}
                  </div>
                )}
              </header>

              {/* Rendered Markdown + KaTeX + Wikilinks */}
              <MarkdownNoteBody
                markdown={activeNote.bodyMarkdown}
                knownNoteIds={knownNoteIds}
                onNavigateNote={handleSelectNote}
              />

              {/* Outgoing Links & Backlinks Footer */}
              <footer className="space-y-3 border-t border-slate-800 pt-3">
                {activeNote.links.length > 0 && (
                  <div className="space-y-1.5">
                    <div className="flex items-center gap-1.5 text-[11px] font-semibold uppercase tracking-wide text-slate-400">
                      <BookMarked className="h-3.5 w-3.5 text-cyan-400" />
                      Linked Concepts ({activeNote.links.length})
                    </div>
                    <div className="flex flex-wrap gap-1.5">
                      {activeNote.links.map((targetId) => {
                        const target = notes.find((n) => n.id === targetId);
                        return (
                          <Fragment key={targetId}>
                            <button
                              type="button"
                              onClick={() => handleSelectNote(targetId)}
                              className="inline-flex items-center gap-1 rounded-md border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-cyan-200 hover:border-cyan-500/60 hover:bg-slate-800"
                            >
                              <Link2 className="h-3 w-3 text-cyan-400" />
                              {target?.title ?? targetId}
                            </button>
                          </Fragment>
                        );
                      })}
                    </div>
                  </div>
                )}

                <div className="space-y-1.5">
                  <div className="flex items-center gap-1.5 text-[11px] font-semibold uppercase tracking-wide text-slate-400">
                    <Link2 className="h-3.5 w-3.5 text-emerald-400" />
                    Backlinks ({backlinks.length})
                  </div>
                  {backlinks.length === 0 ? (
                    <p className="text-[11px] text-slate-500">
                      No other notes link to this page yet.
                    </p>
                  ) : (
                    <div className="flex flex-wrap gap-1.5">
                      {backlinks.map((bl) => (
                        <button
                          key={bl.id}
                          type="button"
                          onClick={() => handleSelectNote(bl.id)}
                          className="inline-flex items-center gap-1.5 rounded-md border border-slate-800 bg-slate-900/70 px-2 py-1 text-[11px] text-slate-200 hover:border-emerald-500/50 hover:text-emerald-200"
                        >
                          <span
                            className={`h-1.5 w-1.5 rounded-full ${CATEGORY_META[bl.category].dotClass}`}
                          />
                          {bl.title}
                        </button>
                      ))}
                    </div>
                  )}
                </div>
              </footer>
            </article>
          ) : (
            <div className="flex h-full flex-col items-center justify-center gap-2 py-10 text-center text-xs text-slate-500">
              <Brain className="h-8 w-8 text-slate-700" />
              <p>Select a note from the list or create a new research note.</p>
            </div>
          )}
        </div>
      </div>
    </div>
  );
}
