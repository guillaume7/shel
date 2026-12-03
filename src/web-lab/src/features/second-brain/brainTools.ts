import type {
  AiHandleDefinition,
  BrainNoteCategory,
  SecondBrainStore,
} from '../../contracts';
import { combineObsidianMarkdownArchive } from './indexedDbStore';

const BRAIN_CATEGORIES: BrainNoteCategory[] = [
  'tutorial',
  'science',
  'numerics',
  'experiment',
  'user_note',
];

export interface SecondBrainLabContext {
  scenarioSummary?: Record<string, unknown>;
  telemetrySummary?: Record<string, unknown>;
  scenarioHash?: string;
}

export interface CreateSecondBrainHandlesOptions {
  /** Optional callback providing active scenario/telemetry context for `brain.logExperiment` */
  getCurrentLabContext?: () => SecondBrainLabContext | null | undefined;
  /** Optional browser download hook invoked by `brain.exportMarkdown` when `download !== false` */
  onTriggerDownload?: (payload: {
    filename: string;
    content: string;
    mimeType: string;
    format: 'markdown' | 'json';
  }) => void;
}

function defaultTriggerBrowserDownload(payload: {
  filename: string;
  content: string;
  mimeType: string;
}): void {
  if (typeof document === 'undefined' || typeof URL === 'undefined' || !URL.createObjectURL) {
    return;
  }
  try {
    const blob = new Blob([payload.content], { type: payload.mimeType });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = payload.filename;
    a.style.display = 'none';
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  } catch {
    // Non-DOM or restricted test environment
  }
}

function isBrainCategory(val: unknown): val is BrainNoteCategory {
  return typeof val === 'string' && BRAIN_CATEGORIES.includes(val as BrainNoteCategory);
}

/**
 * Create the 6 canonical Second Brain AI handles (`CONTRACTS_AI.md`):
 * - `brain.search`
 * - `brain.read`
 * - `brain.upsertNote`
 * - `brain.logExperiment`
 * - `brain.listNotes`
 * - `brain.exportMarkdown`
 */
export function createSecondBrainHandles(
  store: SecondBrainStore,
  options: CreateSecondBrainHandlesOptions = {},
): AiHandleDefinition[] {
  const searchHandle: AiHandleDefinition = {
    name: 'brain.search',
    category: 'second_brain',
    description:
      'BM25 lexical search across SHEL tutorials, GFD science notes, numerical recipes, and personal experiment notes.',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        query: {
          type: 'string',
          description: 'Search query string (keywords, equation concepts, or UI controls).',
        },
        limit: {
          type: 'integer',
          description: 'Maximum number of ranked hits to return (default 8, max 30).',
          minimum: 1,
          maximum: 30,
        },
        category: {
          type: 'string',
          description: 'Optional category filter applied to search results.',
          enum: BRAIN_CATEGORIES,
        },
      },
      required: ['query'],
      additionalProperties: false,
    },
    async execute(args) {
      const query = typeof args.query === 'string' ? args.query.trim() : '';
      if (!query) {
        return { ok: false, error: 'Missing required string argument "query".' };
      }
      const rawLimit = typeof args.limit === 'number' && Number.isFinite(args.limit) ? args.limit : 8;
      const limit = Math.max(1, Math.min(30, Math.floor(rawLimit)));
      const category = isBrainCategory(args.category) ? args.category : undefined;

      const hits = await store.search(query, category ? Math.max(limit * 3, 25) : limit);
      const filtered = category ? hits.filter((h) => h.note.category === category).slice(0, limit) : hits;

      return {
        ok: true,
        data: {
          query,
          total: filtered.length,
          hits: filtered.map((h) => ({
            id: h.note.id,
            title: h.note.title,
            category: h.note.category,
            tags: h.note.tags,
            score: h.score,
            snippet: h.snippet,
            matchedTerms: h.matchedTerms,
          })),
        },
      };
    },
  };

  const readHandle: AiHandleDefinition = {
    name: 'brain.read',
    category: 'second_brain',
    description: 'Read the full Markdown content, metadata, outgoing wikilinks, and backlinks of a Second Brain note by slug ID.',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        id: {
          type: 'string',
          description: 'Canonical note slug ID, e.g. "tutorial/live-lab-space" or "numerics/open-boundary-conditions-flather-gwe".',
        },
      },
      required: ['id'],
      additionalProperties: false,
    },
    async execute(args) {
      const id = typeof args.id === 'string' ? args.id.trim() : '';
      if (!id) {
        return { ok: false, error: 'Missing required string argument "id".' };
      }
      const note = await store.getNote(id);
      if (!note) {
        return { ok: false, error: `Note "${id}" was not found in the Second Brain.` };
      }
      const backlinks = await store.getBacklinks(note.id);
      return {
        ok: true,
        data: {
          note,
          backlinks: backlinks.map((b) => ({
            id: b.id,
            title: b.title,
            category: b.category,
          })),
        },
      };
    },
  };

  const upsertNoteHandle: AiHandleDefinition = {
    name: 'brain.upsertNote',
    category: 'second_brain',
    description:
      'Create or update a persistent Second Brain note in IndexedDB; automatically parses [[wikilinks]] from bodyMarkdown.',
    mutatesState: true,
    parameters: {
      type: 'object',
      properties: {
        id: {
          type: 'string',
          description: 'Slug ID for the note, e.g. "user/tidal-harbor-notes" or "experiment/my-test".',
        },
        title: {
          type: 'string',
          description: 'Human-readable note title.',
        },
        category: {
          type: 'string',
          description: 'Note category.',
          enum: BRAIN_CATEGORIES,
        },
        bodyMarkdown: {
          type: 'string',
          description: 'Full Markdown body (supports KaTeX math and [[wikilinks]]).',
        },
        tags: {
          type: 'array',
          description: 'Optional lowercase keyword tags.',
          items: { type: 'string' },
        },
        source: {
          type: 'string',
          description: 'Origin of the note ("assistant" or "user"). Defaults to "assistant".',
          enum: ['assistant', 'user'],
        },
        pinned: {
          type: 'boolean',
          description: 'Pin this note to the top of note lists.',
        },
        scenarioHash: {
          type: 'string',
          description: 'Optional reproducible SHEL #scenario= token linked to this note.',
        },
      },
      required: ['id', 'title', 'category', 'bodyMarkdown'],
      additionalProperties: false,
    },
    async execute(args) {
      const id = typeof args.id === 'string' ? args.id.trim() : '';
      const title = typeof args.title === 'string' ? args.title.trim() : '';
      const bodyMarkdown = typeof args.bodyMarkdown === 'string' ? args.bodyMarkdown : '';

      if (!id) return { ok: false, error: 'Missing required string argument "id".' };
      if (!title) return { ok: false, error: 'Missing required string argument "title".' };
      if (!isBrainCategory(args.category)) {
        return {
          ok: false,
          error: `Invalid category "${String(args.category)}". Expected one of: ${BRAIN_CATEGORIES.join(', ')}.`,
        };
      }

      const tags = Array.isArray(args.tags)
        ? args.tags.filter((t): t is string => typeof t === 'string')
        : [];
      const source = args.source === 'user' ? 'user' : 'assistant';

      const note = await store.upsertNote({
        id,
        title,
        category: args.category,
        tags,
        source,
        pinned: typeof args.pinned === 'boolean' ? args.pinned : undefined,
        scenarioHash: typeof args.scenarioHash === 'string' ? args.scenarioHash : undefined,
        bodyMarkdown,
      });

      return { ok: true, data: { note } };
    },
  };

  const logExperimentHandle: AiHandleDefinition = {
    name: 'brain.logExperiment',
    category: 'second_brain',
    description:
      'Log a structured experiment lab record with hypothesis, observations, scenario parameters, telemetry summary, and optional #scenario= link.',
    mutatesState: true,
    parameters: {
      type: 'object',
      properties: {
        title: {
          type: 'string',
          description: 'Concise title for the experiment record.',
        },
        hypothesis: {
          type: 'string',
          description: 'Physical or numerical hypothesis being tested.',
        },
        observations: {
          type: 'string',
          description: 'Observed results, metrics, and takeaways.',
        },
        tags: {
          type: 'array',
          description: 'Optional topic tags for search and filtering.',
          items: { type: 'string' },
        },
        scenarioSummary: {
          type: 'object',
          description: 'Key scenario parameters (auto-populated from live lab if omitted).',
          additionalProperties: true,
        },
        telemetrySummary: {
          type: 'object',
          description: 'Optional diagnostic/telemetry metrics (auto-populated from live lab if omitted).',
          additionalProperties: true,
        },
        scenarioHash: {
          type: 'string',
          description: 'Optional reproducible #scenario= URL token.',
        },
      },
      required: ['title', 'hypothesis', 'observations'],
      additionalProperties: false,
    },
    async execute(args) {
      const title = typeof args.title === 'string' ? args.title.trim() : '';
      const hypothesis = typeof args.hypothesis === 'string' ? args.hypothesis.trim() : '';
      const observations = typeof args.observations === 'string' ? args.observations.trim() : '';

      if (!title) return { ok: false, error: 'Missing required string argument "title".' };
      if (!hypothesis) return { ok: false, error: 'Missing required string argument "hypothesis".' };
      if (!observations) return { ok: false, error: 'Missing required string argument "observations".' };

      const liveCtx = options.getCurrentLabContext?.() ?? null;
      const scenarioSummary =
        args.scenarioSummary && typeof args.scenarioSummary === 'object' && !Array.isArray(args.scenarioSummary)
          ? (args.scenarioSummary as Record<string, unknown>)
          : liveCtx?.scenarioSummary ?? {};

      const telemetrySummary =
        args.telemetrySummary && typeof args.telemetrySummary === 'object' && !Array.isArray(args.telemetrySummary)
          ? (args.telemetrySummary as Record<string, unknown>)
          : liveCtx?.telemetrySummary;

      const scenarioHash =
        typeof args.scenarioHash === 'string' && args.scenarioHash.trim()
          ? args.scenarioHash.trim()
          : liveCtx?.scenarioHash;

      const tags = Array.isArray(args.tags)
        ? args.tags.filter((t): t is string => typeof t === 'string')
        : undefined;

      const note = await store.logExperiment({
        title,
        hypothesis,
        observations,
        tags,
        scenarioSummary,
        telemetrySummary,
        scenarioHash,
      });

      return { ok: true, data: { note } };
    },
  };

  const listNotesHandle: AiHandleDefinition = {
    name: 'brain.listNotes',
    category: 'second_brain',
    description: 'List Second Brain notes optionally filtered by category and/or tag.',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        category: {
          type: 'string',
          description: 'Optional category filter.',
          enum: BRAIN_CATEGORIES,
        },
        tag: {
          type: 'string',
          description: 'Optional exact tag filter (case-insensitive).',
        },
      },
      additionalProperties: false,
    },
    async execute(args) {
      const category = isBrainCategory(args.category) ? args.category : undefined;
      if (args.category !== undefined && !category) {
        return {
          ok: false,
          error: `Invalid category "${String(args.category)}". Expected one of: ${BRAIN_CATEGORIES.join(', ')}.`,
        };
      }
      const tag = typeof args.tag === 'string' && args.tag.trim() ? args.tag.trim() : undefined;
      const notes = await store.listNotes({ category, tag });

      return {
        ok: true,
        data: {
          count: notes.length,
          notes: notes.map((n) => ({
            id: n.id,
            title: n.title,
            category: n.category,
            tags: n.tags,
            source: n.source,
            pinned: Boolean(n.pinned),
            hasScenarioHash: Boolean(n.scenarioHash),
            updatedAt: n.updatedAt,
          })),
        },
      };
    },
  };

  const exportMarkdownHandle: AiHandleDefinition = {
    name: 'brain.exportMarkdown',
    category: 'second_brain',
    description:
      'Export the Second Brain vault as Obsidian-compatible YAML+Markdown files (or JSON backup) and optionally trigger a browser download.',
    mutatesState: true,
    parameters: {
      type: 'object',
      properties: {
        format: {
          type: 'string',
          description: 'Export format: "markdown" (default, Obsidian YAML+MD) or "json" (full backup).',
          enum: ['markdown', 'json'],
        },
        download: {
          type: 'boolean',
          description: 'Whether to trigger a browser file download (default true).',
        },
      },
      additionalProperties: false,
    },
    async execute(args) {
      const format = args.format === 'json' ? 'json' : 'markdown';
      const shouldDownload = args.download !== false;
      const dateStamp = new Date().toISOString().slice(0, 10);

      if (format === 'json') {
        const json = await store.exportBundleJson();
        const filename = `shel-second-brain-${dateStamp}.json`;
        if (shouldDownload) {
          const payload = { filename, content: json, mimeType: 'application/json', format: 'json' as const };
          if (options.onTriggerDownload) {
            options.onTriggerDownload(payload);
          } else {
            defaultTriggerBrowserDownload(payload);
          }
        }
        return {
          ok: true,
          data: {
            format,
            filename,
            byteLength: json.length,
            json,
          },
        };
      }

      const files = await store.exportObsidianMarkdownFiles();
      const combinedMarkdown = combineObsidianMarkdownArchive(files);
      const filename = `shel-second-brain-obsidian-${dateStamp}.md`;

      if (shouldDownload) {
        const payload = {
          filename,
          content: combinedMarkdown,
          mimeType: 'text/markdown;charset=utf-8',
          format: 'markdown' as const,
        };
        if (options.onTriggerDownload) {
          options.onTriggerDownload(payload);
        } else {
          defaultTriggerBrowserDownload(payload);
        }
      }

      return {
        ok: true,
        data: {
          format,
          filename,
          fileCount: files.length,
          files,
          combinedMarkdown,
        },
      };
    },
  };

  return [
    searchHandle,
    readHandle,
    upsertNoteHandle,
    logExperimentHandle,
    listNotesHandle,
    exportMarkdownHandle,
  ];
}
