import type {
  BrainNote,
  BrainNoteCategory,
  BrainNoteUpsertInput,
  BrainSearchHit,
  ExperimentLogInput,
  SecondBrainStore,
} from '../../contracts';
import { searchNotesBm25 } from './bm25Search';
import { getSeedNotes, SEED_SCHEMA_VERSION } from './seedKnowledge';
import { extractWikilinks, normalizeNoteSlug, slugifyNoteTitle } from './wikilinks';

const DEFAULT_DB_NAME = 'shel-second-brain-v1';
const DEFAULT_DB_VERSION = 1;
const NOTES_STORE = 'notes';
const META_STORE = 'meta';
const DEFAULT_STORAGE_KEY = 'shel-second-brain-fallback-v1';

const VALID_CATEGORIES = new Set<BrainNoteCategory>([
  'tutorial',
  'science',
  'numerics',
  'experiment',
  'user_note',
]);

export interface CreateSecondBrainStoreOptions {
  /** IndexedDB database name (default: 'shel-second-brain-v1') */
  dbName?: string;
  /** localStorage fallback key when IndexedDB is unavailable */
  storageKey?: string;
  /** Force pure in-memory storage (useful for deterministic unit tests) */
  useMemoryOnly?: boolean;
  /** Optional provider of additional Wave 3/4 seed notes (e.g. from labExtensionRegistry) */
  extraSeedNotes?: () => readonly BrainNoteUpsertInput[];
}

interface PersistenceBackend {
  getAll(): Promise<BrainNote[]>;
  get(id: string): Promise<BrainNote | null>;
  put(note: BrainNote): Promise<void>;
  delete(id: string): Promise<boolean>;
  getMeta(key: string): Promise<string | null>;
  setMeta(key: string, value: string): Promise<void>;
}

function createMemoryOrLocalStorageBackend(
  storageKey: string,
  useMemoryOnly: boolean,
): PersistenceBackend {
  const notes = new Map<string, BrainNote>();
  const meta = new Map<string, string>();

  const loadFromLocalStorage = () => {
    if (useMemoryOnly) return;
    try {
      if (typeof globalThis.localStorage === 'undefined') return;
      const raw = globalThis.localStorage.getItem(storageKey);
      if (!raw) return;
      const parsed = JSON.parse(raw) as {
        notes?: BrainNote[];
        meta?: Record<string, string>;
      };
      if (Array.isArray(parsed.notes)) {
        for (const n of parsed.notes) {
          if (n && typeof n.id === 'string') {
            notes.set(n.id, n);
          }
        }
      }
      if (parsed.meta && typeof parsed.meta === 'object') {
        for (const [k, v] of Object.entries(parsed.meta)) {
          if (typeof v === 'string') meta.set(k, v);
        }
      }
    } catch {
      // Ignore storage read errors (e.g., private browsing quota/security restrictions)
    }
  };

  const persistToLocalStorage = () => {
    if (useMemoryOnly) return;
    try {
      if (typeof globalThis.localStorage === 'undefined') return;
      const payload = {
        notes: Array.from(notes.values()),
        meta: Object.fromEntries(meta.entries()),
      };
      globalThis.localStorage.setItem(storageKey, JSON.stringify(payload));
    } catch {
      // Ignore storage write errors
    }
  };

  loadFromLocalStorage();

  return {
    async getAll() {
      return Array.from(notes.values()).map((n) => ({ ...n, tags: [...n.tags], links: [...n.links] }));
    },
    async get(id) {
      const found = notes.get(id);
      return found ? { ...found, tags: [...found.tags], links: [...found.links] } : null;
    },
    async put(note) {
      notes.set(note.id, { ...note, tags: [...note.tags], links: [...note.links] });
      persistToLocalStorage();
    },
    async delete(id) {
      const existed = notes.delete(id);
      if (existed) persistToLocalStorage();
      return existed;
    },
    async getMeta(key) {
      return meta.get(key) ?? null;
    },
    async setMeta(key, value) {
      meta.set(key, value);
      persistToLocalStorage();
    },
  };
}

function openIndexedDb(dbName: string): Promise<IDBDatabase> {
  return new Promise((resolve, reject) => {
    if (typeof globalThis.indexedDB === 'undefined') {
      reject(new Error('IndexedDB unavailable'));
      return;
    }
    try {
      const req = globalThis.indexedDB.open(dbName, DEFAULT_DB_VERSION);
      req.onupgradeneeded = () => {
        const db = req.result;
        if (!db.objectStoreNames.contains(NOTES_STORE)) {
          const store = db.createObjectStore(NOTES_STORE, { keyPath: 'id' });
          store.createIndex('category', 'category', { unique: false });
          store.createIndex('updatedAt', 'updatedAt', { unique: false });
        }
        if (!db.objectStoreNames.contains(META_STORE)) {
          db.createObjectStore(META_STORE, { keyPath: 'key' });
        }
      };
      req.onsuccess = () => resolve(req.result);
      req.onerror = () => reject(req.error ?? new Error('Failed to open IndexedDB'));
    } catch (err) {
      reject(err);
    }
  });
}

function createIndexedDbBackend(db: IDBDatabase): PersistenceBackend {
  const runTx = <T>(
    storeName: string,
    mode: IDBTransactionMode,
    op: (store: IDBObjectStore) => IDBRequest<T>,
  ): Promise<T> =>
    new Promise((resolve, reject) => {
      const tx = db.transaction(storeName, mode);
      const store = tx.objectStore(storeName);
      const req = op(store);
      req.onsuccess = () => resolve(req.result);
      req.onerror = () => reject(req.error ?? new Error(`IndexedDB operation failed on ${storeName}`));
    });

  return {
    async getAll() {
      const rows = await runTx<BrainNote[]>(NOTES_STORE, 'readonly', (s) => s.getAll());
      return Array.isArray(rows) ? rows : [];
    },
    async get(id) {
      const row = await runTx<BrainNote | undefined>(NOTES_STORE, 'readonly', (s) => s.get(id));
      return row ?? null;
    },
    async put(note) {
      await runTx(NOTES_STORE, 'readwrite', (s) => s.put(note));
    },
    async delete(id) {
      const existing = await this.get(id);
      if (!existing) return false;
      await runTx(NOTES_STORE, 'readwrite', (s) => s.delete(id));
      return true;
    },
    async getMeta(key) {
      const row = await runTx<{ key: string; value: string } | undefined>(
        META_STORE,
        'readonly',
        (s) => s.get(key),
      );
      return row?.value ?? null;
    },
    async setMeta(key, value) {
      await runTx(META_STORE, 'readwrite', (s) => s.put({ key, value }));
    },
  };
}

function sanitizeCategory(value: unknown): BrainNoteCategory {
  if (typeof value === 'string' && VALID_CATEGORIES.has(value as BrainNoteCategory)) {
    return value as BrainNoteCategory;
  }
  return 'user_note';
}

function sanitizeTags(tags: unknown): string[] {
  if (!Array.isArray(tags)) return [];
  const seen = new Set<string>();
  const out: string[] = [];
  for (const item of tags) {
    if (typeof item !== 'string') continue;
    const clean = item.trim().toLowerCase();
    if (clean && !seen.has(clean)) {
      seen.add(clean);
      out.push(clean);
    }
  }
  return out;
}

function buildFullNote(
  input: BrainNoteUpsertInput,
  existing: BrainNote | null,
): BrainNote {
  const id = normalizeNoteSlug(input.id) || slugifyNoteTitle(input.title, input.category);
  const now = new Date().toISOString();
  const bodyMarkdown = input.bodyMarkdown ?? '';
  const note: BrainNote = {
    id,
    title: input.title.trim() || id,
    category: sanitizeCategory(input.category),
    tags: sanitizeTags(input.tags),
    links: extractWikilinks(bodyMarkdown),
    source: input.source === 'seed' || input.source === 'assistant' ? input.source : 'user',
    createdAt: input.createdAt ?? existing?.createdAt ?? now,
    updatedAt: input.updatedAt ?? now,
    bodyMarkdown,
  };
  if (input.pinned !== undefined) {
    note.pinned = Boolean(input.pinned);
  }
  if (input.scenarioHash !== undefined && input.scenarioHash.trim() !== '') {
    note.scenarioHash = input.scenarioHash.trim();
  }
  return note;
}

/**
 * Serialize a single BrainNote to Obsidian-compatible Markdown with YAML frontmatter.
 */
export function serializeNoteToObsidianMarkdown(note: BrainNote): string {
  const lines: string[] = [
    '---',
    `id: ${JSON.stringify(note.id)}`,
    `title: ${JSON.stringify(note.title)}`,
    `category: ${note.category}`,
    `source: ${note.source}`,
  ];

  if (note.pinned !== undefined) {
    lines.push(`pinned: ${note.pinned ? 'true' : 'false'}`);
  }
  if (note.scenarioHash) {
    lines.push(`scenarioHash: ${JSON.stringify(note.scenarioHash)}`);
  }
  if (note.tags.length > 0) {
    lines.push('tags:');
    for (const tag of note.tags) {
      lines.push(`  - ${JSON.stringify(tag)}`);
    }
  } else {
    lines.push('tags: []');
  }
  lines.push(`createdAt: ${JSON.stringify(note.createdAt)}`);
  lines.push(`updatedAt: ${JSON.stringify(note.updatedAt)}`);
  lines.push('---', '');

  return `${lines.join('\n')}${note.bodyMarkdown}`;
}

function parseYamlScalar(raw: string): string {
  const trimmed = raw.trim();
  if (
    (trimmed.startsWith('"') && trimmed.endsWith('"')) ||
    (trimmed.startsWith("'") && trimmed.endsWith("'"))
  ) {
    if (trimmed.startsWith('"')) {
      try {
        return String(JSON.parse(trimmed));
      } catch {
        return trimmed.slice(1, -1);
      }
    }
    return trimmed.slice(1, -1);
  }
  return trimmed;
}

/**
 * Parse an Obsidian-compatible Markdown document with YAML frontmatter back into a BrainNoteUpsertInput.
 */
export function parseObsidianMarkdownNote(
  content: string,
  fallbackPath?: string,
): BrainNoteUpsertInput {
  const normalized = content.replace(/\r\n/g, '\n');
  let bodyMarkdown = normalized;
  const meta: Record<string, unknown> = {};

  if (normalized.startsWith('---\n')) {
    const endIdx = normalized.indexOf('\n---\n', 4);
    const endIdxAlt = endIdx === -1 && normalized.endsWith('\n---') ? normalized.length - 4 : -1;
    const fenceEnd = endIdx !== -1 ? endIdx : endIdxAlt;

    if (fenceEnd !== -1) {
      const yamlBlock = normalized.slice(4, fenceEnd);
      bodyMarkdown =
        endIdx !== -1 ? normalized.slice(endIdx + 5).replace(/^\n/, '') : '';

      const yamlLines = yamlBlock.split('\n');
      let activeListKey: string | null = null;
      const listAcc: string[] = [];

      const flushList = () => {
        if (activeListKey) {
          meta[activeListKey] = [...listAcc];
          activeListKey = null;
          listAcc.length = 0;
        }
      };

      for (const line of yamlLines) {
        const listMatch = /^\s*-\s+(.*)$/.exec(line);
        if (listMatch && activeListKey) {
          listAcc.push(parseYamlScalar(listMatch[1] ?? ''));
          continue;
        }
        flushList();

        const kvMatch = /^([a-zA-Z0-9_-]+)\s*:\s*(.*)$/.exec(line);
        if (!kvMatch) continue;
        const key = kvMatch[1] ?? '';
        const valRaw = (kvMatch[2] ?? '').trim();

        if (valRaw === '') {
          activeListKey = key;
        } else if (valRaw.startsWith('[') && valRaw.endsWith(']')) {
          const inner = valRaw.slice(1, -1).trim();
          meta[key] = inner
            ? inner.split(',').map((part) => parseYamlScalar(part))
            : [];
        } else if (valRaw === 'true' || valRaw === 'false') {
          meta[key] = valRaw === 'true';
        } else {
          meta[key] = parseYamlScalar(valRaw);
        }
      }
      flushList();
    }
  }

  const fallbackId = fallbackPath ? normalizeNoteSlug(fallbackPath) : '';
  const headingMatch = /^#\s+(.+)$/m.exec(bodyMarkdown);
  const title =
    (typeof meta.title === 'string' && meta.title.trim()) ||
    headingMatch?.[1]?.trim() ||
    fallbackId ||
    'Imported Note';

  const category = sanitizeCategory(meta.category);
  const id =
    (typeof meta.id === 'string' && normalizeNoteSlug(meta.id)) ||
    fallbackId ||
    slugifyNoteTitle(title, category);

  const source =
    meta.source === 'seed' || meta.source === 'assistant' || meta.source === 'user'
      ? meta.source
      : 'user';

  const result: BrainNoteUpsertInput = {
    id,
    title,
    category,
    tags: sanitizeTags(meta.tags),
    source,
    bodyMarkdown,
  };

  if (typeof meta.pinned === 'boolean') {
    result.pinned = meta.pinned;
  }
  if (typeof meta.scenarioHash === 'string' && meta.scenarioHash.trim()) {
    result.scenarioHash = meta.scenarioHash.trim();
  }
  if (typeof meta.createdAt === 'string' && meta.createdAt.trim()) {
    result.createdAt = meta.createdAt.trim();
  }
  if (typeof meta.updatedAt === 'string' && meta.updatedAt.trim()) {
    result.updatedAt = meta.updatedAt.trim();
  }

  return result;
}

/**
 * Combine multiple Obsidian Markdown files into a single importable Markdown archive.
 */
export function combineObsidianMarkdownArchive(
  files: ReadonlyArray<{ path: string; content: string }>,
): string {
  return files
    .map((f) => `<!-- SHEL-NOTE-FILE: ${f.path} -->\n${f.content.trimEnd()}`)
    .join('\n\n<!-- SHEL-NOTE-SEPARATOR -->\n\n');
}

function formatKeyValueTable(record: Record<string, unknown>): string {
  const entries = Object.entries(record).filter(([, v]) => v !== undefined);
  if (entries.length === 0) return '_No parameters recorded._';
  const rows = entries.map(([key, val]) => {
    const formatted =
      val !== null && typeof val === 'object' ? `\`${JSON.stringify(val)}\`` : `\`${String(val)}\``;
    return `| \`${key}\` | ${formatted} |`;
  });
  return ['| Parameter | Value |', '| :--- | :--- |', ...rows].join('\n');
}

function formatExperimentMarkdown(input: ExperimentLogInput): string {
  const sections: string[] = [
    `# ${input.title.trim()}`,
    '',
    '## Hypothesis',
    input.hypothesis.trim() || '_No hypothesis specified._',
    '',
    '## Observations & Analysis',
    input.observations.trim() || '_No observations recorded yet._',
    '',
    '## Scenario Configuration Summary',
    formatKeyValueTable(input.scenarioSummary),
  ];

  if (input.telemetrySummary && Object.keys(input.telemetrySummary).length > 0) {
    sections.push('', '## Telemetry & Diagnostics Summary', formatKeyValueTable(input.telemetrySummary));
  }

  if (input.scenarioHash && input.scenarioHash.trim()) {
    const cleanHash = input.scenarioHash.trim().startsWith('#')
      ? input.scenarioHash.trim()
      : `#scenario=${input.scenarioHash.trim()}`;
    sections.push(
      '',
      '## Reproducible Scenario Link',
      `Use **Load Linked Scenario** or open \`${cleanHash}\` to restore this exact setup.`,
    );
  }

  sections.push(
    '',
    '## Related Guides',
    '- [[tutorial/use-case-modeling-workflow]]',
    '- [[tutorial/data-extraction-guide]]',
  );

  return sections.join('\n');
}

/**
 * Create a client-side persistent SecondBrainStore backed by browser `IndexedDB`
 * (`shel-second-brain-v1`) with transparent fallback to `localStorage`/in-memory storage.
 */
export function createSecondBrainStore(
  options: CreateSecondBrainStoreOptions = {},
): SecondBrainStore {
  const dbName = options.dbName ?? DEFAULT_DB_NAME;
  const storageKey = options.storageKey ?? DEFAULT_STORAGE_KEY;
  const useMemoryOnly = options.useMemoryOnly ?? false;
  const extraSeedNotes = options.extraSeedNotes;

  let backend: PersistenceBackend | null = null;
  let initPromise: Promise<void> | null = null;

  const ensureBackend = async (): Promise<PersistenceBackend> => {
    if (backend) return backend;
    if (!useMemoryOnly && typeof globalThis.indexedDB !== 'undefined') {
      try {
        const db = await openIndexedDb(dbName);
        backend = createIndexedDbBackend(db);
        return backend;
      } catch {
        // Transparently fall back to localStorage / memory if IndexedDB is blocked
      }
    }
    backend = createMemoryOrLocalStorageBackend(storageKey, useMemoryOnly);
    return backend;
  };

  const hydrateMissingSeeds = async (store: PersistenceBackend): Promise<void> => {
    const seeds = getSeedNotes(extraSeedNotes ? extraSeedNotes() : []);
    for (const seed of seeds) {
      const id = normalizeNoteSlug(seed.id);
      const existing = await store.get(id);
      if (!existing) {
        await store.put(buildFullNote(seed, null));
      }
    }
    await store.setMeta('seedSchemaVersion', SEED_SCHEMA_VERSION);
  };

  const init = async (): Promise<void> => {
    if (!initPromise) {
      initPromise = (async () => {
        const store = await ensureBackend();
        await hydrateMissingSeeds(store);
      })();
    }
    await initPromise;
    // Also hydrate any late-registered extension seed notes non-destructively
    if (extraSeedNotes && backend) {
      const extras = extraSeedNotes();
      for (const seed of extras) {
        const id = normalizeNoteSlug(seed.id);
        const existing = await backend.get(id);
        if (!existing) {
          await backend.put(buildFullNote(seed, null));
        }
      }
    }
  };

  const ensureReady = async (): Promise<PersistenceBackend> => {
    await init();
    return ensureBackend();
  };

  return {
    init,

    async listNotes(filter) {
      const store = await ensureReady();
      let notes = await store.getAll();
      if (filter?.category) {
        notes = notes.filter((n) => n.category === filter.category);
      }
      if (filter?.tag) {
        const needle = filter.tag.trim().toLowerCase();
        notes = notes.filter((n) => n.tags.some((t) => t.toLowerCase() === needle));
      }
      notes.sort((a, b) => {
        if (Boolean(b.pinned) !== Boolean(a.pinned)) {
          return b.pinned ? 1 : -1;
        }
        if (b.updatedAt !== a.updatedAt) {
          return b.updatedAt.localeCompare(a.updatedAt);
        }
        return a.title.localeCompare(b.title);
      });
      return notes;
    },

    async getNote(id) {
      const store = await ensureReady();
      const slug = normalizeNoteSlug(id);
      if (!slug) return null;
      return store.get(slug);
    },

    async upsertNote(input) {
      const store = await ensureReady();
      const slug = normalizeNoteSlug(input.id) || slugifyNoteTitle(input.title, input.category);
      const existing = await store.get(slug);
      const full = buildFullNote({ ...input, id: slug }, existing);
      await store.put(full);
      return full;
    },

    async deleteNote(id) {
      const store = await ensureReady();
      const slug = normalizeNoteSlug(id);
      if (!slug) return false;
      return store.delete(slug);
    },

    async search(query, limit = 10): Promise<BrainSearchHit[]> {
      const store = await ensureReady();
      const notes = await store.getAll();
      return searchNotesBm25(notes, query, limit);
    },

    async getBacklinks(id) {
      const store = await ensureReady();
      const slug = normalizeNoteSlug(id);
      if (!slug) return [];
      const notes = await store.getAll();
      return notes
        .filter((n) => n.id !== slug && n.links.includes(slug))
        .sort((a, b) => {
          if (b.updatedAt !== a.updatedAt) return b.updatedAt.localeCompare(a.updatedAt);
          return a.id.localeCompare(b.id);
        });
    },

    async logExperiment(input) {
      const store = await ensureReady();
      const datePrefix = new Date().toISOString().slice(0, 10);
      const baseSlug = slugifyNoteTitle(input.title, 'experiment', datePrefix);

      let candidateId = baseSlug;
      let suffix = 2;
      while (await store.get(candidateId)) {
        candidateId = `${baseSlug}-${suffix}`;
        suffix += 1;
      }

      const tags = sanitizeTags(['experiment', ...(input.tags ?? [])]);
      const bodyMarkdown = formatExperimentMarkdown(input);
      const note = buildFullNote(
        {
          id: candidateId,
          title: input.title.trim() || 'SHEL Experiment',
          category: 'experiment',
          tags,
          source: 'user',
          scenarioHash: input.scenarioHash,
          bodyMarkdown,
        },
        null,
      );
      await store.put(note);
      return note;
    },

    async exportBundleJson() {
      const notes = await this.listNotes();
      return JSON.stringify(
        {
          schemaVersion: 'shel-second-brain/v1',
          seedSchemaVersion: SEED_SCHEMA_VERSION,
          exportedAt: new Date().toISOString(),
          notes,
        },
        null,
        2,
      );
    },

    async exportObsidianMarkdownFiles() {
      const notes = await this.listNotes();
      return notes.map((note) => ({
        path: `${note.id}.md`,
        content: serializeNoteToObsidianMarkdown(note),
      }));
    },

    async importBundle(payload) {
      const store = await ensureReady();
      let imported = 0;

      const upsertImported = async (input: BrainNoteUpsertInput) => {
        const slug = normalizeNoteSlug(input.id) || slugifyNoteTitle(input.title, input.category);
        const existing = await store.get(slug);
        const full = buildFullNote({ ...input, id: slug }, existing);
        await store.put(full);
        imported += 1;
      };

      if (Array.isArray(payload)) {
        for (const file of payload) {
          if (!file || typeof file.content !== 'string') continue;
          const parsed = parseObsidianMarkdownNote(file.content, file.path);
          await upsertImported(parsed);
        }
        return { imported };
      }

      const text = payload.trim();
      if (!text) return { imported: 0 };

      // 1. Try JSON bundle (`{ notes: [...] }` or `[...]`)
      if (text.startsWith('{') || text.startsWith('[')) {
        try {
          const parsed = JSON.parse(text) as unknown;
          const rawList = Array.isArray(parsed)
            ? parsed
            : parsed &&
                typeof parsed === 'object' &&
                Array.isArray((parsed as { notes?: unknown }).notes)
              ? (parsed as { notes: unknown[] }).notes
              : null;

          if (rawList) {
            for (const item of rawList) {
              if (!item || typeof item !== 'object') continue;
              const rec = item as Partial<BrainNote>;
              if (typeof rec.title !== 'string' && typeof rec.id !== 'string') continue;
              await upsertImported({
                id: typeof rec.id === 'string' ? rec.id : slugifyNoteTitle(String(rec.title ?? '')),
                title: typeof rec.title === 'string' ? rec.title : String(rec.id),
                category: sanitizeCategory(rec.category),
                tags: sanitizeTags(rec.tags),
                source:
                  rec.source === 'seed' || rec.source === 'assistant' || rec.source === 'user'
                    ? rec.source
                    : 'user',
                pinned: typeof rec.pinned === 'boolean' ? rec.pinned : undefined,
                scenarioHash: typeof rec.scenarioHash === 'string' ? rec.scenarioHash : undefined,
                createdAt: typeof rec.createdAt === 'string' ? rec.createdAt : undefined,
                updatedAt: typeof rec.updatedAt === 'string' ? rec.updatedAt : undefined,
                bodyMarkdown: typeof rec.bodyMarkdown === 'string' ? rec.bodyMarkdown : '',
              });
            }
            return { imported };
          }
        } catch {
          // Not valid JSON; fall through to Markdown parsing
        }
      }

      // 2. Check combined SHEL Obsidian Markdown archive format
      if (text.includes('<!-- SHEL-NOTE-SEPARATOR -->') || text.includes('<!-- SHEL-NOTE-FILE:')) {
        const chunks = text.split(/\n*<!--\s*SHEL-NOTE-SEPARATOR\s*-->\n*/g);
        for (const chunk of chunks) {
          const trimmedChunk = chunk.trim();
          if (!trimmedChunk) continue;
          const headerMatch = /^<!--\s*SHEL-NOTE-FILE:\s*(.+?)\s*-->\n?/.exec(trimmedChunk);
          const path = headerMatch?.[1]?.trim();
          const content = headerMatch ? trimmedChunk.slice(headerMatch[0].length) : trimmedChunk;
          const parsed = parseObsidianMarkdownNote(content, path);
          await upsertImported(parsed);
        }
        return { imported };
      }

      // 3. Single Obsidian Markdown note
      const parsed = parseObsidianMarkdownNote(text);
      await upsertImported(parsed);
      return { imported };
    },

    async resetSeedNotes() {
      const store = await ensureReady();
      const seeds = getSeedNotes(extraSeedNotes ? extraSeedNotes() : []);
      for (const seed of seeds) {
        const id = normalizeNoteSlug(seed.id);
        const existing = await store.get(id);
        // Never clobber a user- or assistant-authored note that happens to share an ID
        if (existing && existing.source !== 'seed') {
          continue;
        }
        await store.put(buildFullNote(seed, null));
      }
      await store.setMeta('seedSchemaVersion', SEED_SCHEMA_VERSION);
    },
  };
}
