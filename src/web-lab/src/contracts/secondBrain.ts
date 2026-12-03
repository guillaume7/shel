/**
 * Frozen Wave 2.5 Client-Side Second Brain Contract (`shel-second-brain/v1`).
 *
 * Shared across Stream X3 (IndexedDB Second Brain + Tutorials) and
 * Stream X4 (BYOK AI Assistant RAG & Note Authoring).
 */

export type BrainNoteCategory =
  | 'tutorial'
  | 'science'
  | 'numerics'
  | 'experiment'
  | 'user_note';

export interface BrainNote {
  /** Slug ID, e.g. 'tutorial/live-lab-space' or 'experiment/2026-12-03-icb-tuning' */
  id: string;
  title: string;
  category: BrainNoteCategory;
  tags: string[];
  /** Outgoing [[wikilink]] note IDs parsed automatically from bodyMarkdown */
  links: string[];
  source: 'seed' | 'assistant' | 'user';
  pinned?: boolean;
  /** Optional reproducible SHEL #scenario= token linked to this note */
  scenarioHash?: string;
  createdAt: string; // ISO-8601
  updatedAt: string; // ISO-8601
  bodyMarkdown: string;
}

export interface BrainSearchHit {
  note: BrainNote;
  score: number;
  snippet: string;
  matchedTerms: string[];
}

export interface ExperimentLogInput {
  title: string;
  hypothesis: string;
  observations: string;
  tags?: string[];
  scenarioSummary: Record<string, unknown>;
  telemetrySummary?: Record<string, unknown>;
  scenarioHash?: string;
}

export type BrainNoteUpsertInput = Omit<BrainNote, 'links' | 'createdAt' | 'updatedAt'> & {
  createdAt?: string;
  updatedAt?: string;
};

export interface SecondBrainStore {
  init(): Promise<void>;
  listNotes(filter?: { category?: BrainNoteCategory; tag?: string }): Promise<BrainNote[]>;
  getNote(id: string): Promise<BrainNote | null>;
  upsertNote(note: BrainNoteUpsertInput): Promise<BrainNote>;
  deleteNote(id: string): Promise<boolean>;
  search(query: string, limit?: number): Promise<BrainSearchHit[]>;
  getBacklinks(id: string): Promise<BrainNote[]>;
  logExperiment(input: ExperimentLogInput): Promise<BrainNote>;
  exportBundleJson(): Promise<string>;
  exportObsidianMarkdownFiles(): Promise<Array<{ path: string; content: string }>>;
  importBundle(
    payload: string | Array<{ path: string; content: string }>,
  ): Promise<{ imported: number }>;
  resetSeedNotes(): Promise<void>;
}
