import { describe, expect, it, vi } from 'vitest';
import { renderToStaticMarkup } from 'react-dom/server';
import { createElement } from 'react';
import {
  combineObsidianMarkdownArchive,
  createSecondBrainHandles,
  createSecondBrainStore,
  extractWikilinks,
  normalizeNoteSlug,
  parseObsidianMarkdownNote,
  searchNotesBm25,
  SecondBrainExplorer,
  SEED_NOTES,
  serializeNoteToObsidianMarkdown,
  slugifyNoteTitle,
} from '../index';

const EXPECTED_SEED_IDS = [
  // 8 Space & Feature Tutorials
  'tutorial/welcome-and-navigation',
  'tutorial/model-builder-space',
  'tutorial/live-lab-space',
  'tutorial/stencil-lab-space',
  'tutorial/lexicon-and-sharing',
  'tutorial/use-case-modeling-workflow',
  'tutorial/data-extraction-guide',
  'tutorial/enkf-for-beginners',
  // 12 GFD Science Notes
  'science/shallow-water-equations',
  'science/geostrophic-adjustment-rossby-radius',
  'science/potential-vorticity-conservation',
  'science/okubo-weiss-vortex-strain',
  'science/wind-setup-and-bottom-drag',
  'science/tidal-forcing-and-shoaling',
  'science/coastal-wetting-and-drying',
  'science/hydrostatic-3d-papa-verzicco-mahdinia',
  'science/rpe-ape-baroclinic-energetics',
  'science/gfd-atlas-waves-vortices-and-stratified-regimes',
  'science/dimensional-analysis-similitude-and-gfd-numbers',
  'science/planetary-cubed-sphere-gcm-climate',
  // 10 Numerical Methods & SHEL Secret Recipes
  'numerics/beckers-vandermonde-3d-cgrid-synthesis',
  'numerics/peregrine-boussinesq-kdv-dispersion',
  'numerics/nonhydrostatic-3d-poisson-line-pcg',
  'numerics/arakawa-c-grid-staggering',
  'numerics/leapfrog-and-robert-asselin',
  'numerics/cfl-stability-criterion',
  'numerics/numerical-vs-physical-viscosity-peclet',
  'numerics/open-boundary-conditions-flather-gwe',
  'numerics/troubleshooting-blowups',
  'numerics/exact-discrete-adjoint-inverse-gfd',
  // 4 Interactive Curriculum Lessons
  'tutorial/lesson-1-site-tour',
  'tutorial/lesson-2-geostrophic-adjustment',
  'tutorial/lesson-3-numerics-obc-peclet',
  'tutorial/lesson-4-build-your-own-model',
] as const;

const CANONICAL_DOM_HANDLES = [
  // Top nav
  'nav.tab.atlas',
  'nav.tab.builder',
  'nav.tab.telemetry',
  'nav.tab.stencil',
  'nav.tab.lexicon',
  'nav.share',
  'nav.ai-assistant',
  // Model Builder
  'builder.presets',
  'builder.grid',
  'builder.time',
  'builder.cfl-banner',
  'builder.bathymetry',
  'builder.sculptor',
  'builder.surface-ic',
  'builder.physics',
  'builder.obc-compass',
  'builder.wetdry',
  'builder.launch',
  // Live Lab
  'telemetry.transport',
  'telemetry.map2d',
  'telemetry.map2d.field',
  'telemetry.map2d.colormap',
  'telemetry.map2d.overlays',
  'telemetry.surface3d',
  'telemetry.surface3d.field',
  'telemetry.probes',
  'telemetry.transect',
  'telemetry.charts',
  'telemetry.export',
  // Stencil Lab
  'stencil.equation',
  'stencil.topology',
  'stencil.bc-scheme',
  'stencil.canvas',
  'stencil.formula',
  'stencil.apply',
  // Lexicon
  'lexicon.search',
  'lexicon.categories',
  'lexicon.entry',
] as const;

describe('wikilinks & slug normalization', () => {
  it('normalizes slugs with aliases, anchors, extensions, and mixed case', () => {
    expect(normalizeNoteSlug('Tutorial/Live Lab Space.md')).toBe('tutorial/live-lab-space');
    expect(normalizeNoteSlug('science/shallow-water-equations#continuity|SWE')).toBe(
      'science/shallow-water-equations',
    );
    expect(normalizeNoteSlug('/numerics/cfl-stability-criterion/')).toBe(
      'numerics/cfl-stability-criterion',
    );
    expect(slugifyNoteTitle('IC-B Geostrophic Run!', 'experiment', '2026-12-03')).toBe(
      'experiment/2026-12-03-ic-b-geostrophic-run',
    );
  });

  it('extracts unique normalized wikilinks while ignoring code spans and fenced blocks', () => {
    const md = [
      'See [[tutorial/live-lab-space]] and [[science/shallow-water-equations|SWE]].',
      'Duplicate: [[tutorial/live-lab-space#probes|Probes]].',
      'Inline code example `[[fake/inline-code-link]]` should be ignored.',
      '```markdown',
      '[[fake/fenced-code-link]]',
      '```',
    ].join('\n');

    expect(extractWikilinks(md)).toEqual([
      'tutorial/live-lab-space',
      'science/shallow-water-equations',
    ]);
  });
});

describe('seedKnowledge integrity (35 curated notes)', () => {
  it('contains all 35 expected seed notes across the 4 learning tracks', () => {
    expect(SEED_NOTES).toHaveLength(35);
    const ids = new Set(SEED_NOTES.map((n) => n.id));
    expect(ids.size).toBe(35);
    for (const expectedId of EXPECTED_SEED_IDS) {
      expect(ids.has(expectedId)).toBe(true);
    }

    const spaceTutorials = SEED_NOTES.filter(
      (n) => n.category === 'tutorial' && !n.tags.includes('curriculum'),
    );
    const curriculumLessons = SEED_NOTES.filter(
      (n) => n.category === 'tutorial' && n.tags.includes('curriculum'),
    );
    const scienceNotes = SEED_NOTES.filter((n) => n.category === 'science');
    const numericsNotes = SEED_NOTES.filter((n) => n.category === 'numerics');

    expect(spaceTutorials).toHaveLength(8);
    expect(curriculumLessons).toHaveLength(4);
    expect(scienceNotes).toHaveLength(13);
    expect(numericsNotes).toHaveLength(10);
  });

  it('has ZERO broken internal [[wikilinks]] across all 27 seed notes', () => {
    const validIds = new Set(SEED_NOTES.map((n) => normalizeNoteSlug(n.id)));
    const broken: Array<{ from: string; to: string }> = [];

    for (const note of SEED_NOTES) {
      const links = extractWikilinks(note.bodyMarkdown);
      expect(links.length).toBeGreaterThan(0);
      for (const target of links) {
        if (!validIds.has(target)) {
          broken.push({ from: note.id, to: target });
        }
      }
    }

    expect(broken).toEqual([]);
  });

  it('documents every canonical data-shel-handle from CONTRACTS_AI.md in the tutorials', () => {
    const tutorialCorpus = SEED_NOTES.filter((n) => n.category === 'tutorial')
      .map((n) => n.bodyMarkdown)
      .join('\n');

    const missingHandles = CANONICAL_DOM_HANDLES.filter((h) => !tutorialCorpus.includes(h));
    expect(missingHandles).toEqual([]);
  });
});

describe('BM25 lexical search engine', () => {
  it('ranks tutorial/live-lab-space top-3 for "dual colormap 2D 3D mooring probe"', async () => {
    const store = createSecondBrainStore({ useMemoryOnly: true });
    await store.init();

    const hits = await store.search('dual colormap 2D 3D mooring probe', 5);
    expect(hits.length).toBeGreaterThan(0);
    const top3Ids = hits.slice(0, 3).map((h) => h.note.id);
    expect(top3Ids).toContain('tutorial/live-lab-space');
    expect(hits[0]?.note.id).toBe('tutorial/live-lab-space');
    expect(hits[0]?.matchedTerms.length).toBeGreaterThanOrEqual(4);
    expect(hits[0]?.snippet.length).toBeGreaterThan(20);
  });

  it('ranks numerics/open-boundary-conditions-flather-gwe top-3 for "Flather Eastern boundary sign"', async () => {
    const store = createSecondBrainStore({ useMemoryOnly: true });
    await store.init();

    const hits = await store.search('Flather Eastern boundary sign', 5);
    expect(hits.length).toBeGreaterThan(0);
    const top3Ids = hits.slice(0, 3).map((h) => h.note.id);
    expect(top3Ids).toContain('numerics/open-boundary-conditions-flather-gwe');
    expect(hits[0]?.note.id).toBe('numerics/open-boundary-conditions-flather-gwe');
  });

  it('ranks science/rpe-ape-baroclinic-energetics top-3 for "RPE APE reference potential energy Bessel Verzicco"', async () => {
    const store = createSecondBrainStore({ useMemoryOnly: true });
    await store.init();

    const hits = await store.search('RPE APE reference potential energy Bessel Verzicco', 5);
    expect(hits.length).toBeGreaterThan(0);
    expect(hits[0]?.note.id).toBe('science/rpe-ape-baroclinic-energetics');
  });

  it('ranks science/hydrostatic-3d-papa-verzicco-mahdinia top-3 for "OWS Papa GOTM Mahdinia 3D hydrostatic"', async () => {
    const store = createSecondBrainStore({ useMemoryOnly: true });
    await store.init();

    const hits = await store.search('OWS Papa GOTM Mahdinia 3D hydrostatic', 5);
    expect(hits.length).toBeGreaterThan(0);
    expect(hits[0]?.note.id).toBe('science/hydrostatic-3d-papa-verzicco-mahdinia');
  });

  it('weights title (3.0x) > tags (2.5x) > bodyMarkdown (1.0x)', () => {
    const base = {
      category: 'user_note' as const,
      links: [],
      source: 'user' as const,
      createdAt: '2026-12-03T00:00:00.000Z',
      updatedAt: '2026-12-03T00:00:00.000Z',
    };

    const hits = searchNotesBm25(
      [
        {
          ...base,
          id: 'user/body-only',
          title: 'Unrelated Alpha',
          tags: ['misc'],
          bodyMarkdown: 'Here we briefly mention bathymetrictensor once.',
        },
        {
          ...base,
          id: 'user/tag-match',
          title: 'Unrelated Beta',
          tags: ['bathymetrictensor'],
          bodyMarkdown: 'General notes without that word in body.',
        },
        {
          ...base,
          id: 'user/title-match',
          title: 'Bathymetrictensor Guide',
          tags: ['misc'],
          bodyMarkdown: 'General notes without that word in body.',
        },
      ],
      'bathymetrictensor',
      5,
    );

    expect(hits.map((h) => h.note.id)).toEqual([
      'user/title-match',
      'user/tag-match',
      'user/body-only',
    ]);
  });
});

describe('SecondBrainStore persistence, backlinks, experiments & Obsidian round-trip', () => {
  it('hydrates 30 seed notes non-destructively and preserves user/assistant notes on resetSeedNotes()', async () => {
    const storageKey = `test-brain-${Date.now()}-${Math.random()}`;
    const store1 = createSecondBrainStore({ storageKey });
    await store1.init();

    const initial = await store1.listNotes();
    expect(initial).toHaveLength(35);

    // User creates a personal note linking to a seed note
    const custom = await store1.upsertNote({
      id: 'user/seamount-eddy-observations',
      title: 'Seamount Eddy Observations',
      category: 'user_note',
      tags: ['seamount', 'custom'],
      source: 'user',
      bodyMarkdown: 'Tested PV conservation over seamount. See [[science/potential-vorticity-conservation]].',
    });
    expect(custom.links).toEqual(['science/potential-vorticity-conservation']);

    // Assistant creates a note
    await store1.upsertNote({
      id: 'user/assistant-summary',
      title: 'Assistant Tuning Checklist',
      category: 'user_note',
      tags: ['assistant'],
      source: 'assistant',
      bodyMarkdown: 'Remember [[numerics/cfl-stability-criterion]].',
    });

    // Check reverse backlinks
    const pvBacklinks = await store1.getBacklinks('science/potential-vorticity-conservation');
    expect(pvBacklinks.some((n) => n.id === 'user/seamount-eddy-observations')).toBe(true);

    // User edits a seed note and deletes another seed note
    await store1.upsertNote({
      id: 'tutorial/live-lab-space',
      title: 'Edited Live Lab Seed',
      category: 'tutorial',
      tags: ['tutorial'],
      source: 'seed',
      bodyMarkdown: 'Temporary edit.',
    });
    await store1.deleteNote('tutorial/stencil-lab-space');

    // Re-initializing a fresh store against the same storageKey must NOT overwrite the edited note
    const store2 = createSecondBrainStore({ storageKey });
    await store2.init();
    const stillEdited = await store2.getNote('tutorial/live-lab-space');
    expect(stillEdited?.title).toBe('Edited Live Lab Seed');
    // Missing seed note IS non-destructively hydrated back
    const rehydratedMissing = await store2.getNote('tutorial/stencil-lab-space');
    expect(rehydratedMissing).not.toBeNull();

    // resetSeedNotes restores canonical seed content while keeping user + assistant notes intact!
    await store2.resetSeedNotes();
    const restoredLiveLab = await store2.getNote('tutorial/live-lab-space');
    expect(restoredLiveLab?.title).toContain('Live Lab Space');
    expect(await store2.getNote('user/seamount-eddy-observations')).not.toBeNull();
    expect(await store2.getNote('user/assistant-summary')).not.toBeNull();
  });

  it('logs structured experiment records with scenario/telemetry tables and #scenario= link', async () => {
    const store = createSecondBrainStore({ useMemoryOnly: true });
    await store.init();

    const exp = await store.logExperiment({
      title: 'IC-B Flather vs Radiative Reflection Test',
      hypothesis: 'Flather OBC reduces boundary wave reflection by >50%.',
      observations: 'Final energy dropped cleanly with negligible spurious reflection at probe #1.',
      tags: ['flather', 'ic-b'],
      scenarioSummary: { nx: 64, ny: 64, dt: 2, obcEast: 'flather' },
      telemetrySummary: { step: 400, totalEnergy: 1.23e9, maxEta: 0.14 },
      scenarioHash: '#scenario=eyJpZCI6ImljLWIifQ',
    });

    expect(exp.id).toMatch(/^experiment\/\d{4}-\d{2}-\d{2}-ic-b-flather-vs-radiative-reflection-test$/);
    expect(exp.category).toBe('experiment');
    expect(exp.tags).toContain('experiment');
    expect(exp.tags).toContain('flather');
    expect(exp.scenarioHash).toBe('#scenario=eyJpZCI6ImljLWIifQ');
    expect(exp.bodyMarkdown).toContain('## Hypothesis');
    expect(exp.bodyMarkdown).toContain('## Observations & Analysis');
    expect(exp.bodyMarkdown).toContain('## Scenario Configuration Summary');
    expect(exp.bodyMarkdown).toContain('## Telemetry & Diagnostics Summary');
    expect(exp.bodyMarkdown).toContain('#scenario=eyJpZCI6ImljLWIifQ');
    expect(exp.links).toContain('tutorial/use-case-modeling-workflow');
  });

  it('losslessly round-trips Obsidian YAML+Markdown files and JSON bundles', async () => {
    const sourceStore = createSecondBrainStore({ useMemoryOnly: true });
    await sourceStore.init();

    await sourceStore.upsertNote({
      id: 'user/roundtrip-note',
      title: 'Roundtrip: "Quotes" & Math',
      category: 'user_note',
      tags: ['roundtrip', 'katex'],
      source: 'user',
      pinned: true,
      scenarioHash: '#scenario=abc123',
      bodyMarkdown: '# Heading\n\nFormula $R_d = \\sqrt{gH}/|f|$ linked to [[science/shallow-water-equations]].',
    });

    // 1. Obsidian Markdown files round-trip
    const mdFiles = await sourceStore.exportObsidianMarkdownFiles();
    expect(mdFiles.length).toBe(SEED_NOTES.length + 1);
    const customFile = mdFiles.find((f) => f.path === 'user/roundtrip-note.md');
    expect(customFile).toBeDefined();
    expect(customFile!.content).toContain('---');
    expect(customFile!.content).toContain('scenarioHash: "#scenario=abc123"');

    const parsedSingle = parseObsidianMarkdownNote(customFile!.content, customFile!.path);
    expect(parsedSingle.title).toBe('Roundtrip: "Quotes" & Math');
    expect(parsedSingle.pinned).toBe(true);
    expect(parsedSingle.tags).toEqual(['roundtrip', 'katex']);

    const targetStoreMd = createSecondBrainStore({ useMemoryOnly: true });
    const resMd = await targetStoreMd.importBundle(mdFiles);
    expect(resMd.imported).toBe(SEED_NOTES.length + 1);
    const roundtripped = await targetStoreMd.getNote('user/roundtrip-note');
    expect(roundtripped?.title).toBe('Roundtrip: "Quotes" & Math');
    expect(roundtripped?.pinned).toBe(true);
    expect(roundtripped?.scenarioHash).toBe('#scenario=abc123');
    expect(roundtripped?.tags).toEqual(['roundtrip', 'katex']);
    expect(roundtripped?.links).toEqual(['science/shallow-water-equations']);
    expect(roundtripped?.bodyMarkdown).toContain('Formula $R_d = \\sqrt{gH}/|f|$');

    // 2. Combined single-file Obsidian archive round-trip
    const combined = combineObsidianMarkdownArchive([customFile!]);
    const targetStoreArchive = createSecondBrainStore({ useMemoryOnly: true });
    const resArchive = await targetStoreArchive.importBundle(combined);
    expect(resArchive.imported).toBe(1);
    expect((await targetStoreArchive.getNote('user/roundtrip-note'))?.title).toBe(
      'Roundtrip: "Quotes" & Math',
    );

    // 3. JSON bundle round-trip
    const json = await sourceStore.exportBundleJson();
    const targetStoreJson = createSecondBrainStore({ useMemoryOnly: true });
    const resJson = await targetStoreJson.importBundle(json);
    expect(resJson.imported).toBe(SEED_NOTES.length + 1);
    const fromJson = await targetStoreJson.getNote('user/roundtrip-note');
    expect(fromJson?.scenarioHash).toBe('#scenario=abc123');

    // Direct serialize helper sanity check
    expect(serializeNoteToObsidianMarkdown(roundtripped!)).toContain('id: "user/roundtrip-note"');
  });

  it('hydrates extra Wave 3/4 seed notes when provided via extraSeedNotes option', async () => {
    const store = createSecondBrainStore({
      useMemoryOnly: true,
      extraSeedNotes: () => [
        {
          id: 'tutorial/twin-diff-extension',
          title: 'Twin Diff Workspace Guide',
          category: 'tutorial',
          tags: ['extension', 'twin-diff'],
          source: 'seed',
          bodyMarkdown: 'Compare two simulations side by side. See [[tutorial/live-lab-space]].',
        },
      ],
    });
    await store.init();
    const notes = await store.listNotes();
    expect(notes).toHaveLength(SEED_NOTES.length + 1);
    expect(await store.getNote('tutorial/twin-diff-extension')).not.toBeNull();
  });
});

describe('brain.* AI Handles (CONTRACTS_AI.md)', () => {
  it('registers all 6 canonical handles and passes JSON-Schema invocation tests', async () => {
    const store = createSecondBrainStore({ useMemoryOnly: true });
    await store.init();
    const onTriggerDownload = vi.fn();

    const handles = createSecondBrainHandles(store, {
      getCurrentLabContext: () => ({
        scenarioSummary: { id: 'ic-b-gaussian-wave', nx: 64, ny: 64, dt: 2 },
        telemetrySummary: { step: 200, totalEnergy: 5e8 },
        scenarioHash: '#scenario=live-token',
      }),
      onTriggerDownload,
    });

    const byName = new Map(handles.map((h) => [h.name, h]));
    expect(Array.from(byName.keys()).sort()).toEqual([
      'brain.exportMarkdown',
      'brain.listNotes',
      'brain.logExperiment',
      'brain.read',
      'brain.search',
      'brain.upsertNote',
    ]);

    for (const def of handles) {
      expect(def.category).toBe('second_brain');
      expect(def.parameters.type).toBe('object');
      expect(def.description.length).toBeGreaterThan(10);
    }

    // 1. brain.search
    const searchRes = await byName.get('brain.search')!.execute({
      query: 'Flather Eastern boundary sign',
      limit: 3,
    });
    expect(searchRes.ok).toBe(true);
    const searchData = searchRes.data as { hits: Array<{ id: string }> };
    expect(searchData.hits[0]?.id).toBe('numerics/open-boundary-conditions-flather-gwe');

    // Validation error on empty query
    expect((await byName.get('brain.search')!.execute({ query: '   ' })).ok).toBe(false);

    // 2. brain.read
    const readRes = await byName.get('brain.read')!.execute({
      id: 'tutorial/live-lab-space',
    });
    expect(readRes.ok).toBe(true);
    const readData = readRes.data as {
      note: { id: string; bodyMarkdown: string };
      backlinks: Array<{ id: string }>;
    };
    expect(readData.note.id).toBe('tutorial/live-lab-space');
    expect(readData.backlinks.length).toBeGreaterThan(0);

    expect((await byName.get('brain.read')!.execute({ id: 'missing/note' })).ok).toBe(false);

    // 3. brain.upsertNote
    const upsertRes = await byName.get('brain.upsertNote')!.execute({
      id: 'user/ai-created-note',
      title: 'AI Created Note',
      category: 'user_note',
      tags: ['ai', 'study'],
      bodyMarkdown: 'Reviewing [[science/okubo-weiss-vortex-strain]].',
    });
    expect(upsertRes.ok).toBe(true);
    const upserted = (upsertRes.data as { note: { source: string; links: string[] } }).note;
    expect(upserted.source).toBe('assistant');
    expect(upserted.links).toEqual(['science/okubo-weiss-vortex-strain']);

    // 4. brain.logExperiment (auto-fills live context when omitted)
    const expRes = await byName.get('brain.logExperiment')!.execute({
      title: 'Auto-Context Experiment',
      hypothesis: 'Testing context auto-fill.',
      observations: 'Context captured accurately.',
    });
    expect(expRes.ok).toBe(true);
    const expNote = (expRes.data as { note: { scenarioHash?: string; bodyMarkdown: string } }).note;
    expect(expNote.scenarioHash).toBe('#scenario=live-token');
    expect(expNote.bodyMarkdown).toContain('ic-b-gaussian-wave');

    // 5. brain.listNotes
    const listRes = await byName.get('brain.listNotes')!.execute({
      category: 'tutorial',
      tag: 'curriculum',
    });
    expect(listRes.ok).toBe(true);
    expect((listRes.data as { count: number }).count).toBe(4);

    // 6. brain.exportMarkdown
    const exportRes = await byName.get('brain.exportMarkdown')!.execute({
      format: 'markdown',
      download: true,
    });
    expect(exportRes.ok).toBe(true);
    expect((exportRes.data as { fileCount: number }).fileCount).toBe(SEED_NOTES.length + 2);
    expect(onTriggerDownload).toHaveBeenCalledTimes(1);
  });
});

describe('SecondBrainExplorer React component', () => {
  it('renders cleanly without crashing', () => {
    const store = createSecondBrainStore({ useMemoryOnly: true });
    const html = renderToStaticMarkup(createElement(SecondBrainExplorer, { store }));
    expect(html).toContain('SHEL Second Brain');
    expect(html).toContain('Restore Seeds');
    expect(html).toContain('Obsidian');
  });
});
