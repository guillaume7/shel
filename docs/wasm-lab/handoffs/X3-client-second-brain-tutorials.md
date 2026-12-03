# Handoff Brief — Stream `X3`: Client-Side Persistent Second Brain (`IndexedDB`) + Built-In Site Tutorials

- **Wave:** 2.5 (Transversal AI-Native Agency)
- **Git Branch:** `feat/x3-second-brain` (branched from `develop` after Gate `X0`)
- **Language / Stack:** TypeScript, React 19, Browser `IndexedDB` (with transparent `localStorage`/in-memory fallback for tests & private mode)
- **Rust Changes Required:** **None**
- **Exclusive Owned Paths:** `src/web-lab/src/features/second-brain/**`
- **Read-Only Dependencies:** `src/web-lab/src/contracts/{secondBrain,aiHandles}.ts`, `src/web-lab/src/features/lexicon/KatexMath.tsx`

---

## 1. Mission

Give every SHEL student and researcher a **100% client-side, persistent, self-expanding Second Brain** that ships pre-loaded with:
1. **Interactive Tutorials for Every SHEL Space** (Model Builder, Live Lab 2D/3D/Probes/Transect, C-Grid Stencil Lab, Lexicon, Data Export),
2. **Core GFD Science & Numerical Methods Notes** (distilled from SHEL's corrected 2026 scientific report & calibrated OBC secret recipes), AND
3. **Living Personal Research Memory** stored in browser `IndexedDB` — so as the user explores, tunes models, and chats with the BYOK AI Assistant (`X4`), both user and assistant continuously log experiments, link concepts with `[[wikilinks]]`, search via client-side BM25, and export their entire notebook as **Obsidian-ready Markdown files**!

---

## 2. Core Modules (`src/web-lab/src/features/second-brain/`)

1. **`indexedDbStore.ts`** — Implements `SecondBrainStore` (`CONTRACTS_AI.md`):
   - Uses native `indexedDB` (`dbName: 'shel-second-brain-v1'`, object store `'notes'`, indexes on `category` and `updatedAt`) — **zero external DB dependencies**!
   - Transparent fallback to in-memory `Map` + `localStorage` when `indexedDB` is unavailable (e.g., jsdom tests or strict private browsing).
   - Automatic `[[wikilink]]` extractor populating `note.links` and reverse `getBacklinks(id)` queries.
   - Non-destructive seed hydration: on first load (or seed schema version bump), inserts missing `source: 'seed'` notes **without overwriting** any user-edited or assistant-created notes!
   - Full **Obsidian-compatible Markdown export** (`exportObsidianMarkdownFiles()` producing YAML frontmatter + Markdown bodies, downloadable as a `.json` backup or single concatenated/bundled Markdown archive) and **import**!
2. **`bm25Search.ts`** — Fast, zero-dependency client-side **BM25 lexical search** weighting `title` (`3.0×`), `tags` (`2.5×`), and `bodyMarkdown` (`1.0×`), returning ranked `BrainSearchHit[]` with highlighted context snippets and matched terms.
3. **`seedKnowledge.ts`** — **22+ curated, deeply practical seed notes** organized across 4 learning tracks (directly covering requirement **(c)**):
   - **Space Tutorials (`category: 'tutorial'`) — 7 notes:**
     1. `tutorial/welcome-and-navigation` — How the 4 spaces fit together + step-by-step spotlight tour script (`nav.tab.*` DOM handles!).
     2. `tutorial/model-builder-space` — Presets, grid resolution, `dt` & CFL Guard, Bathymetry Sculptor, 4-Edge OBC Compass, Wetting & Drying.
     3. `tutorial/live-lab-space` — Play/Step transport, independent **2D WebGL2 & 3D Three.js dual colormaps**, velocity quivers/streamlines, 1D cross-section slicer, virtual mooring probes, uPlot charts, and CSV/JSON export.
     4. `tutorial/stencil-lab-space` — Navigating all 484 C-grid stencil combinations, wall bitmasks (no-slip vs. free-slip), and NVOE Flather signs.
     5. `tutorial/lexicon-and-sharing` — Using the 48-entry KaTeX Lexicon (`?` icons) and sharing exact setups via `#scenario=` URLs.
     6. `tutorial/use-case-modeling-workflow` — 6-step blueprint to model, validate, run, and export a custom coastal/oceanic experiment.
     7. `tutorial/data-extraction-guide` — Exporting input `scenario.json`, `telemetry.csv`, 2D field CSV grids, snapshots, and Obsidian lab notes.
   - **Geophysical Fluid Dynamics Science (`category: 'science'`) — 7 notes:**
     - `science/shallow-water-equations`, `science/geostrophic-adjustment-rossby-radius`, `science/potential-vorticity-conservation`, `science/okubo-weiss-vortex-strain`, `science/wind-setup-and-bottom-drag`, `science/tidal-forcing-and-shoaling`, `science/coastal-wetting-and-drying`.
   - **Numerical Methods & SHEL Secret Recipes (`category: 'numerics'`) — 6 notes:**
     - `numerics/arakawa-c-grid-staggering`, `numerics/leapfrog-and-robert-asselin`, `numerics/cfl-stability-criterion`, `numerics/numerical-vs-physical-viscosity-peclet`, `numerics/open-boundary-conditions-flather-gwe` (including exact NVOE execution order + 2026 Eastern Flather `+sqrt(g/H)` erratum!), `numerics/troubleshooting-blowups`.
   - **Guided Interactive Curricula (`category: 'tutorial'`, tag `'curriculum'`) — 4 lesson scripts** the BYOK assistant can step through interactively with spotlighting:
     - `tutorial/lesson-1-site-tour`, `tutorial/lesson-2-geostrophic-adjustment`, `tutorial/lesson-3-numerics-obc-peclet`, `tutorial/lesson-4-build-your-own-model`.
4. **`brainTools.ts`** — Exports `createSecondBrainHandles(store)` registering `brain.search`, `brain.read`, `brain.upsertNote`, `brain.logExperiment`, `brain.listNotes`, and `brain.exportMarkdown` into `ShelLabAiBridge` (`CONTRACTS_AI.md`)!
5. **`SecondBrainExplorer.tsx`** — Clean React UI (mounted inside the AI Assistant Drawer's **Second Brain** tab):
   - Live BM25 search bar + category filter pills (`All`, `Tutorials`, `Science`, `Numerics`, `My Experiments`, `My Notes`).
   - Note viewer/editor with rendered Markdown + KaTeX inline/display math, clickable `[[wikilinks]]`, backlinks panel, **"Load linked `#scenario=`"** button, **New Note**, **Export Obsidian Markdown**, **Import Notes**, and **Restore Default Tutorials**.

---

## 3. Verification & Acceptance Criteria

- [ ] `src/web-lab/src/features/second-brain/__tests__/secondBrain.test.ts`:
  - Seed hydration loads all 22+ notes with zero broken internal `[[wikilinks]]`!
  - BM25 search ranks `tutorial/live-lab-space` top-3 for `"dual colormap 2D 3D mooring probe"` and `numerics/open-boundary-conditions-flather-gwe` top-3 for `"Flather Eastern boundary sign"`.
  - `upsertNote` persists, updates `links` + `getBacklinks`, and survives re-initialization without losing user notes on `resetSeedNotes()`.
  - `logExperiment` formats a structured Markdown lab note with scenario/telemetry summary and `#scenario=` link.
  - `exportObsidianMarkdownFiles` & `importBundle` round-trip losslessly.
  - All 6 `brain.*` AI handles pass JSON-Schema invocation tests.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside `src/web-lab/src/features/second-brain/**`.
