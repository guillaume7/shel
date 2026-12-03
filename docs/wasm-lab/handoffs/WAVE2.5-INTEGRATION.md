# Handoff Brief — Gate `X-INT`: Wave 2.5 Integration, DOM Handle Wiring, E2E QA & Production Ship

- **Wave:** 2.5 Integration & Release Gate (runs after `X1–X4` complete, BEFORE launching Wave 3 `A1–A4` & Wave 4 `B1–B4`)
- **Git Branch:** `feat/wave25-integration` → merge to `develop` → merge to `master`
- **Owned Shared Wiring Files:**
  - `src/web-lab/src/App.tsx`, `src/web-lab/src/state/labStore.ts`
  - `data-shel-handle` attributes across `src/web-lab/src/features/{builder,telemetry,stencil-lab,lexicon}/**/*.tsx`
  - `src/web-lab/src/telemetry/analytics.ts`
  - `src/web-lab/vite.config.ts` (lazy chunk split `vendor-ai` if needed)

---

## 1. Mission

Merge all 4 Wave 2.5 stream branches (`X1`, `X2`, `X3`, `X4`) into `develop`, wire the unified `window.__SHEL_LAB__` AI-handle bridge, `SpotlightOverlay`, `SecondBrainStore`, and lazy-loaded `AiAssistantDrawer` into `App.tsx`, annotate key UI controls with canonical `data-shel-handle` attributes, verify both in-browser and CLI-driven end-to-end workflows, and ship live to **Cloudflare Workers Production** and **GitHub Pages**!

---

## 2. Deterministic Integration Checklist

1. **Merge Branches onto `feat/wave25-integration` (branched from `develop` after Gate `X0`):**
   - `feat/x1-ai-handles` (`features/ai-handles/`)
   - `feat/x2-ai-skill-cli` (`skills/shel-lab/`, `tools/shel-lab-cli/`)
   - `feat/x3-second-brain` (`features/second-brain/`)
   - `feat/x4-byok-assistant` (`features/ai-assistant/`)
2. **Wire `LabControlAdapter` & Mount `window.__SHEL_LAB__`:**
   - Connect `labStore.ts` + active `SimWorkerClient` + Telemetry viewport state into `createShelLabBridge(...)` (`X1`).
   - Register `createSecondBrainHandles(brainStore)` (`X3`) into the bridge on startup so `window.__SHEL_LAB__` and the BYOK chat share all ~31 core + brain handles!
3. **Add `data-shel-handle` Attributes to Existing 4 Workspaces:**
   - Tag every canonical DOM handle listed in `CONTRACTS_AI.md` (`nav.tab.*`, `builder.*`, `telemetry.*`, `stencil.*`, `lexicon.*`) so `lab.highlightElement` spotlights work accurately on every tab.
4. **Mount Lazy-Loaded `AiAssistantDrawer` & `SpotlightOverlay` in `App.tsx`:**
   - Add a sleek **"AI Lab Tutor"** toggle button (`data-shel-handle="nav.ai-assistant"`) in the header bar next to **Share Link**.
   - Lazy-load `AiAssistantDrawer` via `React.lazy(...)` so initial load stays ultra-fast.
5. **Privacy-Safe PostHog Events (`analytics.ts`):**
   - Add anonymous counters (`ai_assistant_opened`, `ai_provider_connected` with `{ provider }` only, `ai_handle_invoked` with `{ handle }` only, `second_brain_note_saved`, `data_exported` with `{ format }`). **Strictly verify zero API keys, prompts, or note text ever enter PostHog.**

---

## 3. End-to-End Verification Gate

- [ ] **Web Lab Suite:** `cd src/web-lab && npm run typecheck && npm run test && npm run build` — 100% green (`49` existing + all `X1`/`X3`/`X4` tests).
- [ ] **CLI & Skill Suite:** `cd tools/shel-lab-cli && npm run build && npm test` — headless WASM run exports valid `scenario.json`, `telemetry.csv`, `eta_final.csv`, and `#scenario=` link!
- [ ] **Live Browser Smoke Verification (`vite preview` + headless Chromium):**
  1. `window.__SHEL_LAB__.describe()` returns `schemaVersion: 'shel-ai-handles/v1'` and `>= 30` handles.
  2. `window.__SHEL_LAB__.invoke('scenario.loadPreset', { id: 'ic-b-gaussian-wave' })` + `invoke('sim.step', { count: 20 })` advances simulation and updates live 2D/3D canvases with zero console errors.
  3. `window.__SHEL_LAB__.invoke('lab.highlightElement', { domHandle: 'telemetry.map2d', title: '2D Field', message: 'Live WebGL2 map' })` renders visible spotlight ring.
  4. Opening **AI Lab Tutor** in No-Key mode shows the 4 quick-start learning journeys, searchable **Second Brain** (22+ seed tutorials & GFD notes), and **BYOK Setup** for Gemini / OpenAI / Anthropic / GitHub Models.
- [ ] **Docs & Release Propagation:**
  - Update `README.md`, `docs/USER_GUIDE.md`, and `docs/wasm-lab/WAVE2.5_AI_ROADMAP.md` (`DONE`).
  - Commit on `develop`, merge cleanly to `master`, push `origin develop master`, and confirm HTTP 200 on both Cloudflare Workers Production (`https://shel-wasm-lab.guillaume-riflet.workers.dev`) and GitHub Pages (`https://guillaume7.github.io/shel/`).
