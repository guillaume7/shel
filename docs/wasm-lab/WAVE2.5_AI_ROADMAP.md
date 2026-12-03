# SHEL Numerical Laboratory — Wave 2.5: Transversal AI-Native Agency, Skill CLI & BYOK Second-Brain Assistant

**Status:** Planned & Ready for Execution (**Recommended BEFORE Wave 3 `A1–A4` and Wave 4 `B1–B4`**)  
**Authority Branch:** `develop` (releases merge to `master` → Cloudflare Workers Production + GitHub Pages mirror)  
**Why Transversal / First?** Because Wave 2.5 establishes SHEL's unified **AI-Handle Registry (`window.__SHEL_LAB__`)**, **Extension Registry (`labExtensionRegistry.ts`)**, **Persistent Client-Side Second Brain**, and **BYOK Agentic Chat**. Every subsequent Wave 3 (`A1–A4`) and Wave 4 (`B1–B4`) feature then plugs directly into these handles and tutorial chapters with zero retrofit!

---

## 1. Strategic Vision & Learning Pillars

Wave 2.5 transforms SHEL into an **AI-native scientific workbench** operable by **both** external coding/research agents (via a portable Skill + CLI) **and** a **100% client-side BYOK AI Tutor** built directly into the browser app:

| Pillar | What the Student / Researcher Can Do | Powered By |
|--------|--------------------------------------|------------|
| **i) Learn to Navigate** | Take live, spotlight-guided tours of every space (Model Builder, Live Lab 2D/3D/Probes/Transect, C-Grid Stencil Lab, Lexicon) | `X1` Spotlight DOM Handles + `X3` Space Tutorial Seed + `X4` Chat |
| **ii) Learn Science** | Run interactive guided labs on gravity waves, geostrophic adjustment, $R_d$, PV, Okubo–Weiss, wind set-up, tides, and wetting–drying | `X1` Sim/View Handles + `X3` GFD Second Brain + `X4` Tutor |
| **iii) Learn Numerical Methods** | Open exact Arakawa C-grid stencils, compare CFL / Robert–Asselin / Péclet regimes, and inspect NVOE Flather vs. Closed reflections | `X1` Stencil/Scenario Handles + `X3` Numerics Recipes + `X4` Tutor |
| **iv) Model, Simulate & Export** | Translate a real physical use-case into a CFL-safe SHEL model, tune it via chat or CLI, run simulations, log notes to a persistent Second Brain, and export input JSON + output CSV/snapshots | `X1` Patch/Run/Export Handles + `X2` `shel-lab` CLI & Skill + `X3` IndexedDB Brain + `X4` BYOK Chat |

---

## 2. Concurrency & Dependency Architecture

Wave 2.5 follows the exact same conflict-free concurrent multi-session pattern as Waves 3 & 4: **1 lightweight Contract Freeze Gate (`X0`)** → **4 Parallel Development Streams (`X1–X4`)** → **1 Integration & Release Gate (`X-INT`)**:

```mermaid
flowchart TD
    X0["Gate X0: Freeze CONTRACTS_AI + labExtensionRegistry.ts\n(1 short commit on develop)"]

    subgraph W25["Wave 2.5: Transversal AI-Native Agency (4 Concurrent Sessions)"]
        X1["X1: In-Browser AI Handles, Exporters & Spotlight\n(feat/x1-ai-handles)"]
        X2["X2: Portable AI Skill + shel-lab CLI\n(feat/x2-ai-skill-cli)"]
        X3["X3: Client-Side Second Brain (IndexedDB) + Site Tutorials\n(feat/x3-second-brain)"]
        X4["X4: Built-In Client-Side BYOK AI Chat + Model Discovery\n(feat/x4-byok-assistant)"]
    end

    XINT["Gate X-INT: Wire App.tsx + data-shel-handle + E2E QA & Ship\n(WAVE2.5-INTEGRATION.md)"]
    W34["Waves 3 & 4 (A1-A4 & B1-B4)\nAuto-register new AI handles & brain tutorials!"]

    X0 --> X1 & X2 & X3 & X4
    X1 & X2 & X3 & X4 --> XINT
    XINT --> W34
```

### Zero-Rust Fast Turnaround
Notice that **all 4 streams (`X1–X4`) are pure TypeScript / React / Node.js + Markdown** — zero Rust engine recompilation required (and `X2` consumes the already-compiled `src/web-lab/src/wasm-pkg/shel_wasm_engine_bg.wasm` directly in Node.js for headless 450+ steps/s batch runs!).

---

## 3. Exclusive Directory & Branch Ownership Matrix

No stream may edit files owned by another stream. Shared contracts are frozen in **Gate `X0`**, and `src/web-lab/src/App.tsx` + `data-shel-handle` annotations on existing workspaces are wired once during **Gate `X-INT`**.

| Stream | Git Branch | Exclusive Owned Paths | Handoff Brief |
|--------|------------|-----------------------|---------------|
| **Gate `X0`** | `feat/x0-ai-contracts` → `develop` | `src/web-lab/src/contracts/{aiHandles,secondBrain,aiProvider}.ts`, `src/web-lab/src/app/labExtensionRegistry.ts` | [`CONTRACTS_AI.md`](CONTRACTS_AI.md) |
| **`X1`** | `feat/x1-ai-handles` | `src/web-lab/src/features/ai-handles/**` | [`handoffs/X1-ai-handles-and-exporters.md`](handoffs/X1-ai-handles-and-exporters.md) |
| **`X2`** | `feat/x2-ai-skill-cli` | `skills/shel-lab/**`, `tools/shel-lab-cli/**` | [`handoffs/X2-ai-skill-and-cli.md`](handoffs/X2-ai-skill-and-cli.md) |
| **`X3`** | `feat/x3-second-brain` | `src/web-lab/src/features/second-brain/**` | [`handoffs/X3-client-second-brain-tutorials.md`](handoffs/X3-client-second-brain-tutorials.md) |
| **`X4`** | `feat/x4-byok-assistant` | `src/web-lab/src/features/ai-assistant/**` | [`handoffs/X4-byok-ai-assistant-chat.md`](handoffs/X4-byok-ai-assistant-chat.md) |
| **Gate `X-INT`** | `feat/wave25-integration` → `develop` → `master` | `src/web-lab/src/App.tsx`, `src/web-lab/src/state/labStore.ts`, `data-shel-handle` attrs on existing feature views, `src/web-lab/src/telemetry/analytics.ts` | [`handoffs/WAVE2.5-INTEGRATION.md`](handoffs/WAVE2.5-INTEGRATION.md) |

---

## 4. Security, Privacy & CORS Architecture (100% Client-Side BYOK)

Because SHEL is hosted purely as static assets (Cloudflare Workers Static Assets + GitHub Pages) with **zero backend servers**:

1. **Strict Zero-Server Key Isolation:**
   - User API keys are entered in the browser, stored **only** in `sessionStorage` (default ephemeral) or `localStorage` (explicit opt-in *"Remember on this device"*, with optional WebCrypto AES-GCM passphrase lock).
   - Keys are **never** logged to console, **never** encoded into `#scenario=` URLs, and **never** transmitted to PostHog or any SHEL server.
2. **Dynamic Provider & Model Discovery (4 First-Class Providers + Generic OpenAI-Compatible):**
   - **Google Gemini API (`gemini`)**: Direct browser CORS supported natively (`GET /v1beta/models?key=...`, `POST /v1beta/models/{model}:generateContent`).
   - **OpenAI / Codex API (`openai`)**: Direct browser CORS supported natively (`GET /v1/models`, `POST /v1/chat/completions` / `responses`).
   - **Anthropic Claude API (`anthropic`)**: Direct browser CORS supported via `anthropic-dangerous-direct-browser-access: true` (`GET /v1/models`, `POST /v1/messages`).
   - **GitHub Models / GitHub Copilot (`github_models`)**: Targets `https://models.github.ai` (`GET /catalog/models` + `POST /inference/chat/completions` with user's GitHub token). **CORS Fallback Built In:** If a browser/corporate network blocks direct CORS to GitHub's API, the provider settings cleanly accept a **Custom Base URL** (including a 1-command local zero-logging relay `npx shel-lab relay --port 8787` shipped in `X2`!).
   - **Custom OpenAI-Compatible (`openai_compatible`)**: Works with Ollama (`http://localhost:11434/v1`), LM Studio, OpenRouter, Azure OpenAI, or user-owned Cloudflare Workers relays!
3. **Graceful Zero-Key Experience:**
   - Even with **no API key configured**, users still get full access to the **Second Brain Explorer & Search**, **Interactive Spotlight Site Tours**, and **Input/Output Data Exporters** — adding a BYOK key unlocks conversational agency and automatic Second Brain authoring.

---

## 5. Non-Negotiable Quality Invariants

1. **Zero Regression:** All `49` existing Vitest tests and `8` Rust golden tests remain 100% green.
2. **Unified Tool Surface (Single Source of Truth):** Both `X2` (`shel-lab` CLI `--live-url`) and `X4` (BYOK in-browser chat) execute the **exact same `X1` handle registry** (`window.__SHEL_LAB__`) — zero duplicated simulation logic!
3. **Bundle Size Discipline:** Lazy-load the AI Assistant Drawer & Second Brain Explorer via Vite dynamic `import()` (`vendor-ai` chunk) so initial page load for users who don't open chat stays fast.
4. **PostHog Telemetry Hygiene:** Track only anonymous feature adoption (`ai_assistant_opened`, `ai_provider_connected` with provider name only — NEVER keys/prompts/responses!, `ai_handle_invoked` with handle name only, `second_brain_note_saved`, `data_exported`).

---

## 6. How to Launch Wave 2.5 Concurrently

After Gate `X0` lands on `develop`:

```bash
git worktree add ../shel-x1 -b feat/x1-ai-handles develop
git worktree add ../shel-x2 -b feat/x2-ai-skill-cli develop
git worktree add ../shel-x3 -b feat/x3-second-brain develop
git worktree add ../shel-x4 -b feat/x4-byok-assistant develop
```

Give each session `docs/wasm-lab/CONTRACTS_AI.md` plus its respective handoff brief (`X1`–`X4`), then run `WAVE2.5-INTEGRATION.md` to ship v2.0 (AI-Native SHEL) before starting Wave 3 (`A1–A4`) and Wave 4 (`B1–B4`)!

---

## 7. Wave 2.5 Program Status Tracker

| Gate / Stream | Title | Status | Branch | Primary Verification |
|---------------|-------|--------|--------|----------------------|
| `X0` | Freeze `CONTRACTS_AI` & `labExtensionRegistry` | `READY` | `feat/x0-ai-contracts` | Typecheck + contract unit tests |
| `X1` | In-Browser AI Handles, Exporters & Spotlight | `PLANNED` | `feat/x1-ai-handles` | 22+ handles + CSV/JSON export Vitest |
| `X2` | Portable AI Skill (`SKILL.md`) + `shel-lab` CLI | `PLANNED` | `feat/x2-ai-skill-cli` | Headless WASM CLI run + live bridge + relay tests |
| `X3` | Client-Side Second Brain (`IndexedDB`) + Tutorials | `PLANNED` | `feat/x3-second-brain` | BM25 search + CRUD + seed + Obsidian export tests |
| `X4` | Built-In BYOK AI Chat + Dynamic Model Discovery | `PLANNED` | `feat/x4-byok-assistant` | 4 provider adapter mocks + tool-call loop + key vault tests |
| `X-INT` | Wire `App.tsx`, DOM Handles, E2E QA & Ship | `PLANNED` | `feat/wave25-integration` | Full Vitest + headless Playwright CLI-drives-UI smoke |
