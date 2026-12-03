# Handoff Brief — Stream `X4`: Built-In Client-Side BYOK AI Assistant Chat + Dynamic Model Discovery

- **Wave:** 2.5 (Transversal AI-Native Agency)
- **Git Branch:** `feat/x4-byok-assistant` (branched from `develop` after Gate `X0`)
- **Language / Stack:** TypeScript, React 19, Web Fetch + SSE Streaming, WebCrypto (optional key lock), KaTeX
- **Rust Changes Required:** **None**
- **Exclusive Owned Paths:** `src/web-lab/src/features/ai-assistant/**`
- **Read-Only Dependencies:** `src/web-lab/src/contracts/{aiHandles,secondBrain,aiProvider}.ts`, `src/web-lab/src/features/lexicon/KatexMath.tsx`

---

## 1. Mission

Build SHEL's **100% client-side BYOK (Bring Your Own Key) AI Assistant** — a collapsible scientific copilot & interactive tutor embedded right inside the web lab that:
1. Lets the user connect **their own API token** from **Google Gemini**, **OpenAI / Codex**, **Anthropic Claude**, **GitHub Models / Copilot**, or any **Custom OpenAI-Compatible** endpoint (Ollama, LM Studio, OpenRouter, or `shel-lab relay`),
2. **Dynamically queries the provider's live model catalog** using the user's token so they pick from the exact models their key actually has access to,
3. Operates **all SHEL AI handles (`X1`)** and **Second Brain tools (`X3`)** via native LLM tool-calling to teach navigation, teach GFD science, teach numerical methods, set up/tune/run user use-cases, log lab notes to their persistent Second Brain, and export input/output data!

---

## 2. Architecture (`src/web-lab/src/features/ai-assistant/`)

### 2.1 Multi-Provider BYOK Adapters (`providers/`)
All providers implement `AiProviderAdapter` (`CONTRACTS_AI.md`) using standard browser `fetch` (**zero heavyweight LLM SDKs** so the bundle stays tiny!):

1. **`geminiProvider.ts`** (Google Gemini REST API — native browser CORS):
   - `listModels`: `GET https://generativelanguage.googleapis.com/v1beta/models?key=${apiKey}` → filters `supportedGenerationMethods.includes('generateContent')`, prioritizes `gemini-2.5-*` / `gemini-2.0-*` models!
   - `complete`: `POST .../models/${model}:generateContent?key=${apiKey}` with native `tools: [{ functionDeclarations }]` (sanitizing JSON Schema to Gemini's subset), parses `functionCall` parts, maps tool results to `functionResponse` parts!
2. **`openaiProvider.ts`** (OpenAI / Codex API — native browser CORS):
   - `listModels`: `GET https://api.openai.com/v1/models` with `Authorization: Bearer ${apiKey}` → filters chat/reasoning/codex models (`gpt-*`, `o1*`, `o3*`, `o4*`, `codex*`, excluding embeddings/tts/dall-e/whisper).
   - `complete`: `POST /v1/chat/completions` with `tools: [{ type: 'function', function: ... }]`, streaming SSE support + tool-call delta accumulation!
3. **`anthropicProvider.ts`** (Anthropic Claude API — native browser CORS via header):
   - Headers: `x-api-key: ${apiKey}`, `anthropic-version: 2023-06-01`, `anthropic-dangerous-direct-browser-access: true`.
   - `listModels`: `GET https://api.anthropic.com/v1/models` → returns available Claude models sorted newest-first!
   - `complete`: `POST https://api.anthropic.com/v1/messages` with native `tools: [{ name, description, input_schema }]` and `tool_use` / `tool_result` blocks!
4. **`githubCopilotProvider.ts`** (GitHub Models / GitHub Copilot Token + CORS-Safe Relay):
   - Default base URL: `https://models.github.ai` (`GET /catalog/models` + `POST /inference/chat/completions`, `Authorization: Bearer ${apiKey}`).
   - If browser CORS rejects direct fetch (detectable via `TypeError: Failed to fetch`), displays a friendly, actionable inline card allowing the user to paste a custom **Relay Base URL** (e.g., `http://127.0.0.1:8787/github` from `npx shel-lab relay` or their own Cloudflare Worker!).
5. **`openaiCompatibleProvider.ts`** (Custom Base URL — Ollama, LM Studio, OpenRouter, Azure, self-hosted relays):
   - Reuses OpenAI-compatible `/models` discovery + `/chat/completions` tool calling against any user-specified `baseUrl`!

### 2.2 Client-Side Key Vault (`keyVault.ts`)
- Persists provider config strictly client-side in **`sessionStorage`** (default ephemeral) or **`localStorage`** (explicit opt-in checkbox *"Remember key in this browser"*).
- Optional passphrase encryption via browser `crypto.subtle` (AES-GCM + PBKDF2) when user chooses *"Lock key with passphrase"*.
- One-click **Clear Saved Keys** button wipes both `sessionStorage` and `localStorage` immediately.
- Strict rule: API key NEVER appears in `console.log`, telemetry, error messages, or exported bundles.

### 2.3 Context-Aware Agentic Orchestrator (`agentLoop.ts`)
- Builds a rich, compact system prompt on every turn containing:
  1. SHEL Scientific Tutor & Numerical Modeller instructions (teaches navigation, GFD science, numerical methods, and end-to-end modeling & export; always checks CFL before running; proactively offers to save discoveries to the Second Brain!).
  2. Live lab context from `bridge.describe()` (active workspace, current scenario parameters, CFL/$R_d$ status, latest telemetry snapshot).
  3. **Auto-RAG from Second Brain:** runs `brain.search(userQuery, 4)` and injects top matching tutorial/science/experiment note summaries (so the assistant knows every SHEL space tutorial and the user's prior experiments immediately!).
- Runs a bounded tool-calling loop (`maxToolRounds = 8`, abortable via **Stop** button):
  - When **Safe Mode** is toggled ON, pauses before executing any handle with `requiresConfirmation: true` (e.g., resetting a run or loading a new preset) and shows **Approve / Skip** inline buttons!
  - Renders crisp collapsible **Tool Execution Pills** showing handle name, arguments summary, `OK/ERR` status, and any CFL warnings.
- Persists recent chat threads in `localStorage` (`shel-ai-chat-history-v1`) with **New Chat** & **Clear History** buttons.

### 2.4 Assistant Dock UI (`AiAssistantDrawer.tsx` + `ProviderSettingsPanel.tsx`)
- Sleek collapsible right-hand drawer (resizable width, zero overlap with 2D/3D canvas when collapsed, keyboard shortcut `Ctrl/Cmd+K` or top-bar **AI Lab Tutor** pill).
- Three clean inner tabs:
  - **Chat** — Markdown + KaTeX replies, streaming output, tool pills, and **4 Quick-Start Journey Chips** on empty thread:
    1. *"Give me a guided tour of SHEL's 4 spaces"*
    2. *"Teach me Geostrophic Adjustment live"*
    3. *"Show me C-grid stencils & why Flather beats closed walls"*
    4. *"Help me model my own coastal scenario & export CSV/JSON"*
  - **Second Brain** — embeds `SecondBrainExplorer` (`X3`)!
  - **BYOK Setup** — provider selector cards (Gemini, OpenAI/Codex, Anthropic, GitHub Models/Copilot, Custom), token input (masked), **Fetch Available Models** button with dynamic dropdown, storage mode toggle, Safe Mode toggle, and zero-server privacy badge.
- **No-Key Mode:** Before any key is entered, Chat shows a friendly onboarding card with 1-click access to **Start Offline Spotlight Site Tour** (uses `X1` directly without an LLM!), **Browse Second Brain Tutorials**, **Export Current Data**, and **Connect Your API Key**.

---

## 3. Verification & Acceptance Criteria

- [ ] `src/web-lab/src/features/ai-assistant/__tests__/providers.test.ts`:
  - Mocked `fetch` tests verifying dynamic `listModels()` and tool-call `complete()` request/response formatting for ALL 4 providers (`gemini`, `openai`, `anthropic`, `github_models`) + CORS error guidance fallback.
- [ ] `src/web-lab/src/features/ai-assistant/__tests__/agentLoop.test.ts`:
  - End-to-end mock-provider tool-calling loop: assistant calls `scenario.patch` → receives CFL check → calls `sim.step` → calls `brain.logExperiment` → replies with final summary!
  - Safe Mode blocks `requiresConfirmation` tools until approved.
  - AbortSignal cancels an active loop cleanly.
- [ ] `src/web-lab/src/features/ai-assistant/__tests__/keyVault.test.ts`:
  - Verifies `sessionStorage` vs `localStorage` isolation, wipe behavior, and zero key leakage in serialized debug info.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside `src/web-lab/src/features/ai-assistant/**`.
