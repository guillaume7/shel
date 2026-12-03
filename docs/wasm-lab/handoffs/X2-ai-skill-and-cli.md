# Handoff Brief — Stream `X2`: Portable AI Skill (`SKILL.md`) + `shel-lab` CLI Tool

- **Wave:** 2.5 (Transversal AI-Native Agency)
- **Git Branch:** `feat/x2-ai-skill-cli` (branched from `develop` after Gate `X0`)
- **Language / Stack:** TypeScript / Node.js 20+ (ESM), consumes compiled Rust WASM (`src/web-lab/src/wasm-pkg/shel_wasm_engine_bg.wasm`), optional Playwright/CDP live-browser bridge
- **Rust Changes Required:** **None**
- **Exclusive Owned Paths:**
  - `skills/shel-lab/**`
  - `tools/shel-lab-cli/**`
- **Read-Only Dependencies:** `src/web-lab/src/contracts/*`, `src/web-lab/src/wasm-pkg/*`, `src/web-lab/src/features/builder/{presets,physics,serialization}.ts`

---

## 1. Mission

Give any external AI agent (Antigravity, Claude Code, Codex, Gemini CLI, GitHub Copilot CLI) — AND any researcher working from their terminal — a **portable Agent Skill** (`skills/shel-lab/SKILL.md`) backed by a fast, scriptable **`shel-lab` CLI** (`tools/shel-lab-cli/`) that:
1. Guides setup, physics scaling, and CFL tuning of custom shallow-water scenarios,
2. Runs **headless native-WASM simulations** at 450+ steps/s directly in Node.js (exporting input JSON, telemetry CSV, 2D field CSVs, and reproducible `#scenario=` URLs!),
3. Drives a **live SHEL browser tab** via `window.__SHEL_LAB__` handles (`--live-url` / `--cdp`) so students watch the agent sculpt bathymetry, launch simulations, highlight controls, and inspect diagnostics in real time, AND
4. Provides an optional zero-logging **localhost CORS relay (`shel-lab relay`)** for BYOK users whose corporate/GitHub Copilot endpoint blocks direct browser CORS.

---

## 2. Deliverable A — Portable AI Skill (`skills/shel-lab/`)

1. **`skills/shel-lab/SKILL.md`** (with valid YAML frontmatter `name: shel-lab`, `description: ...`):
   - Clear workflow for assisting students/researchers across all 4 journeys:
     - **Translate physical problem → `ScenarioConfig`** (domain $L_x, L_y$, depth $H$, latitude $f$, Rossby radius $R_d$, Froude number $\text{Fr}$, cell Péclet $\text{Pe}_{\text{num}}$, conservative $\text{CFL} \le 0.45$).
     - **Choose OBCs & avoid reflections** (Flather vs. GWE vs. Closed vs. Active Tidal vs. Cosine Sponge).
     - **Run & verify** via `shel-lab validate` and `shel-lab run` (or live browser handles `shel-lab live invoke ...`).
     - **Extract & analyze input/output data** (`scenario.json`, `telemetry.csv`, `eta_final.csv`, `#scenario=` share link).
2. **`skills/shel-lab/references/handles-reference.md`** — Complete catalog of all `window.__SHEL_LAB__` handle names, arguments, and return schemas (`CONTRACTS_AI.md`).
3. **`skills/shel-lab/references/physics-tuning-recipes.md`** — Quick recipes for Geostrophic Adjustment, Closed-Basin Energy Half-Life, Coastal Tidal Inlet, Tsunami Beach Run-Up (Wetting & Drying), Wind-Driven Set-Up, and diagnosing numerical blow-ups.

---

## 3. Deliverable B — `shel-lab` CLI (`tools/shel-lab-cli/`)

Clean Node.js 20+ TypeScript package (`package.json` with `"bin": { "shel-lab": "./dist/cli.js" }`, zero heavy dependencies):

### Subcommands
- `shel-lab presets [--json]` — Lists all built-in presets with physics parameters & CFL.
- `shel-lab init --preset <id> --out scenario.json` — Writes a starter `ScenarioConfig` JSON.
- `shel-lab patch --in scenario.json --set time.dt=2 --set physics.coriolis.f0=1e-4 --out scenario.json` — Dot-path patching + instant CFL validation!
- `shel-lab validate --in scenario.json [--json]` — Computes `c_max`, `CFL`, `suggestedSafeDt`, `R_d`, `Pe_num`, and exits non-zero if unstable (`CFL >= 1.0`).
- `shel-lab share-url --in scenario.json [--base https://guillaume7.github.io/shel/]` — Outputs a clickable `#scenario=` link that opens the exact scenario in the live browser lab!
- `shel-lab run --in scenario.json --steps 500 [--sample-every 10] [--fields eta,speed,curl_t] --out ./run-out/` — Loads the compiled Rust WASM (`shel_wasm_engine_bg.wasm`) directly via `fs.readFileSync` + `initSync(...)`, marches the simulation at native WASM speed, and writes:
  - `scenario.json` (exact input archive)
  - `telemetry.csv` (full time series of `TE/KE/PE`, volume, enstrophy, OW, CFL, `maxEta`, `maxSpeed`)
  - `<field>_final.csv` (2D matrices for requested fields)
  - `summary.json` (conservation drift, peaks, timing, `#scenario=` URL)
- `shel-lab sweep --in scenario.json --param physics.viscosity.nu --values 50,500,5000 --steps 500 --out ./sweep/` — Automated parameter sweep outputting a comparison table (e.g., reproducing the SHEL energy half-life curve in 2 seconds!).
- `shel-lab live describe --cdp http://127.0.0.1:9222` / `shel-lab live invoke <handle> --args '<json>' --cdp ...` — Connects over Chrome DevTools Protocol (raw WebSocket — zero Playwright install required!) to any running SHEL browser tab and invokes `window.__SHEL_LAB__.invoke(handle, args)` live!
- `shel-lab relay --port 8787` — Tiny localhost-only (`127.0.0.1`) zero-logging CORS relay strictly allowlisting `models.github.ai`, `api.githubcopilot.com`, `api.openai.com`, `api.anthropic.com`, and `generativelanguage.googleapis.com` for BYOK browser users whose provider blocks direct browser CORS!

---

## 4. Verification & Acceptance Criteria

- [ ] `tools/shel-lab-cli` builds cleanly (`npm run build`) and passes its test suite (`npm test`):
  1. `shel-lab presets --json` returns all 8 presets.
  2. `shel-lab validate` flags `dt = 500s` as unstable and passes `dt = 2s`.
  3. `shel-lab run` executes 50 steps of `IC-B` and `IC-G` against the real compiled Rust WASM module in Node.js, writing non-empty `scenario.json`, `telemetry.csv`, `eta_final.csv`, and `summary.json` with conserved closed-basin volume (`IC-G` drift `< 1e-12`).
  4. `shel-lab share-url` round-trips cleanly through `decodeScenarioFromUrlToken`.
  5. `shel-lab relay` rejects non-allowlisted target hosts with HTTP 403 and adds CORS headers cleanly for allowlisted hosts.
- [ ] `skills/shel-lab/SKILL.md` validated for clean YAML frontmatter and accurate command examples.
- [ ] Zero edits outside `skills/shel-lab/**` and `tools/shel-lab-cli/**`.
