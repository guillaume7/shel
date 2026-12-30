# SHEL WASM Numerical Lab — Cloudflare Workers Deployment & PostHog Dashboard Guide

This guide documents the GitHub Actions CI/CD deployment pipeline to **Cloudflare Workers Static Assets** and the **PostHog Telemetry & Dashboard Blueprint** embedded in `src/web-lab/`.

---

## 1. One-Time GitHub Secrets & Variables Setup

The CI/CD workflow [`.github/workflows/deploy-wasm-lab.yml`](../../.github/workflows/deploy-wasm-lab.yml) runs on every push to `develop` or `master` (and manually via **Actions → Run workflow**). It compiles Rust → WASM, verifies all `cargo test --release` & `vitest` golden parity gates, builds `src/web-lab/dist/`, and deploys to Cloudflare Workers Static Assets (`src/web-lab/wrangler.jsonc`, worker name `shel-wasm-lab`).

### Required GitHub Repository Secrets (`Settings → Secrets and variables → Actions`)

| Secret | Where to Get It |
|---|---|
| `CLOUDFLARE_API_TOKEN` | Cloudflare Dashboard → **My Profile → API Tokens → Create Token → Edit Cloudflare Workers** template |
| `CLOUDFLARE_ACCOUNT_ID` | Cloudflare Dashboard → **Workers & Pages** right sidebar (**Account ID**) |
| `VITE_POSTHOG_KEY` | PostHog → **Project Settings → Project API Key** (`phc_...`) |

### Optional GitHub Repository Variable

| Variable | Default | Notes |
|---|---|---|
| `VITE_POSTHOG_HOST` | `https://eu.i.posthog.com` | Set to `https://us.i.posthog.com` if your PostHog project is in US Cloud |

---

## 2. Embedded PostHog Event Taxonomy (`src/web-lab/src/telemetry/analytics.ts`)

Telemetry collects **zero PII** (anonymous PostHog `distinct_id`, `autocapture: false`, `disable_session_recording: true`, plus a 1-click **Anonymous usage telemetry: Active / Paused** opt-out toggle in the Version/Credits modal whenever `VITE_POSTHOG_KEY` is configured).

| Event Name | When Fired | Key Properties |
|---|---|---|
| `lab_session_started` | App mount | `engine_backend`, `webgl2_supported`, `from_shared_url`, `initial_use_case_id`, `initial_use_case_code`, `viewport_width/height` |
| `use_case_selected` | User picks a preset in Atlas or Builder | `use_case_id`, `use_case_code`, `use_case_category`, `dimension`, `is_baseline_preset`, `config_mode` |
| **`simulation_run_started`** | Builder **Run**, Live Lab **Play** / **Step**, or Stencil **Apply & Run** | Full scenario properties including **`is_baseline_preset`**, **`is_customized`**, **`config_mode`** (`default` \| `customized` \| `custom_scenario`), **`customized_param_count`**, **`customized_params`**, `dimension`, `backend`, `trigger` |
| **`simulation_run_summary`** | Pause, Reset, Instability, or Tab Leave (`steps_executed > 0` or `unstable = true`) | `use_case_id`, `use_case_code`, `dimension`, **`config_mode`** (`default` \| `customized` \| `custom_scenario`), `is_baseline_preset`, `is_customized`, `customized_param_count`, **`steps_executed`**, `sim_time_sec`, `avg_step_ms`, `max_cfl`, **`unstable`**, **`run_outcome`** (`stable` \| `unstable`), `end_reason` |
| `simulation_instability` | NaN/Inf or CFL blow-up detected | Full scenario properties (`config_mode`, `customized_param_count`), `dt`, `cfl`, `step`, `backend`, `message` |
| `simulation_fix_dt_clicked` | User clicks **"Return to Builder & Fix Δt"** | `use_case_id`, `use_case_code`, `old_dt`, `new_dt` |
| **`tool_used`** | Any UI tool invoked across 4 categories | **`tool_category`** (`import` \| `export` \| `analyze` \| `ai-tutor`), **`tool_name`** (e.g. `mohid_zip`, `bathymetry_file`, `live_ocean_coupler`, `publication_figure_png`, `setup_sheet_pdf`, `rhs_force_balance`, `stencil`, `chat_prompt_sent`, `offline_tour_started`, ...) |
| **`lexicon_entry_opened`** | Any Lexicon page read (Workspace tab, `?` Drawer, or internal cross-ref click) | `entry_id`, `entry_title`, `entry_category`, `stagger_location`, `source` (`workspace` \| `workspace_crossref` \| `drawer` \| `drawer_crossref`) |
| **`version_modal_opened`** | User clicks the `v6.x.x` version badge to open Credits & Citations | `app_version`, `git_sha`, `build_date` |
| **`bibtex_citation_copied`** | User clicks **"Copy BibTeX"** in the Version/Credits modal | `app_version`, `git_sha`, `copied` (`true` \| `false`), `citation_keys` |
| `workspace_tab_viewed` | Tab switched | `tab`, `use_case_id`, `use_case_code` |
| `stencil_explored` | Debounced 800 ms on Stencil Lab state change | `property`, `sub_term`, `topology`, `boundary_mask`, `wall_slip`, `open_bc_scheme` |
| `stencil_method_applied` | User clicks **"Apply Method to Scenario & Run"** | Full scenario properties |

---

## 3. PostHog Dashboard Blueprint ("SHEL WASM Lab — Geophysics Observatory")

### Insight 1 — Baseline Experiments: Defaults vs Customized (Steps, Stable & Unstable Runs)
**Type:** HogQL Table + Stacked Bar Chart
```sql
SELECT
  properties.use_case_code AS experiment,
  properties.dimension AS dim,
  coalesce(properties.config_mode, 'unknown') AS config_mode,
  count() AS total_runs,
  countIf(properties.run_outcome = 'stable' OR properties.unstable = false) AS stable_runs,
  countIf(properties.run_outcome = 'unstable' OR properties.unstable = true) AS unstable_runs,
  sum(toFloat64OrZero(toString(properties.steps_executed))) AS total_steps,
  round(avg(toFloat64OrZero(toString(properties.steps_executed))), 1) AS avg_steps_per_run,
  count(DISTINCT distinct_id) AS unique_users
FROM events
WHERE event = 'simulation_run_summary'
  AND timestamp >= now() - INTERVAL 90 DAY
GROUP BY experiment, dim, config_mode
ORDER BY total_runs DESC
```

### Insight 2 — Tool Usage by Category (`import`, `export`, `analyze`, `ai-tutor`)
**Type:** Trends Bar / Pie Chart
- Event: `tool_used`
- Aggregation: Total count & Unique users
- Breakdown by: `tool_category`

### Insight 3 — Tool Usage Segregated by Category & Tool
**Type:** HogQL Table / Bar Chart
```sql
SELECT
  properties.tool_category AS category,
  properties.tool_name AS tool,
  count() AS uses,
  count(DISTINCT distinct_id) AS unique_users
FROM events
WHERE event = 'tool_used'
  AND timestamp >= now() - INTERVAL 90 DAY
GROUP BY category, tool
ORDER BY category ASC, uses DESC
```

### Insight 4 — Lexicon Page Reads
**Type:** HogQL Table / Horizontal Bar Chart
```sql
SELECT
  properties.entry_id AS entry_id,
  any(properties.entry_title) AS title,
  any(properties.entry_category) AS category,
  count() AS reads,
  countIf(properties.source IN ('workspace', 'workspace_crossref')) AS workspace_reads,
  countIf(properties.source IN ('drawer', 'drawer_crossref')) AS drawer_reads,
  count(DISTINCT distinct_id) AS unique_readers
FROM events
WHERE event = 'lexicon_entry_opened'
  AND timestamp >= now() - INTERVAL 90 DAY
GROUP BY entry_id
ORDER BY reads DESC
```

### Insight 5 — Version Modal Reads & BibTeX Clipboard Copies
**Type:** Big Number / Trends + Funnel (`version_modal_opened` → `bibtex_citation_copied`)
```sql
SELECT
  countIf(event = 'version_modal_opened') AS version_reads,
  count(DISTINCT if(event = 'version_modal_opened', distinct_id, NULL)) AS unique_version_readers,
  countIf(event = 'bibtex_citation_copied' AND properties.copied = true) AS bibtex_copies,
  count(DISTINCT if(event = 'bibtex_citation_copied' AND properties.copied = true, distinct_id, NULL)) AS unique_bibtex_copiers,
  round(
    100.0 * countIf(event = 'bibtex_citation_copied' AND properties.copied = true)
    / greatest(countIf(event = 'version_modal_opened'), 1),
    1
  ) AS copy_rate_pct
FROM events
WHERE event IN ('version_modal_opened', 'bibtex_citation_copied')
  AND timestamp >= now() - INTERVAL 90 DAY
```
