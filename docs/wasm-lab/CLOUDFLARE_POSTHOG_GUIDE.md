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

### Fast Setup via `gh` CLI

```bash
gh secret set CLOUDFLARE_API_TOKEN
gh secret set CLOUDFLARE_ACCOUNT_ID
gh secret set VITE_POSTHOG_KEY
gh variable set VITE_POSTHOG_HOST --body "https://eu.i.posthog.com"
```

Once those 3 secrets are set, trigger a live deploy immediately:

```bash
gh workflow run deploy-wasm-lab.yml --ref develop
```

---

## 2. Embedded PostHog Event Taxonomy (`src/web-lab/src/telemetry/analytics.ts`)

Telemetry collects **zero PII** (anonymous PostHog `distinct_id`, `autocapture: false`, `disable_session_recording: true`, plus a 1-click **`Telemetry: On / Off`** opt-out toggle in the header whenever `VITE_POSTHOG_KEY` is configured).

| Event Name | When Fired | Key Properties |
|---|---|---|
| `lab_session_started` | App mount | `engine_backend`, `webgl2_supported`, `from_shared_url`, `initial_use_case_id`, `initial_use_case_code`, `viewport_width/height` |
| `use_case_selected` | User picks a preset in Builder | `use_case_id`, `use_case_code` (`IC-G`, `IC-B`, `C-SU`, `T-FT`, `WAKE`, `RUNUP`, `TIDE`, `DAM`, `CUSTOM`), `use_case_category` |
| **`simulation_run_started`** | Builder **Run**, Telemetry **Play** / **Step**, or Stencil **Apply & Run** | `use_case_id`, `use_case_code`, `use_case_category`, `backend`, `trigger`, `grid_nx`, `grid_ny`, `grid_cells`, `dt`, `integrator`, `obc_signature`, `wetting_drying_enabled`, `tracer_enabled`, `coriolis_enabled`, `wind_enabled`, `bottom_friction_scheme`, `is_custom_bathymetry` |
| `simulation_run_summary` | Pause, Reset, Instability, or Tab Leave (if `steps_executed > 0`) | `use_case_id`, `use_case_code`, `steps_executed`, `sim_time_sec`, `avg_step_ms`, `max_cfl`, `final_wet_fraction`, `unstable`, `end_reason` |
| `simulation_instability` | NaN/Inf or CFL blow-up detected | `use_case_id`, `use_case_code`, `dt`, `cfl`, `step`, `backend`, `message` |
| `simulation_fix_dt_clicked` | User clicks **"Return to Builder & Fix Δt"** | `use_case_id`, `use_case_code`, `old_dt`, `new_dt` |
| `workspace_tab_viewed` | Tab switched | `tab` (`builder`, `telemetry`, `stencil`, `lexicon`), `use_case_code` |
| `stencil_explored` | Debounced 800 ms on Stencil Lab state change | `property`, `sub_term`, `topology`, `boundary_mask` (`0..15`), `wall_slip`, `open_bc_scheme` |
| `stencil_method_applied` | User clicks **"Apply Method to Scenario & Run"** | Full scenario physics/integrator/OBC properties |
| `lexicon_entry_opened` | Contextual `?` drawer opened | `entry_id`, `source` (`drawer` \| `workspace`) |
| `lab_feature_used` | High-signal lab actions | `action` (`mooring_probe_added`, `snapshot_exported`, `scenario_shared`, `engine_backend_switched`, ...) |

---

## 3. Recommended PostHog Dashboard Blueprint ("SHEL WASM Lab — Geophysics Observatory")

Create a single PostHog dashboard with these **7 insights**:

1. **Unique Users by Use-Case Run (Primary KPI — Trends / Bar + Line)**
   - Event: `simulation_run_started`
   - Aggregation: **Unique users (DAU / WAU)**
   - Breakdown by: `use_case_code` (or `use_case_id`)
2. **Use-Case Engagement Depth (Trends / Table)**
   - Event: `simulation_run_summary`
   - Series A: **Total count** (runs); Series B: **Median `steps_executed`**; Series C: **Median `sim_time_sec`**
   - Breakdown by: `use_case_code`
3. **Numerical Instability Radar (Alerts / Bar Chart)**
   - Event: `simulation_instability`
   - Breakdown by: `use_case_code` (secondary breakdown or HogQL table with `dt`, `cfl`, `step`) — instantly spots unstable defaults or tricky user configs!
4. **WASM Engine Real-World Throughput (Trends / Line)**
   - Event: `simulation_run_summary` (filter `backend = wasm`)
   - Metrics: **P50** and **P95** of `avg_step_ms`, broken down by `grid_cells`
5. **Arakawa C-Grid Stencil Explorer Heatmap (HogQL / Bar)**
   - Event: `stencil_explored`
   - Breakdown by: `property` and `topology` (and filter `topology = open` broken down by `open_bc_scheme`) — reveals which OBCs & C-grid operators modellers study most!
6. **Top Geophysics Lexicon Lookups (Trends / Bar)**
   - Event: `lexicon_entry_opened`
   - Breakdown by: `entry_id` — shows which equations/OBC "secret recipes" get clicked most via `?` drawers.
7. **Modeller Journey Funnel (Funnel)**
   - Step 1: `lab_session_started` → Step 2: `use_case_selected` → Step 3: `simulation_run_started` → Step 4: `lab_feature_used` (`scenario_shared` or `snapshot_exported`).

### Sample HogQL Query: Unique Users & Instability Rate per Use Case

```sql
SELECT
  properties.use_case_code AS use_case,
  count(DISTINCT distinct_id) AS unique_users,
  countIf(event = 'simulation_run_started') AS total_runs,
  countIf(event = 'simulation_instability') AS instabilities,
  round(100.0 * countIf(event = 'simulation_instability') / greatest(countIf(event = 'simulation_run_started'), 1), 1) AS instability_pct
FROM events
WHERE event IN ('simulation_run_started', 'simulation_instability')
  AND timestamp >= now() - INTERVAL 30 DAY
GROUP BY use_case
ORDER BY unique_users DESC
```
