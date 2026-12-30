#!/usr/bin/env node
/**
 * Sync the "SHEL WASM Lab — Site Usage Observatory" dashboard in PostHog via REST API.
 *
 * Usage:
 *   node scripts/sync-posthog-dashboard.mjs
 *
 * Credentials lookup order:
 *   1. Env vars: POSTHOG_PERSONAL_API_KEY / PHG_API_KEY and POSTHOG_PROJECT_ID / PHG_PROJECT_ID
 *   2. ~/.secrets/credentials (PHG_API_KEY, PHG_PROJECT_ID)
 *
 * Optional env vars:
 *   POSTHOG_HOST=https://eu.posthog.com       (default)
 *   POSTHOG_DASHBOARD_ID=1261003              (optional; auto-found/created by name if omitted)
 */

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';

function loadCredentialsFile(filePath) {
  const out = {};
  try {
    const raw = fs.readFileSync(filePath, 'utf8');
    for (const line of raw.split(/\r?\n/)) {
      const trimmed = line.trim();
      if (!trimmed || trimmed.startsWith('#')) continue;
      const cleaned = trimmed.startsWith('export ') ? trimmed.slice(7).trim() : trimmed;
      const eq = cleaned.indexOf('=');
      if (eq <= 0) continue;
      const key = cleaned.slice(0, eq).trim();
      let val = cleaned.slice(eq + 1).trim();
      if (
        (val.startsWith('"') && val.endsWith('"')) ||
        (val.startsWith("'") && val.endsWith("'"))
      ) {
        val = val.slice(1, -1);
      }
      out[key] = val;
    }
  } catch {
    // Ignore missing/unreadable credentials file
  }
  return out;
}

const fileCreds = loadCredentialsFile(path.join(os.homedir(), '.secrets', 'credentials'));
const HOST = (
  process.env.POSTHOG_HOST ||
  process.env.PHG_HOST ||
  fileCreds.PHG_HOST ||
  'https://eu.posthog.com'
).replace(/\/+$/, '');
const PROJECT_ID = (
  process.env.POSTHOG_PROJECT_ID ||
  process.env.PHG_PROJECT_ID ||
  fileCreds.PHG_PROJECT_ID ||
  '284770'
).trim();
const API_KEY = (
  process.env.POSTHOG_PERSONAL_API_KEY ||
  process.env.PHG_PERSONAL_API_KEY ||
  fileCreds.PHG_PERSONAL_API_KEY ||
  process.env.PHG_API_KEY ||
  fileCreds.PHG_API_KEY ||
  ''
).trim();
const DASHBOARD_NAME = 'SHEL WASM Lab — Site Usage Observatory';

if (!API_KEY || API_KEY.startsWith('phc_')) {
  console.error(
    API_KEY.startsWith('phc_')
      ? 'Found a Project API Key (phc_...), which is write-only for event ingestion. PostHog Dashboard/Insight REST APIs require a Personal API Key (phx_...).\n' +
          'Add PHG_PERSONAL_API_KEY=phx_... to ~/.secrets/credentials (PostHog -> Settings -> Personal API Keys) and re-run.'
      : 'Missing PostHog Personal API Key (POSTHOG_PERSONAL_API_KEY / PHG_PERSONAL_API_KEY in ~/.secrets/credentials).',
  );
  process.exit(1);
}

const INSIGHTS = [
  {
    name: 'Daily Unique Users (DAU) & Lab Sessions',
    display: 'ActionsLineGraph',
    sql: `SELECT
  toDate(timestamp) AS day,
  count(DISTINCT distinct_id) AS unique_users,
  countIf(event = 'lab_session_started') AS sessions
FROM events
WHERE timestamp >= now() - INTERVAL 90 DAY
GROUP BY day
ORDER BY day ASC`,
  },
  {
    name: 'Users by Country of Origin',
    display: 'ActionsTable',
    sql: `SELECT
  coalesce(properties.$geoip_country_name, 'Unknown') AS country,
  coalesce(properties.$geoip_country_code, '--') AS code,
  count(DISTINCT distinct_id) AS unique_users,
  countIf(event = 'lab_session_started') AS sessions,
  countIf(event = 'simulation_run_summary') AS sim_runs
FROM events
WHERE timestamp >= now() - INTERVAL 90 DAY
GROUP BY country, code
ORDER BY unique_users DESC
LIMIT 30`,
  },
  {
    name: 'Baseline Experiments: Defaults vs Customized (Steps, Stable & Unstable)',
    display: 'ActionsTable',
    sql: `SELECT
  properties.use_case_code AS experiment,
  coalesce(properties.dimension, '2D') AS dim,
  coalesce(properties.config_mode, 'legacy') AS config_mode,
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
ORDER BY total_runs DESC`,
  },
  {
    name: 'Tool Usage by Category (Import, Export, Analyze, AI-Tutor)',
    display: 'ActionsBar',
    sql: `SELECT
  properties.tool_category AS category,
  count() AS uses,
  count(DISTINCT distinct_id) AS unique_users
FROM events
WHERE event = 'tool_used'
  AND timestamp >= now() - INTERVAL 90 DAY
GROUP BY category
ORDER BY uses DESC`,
  },
  {
    name: 'Tool Usage by Category & Tool',
    display: 'ActionsTable',
    sql: `SELECT
  properties.tool_category AS category,
  properties.tool_name AS tool,
  count() AS uses,
  count(DISTINCT distinct_id) AS unique_users
FROM events
WHERE event = 'tool_used'
  AND timestamp >= now() - INTERVAL 90 DAY
GROUP BY category, tool
ORDER BY category ASC, uses DESC`,
  },
  {
    name: 'Lexicon Page Reads',
    display: 'ActionsTable',
    sql: `SELECT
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
ORDER BY reads DESC`,
  },
  {
    name: 'Version Reads & BibTeX Citation Copies',
    display: 'ActionsTable',
    sql: `SELECT
  countIf(event = 'version_modal_opened') AS version_reads,
  count(DISTINCT if(event = 'version_modal_opened', distinct_id, NULL)) AS unique_version_readers,
  countIf(event = 'bibtex_citation_copied' AND properties.copied = true) AS bibtex_copies,
  count(DISTINCT if(event = 'bibtex_citation_copied' AND properties.copied = true, distinct_id, NULL)) AS unique_bibtex_copiers,
  round(100.0 * countIf(event = 'bibtex_citation_copied' AND properties.copied = true) / greatest(countIf(event = 'version_modal_opened'), 1), 1) AS copy_rate_pct
FROM events
WHERE event IN ('version_modal_opened', 'bibtex_citation_copied')
  AND timestamp >= now() - INTERVAL 90 DAY`,
  },
  {
    name: 'Traffic by Deployment Site (Cloudflare, GitHub, Localhost)',
    display: 'ActionsTable',
    sql: `SELECT
  coalesce(properties.site, 'unknown') AS site,
  coalesce(properties.app, 'shel-wasm-lab') AS surface,
  count(DISTINCT distinct_id) AS unique_users,
  count() AS total_events
FROM events
WHERE timestamp >= now() - INTERVAL 90 DAY
GROUP BY site, surface
ORDER BY unique_users DESC`,
  },
  {
    name: 'Scientific Docs: Individual Readers by Country of Origin',
    display: 'ActionsTable',
    sql: `SELECT
  coalesce(properties.$geoip_country_name, 'Unknown') AS country,
  coalesce(properties.$geoip_country_code, '--') AS code,
  coalesce(properties.site, 'unknown') AS site,
  count(DISTINCT distinct_id) AS unique_readers,
  count() AS pages_read
FROM events
WHERE event = 'doc_page_read'
  AND timestamp >= now() - INTERVAL 90 DAY
GROUP BY country, code, site
ORDER BY unique_readers DESC
LIMIT 30`,
  },
  {
    name: 'Scientific Docs: Individual Readers per Page (Partial / Substantial / Complete)',
    display: 'ActionsTable',
    sql: `SELECT
  coalesce(properties.doc_version, 'unknown') AS version,
  properties.doc_page_path AS page_path,
  any(properties.doc_page_title) AS title,
  count(DISTINCT if(event = 'doc_page_read', distinct_id, NULL)) AS unique_readers,
  countIf(event = 'doc_page_read') AS total_reads,
  countIf(event = 'doc_page_read_summary' AND properties.read_tier = 'partial') AS partial_reads,
  countIf(event = 'doc_page_read_summary' AND properties.read_tier = 'substantial') AS substantial_reads,
  countIf(event = 'doc_page_read_summary' AND properties.read_tier = 'complete') AS complete_reads,
  round(medianIf(toFloat64OrZero(toString(properties.max_scroll_pct)), event = 'doc_page_read_summary'), 0) AS median_scroll_pct,
  round(medianIf(toFloat64OrZero(toString(properties.active_read_sec)), event = 'doc_page_read_summary'), 1) AS median_read_sec
FROM events
WHERE event IN ('doc_page_read', 'doc_page_read_summary')
  AND timestamp >= now() - INTERVAL 90 DAY
GROUP BY version, page_path
ORDER BY unique_readers DESC, total_reads DESC`,
  },
];

async function phFetch(path, options = {}) {
  const res = await fetch(`${HOST}${path}`, {
    ...options,
    headers: {
      Authorization: `Bearer ${API_KEY}`,
      'Content-Type': 'application/json',
      ...(options.headers || {}),
    },
  });
  if (!res.ok) {
    const body = await res.text();
    throw new Error(`PostHog API ${options.method || 'GET'} ${path} -> ${res.status}: ${body}`);
  }
  return res.json();
}

async function main() {
  let dashboardId = process.env.POSTHOG_DASHBOARD_ID ? Number(process.env.POSTHOG_DASHBOARD_ID) : null;

  if (!dashboardId) {
    const list = await phFetch(`/api/projects/${PROJECT_ID}/dashboards/?limit=100`);
    const existing = (list.results || []).find((d) => d.name === DASHBOARD_NAME && !d.deleted);
    if (existing) {
      dashboardId = existing.id;
    } else {
      const created = await phFetch(`/api/projects/${PROJECT_ID}/dashboards/`, {
        method: 'POST',
        body: JSON.stringify({ name: DASHBOARD_NAME }),
      });
      dashboardId = created.id;
    }
  }

  const dash = await phFetch(`/api/projects/${PROJECT_ID}/dashboards/${dashboardId}/`);
  const existingByName = new Map();
  for (const tile of dash.tiles || []) {
    if (tile.insight && !tile.insight.deleted) {
      existingByName.set(tile.insight.name, tile.insight);
    }
  }

  for (const spec of INSIGHTS) {
    const query = {
      kind: 'DataVisualizationNode',
      source: {
        kind: 'HogQLQuery',
        query: spec.sql,
      },
      display: spec.display,
    };
    const existing = existingByName.get(spec.name);
    if (existing) {
      await phFetch(`/api/projects/${PROJECT_ID}/insights/${existing.id}/`, {
        method: 'PATCH',
        body: JSON.stringify({ name: spec.name, query }),
      });
      console.log(`Updated insight: ${spec.name} (#${existing.id})`);
    } else {
      const created = await phFetch(`/api/projects/${PROJECT_ID}/insights/`, {
        method: 'POST',
        body: JSON.stringify({ name: spec.name, dashboards: [dashboardId], query }),
      });
      console.log(`Created insight: ${spec.name} (#${created.id})`);
    }
  }

  console.log(`\nDashboard synced: ${HOST}/project/${PROJECT_ID}/dashboard/${dashboardId}`);
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
