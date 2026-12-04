/**
 * Direct Browser Tools for CORS-Open Scientific & Ocean APIs (Wave 2.5b)
 * + Opt-In Localhost Relay Fetcher (`web.fetchViaRelay`).
 *
 * All direct scientific APIs below send permissive CORS headers (`*`) and require
 * ZERO API keys and ZERO SHEL backend proxy:
 * - `web.searchPapers`: OpenAlex (`api.openalex.org`) with Crossref (`api.crossref.org`) fallback
 * - `web.lookupTopic`: Wikipedia REST Summary API (`en.wikipedia.org/api/rest_v1`)
 * - `web.readShelDoc`: SHEL's own GitHub raw scientific docs & source (`raw.githubusercontent.com/guillaume7/shel`)
 * - `web.fetchMarineConditions`: Open-Meteo Marine + Forecast APIs (live waves, SST, 10m wind + Coriolis f0)
 * - `web.fetchViaRelay`: Optional read-only localhost `shel-lab relay --allow-fetch` HTML/text reader
 */

import type { AiHandleDefinition, AiHandleResult } from '../../contracts';

export type FetchLike = typeof fetch;

export interface ScientificWebToolsOptions {
  fetchImpl?: FetchLike;
  defaultRelayUrl?: string;
}

const EARTH_OMEGA = 7.2921159e-5; // rad/s
const DEFAULT_RELAY_URL = 'http://127.0.0.1:8787';

/**
 * Reconstruct plain text from an OpenAlex `abstract_inverted_index` object.
 */
export function reconstructOpenAlexAbstract(
  inverted: Record<string, number[]> | null | undefined,
  maxChars = 320,
): string | null {
  if (!inverted || typeof inverted !== 'object') return null;
  let maxPos = -1;
  for (const positions of Object.values(inverted)) {
    if (!Array.isArray(positions)) continue;
    for (const pos of positions) {
      if (typeof pos === 'number' && pos > maxPos) maxPos = pos;
    }
  }
  if (maxPos < 0) return null;
  const words = new Array<string>(Math.min(maxPos + 1, 2000)).fill('');
  for (const [word, positions] of Object.entries(inverted)) {
    if (!Array.isArray(positions)) continue;
    for (const pos of positions) {
      if (typeof pos === 'number' && pos >= 0 && pos < words.length) {
        words[pos] = word;
      }
    }
  }
  const joined = words.filter(Boolean).join(' ').replace(/\s+/g, ' ').trim();
  if (!joined) return null;
  return joined.length > maxChars ? `${joined.slice(0, maxChars - 1)}…` : joined;
}

function truncateText(text: string, maxChars: number): string {
  const clean = text.trim();
  return clean.length > maxChars ? `${clean.slice(0, maxChars - 1)}…` : clean;
}

/**
 * Validate a relative path for `web.readShelDoc` to stay strictly inside SHEL docs/source.
 */
export function sanitizeShelRepoPath(rawPath: string): string | null {
  const cleaned = rawPath.trim().replace(/^\/+/, '');
  if (!cleaned || cleaned.includes('..') || cleaned.includes('\\') || /[\s?#]/.test(cleaned)) {
    return null;
  }
  const allowedPrefixes = ['README.md', 'docs/', 'skills/', 'src/', 'examples/'];
  if (!allowedPrefixes.some((p) => cleaned === p || cleaned.startsWith(p))) {
    return null;
  }
  return cleaned;
}

/**
 * Convert meteorological wind speed (m/s) & direction-from (deg clockwise from North)
 * into Cartesian zonal/meridional wind components `(uWind, vWind)` in m/s (blowing TOWARD).
 */
export function windSpeedDirToUv(speedMs: number, dirFromDeg: number): {
  uWind: number;
  vWind: number;
} {
  const rad = (dirFromDeg * Math.PI) / 180;
  return {
    uWind: Number((-speedMs * Math.sin(rad)).toFixed(3)),
    vWind: Number((-speedMs * Math.cos(rad)).toFixed(3)),
  };
}

/**
 * Create the 5 zero-fee scientific web handles registered on `window.__SHEL_LAB__`.
 */
export function createScientificWebHandles(
  options: ScientificWebToolsOptions = {},
): AiHandleDefinition[] {
  const fetchFn: FetchLike = options.fetchImpl ?? ((...args) => fetch(...args));
  const defaultRelayUrl = options.defaultRelayUrl ?? DEFAULT_RELAY_URL;

  const searchPapersHandle: AiHandleDefinition = {
    name: 'web.searchPapers',
    category: 'extension',
    description:
      'Search peer-reviewed oceanography, GFD, and numerical-methods papers via CORS-open OpenAlex (with Crossref fallback). Returns compact titles, authors, years, DOIs, citation counts, and short abstracts ready to cite or file into the Second Brain.',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        query: {
          type: 'string',
          description: 'Search query (e.g. "Flather 1976 tidal open boundary" or "Arakawa C-grid geostrophic adjustment").',
        },
        limit: {
          type: 'integer',
          description: 'Max papers to return (1..8, default 5).',
          minimum: 1,
          maximum: 8,
        },
        fromYear: {
          type: 'integer',
          description: 'Optional earliest publication year filter (e.g. 1960).',
          minimum: 1800,
          maximum: 2100,
        },
      },
      required: ['query'],
      additionalProperties: false,
    },
    async execute(args): Promise<AiHandleResult> {
      const query = typeof args.query === 'string' ? args.query.trim() : '';
      if (!query) return { ok: false, error: 'query must be a non-empty string.' };
      const limit = Math.max(1, Math.min(8, Number(args.limit ?? 5) || 5));
      const fromYear =
        typeof args.fromYear === 'number' && Number.isFinite(args.fromYear)
          ? Math.floor(args.fromYear)
          : undefined;

      // Primary: OpenAlex (CORS *, zero API key, includes citation counts & inverted-index abstracts)
      try {
        const params = new URLSearchParams({
          search: query,
          'per-page': String(limit),
          select:
            'id,doi,display_name,publication_year,cited_by_count,authorships,primary_location,open_access,abstract_inverted_index',
        });
        if (fromYear) {
          params.set('filter', `from_publication_date:${fromYear}-01-01`);
        }
        const res = await fetchFn(`https://api.openalex.org/works?${params.toString()}`, {
          headers: { Accept: 'application/json' },
        });
        if (res.ok) {
          const json = (await res.json()) as {
            results?: Array<{
              display_name?: string;
              publication_year?: number;
              doi?: string;
              cited_by_count?: number;
              authorships?: Array<{ author?: { display_name?: string } }>;
              primary_location?: { source?: { display_name?: string } };
              open_access?: { oa_url?: string };
              abstract_inverted_index?: Record<string, number[]>;
            }>;
          };
          const papers = (json.results ?? []).map((w) => ({
            title: w.display_name ?? 'Untitled',
            authors: (w.authorships ?? [])
              .slice(0, 4)
              .map((a) => a.author?.display_name)
              .filter(Boolean),
            year: w.publication_year ?? null,
            venue: w.primary_location?.source?.display_name ?? null,
            doi: w.doi ?? null,
            citedByCount: w.cited_by_count ?? 0,
            openAccessUrl: w.open_access?.oa_url ?? null,
            abstractSnippet: reconstructOpenAlexAbstract(w.abstract_inverted_index, 300),
          }));
          return {
            ok: true,
            data: { source: 'openalex', query, count: papers.length, papers },
          };
        }
      } catch {
        // Fall through to Crossref
      }

      // Fallback: Crossref (CORS *, zero API key)
      try {
        const params = new URLSearchParams({
          query,
          rows: String(limit),
        });
        if (fromYear) {
          params.set('filter', `from-pub-date:${fromYear}`);
        }
        const res = await fetchFn(`https://api.crossref.org/works?${params.toString()}`, {
          headers: { Accept: 'application/json' },
        });
        if (!res.ok) {
          return { ok: false, error: `Literature search failed (HTTP ${res.status}).` };
        }
        const json = (await res.json()) as {
          message?: {
            items?: Array<{
              title?: string[];
              DOI?: string;
              URL?: string;
              'is-referenced-by-count'?: number;
              'container-title'?: string[];
              author?: Array<{ given?: string; family?: string }>;
              issued?: { 'date-parts'?: number[][] };
              abstract?: string;
            }>;
          };
        };
        const papers = (json.message?.items ?? []).map((item) => ({
          title: item.title?.[0] ?? 'Untitled',
          authors: (item.author ?? [])
            .slice(0, 4)
            .map((a) => [a.given, a.family].filter(Boolean).join(' '))
            .filter(Boolean),
          year: item.issued?.['date-parts']?.[0]?.[0] ?? null,
          venue: item['container-title']?.[0] ?? null,
          doi: item.DOI ? `https://doi.org/${item.DOI}` : null,
          citedByCount: item['is-referenced-by-count'] ?? 0,
          openAccessUrl: item.URL ?? null,
          abstractSnippet: item.abstract
            ? truncateText(item.abstract.replace(/<[^>]+>/g, ' ').replace(/\s+/g, ' '), 300)
            : null,
        }));
        return {
          ok: true,
          data: { source: 'crossref', query, count: papers.length, papers },
        };
      } catch (err) {
        return {
          ok: false,
          error: `Literature search failed: ${err instanceof Error ? err.message : String(err)}`,
        };
      }
    },
  };

  const lookupTopicHandle: AiHandleDefinition = {
    name: 'web.lookupTopic',
    category: 'extension',
    description:
      'Look up a concise scientific or coastal geography summary via the CORS-open Wikipedia REST API (e.g. "Rossby radius of deformation", "Tagus Estuary", "Okubo-Weiss parameter").',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        topic: {
          type: 'string',
          description: 'Topic or geographic feature title to look up.',
        },
      },
      required: ['topic'],
      additionalProperties: false,
    },
    async execute(args): Promise<AiHandleResult> {
      const topic = typeof args.topic === 'string' ? args.topic.trim() : '';
      if (!topic) return { ok: false, error: 'topic must be a non-empty string.' };

      const fetchSummary = async (title: string) => {
        const slug = encodeURIComponent(title.replace(/\s+/g, '_'));
        const res = await fetchFn(
          `https://en.wikipedia.org/api/rest_v1/page/summary/${slug}`,
          { headers: { Accept: 'application/json' } },
        );
        if (!res.ok) return null;
        return (await res.json()) as {
          title?: string;
          description?: string;
          extract?: string;
          content_urls?: { desktop?: { page?: string } };
          type?: string;
        };
      };

      try {
        let summary = await fetchSummary(topic);
        if (!summary || summary.type === 'https://mediawiki.org/wiki/HyperSwitch/errors/not_found') {
          const searchRes = await fetchFn(
            `https://en.wikipedia.org/w/api.php?action=opensearch&search=${encodeURIComponent(topic)}&limit=1&namespace=0&format=json&origin=*`,
          );
          if (searchRes.ok) {
            const arr = (await searchRes.json()) as [string, string[]];
            const bestTitle = arr?.[1]?.[0];
            if (bestTitle) {
              summary = await fetchSummary(bestTitle);
            }
          }
        }
        if (!summary || !summary.extract) {
          return { ok: false, error: `No Wikipedia summary found for "${topic}".` };
        }
        return {
          ok: true,
          data: {
            source: 'wikipedia',
            title: summary.title ?? topic,
            description: summary.description ?? null,
            extract: truncateText(summary.extract, 1200),
            url: summary.content_urls?.desktop?.page ?? null,
          },
        };
      } catch (err) {
        return {
          ok: false,
          error: `Topic lookup failed: ${err instanceof Error ? err.message : String(err)}`,
        };
      }
    },
  };

  const readShelDocHandle: AiHandleDefinition = {
    name: 'web.readShelDoc',
    category: 'extension',
    description:
      'Read SHEL repository documentation or reference code directly from GitHub (`raw.githubusercontent.com/guillaume7/shel/master/...`), such as `docs/markdown/swe-part1.md`, `docs/markdown/swe-part2.md`, `docs/markdown/swe-part3.md`, `docs/USER_GUIDE.md`, or `README.md`.',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        path: {
          type: 'string',
          description: 'Repo-relative path (must start with README.md, docs/, skills/, src/, or examples/).',
        },
        offset: {
          type: 'integer',
          description: 'Optional character offset (default 0).',
          minimum: 0,
        },
        maxChars: {
          type: 'integer',
          description: 'Maximum characters to return (200..8000, default 3500).',
          minimum: 200,
          maximum: 8000,
        },
      },
      required: ['path'],
      additionalProperties: false,
    },
    async execute(args): Promise<AiHandleResult> {
      const rawPath = typeof args.path === 'string' ? args.path : '';
      const safePath = sanitizeShelRepoPath(rawPath);
      if (!safePath) {
        return {
          ok: false,
          error:
            'Invalid path. Must be a clean repo-relative path starting with README.md, docs/, skills/, src/, or examples/.',
        };
      }
      const offset = Math.max(0, Math.floor(Number(args.offset ?? 0) || 0));
      const maxChars = Math.max(200, Math.min(8000, Math.floor(Number(args.maxChars ?? 3500) || 3500)));
      const url = `https://raw.githubusercontent.com/guillaume7/shel/master/${safePath}`;

      try {
        const res = await fetchFn(url);
        if (!res.ok) {
          return { ok: false, error: `Could not fetch ${safePath} (HTTP ${res.status}).` };
        }
        const fullText = await res.text();
        const slice = fullText.slice(offset, offset + maxChars);
        return {
          ok: true,
          data: {
            source: 'github-raw',
            path: safePath,
            url,
            totalChars: fullText.length,
            offset,
            returnedChars: slice.length,
            hasMore: offset + slice.length < fullText.length,
            content: slice,
          },
        };
      } catch (err) {
        return {
          ok: false,
          error: `Failed to read SHEL repo file: ${err instanceof Error ? err.message : String(err)}`,
        };
      }
    },
  };

  const fetchMarineConditionsHandle: AiHandleDefinition = {
    name: 'web.fetchMarineConditions',
    category: 'extension',
    description:
      'Fetch live coastal ocean & 10m wind forcing for any (latitude, longitude) via free CORS-open Open-Meteo Marine + Weather APIs. Returns wave height/period, SST, Cartesian (uWind, vWind) in m/s, and exact local Coriolis f0 = 2Ω sin(lat) ready to plug into `scenario.patch`!',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        latitude: {
          type: 'number',
          description: 'Latitude in decimal degrees (-90..90, e.g. 38.68 for Lisbon/Tagus).',
          minimum: -90,
          maximum: 90,
        },
        longitude: {
          type: 'number',
          description: 'Longitude in decimal degrees (-180..180, e.g. -9.35 for Lisbon/Tagus).',
          minimum: -180,
          maximum: 180,
        },
      },
      required: ['latitude', 'longitude'],
      additionalProperties: false,
    },
    async execute(args): Promise<AiHandleResult> {
      const lat = Number(args.latitude);
      const lon = Number(args.longitude);
      if (!Number.isFinite(lat) || lat < -90 || lat > 90 || !Number.isFinite(lon) || lon < -180 || lon > 180) {
        return { ok: false, error: 'latitude (-90..90) and longitude (-180..180) must be finite numbers.' };
      }

      const f0 = 2 * EARTH_OMEGA * Math.sin((lat * Math.PI) / 180);
      const beta = (2 * EARTH_OMEGA * Math.cos((lat * Math.PI) / 180)) / 6_371_000;

      const marineUrl = `https://marine-api.open-meteo.com/v1/marine?latitude=${lat}&longitude=${lon}&current=wave_height,wave_direction,wave_period,sea_surface_temperature`;
      const windUrl = `https://api.open-meteo.com/v1/forecast?latitude=${lat}&longitude=${lon}&current=wind_speed_10m,wind_direction_10m&wind_speed_unit=ms`;

      try {
        const [marineRes, windRes] = await Promise.all([
          fetchFn(marineUrl).catch(() => null),
          fetchFn(windUrl).catch(() => null),
        ]);

        const marineJson =
          marineRes && marineRes.ok
            ? ((await marineRes.json()) as {
                current?: {
                  time?: string;
                  wave_height?: number;
                  wave_direction?: number;
                  wave_period?: number;
                  sea_surface_temperature?: number;
                };
              })
            : null;

        const windJson =
          windRes && windRes.ok
            ? ((await windRes.json()) as {
                current?: {
                  time?: string;
                  wind_speed_10m?: number;
                  wind_direction_10m?: number;
                };
              })
            : null;

        if (!marineJson?.current && !windJson?.current) {
          return {
            ok: false,
            error: 'Open-Meteo Marine and Weather APIs returned no data for those coordinates.',
          };
        }

        const windSpeedMs = windJson?.current?.wind_speed_10m ?? null;
        const windDirDeg = windJson?.current?.wind_direction_10m ?? null;
        const windUv =
          windSpeedMs !== null && windDirDeg !== null
            ? windSpeedDirToUv(windSpeedMs, windDirDeg)
            : null;

        return {
          ok: true,
          data: {
            source: 'open-meteo',
            latitude: lat,
            longitude: lon,
            coriolis: {
              f0: Number(f0.toExponential(4)),
              beta: Number(beta.toExponential(4)),
              latitudeDeg: lat,
            },
            marine: marineJson?.current
              ? {
                  time: marineJson.current.time ?? null,
                  waveHeightM: marineJson.current.wave_height ?? null,
                  wavePeriodSec: marineJson.current.wave_period ?? null,
                  waveDirectionDeg: marineJson.current.wave_direction ?? null,
                  seaSurfaceTempC: marineJson.current.sea_surface_temperature ?? null,
                }
              : null,
            wind10m: windJson?.current
              ? {
                  time: windJson.current.time ?? null,
                  speedMs: windSpeedMs,
                  directionFromDeg: windDirDeg,
                  uWind: windUv?.uWind ?? null,
                  vWind: windUv?.vWind ?? null,
                }
              : null,
            suggestedShelPatch: {
              physics: {
                coriolis: { enabled: true, mode: 'f_plane', f0, latitudeDeg: lat },
                ...(windUv
                  ? { wind: { enabled: true, uWind: windUv.uWind, vWind: windUv.vWind } }
                  : {}),
              },
            },
          },
        };
      } catch (err) {
        return {
          ok: false,
          error: `Marine conditions fetch failed: ${err instanceof Error ? err.message : String(err)}`,
        };
      }
    },
  };

  const fetchViaRelayHandle: AiHandleDefinition = {
    name: 'web.fetchViaRelay',
    category: 'extension',
    description:
      'Fetch and extract clean text from an arbitrary public HTTPS URL (e.g. arXiv page, course lecture notes, oceanographic dataset docs) using the user’s optional local `shel-lab relay --allow-fetch` companion running on 127.0.0.1.',
    mutatesState: false,
    parameters: {
      type: 'object',
      properties: {
        url: {
          type: 'string',
          description: 'Public HTTPS URL to read via the local shel-lab relay.',
        },
        relayUrl: {
          type: 'string',
          description: 'Localhost relay base URL (default "http://127.0.0.1:8787").',
        },
        maxChars: {
          type: 'integer',
          description: 'Max extracted text characters to return (200..8000, default 4000).',
          minimum: 200,
          maximum: 8000,
        },
      },
      required: ['url'],
      additionalProperties: false,
    },
    async execute(args): Promise<AiHandleResult> {
      const targetUrl = typeof args.url === 'string' ? args.url.trim() : '';
      if (!targetUrl.startsWith('https://')) {
        return { ok: false, error: 'url must be a public https:// URL.' };
      }
      const relayBase =
        typeof args.relayUrl === 'string' && args.relayUrl.trim()
          ? args.relayUrl.trim().replace(/\/+$/, '')
          : defaultRelayUrl;

      // Enforce localhost-only relay target from browser side too
      try {
        const parsedRelay = new URL(relayBase);
        if (parsedRelay.hostname !== '127.0.0.1' && parsedRelay.hostname !== 'localhost') {
          return {
            ok: false,
            error: 'relayUrl must point to localhost / 127.0.0.1 for security.',
          };
        }
      } catch {
        return { ok: false, error: 'Invalid relayUrl.' };
      }

      const maxChars = Math.max(200, Math.min(8000, Math.floor(Number(args.maxChars ?? 4000) || 4000)));
      const endpoint = `${relayBase}/fetch?url=${encodeURIComponent(targetUrl)}&maxChars=${maxChars}`;

      try {
        const res = await fetchFn(endpoint, { headers: { Accept: 'application/json' } });
        const body = (await res.json().catch(() => null)) as {
          ok?: boolean;
          error?: string;
          url?: string;
          title?: string;
          contentType?: string;
          text?: string;
          truncated?: boolean;
        } | null;

        if (!res.ok || !body?.ok) {
          return {
            ok: false,
            error:
              body?.error ??
              `Local relay returned HTTP ${res.status}. Start with: node tools/shel-lab-cli/bin/shel-lab.mjs relay --port 8787 --allow-fetch`,
          };
        }
        return {
          ok: true,
          data: {
            source: 'shel-lab-relay',
            url: body.url ?? targetUrl,
            title: body.title ?? null,
            contentType: body.contentType ?? null,
            truncated: Boolean(body.truncated),
            text: body.text ?? '',
          },
        };
      } catch {
        return {
          ok: false,
          error: `Could not reach local shel-lab relay at ${relayBase}. To enable arbitrary non-CORS URL reading locally, run: node tools/shel-lab-cli/bin/shel-lab.mjs relay --port 8787 --allow-fetch`,
        };
      }
    },
  };

  return [
    searchPapersHandle,
    lookupTopicHandle,
    readShelDocHandle,
    fetchMarineConditionsHandle,
    fetchViaRelayHandle,
  ];
}
