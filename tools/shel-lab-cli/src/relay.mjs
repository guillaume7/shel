/**
 * Zero-logging localhost-only (127.0.0.1) CORS relay for BYOK SHEL browser users.
 * Strictly allowlists known LLM provider hostnames and rejects all other targets with HTTP 403.
 * Never logs Authorization headers, API keys, or request/response bodies.
 */

import http from 'node:http';
import https from 'node:https';
import dns from 'node:dns/promises';
import net from 'node:net';

/** Browser origins allowed to call the opt-in `/fetch` reader (defaults; extend via --allow-origin). */
export const DEFAULT_FETCH_ALLOWED_ORIGINS = Object.freeze([
  'http://127.0.0.1:4173',
  'http://localhost:4173',
  'http://127.0.0.1:5173',
  'http://localhost:5173',
  'https://guillaume7.github.io',
  'https://shel-wasm-lab.guillaume-riflet.workers.dev',
  'https://shel-wasm-lab-preview.guillaume-riflet.workers.dev',
]);

const FETCH_MAX_BYTES = 2 * 1024 * 1024; // 2 MB raw body cap
const FETCH_TIMEOUT_MS = 12000;
const FETCH_MAX_REDIRECTS = 3;

/**
 * Return true when an IP address is loopback, private, link-local, CGNAT, multicast or otherwise
 * non-public. Used to block SSRF into the user's local network from the `/fetch` reader.
 */
export function isPrivateOrReservedIp(ip) {
  if (!ip || typeof ip !== 'string') return true;
  let addr = ip.toLowerCase();
  if (addr.startsWith('::ffff:')) addr = addr.slice(7); // IPv4-mapped IPv6
  if (net.isIPv4(addr)) {
    const [a, b] = addr.split('.').map(Number);
    if (a === 0 || a === 10 || a === 127) return true;
    if (a === 169 && b === 254) return true;
    if (a === 172 && b >= 16 && b <= 31) return true;
    if (a === 192 && b === 168) return true;
    if (a === 100 && b >= 64 && b <= 127) return true; // CGNAT
    if (a >= 224) return true; // multicast & reserved
    return false;
  }
  if (net.isIPv6(addr)) {
    if (addr === '::' || addr === '::1') return true;
    if (addr.startsWith('fc') || addr.startsWith('fd')) return true; // unique local
    if (addr.startsWith('fe8') || addr.startsWith('fe9') || addr.startsWith('fea') || addr.startsWith('feb')) {
      return true; // link-local
    }
    if (addr.startsWith('ff')) return true; // multicast
    return false;
  }
  return true;
}

/**
 * Validate an arbitrary public URL for the opt-in `/fetch` reader.
 */
export async function validatePublicFetchUrl(rawUrl, { lookupImpl = dns.lookup } = {}) {
  let parsed;
  try {
    parsed = new URL(rawUrl);
  } catch {
    return { ok: false, status: 400, error: 'Invalid url.' };
  }
  if (parsed.protocol !== 'https:') {
    return { ok: false, status: 403, error: 'Only https:// URLs may be fetched.' };
  }
  if (parsed.username || parsed.password) {
    return { ok: false, status: 403, error: 'URLs with embedded credentials are blocked.' };
  }
  if (parsed.port && parsed.port !== '443') {
    return { ok: false, status: 403, error: `Blocked non-443 port "${parsed.port}".` };
  }
  const host = parsed.hostname.replace(/^\[|\]$/g, '').toLowerCase();
  if (host === 'localhost' || host.endsWith('.localhost') || host.endsWith('.local') || host.endsWith('.internal')) {
    return { ok: false, status: 403, error: `Blocked local hostname "${host}".` };
  }
  let addresses;
  try {
    addresses = net.isIP(host) ? [{ address: host }] : await lookupImpl(host, { all: true });
  } catch {
    return { ok: false, status: 502, error: `DNS lookup failed for "${host}".` };
  }
  if (!addresses.length || addresses.some((a) => isPrivateOrReservedIp(a.address))) {
    return { ok: false, status: 403, error: `Blocked host "${host}" resolving to a private/reserved address.` };
  }
  return { ok: true, url: parsed, address: addresses[0].address };
}

/**
 * Convert HTML into compact readable text (drops scripts/styles/nav, decodes common entities).
 */
export function htmlToReadableText(html) {
  const titleMatch = /<title[^>]*>([\s\S]*?)<\/title>/i.exec(html);
  const title = titleMatch ? decodeEntities(titleMatch[1]).replace(/\s+/g, ' ').trim() : null;
  let body = html
    .replace(/<!--[\s\S]*?-->/g, ' ')
    .replace(/<(script|style|noscript|svg|nav|footer|header|form|iframe)[^>]*>[\s\S]*?<\/\1>/gi, ' ')
    .replace(/<br\s*\/?>/gi, '\n')
    .replace(/<\/(p|div|h[1-6]|li|tr|section|article|pre|blockquote)>/gi, '\n')
    .replace(/<li[^>]*>/gi, '\n• ')
    .replace(/<[^>]+>/g, ' ');
  body = decodeEntities(body)
    .replace(/[ \t\f\v]+/g, ' ')
    .replace(/\n\s*\n\s*\n+/g, '\n\n')
    .trim();
  return { title, text: body };
}

function decodeEntities(s) {
  return s
    .replace(/&nbsp;/g, ' ')
    .replace(/&amp;/g, '&')
    .replace(/&lt;/g, '<')
    .replace(/&gt;/g, '>')
    .replace(/&quot;/g, '"')
    .replace(/&#39;|&apos;/g, "'")
    .replace(/&#(\d+);/g, (_, n) => {
      const code = Number(n);
      return Number.isFinite(code) && code > 0 && code < 0x110000 ? String.fromCodePoint(code) : ' ';
    });
}

/**
 * Perform a validated GET with manual redirect re-validation, timeout and size cap.
 */
async function fetchPublicText(targetUrl, { requestImpl, lookupImpl }) {
  let current = targetUrl;
  for (let hop = 0; hop <= FETCH_MAX_REDIRECTS; hop++) {
    const check = await validatePublicFetchUrl(current, { lookupImpl });
    if (!check.ok) return check;
    const url = check.url;
    const result = await new Promise((resolve) => {
      const req = requestImpl(
        {
          protocol: 'https:',
          hostname: url.hostname,
          port: 443,
          method: 'GET',
          path: `${url.pathname}${url.search}`,
          headers: {
            'user-agent': 'shel-lab-relay/1.0 (+https://github.com/guillaume7/shel)',
            accept: 'text/html,text/plain,text/markdown,application/json;q=0.9,*/*;q=0.5',
          },
          // Pin the connection to the validated public address (prevents DNS rebinding)
          lookup: (_host, _opts, cb) => cb(null, check.address, net.isIPv6(check.address) ? 6 : 4),
          servername: url.hostname,
        },
        (res) => {
          const status = res.statusCode ?? 502;
          if (status >= 300 && status < 400 && res.headers.location) {
            res.resume();
            resolve({ redirect: new URL(res.headers.location, url).toString() });
            return;
          }
          const chunks = [];
          let size = 0;
          let truncatedBytes = false;
          res.on('data', (chunk) => {
            if (size + chunk.length > FETCH_MAX_BYTES) {
              truncatedBytes = true;
              chunks.push(chunk.subarray(0, Math.max(0, FETCH_MAX_BYTES - size)));
              size = FETCH_MAX_BYTES;
              res.destroy();
              return;
            }
            size += chunk.length;
            chunks.push(chunk);
          });
          const finish = () =>
            resolve({
              status,
              contentType: String(res.headers['content-type'] ?? ''),
              body: Buffer.concat(chunks).toString('utf8'),
              truncatedBytes,
              finalUrl: url.toString(),
            });
          res.on('end', finish);
          res.on('close', finish);
          res.on('error', () => resolve({ error: 'Upstream stream error.' }));
        },
      );
      req.setTimeout(FETCH_TIMEOUT_MS, () => {
        req.destroy();
        resolve({ error: `Upstream timed out after ${FETCH_TIMEOUT_MS} ms.` });
      });
      req.on('error', (err) => resolve({ error: `Upstream request failed: ${err.message}` }));
      req.end();
    });

    if (result.redirect) {
      current = result.redirect;
      continue;
    }
    if (result.error) return { ok: false, status: 502, error: result.error };
    return { ok: true, ...result };
  }
  return { ok: false, status: 508, error: `Too many redirects (> ${FETCH_MAX_REDIRECTS}).` };
}

export const ALLOWLISTED_HOSTS = Object.freeze(
  new Set([
    'models.github.ai',
    'api.githubcopilot.com',
    'api.openai.com',
    'api.anthropic.com',
    'generativelanguage.googleapis.com',
  ]),
);

const HOP_BY_HOP_HEADERS = new Set([
  'connection',
  'keep-alive',
  'proxy-authenticate',
  'proxy-authorization',
  'te',
  'trailers',
  'transfer-encoding',
  'upgrade',
  'host',
  'origin',
  'referer',
  'x-shel-target-url',
]);

/**
 * Parse and validate an upstream target URL from an incoming relay request.
 * Supports:
 *   1. `X-Shel-Target-Url: https://models.github.ai/...`
 *   2. `/?target=https://models.github.ai/...`
 *   3. `/https://models.github.ai/...`
 *   4. `/models.github.ai/...` (defaults to https://)
 */
export function resolveTargetUrl(req) {
  const headerTarget = req.headers['x-shel-target-url'];
  let rawTarget = '';

  if (typeof headerTarget === 'string' && headerTarget.trim()) {
    rawTarget = headerTarget.trim();
  } else {
    const reqUrl = new URL(req.url || '/', 'http://127.0.0.1');
    const queryTarget = reqUrl.searchParams.get('target');
    if (queryTarget && queryTarget.trim()) {
      rawTarget = queryTarget.trim();
    } else {
      const strippedPath = (req.url || '/').replace(/^\/+/, '');
      if (strippedPath.startsWith('https://') || strippedPath.startsWith('http://')) {
        rawTarget = strippedPath;
      } else if (strippedPath.length > 0 && strippedPath !== 'health') {
        rawTarget = `https://${strippedPath}`;
      }
    }
  }

  if (!rawTarget) {
    return { ok: false, status: 400, error: 'Missing upstream target URL.' };
  }

  let parsed;
  try {
    parsed = new URL(rawTarget);
  } catch {
    return { ok: false, status: 403, error: 'Invalid upstream target URL.' };
  }

  if (parsed.protocol !== 'https:') {
    return {
      ok: false,
      status: 403,
      error: `Blocked protocol "${parsed.protocol}". Only HTTPS requests to allowlisted AI providers are permitted.`,
    };
  }

  if (parsed.username || parsed.password) {
    return { ok: false, status: 403, error: 'Blocked target URL containing embedded credentials.' };
  }

  if (parsed.port && parsed.port !== '443') {
    return { ok: false, status: 403, error: `Blocked non-443 port "${parsed.port}".` };
  }

  const host = parsed.hostname.toLowerCase();
  if (!ALLOWLISTED_HOSTS.has(host)) {
    return {
      ok: false,
      status: 403,
      error: `Blocked host "${host}". Allowed hosts: ${Array.from(ALLOWLISTED_HOSTS).join(', ')}.`,
    };
  }

  return { ok: true, url: parsed };
}

function buildCorsHeaders(req) {
  const reqOrigin = req.headers.origin;
  const reqHeaders = req.headers['access-control-request-headers'];
  return {
    'access-control-allow-origin': typeof reqOrigin === 'string' && reqOrigin ? reqOrigin : '*',
    'access-control-allow-methods': 'GET, POST, PUT, PATCH, DELETE, OPTIONS',
    'access-control-allow-headers':
      typeof reqHeaders === 'string' && reqHeaders
        ? reqHeaders
        : 'Authorization, Content-Type, X-Api-Key, X-Shel-Target-Url, anthropic-version, anthropic-dangerous-direct-browser-access',
    'access-control-max-age': '86400',
    vary: 'Origin',
  };
}

/**
 * Create a zero-logging localhost-only HTTP CORS relay server.
 *
 * Options:
 * - `allowFetch` (default false): enables the read-only `GET /fetch?url=...` public-page text reader.
 * - `allowedOrigins`: browser origins permitted to call `/fetch` (defaults to SHEL lab origins).
 */
export function createRelayServer({
  requestImpl = https.request,
  allowFetch = false,
  allowedOrigins = DEFAULT_FETCH_ALLOWED_ORIGINS,
  lookupImpl = dns.lookup,
} = {}) {
  const originSet = new Set(allowedOrigins);
  const server = http.createServer(async (req, res) => {
    const cors = buildCorsHeaders(req);

    // Health endpoint (no target required)
    if (req.method === 'GET' && (req.url === '/health' || req.url === '/')) {
      res.writeHead(200, {
        ...cors,
        'content-type': 'application/json; charset=utf-8',
        'cache-control': 'no-store',
      });
      res.end(
        JSON.stringify({
          ok: true,
          service: 'shel-lab-relay',
          logging: 'disabled',
          allowlistedHosts: Array.from(ALLOWLISTED_HOSTS),
          fetchEnabled: allowFetch,
        }),
      );
      return;
    }

    // Opt-in read-only public page reader: GET /fetch?url=https://...&maxChars=4000
    const reqPath = new URL(req.url || '/', 'http://127.0.0.1');
    if (reqPath.pathname === '/fetch') {
      const origin = typeof req.headers.origin === 'string' ? req.headers.origin : '';
      const sendJson = (status, payload, extraHeaders = {}) => {
        res.writeHead(status, {
          'content-type': 'application/json; charset=utf-8',
          'cache-control': 'no-store',
          ...extraHeaders,
        });
        res.end(JSON.stringify(payload));
      };
      const fetchCors =
        origin && originSet.has(origin)
          ? {
              'access-control-allow-origin': origin,
              'access-control-allow-methods': 'GET, OPTIONS',
              'access-control-allow-headers': 'Accept, Content-Type',
              vary: 'Origin',
            }
          : {};

      if (!allowFetch) {
        sendJson(
          403,
          { ok: false, error: 'The /fetch reader is disabled. Restart with: shel-lab relay --allow-fetch' },
          fetchCors,
        );
        return;
      }
      // Browser callers must come from an allowed SHEL origin (non-browser CLI callers send no Origin)
      if (origin && !originSet.has(origin)) {
        sendJson(403, { ok: false, error: `Origin "${origin}" is not allowed to use /fetch.` });
        return;
      }
      if (req.method === 'OPTIONS') {
        res.writeHead(204, fetchCors);
        res.end();
        return;
      }
      if (req.method !== 'GET') {
        sendJson(405, { ok: false, error: 'Only GET is supported on /fetch.' }, fetchCors);
        return;
      }
      const target = reqPath.searchParams.get('url') ?? '';
      const maxChars = Math.max(
        200,
        Math.min(20000, Number.parseInt(reqPath.searchParams.get('maxChars') ?? '4000', 10) || 4000),
      );
      const out = await fetchPublicText(target, { requestImpl, lookupImpl });
      if (!out.ok) {
        sendJson(out.status ?? 502, { ok: false, error: out.error }, fetchCors);
        return;
      }
      const ct = out.contentType.toLowerCase();
      if (!/text\/|json|xml|markdown/.test(ct) && ct !== '') {
        sendJson(415, { ok: false, error: `Unsupported content-type "${out.contentType}" (text/HTML/JSON only).` }, fetchCors);
        return;
      }
      const { title, text } = ct.includes('html') ? htmlToReadableText(out.body) : { title: null, text: out.body.trim() };
      const truncated = out.truncatedBytes || text.length > maxChars;
      sendJson(
        out.status >= 400 ? 502 : 200,
        {
          ok: out.status < 400,
          error: out.status >= 400 ? `Upstream returned HTTP ${out.status}.` : undefined,
          url: out.finalUrl,
          title,
          contentType: out.contentType,
          truncated,
          text: text.slice(0, maxChars),
        },
        fetchCors,
      );
      return;
    }

    const resolved = resolveTargetUrl(req);
    if (!resolved.ok) {
      res.writeHead(resolved.status, {
        ...cors,
        'content-type': 'application/json; charset=utf-8',
        'cache-control': 'no-store',
      });
      res.end(JSON.stringify({ ok: false, error: resolved.error }));
      return;
    }

    if (req.method === 'OPTIONS') {
      res.writeHead(204, cors);
      res.end();
      return;
    }

    const targetUrl = resolved.url;
    const forwardHeaders = {};
    for (const [key, val] of Object.entries(req.headers)) {
      const lower = key.toLowerCase();
      if (HOP_BY_HOP_HEADERS.has(lower) || val === undefined) continue;
      forwardHeaders[key] = val;
    }
    forwardHeaders.host = targetUrl.host;

    const upstreamReq = requestImpl(
      {
        protocol: 'https:',
        hostname: targetUrl.hostname,
        port: 443,
        method: req.method,
        path: `${targetUrl.pathname}${targetUrl.search}`,
        headers: forwardHeaders,
      },
      (upstreamRes) => {
        const responseHeaders = {};
        for (const [key, val] of Object.entries(upstreamRes.headers)) {
          const lower = key.toLowerCase();
          if (lower.startsWith('access-control-') || lower === 'transfer-encoding' || val === undefined) {
            continue;
          }
          responseHeaders[key] = val;
        }
        res.writeHead(upstreamRes.statusCode ?? 502, {
          ...responseHeaders,
          ...cors,
        });
        upstreamRes.pipe(res);
      },
    );

    upstreamReq.on('error', (err) => {
      if (!res.headersSent) {
        res.writeHead(502, {
          ...cors,
          'content-type': 'application/json; charset=utf-8',
        });
      }
      res.end(
        JSON.stringify({
          ok: false,
          error: `Upstream request failed: ${err instanceof Error ? err.message : String(err)}`,
        }),
      );
    });

    req.pipe(upstreamReq);
  });

  return server;
}

/**
 * Start the relay server strictly bound to `127.0.0.1`.
 */
export function startRelayServer({ port = 8787, requestImpl, allowFetch = false, allowedOrigins, lookupImpl } = {}) {
  const server = createRelayServer({
    ...(requestImpl ? { requestImpl } : {}),
    ...(lookupImpl ? { lookupImpl } : {}),
    ...(allowedOrigins ? { allowedOrigins } : {}),
    allowFetch,
  });
  return new Promise((resolve, reject) => {
    server.once('error', reject);
    server.listen(port, '127.0.0.1', () => {
      server.off('error', reject);
      const addr = server.address();
      resolve({
        server,
        host: '127.0.0.1',
        port: typeof addr === 'object' && addr ? addr.port : port,
      });
    });
  });
}
