/**
 * Zero-logging localhost-only (127.0.0.1) CORS relay for BYOK SHEL browser users.
 * Strictly allowlists known LLM provider hostnames and rejects all other targets with HTTP 403.
 * Never logs Authorization headers, API keys, or request/response bodies.
 */

import http from 'node:http';
import https from 'node:https';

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
 */
export function createRelayServer({ requestImpl = https.request } = {}) {
  const server = http.createServer((req, res) => {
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
        }),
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
export function startRelayServer({ port = 8787, requestImpl } = {}) {
  const server = createRelayServer({ requestImpl });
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
