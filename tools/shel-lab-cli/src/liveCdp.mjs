/**
 * Raw Chrome DevTools Protocol (CDP) client over Node.js built-in HTTP `fetch` + `WebSocket`.
 * Zero Playwright or third-party dependencies required.
 * Connects to any running Chromium/Chrome tab with `--remote-debugging-port=9222`
 * and evaluates `window.__SHEL_LAB__` handles live.
 */

async function fetchCdpTargets(cdpUrl) {
  const base = String(cdpUrl || 'http://127.0.0.1:9222').replace(/\/$/, '');
  const listUrl = `${base}/json/list`;
  let res;
  try {
    res = await fetch(listUrl);
  } catch (err) {
    throw new Error(
      `Failed to connect to Chrome DevTools at ${listUrl}. Launch Chrome/Chromium with --remote-debugging-port=9222 first. (${err instanceof Error ? err.message : String(err)})`,
    );
  }
  if (!res.ok) {
    throw new Error(`CDP target listing failed with HTTP ${res.status} at ${listUrl}`);
  }
  const targets = await res.json();
  if (!Array.isArray(targets)) {
    throw new Error(`Unexpected CDP /json/list response from ${listUrl}`);
  }
  return targets;
}

export function pickShelTarget(targets, targetFilter) {
  const pages = targets.filter((t) => t && t.type === 'page' && t.webSocketDebuggerUrl);
  if (pages.length === 0) {
    throw new Error('No debuggable browser page targets found via CDP /json/list.');
  }
  if (targetFilter) {
    const needle = targetFilter.toLowerCase();
    const matched = pages.find(
      (t) =>
        String(t.url ?? '').toLowerCase().includes(needle) ||
        String(t.title ?? '').toLowerCase().includes(needle),
    );
    if (matched) return matched;
  }
  const shelTab = pages.find(
    (t) =>
      String(t.url ?? '').toLowerCase().includes('shel') ||
      String(t.title ?? '').toLowerCase().includes('shel'),
  );
  return shelTab ?? pages[0];
}

export async function cdpEvaluate({ wsUrl, expression, timeoutMs = 15000 }) {
  if (typeof WebSocket !== 'function') {
    throw new Error('Global WebSocket is unavailable; Node.js 22+ (or --experimental-websocket) is required.');
  }

  return new Promise((resolve, reject) => {
    const ws = new WebSocket(wsUrl);
    let settled = false;
    const reqId = 1;

    const timer = setTimeout(() => {
      if (!settled) {
        settled = true;
        try {
          ws.close();
        } catch {
          // ignore
        }
        reject(new Error(`CDP Runtime.evaluate timed out after ${timeoutMs} ms.`));
      }
    }, timeoutMs);

    const finish = (err, value) => {
      if (settled) return;
      settled = true;
      clearTimeout(timer);
      try {
        ws.close();
      } catch {
        // ignore
      }
      if (err) reject(err);
      else resolve(value);
    };

    ws.addEventListener('open', () => {
      ws.send(
        JSON.stringify({
          id: reqId,
          method: 'Runtime.evaluate',
          params: {
            expression,
            awaitPromise: true,
            returnByValue: true,
          },
        }),
      );
    });

    ws.addEventListener('message', (event) => {
      let msg;
      try {
        msg = JSON.parse(String(event.data));
      } catch {
        return;
      }
      if (msg.id !== reqId) return;

      if (msg.error) {
        finish(new Error(`CDP error (${msg.error.code}): ${msg.error.message}`));
        return;
      }

      const result = msg.result;
      if (result?.exceptionDetails) {
        const text =
          result.exceptionDetails.exception?.description ||
          result.exceptionDetails.text ||
          'Browser JS exception during Runtime.evaluate';
        finish(new Error(text));
        return;
      }

      finish(null, result?.result?.value);
    });

    ws.addEventListener('error', (event) => {
      finish(new Error(`CDP WebSocket error connecting to ${wsUrl}: ${event?.message ?? 'connection failed'}`));
    });

    ws.addEventListener('close', () => {
      if (!settled) {
        finish(new Error('CDP WebSocket closed before receiving evaluation response.'));
      }
    });
  });
}

export async function liveDescribe({ cdpUrl = 'http://127.0.0.1:9222', targetFilter, timeoutMs = 15000 }) {
  const targets = await fetchCdpTargets(cdpUrl);
  const target = pickShelTarget(targets, targetFilter);
  const expression = `(async () => {
    if (!window.__SHEL_LAB__) {
      return { ok: false, error: 'window.__SHEL_LAB__ is not mounted on this page (' + location.href + ')' };
    }
    return { ok: true, targetUrl: location.href, snapshot: window.__SHEL_LAB__.describe() };
  })()`;

  const result = await cdpEvaluate({
    wsUrl: target.webSocketDebuggerUrl,
    expression,
    timeoutMs,
  });
  return { target: { id: target.id, title: target.title, url: target.url }, result };
}

export async function liveInvoke({
  cdpUrl = 'http://127.0.0.1:9222',
  handle,
  args = {},
  targetFilter,
  timeoutMs = 30000,
}) {
  if (!handle || !String(handle).trim()) {
    throw new Error('Missing handle name for live invoke.');
  }
  const targets = await fetchCdpTargets(cdpUrl);
  const target = pickShelTarget(targets, targetFilter);

  const handleJson = JSON.stringify(String(handle));
  const argsJson = JSON.stringify(args ?? {});
  const expression = `(async () => {
    if (!window.__SHEL_LAB__) {
      return { ok: false, error: 'window.__SHEL_LAB__ is not mounted on this page (' + location.href + ')' };
    }
    return await window.__SHEL_LAB__.invoke(${handleJson}, ${argsJson});
  })()`;

  const result = await cdpEvaluate({
    wsUrl: target.webSocketDebuggerUrl,
    expression,
    timeoutMs,
  });
  return { target: { id: target.id, title: target.title, url: target.url }, result };
}
