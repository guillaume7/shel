/**
 * Privacy-friendly PostHog reading telemetry for SHEL Official Scientific Documentation.
 *
 * - Zero PII, zero external CDN dependencies (posts directly to PostHog /capture/ via sendBeacon/fetch).
 * - Automatically honors SHEL Web Lab's `shel-wasm-lab:analytics-opt-out` preference and reuses the
 *   same anonymous PostHog distinct_id when hosted on the same origin.
 * - Detects genuine page reads (including partial reads) by combining active visible dwell time
 *   with maximum scroll depth, and supports MkDocs Material `navigation.instant` SPA transitions.
 *
 * Stamped at build time by `docs/scientific/build_docs.sh` via:
 *   - VITE_POSTHOG_KEY  -> __SHEL_POSTHOG_KEY__
 *   - VITE_POSTHOG_HOST -> __SHEL_POSTHOG_HOST__
 */
(function () {
  var API_KEY = '__SHEL_POSTHOG_KEY__';
  var API_HOST = '__SHEL_POSTHOG_HOST__';

  if (!API_KEY || API_KEY.indexOf('__SHEL_') === 0) return;
  if (!API_HOST || API_HOST.indexOf('__SHEL_') === 0) {
    API_HOST = 'https://eu.i.posthog.com';
  }
  API_HOST = API_HOST.replace(/\/+$/, '');

  var OPT_OUT_KEY = 'shel-wasm-lab:analytics-opt-out';
  var DOCS_ID_KEY = 'shel-docs:distinct-id';

  function isOptedOut() {
    try {
      return window.localStorage.getItem(OPT_OUT_KEY) === '1';
    } catch (_e) {
      return false;
    }
  }

  function detectSite(hostname) {
    var host = (hostname || window.location.hostname || '').trim().toLowerCase();
    if (!host) return 'unknown';
    if (
      host === 'localhost' ||
      host === '127.0.0.1' ||
      host === '[::1]' ||
      host === '::1' ||
      host.slice(-6) === '.local'
    ) {
      return 'localhost';
    }
    if (host.slice(-12) === '.workers.dev' || host.slice(-10) === '.pages.dev') {
      return 'cloudflare';
    }
    if (host.slice(-10) === '.github.io') {
      return 'github';
    }
    return 'unknown';
  }

  function randomUuid() {
    if (typeof crypto !== 'undefined' && typeof crypto.randomUUID === 'function') {
      return crypto.randomUUID();
    }
    return 'shel-doc-' + Math.random().toString(36).slice(2) + '-' + Date.now().toString(36);
  }

  function getDistinctId() {
    try {
      // Reuse SHEL Web Lab's anonymous PostHog distinct_id when on the same origin
      var phKey = 'ph_' + API_KEY + '_posthog';
      var rawPh = window.localStorage.getItem(phKey);
      if (rawPh) {
        var parsed = JSON.parse(rawPh);
        if (parsed && typeof parsed.distinct_id === 'string' && parsed.distinct_id.length > 0) {
          return parsed.distinct_id;
        }
      }
      var existing = window.localStorage.getItem(DOCS_ID_KEY);
      if (existing) return existing;
      var created = randomUuid();
      window.localStorage.setItem(DOCS_ID_KEY, created);
      return created;
    } catch (_e) {
      return randomUuid();
    }
  }

  function parseDocRoute(pathname) {
    var p = (pathname || window.location.pathname || '/').replace(/\/index\.html$/i, '/');
    var match = p.match(/\/docs\/([^/]+)\/?(.*)$/i);
    var version = match ? match[1] : 'unknown';
    var rel = match ? match[2] : p.replace(/^\/+/, '');
    rel = rel.replace(/^\/+|\/+$/g, '');
    var pagePath = rel || 'index';
    var chapter = pagePath.split('/')[0] || 'index';
    return {
      doc_version: version,
      doc_page_path: pagePath,
      doc_chapter: chapter,
    };
  }

  function getPageTitle() {
    var h1 = document.querySelector('article h1, .md-content h1, h1');
    if (h1 && h1.textContent) {
      return h1.textContent.replace(/¶/g, '').trim();
    }
    return (document.title || '').trim();
  }

  function computeScrollPct() {
    var docEl = document.documentElement;
    var body = document.body;
    var scrollTop = window.pageYOffset || docEl.scrollTop || (body ? body.scrollTop : 0) || 0;
    var viewH = window.innerHeight || docEl.clientHeight || 0;
    var scrollH = Math.max(
      docEl.scrollHeight || 0,
      body ? body.scrollHeight : 0,
      viewH,
    );
    if (scrollH <= viewH + 40) return 100;
    var pct = Math.round(((scrollTop + viewH) / scrollH) * 100);
    return Math.max(0, Math.min(100, pct));
  }

  function classifyReadTier(activeSec, maxScrollPct, isShortPage) {
    if (maxScrollPct >= 80 && (activeSec >= 15 || (isShortPage && activeSec >= 10))) {
      return 'complete';
    }
    if ((activeSec >= 25 && maxScrollPct >= 50) || activeSec >= 60) {
      return 'substantial';
    }
    if (activeSec >= 8 || (maxScrollPct >= 25 && activeSec >= 3)) {
      return 'partial';
    }
    return 'bounce';
  }

  function sendPostHogEvent(eventName, props) {
    if (isOptedOut()) return;
    var payload = JSON.stringify({
      api_key: API_KEY,
      event: eventName,
      distinct_id: getDistinctId(),
      properties: Object.assign(
        {
          app: 'shel-scientific-docs',
          site: detectSite(),
          $current_url: window.location.href,
          $pathname: window.location.pathname,
          $host: window.location.host,
          $referrer: document.referrer || undefined,
        },
        props,
      ),
      timestamp: new Date().toISOString(),
    });

    var url = API_HOST + '/capture/';
    try {
      if (typeof navigator !== 'undefined' && typeof navigator.sendBeacon === 'function') {
        var blob = new Blob([payload], { type: 'text/plain;charset=UTF-8' });
        if (navigator.sendBeacon(url, blob)) return;
      }
      if (typeof fetch === 'function') {
        fetch(url, {
          method: 'POST',
          headers: { 'Content-Type': 'application/json' },
          body: payload,
          keepalive: true,
        }).catch(function () {});
      }
    } catch (_e) {
      // Telemetry must never disrupt documentation rendering
    }
  }

  var state = null;
  var ticker = null;

  function isCurrentPageShort() {
    var docEl = document.documentElement;
    var viewH = window.innerHeight || docEl.clientHeight || 0;
    var scrollH = Math.max(docEl.scrollHeight || 0, document.body ? document.body.scrollHeight : 0);
    return scrollH <= viewH * 1.15;
  }

  function updateEngagement() {
    if (!state) return;
    var now = Date.now();
    if (document.visibilityState === 'visible') {
      state.activeMs += Math.min(2000, Math.max(0, now - state.lastTick));
    }
    state.lastTick = now;

    var scrollPct = computeScrollPct();
    if (scrollPct > state.maxScrollPct) state.maxScrollPct = scrollPct;

    var activeSec = Math.round(state.activeMs / 1000);
    var tier = classifyReadTier(activeSec, state.maxScrollPct, state.isShortPage);

    if (!state.readEmitted && tier !== 'bounce') {
      state.readEmitted = true;
      sendPostHogEvent('doc_page_read', {
        doc_version: state.route.doc_version,
        doc_page_path: state.route.doc_page_path,
        doc_chapter: state.route.doc_chapter,
        doc_page_title: state.title,
        read_tier: tier,
        max_scroll_pct: state.maxScrollPct,
        active_read_sec: activeSec,
      });
    }
  }

  function flushSummary(reason) {
    if (!state || state.summarySent) return;
    updateEngagement();
    var activeSec = Math.round(state.activeMs / 1000);
    var tier = classifyReadTier(activeSec, state.maxScrollPct, state.isShortPage);
    if (tier === 'bounce') return;
    state.summarySent = true;
    sendPostHogEvent('doc_page_read_summary', {
      doc_version: state.route.doc_version,
      doc_page_path: state.route.doc_page_path,
      doc_chapter: state.route.doc_chapter,
      doc_page_title: state.title,
      read_tier: tier,
      max_scroll_pct: state.maxScrollPct,
      active_read_sec: activeSec,
      end_reason: reason,
    });
  }

  function startPageTracking() {
    if (state) {
      flushSummary('route_change');
    }
    state = {
      route: parseDocRoute(window.location.pathname),
      title: getPageTitle(),
      activeMs: 0,
      lastTick: Date.now(),
      maxScrollPct: computeScrollPct(),
      isShortPage: isCurrentPageShort(),
      readEmitted: false,
      summarySent: false,
    };
    if (!ticker) {
      ticker = window.setInterval(updateEngagement, 1000);
    }
  }

  window.addEventListener('scroll', updateEngagement, { passive: true });
  document.addEventListener('visibilitychange', function () {
    if (!state) return;
    if (document.visibilityState === 'hidden') {
      updateEngagement();
      if (state.readEmitted) {
        flushSummary('tab_hidden');
      }
    } else {
      state.lastTick = Date.now();
    }
  });
  window.addEventListener('pagehide', function () {
    flushSummary('pagehide');
  });

  // Hook MkDocs Material `navigation.instant` observable if present, else standard load
  if (typeof window.document$ !== 'undefined' && typeof window.document$.subscribe === 'function') {
    window.document$.subscribe(function () {
      startPageTracking();
    });
  } else if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', startPageTracking);
  } else {
    startPageTracking();
  }
})();
