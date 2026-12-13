import { describe, it, before, after } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import http from 'node:http';
import crypto from 'node:crypto';
import { PassThrough } from 'node:stream';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

import {
  ALLOWLISTED_HOSTS,
  createStoredZip,
  decodeScenarioFromUrlToken,
  encodeScenarioToUrlToken,
  liveDescribe,
  liveInvoke,
  startRelayServer,
} from '../src/index.mjs';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const CLI_BIN = path.resolve(__dirname, '../bin/shel-lab.mjs');
const REPO_ROOT = path.resolve(__dirname, '../../..');

function runCliProc(args, { expectFail = false } = {}) {
  try {
    const stdout = execFileSync(process.execPath, [CLI_BIN, ...args], {
      encoding: 'utf8',
      stdio: ['ignore', 'pipe', 'pipe'],
    });
    if (expectFail) {
      assert.fail(`Expected CLI to exit non-zero for args: ${args.join(' ')}`);
    }
    return { exitCode: 0, stdout, stderr: '' };
  } catch (err) {
    if (!expectFail) {
      throw new Error(
        `CLI failed unexpectedly (exit ${err.status}) for [${args.join(' ')}]:\nSTDOUT:\n${err.stdout}\nSTDERR:\n${err.stderr}`,
      );
    }
    return {
      exitCode: err.status ?? 1,
      stdout: String(err.stdout ?? ''),
      stderr: String(err.stderr ?? ''),
    };
  }
}

describe('shel-lab CLI & Portable AI Skill', () => {
  let tmpDir;

  before(() => {
    tmpDir = fs.mkdtempSync(path.join(os.tmpdir(), 'shel-lab-cli-test-'));
  });

  after(() => {
    if (tmpDir && fs.existsSync(tmpDir)) {
      fs.rmSync(tmpDir, { recursive: true, force: true });
    }
  });

  it('presets --json returns all 8 curated SHEL presets with safe CFL', () => {
    const { stdout } = runCliProc(['presets', '--json']);
    const presets = JSON.parse(stdout);
    assert.equal(Array.isArray(presets), true);
    assert.equal(presets.length, 8);

    const codes = new Set(presets.map((p) => p.code));
    for (const expected of ['IC-G', 'IC-B', 'C-SU', 'T-FT', 'WAKE', 'RUNUP', 'TIDE', 'DAM']) {
      assert.ok(codes.has(expected), `Missing preset code ${expected}`);
    }
    for (const p of presets) {
      assert.equal(p.status, 'safe', `Preset ${p.id} should be safe`);
      assert.ok(p.cMax > 0);
      assert.ok(p.cfl > 0 && p.cfl < 0.7);
    }
  });

  it('init, patch, and validate pass dt=2s and reject unstable dt=500s', () => {
    const scenarioPath = path.join(tmpDir, 'icb.json');
    runCliProc(['init', '--preset', 'ic-b-gaussian-wave', '--out', scenarioPath]);
    assert.ok(fs.existsSync(scenarioPath));

    const validOut = runCliProc(['validate', '--in', scenarioPath, '--json']);
    const validMetrics = JSON.parse(validOut.stdout);
    assert.equal(validMetrics.ok, true);
    assert.equal(validMetrics.unstable, false);
    assert.equal(validMetrics.status, 'safe');
    assert.ok(validMetrics.c_max > 30 && validMetrics.c_max < 40);
    assert.ok(validMetrics.cfl < 0.1);
    assert.ok(validMetrics.suggestedSafeDt > 0);
    assert.ok(validMetrics.R_d > 100000);
    assert.equal(typeof validMetrics.Pe_num, 'number');

    const unstablePath = path.join(tmpDir, 'icb-unstable.json');
    runCliProc([
      'patch',
      '--in',
      scenarioPath,
      '--set',
      'time.dt=500',
      '--set',
      'physics.coriolis.f0=1e-4',
      '--out',
      unstablePath,
    ]);

    const badOut = runCliProc(['validate', '--in', unstablePath, '--json'], { expectFail: true });
    assert.notEqual(badOut.exitCode, 0);
    const badMetrics = JSON.parse(badOut.stdout);
    assert.equal(badMetrics.ok, false);
    assert.equal(badMetrics.unstable, true);
    assert.equal(badMetrics.status, 'danger');
    assert.ok(badMetrics.cfl >= 1.0);
  });

  it('share-url generates base64url #scenario= link that round-trips cleanly', () => {
    const scenarioPath = path.join(tmpDir, 'share-icb.json');
    runCliProc(['init', '--preset', 'IC-B', '--out', scenarioPath]);
    const original = JSON.parse(fs.readFileSync(scenarioPath, 'utf8'));

    const base = 'https://guillaume7.github.io/shel/';
    const { stdout } = runCliProc(['share-url', '--in', scenarioPath, '--base', base]);
    const url = stdout.trim();
    assert.ok(url.startsWith(`${base}#scenario=`));

    // Must match encodeScenarioToUrlToken exact byte output
    const direct = encodeScenarioToUrlToken(original);
    assert.equal(url, `${base}#scenario=${direct.token}`);

    // Round-trip decode
    const decoded = decodeScenarioFromUrlToken(url);
    assert.equal(decoded.ok, true);
    assert.deepEqual(decoded.scenario, original);
  });

  it('run executes 50 steps of IC-B against real Rust WASM and writes all artifacts with conserved volume', () => {
    const scenarioPath = path.join(tmpDir, 'run-icb.json');
    const outDir = path.join(tmpDir, 'out-icb');
    runCliProc(['init', '--preset', 'IC-B', '--out', scenarioPath]);

    const { stdout } = runCliProc([
      'run',
      '--in',
      scenarioPath,
      '--steps',
      '50',
      '--sample-every',
      '10',
      '--fields',
      'eta,speed,curl_t',
      '--out',
      outDir,
      '--json',
    ]);

    const summary = JSON.parse(stdout);
    assert.equal(summary.stepsCompleted, 50);
    assert.equal(summary.unstable, false);
    assert.ok(summary.stepsPerSec > 50);
    assert.ok(summary.conservation.totalVolumeRelDrift < 1e-12, `IC-B totalVolumeRelDrift=${summary.conservation.totalVolumeRelDrift}`);

    for (const file of [
      'scenario.json',
      'telemetry.csv',
      'eta_final.csv',
      'speed_final.csv',
      'curl_t_final.csv',
      'summary.json',
    ]) {
      const fullPath = path.join(outDir, file);
      assert.ok(fs.existsSync(fullPath), `Missing artifact ${file}`);
      assert.ok(fs.statSync(fullPath).size > 0, `Empty artifact ${file}`);
    }

    // Check telemetry.csv header and row count (step 0 + 5 batches = 6 rows + header = 7 lines)
    const telLines = fs.readFileSync(path.join(outDir, 'telemetry.csv'), 'utf8').trim().split('\n');
    assert.equal(telLines.length, 7);
    assert.ok(telLines[0].includes('totalEnergy'));
    assert.ok(telLines[0].includes('totalVolume'));

    // Check eta_final.csv dimensions (ny=64 rows, nx=64 cols)
    const etaRows = fs.readFileSync(path.join(outDir, 'eta_final.csv'), 'utf8').trim().split('\n');
    assert.equal(etaRows.length, 64);
    assert.equal(etaRows[0].split(',').length, 64);

    // Check shareUrl round-trip in summary.json
    const decoded = decodeScenarioFromUrlToken(summary.shareUrl);
    assert.equal(decoded.ok, true);
    assert.equal(decoded.scenario.id, 'ic-b-gaussian-wave');
  });

  it('run executes 50 steps of IC-G (open & closed-basin) against real Rust WASM with closed-basin volume drift < 1e-12', () => {
    const openIcgPath = path.join(tmpDir, 'icg-open.json');
    const openOutDir = path.join(tmpDir, 'out-icg-open');
    runCliProc(['init', '--preset', 'IC-G', '--out', openIcgPath]);

    const openRes = JSON.parse(
      runCliProc([
        'run',
        '--in',
        openIcgPath,
        '--steps',
        '50',
        '--sample-every',
        '10',
        '--fields',
        'eta',
        '--out',
        openOutDir,
        '--json',
      ]).stdout,
    );
    assert.equal(openRes.stepsCompleted, 50);
    assert.equal(openRes.unstable, false);
    assert.ok(fs.existsSync(path.join(openOutDir, 'eta_final.csv')));

    // Closed-basin IC-G: strict machine-precision volume conservation (< 1e-12)
    const closedIcgPath = path.join(tmpDir, 'icg-closed.json');
    const closedOutDir = path.join(tmpDir, 'out-icg-closed');
    runCliProc([
      'patch',
      '--in',
      openIcgPath,
      '--set',
      'boundaryConditions.sides.east.kind=closed_freeslip',
      '--set',
      'boundaryConditions.sides.west.kind=closed_freeslip',
      '--set',
      'boundaryConditions.sides.north.kind=closed_freeslip',
      '--set',
      'boundaryConditions.sides.south.kind=closed_freeslip',
      '--out',
      closedIcgPath,
    ]);

    const closedRes = JSON.parse(
      runCliProc([
        'run',
        '--in',
        closedIcgPath,
        '--steps',
        '50',
        '--sample-every',
        '10',
        '--fields',
        'eta',
        '--out',
        closedOutDir,
        '--json',
      ]).stdout,
    );
    assert.equal(closedRes.stepsCompleted, 50);
    assert.equal(closedRes.unstable, false);
    assert.ok(
      closedRes.conservation.volumeRelDrift < 1e-12,
      `Closed IC-G volumeRelDrift=${closedRes.conservation.volumeRelDrift}`,
    );
    assert.ok(
      closedRes.conservation.totalVolumeRelDrift < 1e-12,
      `Closed IC-G totalVolumeRelDrift=${closedRes.conservation.totalVolumeRelDrift}`,
    );
  });

  it('sweep runs viscosity parameter sweep and outputs comparison CSV/JSON showing monotonic energy decay', () => {
    const basePath = path.join(tmpDir, 'sweep-base.json');
    const sweepOut = path.join(tmpDir, 'sweep-out');
    runCliProc(['init', '--preset', 'IC-B', '--out', basePath]);
    runCliProc([
      'patch',
      '--in',
      basePath,
      '--set',
      'boundaryConditions.sides.north.kind=closed_freeslip',
      '--set',
      'boundaryConditions.sides.south.kind=closed_freeslip',
      '--set',
      'boundaryConditions.sides.east.kind=closed_freeslip',
      '--set',
      'boundaryConditions.sides.west.kind=closed_freeslip',
    ]);

    const { stdout } = runCliProc([
      'sweep',
      '--in',
      basePath,
      '--param',
      'physics.viscosity.nu',
      '--values',
      '50,500,5000',
      '--steps',
      '40',
      '--sample-every',
      '10',
      '--out',
      sweepOut,
      '--json',
    ]);

    const sweep = JSON.parse(stdout);
    assert.equal(sweep.results.length, 3);
    assert.ok(fs.existsSync(path.join(sweepOut, 'sweep_summary.csv')));
    assert.ok(fs.existsSync(path.join(sweepOut, 'sweep_summary.json')));

    for (const r of sweep.results) {
      assert.equal(r.unstable, false);
      assert.equal(r.stepsCompleted, 40);
      assert.ok(r.totalVolumeRelDrift < 1e-12);
    }
    // Higher horizontal viscosity dissipates more energy over the same 40 steps
    assert.ok(sweep.results[0].energyFinal > sweep.results[1].energyFinal);
    assert.ok(sweep.results[1].energyFinal > sweep.results[2].energyFinal);
  });

  it('relay rejects non-allowlisted hosts with HTTP 403 and proxies allowlisted hosts with CORS headers', async () => {
    const forwardedRequests = [];

    // Mock https.request so this test runs 100% offline with zero network calls
    const mockHttpsRequest = (options, onResponse) => {
      const reqStream = new PassThrough();
      const chunks = [];
      reqStream.on('data', (c) => chunks.push(c));
      reqStream.on('end', () => {
        forwardedRequests.push({
          hostname: options.hostname,
          path: options.path,
          method: options.method,
          headers: options.headers,
          body: Buffer.concat(chunks).toString('utf8'),
        });
        const upstreamRes = new PassThrough();
        upstreamRes.statusCode = 200;
        upstreamRes.headers = { 'content-type': 'application/json' };
        onResponse(upstreamRes);
        upstreamRes.end(JSON.stringify({ ok: true, echoedHost: options.hostname }));
      });
      return reqStream;
    };

    const { server, host, port } = await startRelayServer({
      port: 0,
      requestImpl: mockHttpsRequest,
    });
    assert.equal(host, '127.0.0.1');
    const relayBase = `http://${host}:${port}`;

    try {
      // 1. Health endpoint works
      const healthRes = await fetch(`${relayBase}/health`);
      assert.equal(healthRes.status, 200);
      const healthBody = await healthRes.json();
      assert.equal(healthBody.logging, 'disabled');
      assert.deepEqual(new Set(healthBody.allowlistedHosts), ALLOWLISTED_HOSTS);

      // 2. Non-allowlisted host is rejected with HTTP 403
      const blockedRes = await fetch(`${relayBase}/https://evil.example.com/v1/chat/completions`, {
        method: 'POST',
        headers: { Origin: 'https://guillaume7.github.io', 'Content-Type': 'application/json' },
        body: JSON.stringify({ model: 'x' }),
      });
      assert.equal(blockedRes.status, 403);
      assert.equal(blockedRes.headers.get('access-control-allow-origin'), 'https://guillaume7.github.io');

      // 3. Plain HTTP to an allowlisted host is also rejected with HTTP 403
      const httpRes = await fetch(`${relayBase}/http://models.github.ai/inference/chat/completions`, {
        method: 'POST',
      });
      assert.equal(httpRes.status, 403);

      // 4. Localhost/SSRF attempt is rejected with HTTP 403
      const ssrfRes = await fetch(`${relayBase}/https://127.0.0.1/secret`);
      assert.equal(ssrfRes.status, 403);

      // 5. OPTIONS preflight succeeds with CORS headers for every allowlisted host
      for (const allowedHost of ALLOWLISTED_HOSTS) {
        const preflight = await fetch(`${relayBase}/https://${allowedHost}/v1/models`, {
          method: 'OPTIONS',
          headers: {
            Origin: 'http://localhost:5173',
            'Access-Control-Request-Headers': 'Authorization, Content-Type',
          },
        });
        assert.equal(preflight.status, 204, `Preflight failed for ${allowedHost}`);
        assert.equal(preflight.headers.get('access-control-allow-origin'), 'http://localhost:5173');
        assert.ok(preflight.headers.get('access-control-allow-headers').includes('Authorization'));
      }

      // 6. Allowlisted POST is forwarded cleanly with CORS headers and stripped hop headers
      const okRes = await fetch(`${relayBase}/https://models.github.ai/inference/chat/completions`, {
        method: 'POST',
        headers: {
          Origin: 'https://guillaume7.github.io',
          Authorization: 'Bearer ghp_test_secret_token',
          'Content-Type': 'application/json',
        },
        body: JSON.stringify({ model: 'gpt-4o-mini', messages: [] }),
      });
      assert.equal(okRes.status, 200);
      assert.equal(okRes.headers.get('access-control-allow-origin'), 'https://guillaume7.github.io');
      const okData = await okRes.json();
      assert.equal(okData.echoedHost, 'models.github.ai');

      assert.equal(forwardedRequests.length, 1);
      assert.equal(forwardedRequests[0].hostname, 'models.github.ai');
      assert.equal(forwardedRequests[0].path, '/inference/chat/completions');
      assert.equal(forwardedRequests[0].headers.authorization, 'Bearer ghp_test_secret_token');
      assert.equal(forwardedRequests[0].headers.origin, undefined);
    } finally {
      await new Promise((resolve) => server.close(resolve));
    }
  });

  it('live describe and live invoke evaluate window.__SHEL_LAB__ over raw CDP HTTP + WebSocket', async () => {
    // Minimal RFC 6455 WebSocket + CDP /json/list test harness (zero deps)
    const cdpServer = http.createServer((req, res) => {
      if (req.url === '/json/list') {
        const addr = cdpServer.address();
        res.writeHead(200, { 'content-type': 'application/json' });
        res.end(
          JSON.stringify([
            {
              id: 'tab-1',
              type: 'page',
              title: 'SHEL WASM Numerical Laboratory',
              url: 'http://localhost:5173/',
              webSocketDebuggerUrl: `ws://127.0.0.1:${addr.port}/devtools/page/tab-1`,
            },
          ]),
        );
        return;
      }
      res.writeHead(404);
      res.end();
    });

    cdpServer.on('upgrade', (req, socket) => {
      const key = req.headers['sec-websocket-key'];
      const accept = crypto
        .createHash('sha1')
        .update(`${key}258EAFA5-E914-47DA-95CA-C5AB0DC85B11`)
        .digest('base64');
      socket.write(
        'HTTP/1.1 101 Switching Protocols\r\n' +
          'Upgrade: websocket\r\n' +
          'Connection: Upgrade\r\n' +
          `Sec-WebSocket-Accept: ${accept}\r\n\r\n`,
      );

      let buf = Buffer.alloc(0);
      socket.on('data', (chunk) => {
        buf = Buffer.concat([buf, chunk]);
        if (buf.length < 2) return;
        const opcode = buf[0] & 0x0f;
        if (opcode === 0x08) {
          socket.end();
          return;
        }
        const masked = (buf[1] & 0x80) !== 0;
        let len = buf[1] & 0x7f;
        let offset = 2;
        if (len === 126) {
          if (buf.length < 4) return;
          len = buf.readUInt16BE(2);
          offset = 4;
        } else if (len === 127) {
          if (buf.length < 10) return;
          len = Number(buf.readBigUInt64BE(2));
          offset = 10;
        }
        const maskLen = masked ? 4 : 0;
        if (buf.length < offset + maskLen + len) return;
        const mask = masked ? buf.subarray(offset, offset + 4) : null;
        const payload = Buffer.from(buf.subarray(offset + maskLen, offset + maskLen + len));
        if (mask) {
          for (let i = 0; i < payload.length; i++) payload[i] ^= mask[i % 4];
        }
        buf = buf.subarray(offset + maskLen + len);

        const msg = JSON.parse(payload.toString('utf8'));
        assert.equal(msg.method, 'Runtime.evaluate');
        const expr = msg.params.expression;
        let value;
        if (expr.includes('window.__SHEL_LAB__.describe()')) {
          value = {
            ok: true,
            targetUrl: 'http://localhost:5173/',
            snapshot: { schemaVersion: 'shel-ai-handles/v1', activeTab: 'builder', engineBackend: 'wasm' },
          };
        } else if (expr.includes('window.__SHEL_LAB__.invoke("scenario.validate"')) {
          value = { ok: true, data: { status: 'safe', cfl: 0.034 } };
        } else {
          value = { ok: false, error: 'unexpected expression' };
        }

        const outPayload = Buffer.from(
          JSON.stringify({ id: msg.id, result: { result: { type: 'object', value } } }),
          'utf8',
        );
        const header =
          outPayload.length < 126
            ? Buffer.from([0x81, outPayload.length])
            : Buffer.from([0x81, 126, (outPayload.length >> 8) & 0xff, outPayload.length & 0xff]);
        socket.write(Buffer.concat([header, outPayload]));
      });
    });

    await new Promise((resolve) => cdpServer.listen(0, '127.0.0.1', resolve));
    const port = cdpServer.address().port;
    const cdpUrl = `http://127.0.0.1:${port}`;

    try {
      const desc = await liveDescribe({ cdpUrl });
      assert.equal(desc.result.ok, true);
      assert.equal(desc.result.snapshot.schemaVersion, 'shel-ai-handles/v1');

      const inv = await liveInvoke({ cdpUrl, handle: 'scenario.validate', args: {} });
      assert.equal(inv.result.ok, true);
      assert.equal(inv.result.data.status, 'safe');
    } finally {
      await new Promise((resolve) => cdpServer.close(resolve));
    }
  });

  it('portable AI skill SKILL.md has valid YAML frontmatter and non-empty reference docs', () => {
    const skillPath = path.join(REPO_ROOT, 'skills/shel-lab/SKILL.md');
    const handlesPath = path.join(REPO_ROOT, 'skills/shel-lab/references/handles-reference.md');
    const recipesPath = path.join(REPO_ROOT, 'skills/shel-lab/references/physics-tuning-recipes.md');

    const skillText = fs.readFileSync(skillPath, 'utf8');
    const fmMatch = skillText.match(/^---\n([\s\S]*?)\n---/);
    assert.ok(fmMatch, 'SKILL.md must begin with valid YAML frontmatter');
    assert.match(fmMatch[1], /^name:\s*shel-lab$/m);
    assert.match(fmMatch[1], /^description:\s*.+/m);

    assert.ok(fs.readFileSync(handlesPath, 'utf8').includes('window.__SHEL_LAB__'));
    assert.ok(fs.readFileSync(recipesPath, 'utf8').includes('Geostrophic Adjustment'));
  });

  it('relay /fetch is disabled by default and extracts readable text with strict SSRF & Origin guards when --allow-fetch is enabled', async () => {
    // 1. Disabled by default -> 403
    const disabledRelay = await startRelayServer({ port: 0, allowFetch: false });
    try {
      const r = await fetch(`http://127.0.0.1:${disabledRelay.port}/fetch?url=https://example.org/`);
      assert.equal(r.status, 403);
      const body = await r.json();
      assert.equal(body.ok, false);
      assert.match(body.error, /--allow-fetch/);
    } finally {
      await new Promise((resolve) => disabledRelay.server.close(resolve));
    }

    // 2. Enabled with mock lookup & upstream request
    const fakeLookup = async (host) => {
      if (host === 'private.test') return [{ address: '10.0.0.5', family: 4 }];
      if (host === 'loopback.test') return [{ address: '127.0.0.1', family: 4 }];
      return [{ address: '93.184.216.34', family: 4 }];
    };
    const fakeHttpsRequest = (_opts, cb) => {
      const reqStream = new PassThrough();
      reqStream.setTimeout = () => reqStream;
      queueMicrotask(() => {
        const resStream = new PassThrough();
        resStream.statusCode = 200;
        resStream.headers = { 'content-type': 'text/html; charset=utf-8' };
        cb(resStream);
        resStream.end(
          '<html><head><title>Ocean Notes</title><script>evil()</script></head><body><h1>Geostrophy</h1><p>Rossby radius &amp; Kelvin waves.</p></body></html>',
        );
      });
      return reqStream;
    };

    const enabledRelay = await startRelayServer({
      port: 0,
      allowFetch: true,
      lookupImpl: fakeLookup,
      requestImpl: fakeHttpsRequest,
    });
    try {
      const base = `http://127.0.0.1:${enabledRelay.port}`;

      // Rejects disallowed browser Origin
      const badOrigin = await fetch(`${base}/fetch?url=https://public.example/page`, {
        headers: { Origin: 'https://evil.attacker.test' },
      });
      assert.equal(badOrigin.status, 403);

      // Rejects non-HTTPS
      const badProto = await fetch(`${base}/fetch?url=http://public.example/page`);
      assert.equal(badProto.status, 403);

      // Rejects private IP / SSRF
      const ssrfPriv = await fetch(`${base}/fetch?url=https://private.test/secret`);
      assert.equal(ssrfPriv.status, 403);
      const ssrfLoop = await fetch(`${base}/fetch?url=https://loopback.test/secret`);
      assert.equal(ssrfLoop.status, 403);

      // Succeeds for allowed SHEL origin + strips scripts and decodes entities
      const ok = await fetch(`${base}/fetch?url=https://public.example/page`, {
        headers: { Origin: 'http://127.0.0.1:4173' },
      });
      assert.equal(ok.status, 200);
      assert.equal(ok.headers.get('access-control-allow-origin'), 'http://127.0.0.1:4173');
      const data = await ok.json();
      assert.equal(data.ok, true);
      assert.equal(data.title, 'Ocean Notes');
      assert.match(data.text, /Geostrophy/);
      assert.match(data.text, /Rossby radius & Kelvin waves/);
      assert.doesNotMatch(data.text, /evil/);
    } finally {
      await new Promise((resolve) => enabledRelay.server.close(resolve));
    }
  });

  it('imports and runs a native MOHID ZIP bundle end-to-end in Rust WASM (`--mohid-zip`)', () => {
    const nx = 12;
    const ny = 6;
    const vals = [];
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) vals.push(25.0);
    }
    const zipBytes = createStoredZip({
      'Level_1/exe/Nomfich.dat': [
        'IN_BATIM : ../../GeneralData/Batim/Channel.dat',
        'IN_MODEL : ../data/Model_1.dat',
        'IN_DAD3D : ../data/Hydrodynamic_1.dat',
        'DISCHARG : ../data/Discharges_1.dat',
      ].join('\n'),
      'GeneralData/Batim/Channel.dat': [
        'FILL_VALUE : -99',
        `ILB_IUB : 1 ${ny}`,
        `JLB_JUB : 1 ${nx}`,
        'ORIGIN : -9.0 41.0',
        'COORD_TIP : 4',
        'LATITUDE : 41.0',
        'DX : 0.005',
        'DY : 0.005',
        '<BeginGridData2D>',
        ...vals.map(String),
        '<EndGridData2D>',
      ].join('\n'),
      'Level_1/data/Model_1.dat': 'START : 2026 06 01 00 00 00\nEND : 2026 06 01 01 00 00\nDT : 60\n',
      'Level_1/data/Hydrodynamic_1.dat': [
        'CORIOLIS : 1',
        'VISCOSITY_H : 10',
        'BOTTOM_FRICTION : 0.001',
        'TIDE : 1',
        'TIDE_FILE : ../data/Tide.dat',
        'TIME_SERIE : 1',
        'TIME_SERIE_LOCATION : ../../GeneralData/Probes.dat',
        'BOXFLUXES : 1',
        'BOXES_FILE : ../../GeneralData/Boxes.dat',
      ].join('\n'),
      'Level_1/data/Tide.dat': '<begingauge>\nREF_LEVEL : 0.05\nAMPLITUDE_M2 : 0.6\nPHASE_M2 : 0\n<endgauge>\n',
      'Level_1/data/Discharges_1.dat': '<begindischarge>\nNAME : Rio\nI_CELL : 3\nJ_CELL : 6\nDEFAULT_FLOW_VALUE : 50\n<enddischarge>\n',
      'GeneralData/Probes.dat': '<BeginTimeSerie>\nNAME : MidStation\nLOCALIZATION_I : 3\nLOCALIZATION_J : 6\n<EndTimeSerie>\n',
      'GeneralData/Boxes.dat': [
        '<beginpolygon>',
        'ID : 1',
        'NAME : West',
        '-9.000 41.000',
        '-8.970 41.000',
        '-8.970 41.030',
        '-9.000 41.030',
        '<endpolygon>',
        '<beginpolygon>',
        'ID : 2',
        'NAME : East',
        '-8.970 41.000',
        '-8.940 41.000',
        '-8.940 41.030',
        '-8.970 41.030',
        '<endpolygon>',
      ].join('\n'),
    });

    const zipPath = path.join(tmpDir, 'synthetic_mohid.zip');
    const outDir = path.join(tmpDir, 'mohid-run-out');
    fs.writeFileSync(zipPath, zipBytes);

    const impRes = runCliProc(['import-mohid', '--mohid-zip', zipPath, '--json']);
    const imported = JSON.parse(impRes.stdout);
    assert.equal(imported.report.stageMode, '2d_barotropic');
    assert.equal(imported.scenario.fluxBoxes.length, 2);
    assert.equal(imported.scenario.mooringProbes.length, 1);

    const runRes = runCliProc([
      'run',
      '--mohid-zip',
      zipPath,
      '--steps',
      '25',
      '--out',
      outDir,
      '--json',
    ]);
    const summary = JSON.parse(runRes.stdout);
    assert.equal(summary.unstable, false);
    assert.equal(summary.stepsCompleted, 25);
    assert.ok(summary.memoryBytesEstimate > 0);
    assert.equal(summary.fluxBoxesTelemetry.boxes.length, 2);
    assert.equal(summary.mooringProbes.length, 1);
    assert.ok(fs.existsSync(path.join(outDir, 'mohid-import-report.json')));
  });
});
