/**
 * Command-line interface implementation for `shel-lab`.
 */

import fs from 'node:fs';
import path from 'node:path';
import { SCENARIO_PRESETS, getPresetById, VALID_FIELDS } from './presets.mjs';
import { computeStabilityMetrics } from './physics.mjs';
import {
  buildShareUrl,
  DEFAULT_SHARE_BASE_URL,
  parseScenarioJson,
  serializeScenarioJson,
} from './serialization.mjs';
import { applyAssignments } from './patch.mjs';
import { importMohidBundle } from './mohidImport.mjs';
import { runScenarioHeadless } from './wasmRunner.mjs';
import { runParameterSweep } from './sweep.mjs';
import { liveDescribe, liveInvoke } from './liveCdp.mjs';
import { ALLOWLISTED_HOSTS, DEFAULT_FETCH_ALLOWED_ORIGINS, startRelayServer } from './relay.mjs';

const CLI_VERSION = '0.1.0';

function printHelp() {
  console.log(`shel-lab v${CLI_VERSION} — SHEL WASM Numerical Laboratory CLI

Usage:
  shel-lab presets [--json]
  shel-lab init --preset <id|code> [--out <file>]
  shel-lab import-mohid --mohid-zip <bundle.zip|dir> [--level <name>] [--integrator semi_implicit_adi|leapfrog_asselin|rk2_heun] [--out <file>] [--json]
  shel-lab patch --in <file> --set <dot.path=val> [--set ...] [--out <file>] [--json]
  shel-lab validate --in <file> [--json]
  shel-lab share-url --in <file> [--base <url>] [--include-large-arrays] [--json]
  shel-lab run (--in <file> | --mohid-zip <bundle.zip|dir>) [--level <name>] [--integrator <kind>] [--steps <N>] [--sample-every <K>] [--fields eta,speed,curl_t] --out <dir> [--base <url>] [--json]
  shel-lab sweep --in <file> --param <dot.path> --values <v1,v2,...> [--steps <N>] [--sample-every <K>] [--fields eta] --out <dir> [--json]
  shel-lab live describe [--cdp <http://127.0.0.1:9222>] [--target <substr>]
  shel-lab live invoke <handle> [--args '<json>'] [--cdp <http://127.0.0.1:9222>] [--target <substr>]
  shel-lab relay [--port 8787] [--allow-fetch] [--allow-origin https://my.origin,...]

Valid --fields keys:
  ${VALID_FIELDS.join(', ')}
`);
}

/**
 * Simple, deterministic argv parser supporting repeated flags (e.g. `--set`).
 */
export function parseArgs(argv) {
  const positionals = [];
  const flags = {};
  const multiFlags = {};

  for (let i = 0; i < argv.length; i++) {
    const token = argv[i];
    if (token === '--') {
      positionals.push(...argv.slice(i + 1));
      break;
    }
    if (token.startsWith('--')) {
      const eqIdx = token.indexOf('=');
      let key;
      let val;
      if (eqIdx !== -1) {
        key = token.slice(2, eqIdx);
        val = token.slice(eqIdx + 1);
      } else {
        key = token.slice(2);
        const next = argv[i + 1];
        if (
          key === 'json' ||
          key === 'help' ||
          key === 'version' ||
          key === 'include-large-arrays'
        ) {
          val = true;
        } else if (next !== undefined && !next.startsWith('--')) {
          val = next;
          i++;
        } else {
          val = true;
        }
      }
      flags[key] = val;
      if (!multiFlags[key]) multiFlags[key] = [];
      multiFlags[key].push(val);
    } else if (token === '-h') {
      flags.help = true;
    } else if (token === '-v') {
      flags.version = true;
    } else {
      positionals.push(token);
    }
  }

  return { positionals, flags, multiFlags };
}

function loadScenarioFile(filePath) {
  if (!filePath || typeof filePath !== 'string') {
    throw new Error('Missing required --in <scenario.json> argument.');
  }
  const resolved = path.resolve(filePath);
  if (!fs.existsSync(resolved)) {
    throw new Error(`Scenario file not found: ${resolved}`);
  }
  const raw = fs.readFileSync(resolved, 'utf8');
  const parsed = parseScenarioJson(raw);
  if (!parsed.ok) {
    throw new Error(`Invalid scenario file (${resolved}): ${parsed.error}`);
  }
  return { scenario: parsed.scenario, resolvedPath: resolved };
}

function writeTextFile(filePath, content) {
  const resolved = path.resolve(filePath);
  fs.mkdirSync(path.dirname(resolved), { recursive: true });
  fs.writeFileSync(resolved, content, 'utf8');
  return resolved;
}

function cmdPresets(flags) {
  const items = SCENARIO_PRESETS.map((meta) => {
    const scenario = meta.create();
    const stability = computeStabilityMetrics(scenario);
    return {
      id: meta.id,
      code: meta.code,
      title: meta.title,
      subtitle: meta.subtitle,
      category: meta.category,
      highlights: meta.highlights,
      grid: `${scenario.grid.nx}x${scenario.grid.ny} (${scenario.grid.dx}m)`,
      dt: scenario.time.dt,
      numSteps: scenario.time.numSteps,
      cMax: Number(stability.cMax.toFixed(3)),
      cfl: Number(stability.cfl.toFixed(4)),
      cfl2d: Number(stability.cfl2d.toFixed(4)),
      rossbyRadiusM: stability.rossbyRadiusM ? Math.round(stability.rossbyRadiusM) : null,
      status: stability.status,
    };
  });

  if (flags.json) {
    console.log(JSON.stringify(items, null, 2));
    return 0;
  }

  console.log('CODE   ID                          GRID              DT(s)  CFL     STATUS   TITLE');
  console.log('-----  --------------------------  ----------------  -----  ------  -------  -----');
  for (const p of items) {
    console.log(
      `${p.code.padEnd(5)}  ${p.id.padEnd(26)}  ${p.grid.padEnd(16)}  ${String(p.dt).padStart(5)}  ${p.cfl.toFixed(3).padStart(6)}  ${p.status.padEnd(7)}  ${p.title}`,
    );
  }
  return 0;
}

function cmdInit(flags) {
  const presetKey = flags.preset;
  if (!presetKey || typeof presetKey !== 'string') {
    throw new Error('Missing required --preset <id|code>. Run `shel-lab presets` to see available presets.');
  }
  const meta = getPresetById(presetKey);
  if (!meta) {
    throw new Error(
      `Unknown preset "${presetKey}". Available: ${SCENARIO_PRESETS.map((p) => `${p.id} (${p.code})`).join(', ')}`,
    );
  }
  const scenario = meta.create();
  const json = `${serializeScenarioJson(scenario)}\n`;

  if (flags.out && typeof flags.out === 'string') {
    const outPath = writeTextFile(flags.out, json);
    const metrics = computeStabilityMetrics(scenario);
    console.log(
      `Initialized preset ${meta.code} (${meta.id}) -> ${outPath} (CFL=${metrics.cfl.toFixed(3)}, status=${metrics.status})`,
    );
  } else {
    process.stdout.write(json);
  }
  return 0;
}

function cmdPatch(flags, multiFlags) {
  const { scenario, resolvedPath } = loadScenarioFile(flags.in);
  const assignments = (multiFlags.set ?? []).filter((v) => typeof v === 'string');
  if (assignments.length === 0) {
    throw new Error('At least one --set <dot.path=value> assignment is required.');
  }

  const { scenario: patched, applied } = applyAssignments(scenario, assignments);
  const revalidated = parseScenarioJson(JSON.stringify(patched));
  if (!revalidated.ok) {
    throw new Error(`Patched scenario is invalid: ${revalidated.error}`);
  }

  const targetOut = typeof flags.out === 'string' && flags.out ? flags.out : resolvedPath;
  const outPath = writeTextFile(targetOut, `${serializeScenarioJson(revalidated.scenario)}\n`);
  const stability = computeStabilityMetrics(revalidated.scenario);

  if (flags.json) {
    console.log(
      JSON.stringify(
        {
          ok: !stability.unstable,
          outPath,
          applied,
          stability,
        },
        null,
        2,
      ),
    );
  } else {
    console.log(`Patched ${outPath}:`);
    for (const a of applied) {
      console.log(`  - ${a.path} = ${JSON.stringify(a.value)}`);
    }
    console.log(
      `Validation: c_max=${stability.cMax.toFixed(3)} m/s, CFL=${stability.cfl.toFixed(4)} (2D ${stability.cfl2d.toFixed(4)}), suggestedSafeDt=${stability.suggestedSafeDt} s, status=${stability.status}`,
    );
    for (const w of stability.warnings) {
      console.log(`  [warn] ${w}`);
    }
  }
  return 0;
}

function cmdValidate(flags) {
  const { scenario, resolvedPath } = loadScenarioFile(flags.in);
  const metrics = computeStabilityMetrics(scenario);
  const payload = {
    ok: !metrics.unstable,
    file: resolvedPath,
    scenarioId: scenario.id,
    c_max: metrics.cMax,
    cMax: metrics.cMax,
    cfl: metrics.cfl,
    cfl2d: metrics.cfl2d,
    suggestedSafeDt: metrics.suggestedSafeDt,
    R_d: metrics.rossbyRadiusM,
    rossbyRadiusM: metrics.rossbyRadiusM,
    cellsPerRossby: metrics.cellsPerRossby,
    inertialPeriodHours: metrics.inertialPeriodHours,
    Pe_num: metrics.peNum,
    peNum: metrics.peNum,
    froudeNum: metrics.froudeNum,
    viscNumber: metrics.viscNumber,
    tracerDiffNumber: metrics.tracerDiffNumber,
    status: metrics.status,
    unstable: metrics.unstable,
    warnings: metrics.warnings,
  };

  if (flags.json) {
    console.log(JSON.stringify(payload, null, 2));
  } else {
    console.log(`Scenario: ${scenario.name} (${scenario.id})`);
    console.log(`  c_max           : ${metrics.cMax.toFixed(3)} m/s (H_max = ${metrics.hMax.toFixed(2)} m)`);
    console.log(`  CFL (1D / 2D)   : ${metrics.cfl.toFixed(4)} / ${metrics.cfl2d.toFixed(4)} (dt = ${scenario.time.dt} s)`);
    console.log(`  suggestedSafeDt : ${metrics.suggestedSafeDt} s`);
    console.log(
      `  R_d (Rossby)    : ${metrics.rossbyRadiusM !== null ? `${(metrics.rossbyRadiusM / 1000).toFixed(2)} km (${metrics.cellsPerRossby.toFixed(1)} cells)` : 'n/a (Coriolis off)'}`,
    );
    console.log(
      `  Pe_num          : ${metrics.peNum !== null ? metrics.peNum.toFixed(3) : 'n/a'} (Fr = ${metrics.froudeNum.toFixed(4)})`,
    );
    console.log(`  Visc / Tracer # : ${metrics.viscNumber.toExponential(2)} / ${metrics.tracerDiffNumber.toExponential(2)}`);
    console.log(`  Status          : ${metrics.status.toUpperCase()}${metrics.unstable ? ' (UNSTABLE)' : ''}`);
    for (const w of metrics.warnings) {
      console.log(`  [warn] ${w}`);
    }
  }

  return metrics.unstable ? 1 : 0;
}

function cmdShareUrl(flags) {
  const { scenario } = loadScenarioFile(flags.in);
  const baseUrl =
    typeof flags.base === 'string' && flags.base.trim() ? flags.base.trim() : DEFAULT_SHARE_BASE_URL;
  const includeLargeArrays = Boolean(flags['include-large-arrays']);
  const share = buildShareUrl(scenario, baseUrl, includeLargeArrays);

  if (flags.json) {
    console.log(JSON.stringify(share, null, 2));
  } else {
    console.log(share.url);
    if (share.strippedCustomArrays) {
      console.error(
        'Note: Custom 2D arrays (> 2500 cells) were stripped for URL compactness. Pass --include-large-arrays to keep them.',
      );
    }
  }
  return 0;
}

function cmdImportMohid(flags) {
  const target = flags['mohid-zip'];
  if (!target || typeof target !== 'string') {
    throw new Error('Missing required --mohid-zip <bundle.zip|dir> argument.');
  }
  const { scenario, report, levels } = importMohidBundle(target, {
    selectedLevel: typeof flags.level === 'string' ? flags.level : undefined,
    integrator: typeof flags.integrator === 'string' ? flags.integrator : undefined,
  });
  const json = `${serializeScenarioJson(scenario)}\n`;
  if (flags.out && typeof flags.out === 'string') {
    writeTextFile(flags.out, json);
  }
  if (flags.json) {
    console.log(JSON.stringify({ scenario, report, levels }, null, 2));
  } else {
    console.log(
      `Imported MOHID bundle "${report.bundleName}" [${report.selectedLevel}] (${report.stageMode}): grid=${scenario.grid.nx}x${scenario.grid.ny}, dt=${scenario.time.dt}s, integrator=${scenario.time.integrator}`,
    );
    for (const item of report.mapped) console.log(`  [mapped] ${item}`);
    for (const item of report.approximated) console.log(`  [approx] ${item}`);
    for (const item of report.deferredStage2) console.log(`  [stage2] ${item}`);
    for (const item of report.warnings) console.log(`  [warn]   ${item}`);
  }
  return 0;
}

async function cmdRun(flags) {
  const { scenario } =
    typeof flags['mohid-zip'] === 'string' && flags['mohid-zip'].trim()
      ? importMohidBundle(flags['mohid-zip'], {
          selectedLevel: typeof flags.level === 'string' ? flags.level : undefined,
          integrator: typeof flags.integrator === 'string' ? flags.integrator : undefined,
        })
      : loadScenarioFile(flags.in);
  const steps = flags.steps !== undefined ? Number(flags.steps) : scenario.time.numSteps;
  if (!Number.isInteger(steps) || steps < 0) {
    throw new Error(`Invalid --steps "${flags.steps}". Must be a non-negative integer.`);
  }
  const sampleEvery = flags['sample-every'] !== undefined ? Number(flags['sample-every']) : 10;
  if (!Number.isInteger(sampleEvery) || sampleEvery < 1) {
    throw new Error(`Invalid --sample-every "${flags['sample-every']}". Must be a positive integer.`);
  }
  const fields =
    typeof flags.fields === 'string' && flags.fields.trim()
      ? flags.fields
          .split(',')
          .map((s) => s.trim())
          .filter(Boolean)
      : ['eta'];
  const outDir = typeof flags.out === 'string' && flags.out.trim() ? flags.out.trim() : './shel-run-out';
  const baseUrl =
    typeof flags.base === 'string' && flags.base.trim() ? flags.base.trim() : DEFAULT_SHARE_BASE_URL;

  const { summary, outDir: resolvedOut } = await runScenarioHeadless({
    scenario,
    steps,
    sampleEvery,
    fields,
    outDir,
    baseUrl,
  });

  if (flags.json) {
    console.log(JSON.stringify(summary, null, 2));
  } else {
    console.log(`SHEL WASM Run Complete: ${summary.scenarioName}`);
    console.log(
      `  Steps     : ${summary.stepsCompleted}/${summary.stepsRequested} in ${summary.wallTimeMs} ms (${summary.stepsPerSec} steps/s)`,
    );
    console.log(
      `  Stability : unstable=${summary.unstable}, maxCfl=${summary.peaks.maxCfl.toFixed(4)}, max|eta|=${summary.peaks.maxAbsEta.toExponential(3)} m, maxSpeed=${summary.peaks.maxSpeed.toExponential(3)} m/s`,
    );
    console.log(
      `  Volume    : relDrift=${summary.conservation.totalVolumeRelDrift.toExponential(3)} (eta-vol absDrift=${summary.conservation.volumeAbsDrift.toExponential(3)} m^3)`,
    );
    console.log(
      `  Energy    : E0=${summary.conservation.energyInitial.toExponential(3)} J -> Ef=${summary.conservation.energyFinal.toExponential(3)} J (ratio=${summary.conservation.energyRatio !== null ? summary.conservation.energyRatio.toFixed(4) : 'n/a'})`,
    );
    console.log(`  Artifacts : ${resolvedOut} [${summary.files.join(', ')}]`);
  }

  return summary.unstable ? 1 : 0;
}

async function cmdSweep(flags) {
  const { scenario } = loadScenarioFile(flags.in);
  const param = flags.param;
  if (!param || typeof param !== 'string') {
    throw new Error('Missing required --param <dot.path> for sweep.');
  }
  if (!flags.values || typeof flags.values !== 'string') {
    throw new Error('Missing required --values <v1,v2,...> for sweep.');
  }
  const values = flags.values
    .split(',')
    .map((v) => v.trim())
    .filter((v) => v.length > 0);
  const steps = flags.steps !== undefined ? Number(flags.steps) : scenario.time.numSteps;
  if (!Number.isInteger(steps) || steps < 0) {
    throw new Error(`Invalid --steps "${flags.steps}". Must be a non-negative integer.`);
  }
  const sampleEvery = flags['sample-every'] !== undefined ? Number(flags['sample-every']) : 10;
  const fields =
    typeof flags.fields === 'string' && flags.fields.trim()
      ? flags.fields
          .split(',')
          .map((s) => s.trim())
          .filter(Boolean)
      : ['eta'];
  const outDir = typeof flags.out === 'string' && flags.out.trim() ? flags.out.trim() : './shel-sweep-out';
  const baseUrl =
    typeof flags.base === 'string' && flags.base.trim() ? flags.base.trim() : DEFAULT_SHARE_BASE_URL;

  const { payload, outDir: resolvedOut } = await runParameterSweep({
    scenario,
    param,
    values,
    steps,
    sampleEvery,
    fields,
    outDir,
    baseUrl,
  });

  if (flags.json) {
    console.log(JSON.stringify(payload, null, 2));
  } else {
    console.log(`SHEL Parameter Sweep: ${param} (${values.length} runs, ${steps} steps) -> ${resolvedOut}`);
    console.log('VALUE        UNSTABLE  CFL     E_FINAL/E0  HALF_LIFE(s)  VOL_REL_DRIFT  MAX|ETA|');
    console.log('-----------  --------  ------  ----------  ------------  -------------  ---------');
    for (const r of payload.results) {
      const eRatio = r.energyRatio !== null ? r.energyRatio.toFixed(4) : 'n/a';
      const hl = r.energyHalfLifeSec !== null ? r.energyHalfLifeSec.toFixed(1) : 'n/a';
      console.log(
        `${String(r.rawValue).padEnd(11)}  ${String(r.unstable).padEnd(8)}  ${r.cfl.toFixed(3).padStart(6)}  ${eRatio.padStart(10)}  ${hl.padStart(12)}  ${r.totalVolumeRelDrift.toExponential(2).padStart(13)}  ${r.maxAbsEta.toExponential(2).padStart(9)}`,
      );
    }
  }

  return 0;
}

async function cmdLive(subArgs, flags) {
  const action = subArgs[0];
  const cdpUrl = typeof flags.cdp === 'string' && flags.cdp ? flags.cdp : 'http://127.0.0.1:9222';
  const targetFilter = typeof flags.target === 'string' ? flags.target : undefined;

  if (action === 'describe') {
    const out = await liveDescribe({ cdpUrl, targetFilter });
    console.log(JSON.stringify(out, null, 2));
    return out.result?.ok === false ? 1 : 0;
  }

  if (action === 'invoke') {
    const handle = subArgs[1];
    if (!handle) {
      throw new Error('Usage: shel-lab live invoke <handle> [--args \'<json>\'] [--cdp http://127.0.0.1:9222]');
    }
    let parsedArgs = {};
    if (typeof flags.args === 'string' && flags.args.trim()) {
      try {
        parsedArgs = JSON.parse(flags.args);
      } catch (err) {
        throw new Error(`Invalid --args JSON: ${err instanceof Error ? err.message : String(err)}`);
      }
    }
    const out = await liveInvoke({ cdpUrl, handle, args: parsedArgs, targetFilter });
    console.log(JSON.stringify(out, null, 2));
    return out.result?.ok === false ? 1 : 0;
  }

  throw new Error(`Unknown live subcommand "${action ?? ''}". Expected "describe" or "invoke".`);
}

async function cmdRelay(flags) {
  const port = flags.port !== undefined ? Number(flags.port) : 8787;
  if (!Number.isInteger(port) || port < 0 || port > 65535) {
    throw new Error(`Invalid --port "${flags.port}".`);
  }

  const allowFetch = Boolean(flags['allow-fetch']);
  const extraOrigins =
    typeof flags['allow-origin'] === 'string' && flags['allow-origin'].trim()
      ? flags['allow-origin'].split(',').map((s) => s.trim()).filter(Boolean)
      : [];
  const allowedOrigins = [...DEFAULT_FETCH_ALLOWED_ORIGINS, ...extraOrigins];

  const { host, port: boundPort, server } = await startRelayServer({ port, allowFetch, allowedOrigins });
  console.log(`shel-lab zero-logging CORS relay listening on http://${host}:${boundPort}`);
  console.log(`Allowlisted upstream hosts: ${Array.from(ALLOWLISTED_HOSTS).join(', ')}`);
  if (allowFetch) {
    console.log(`Opt-in /fetch reader ENABLED (public HTTPS only, private IPs blocked) for origins: ${allowedOrigins.join(', ')}`);
  } else {
    console.log('Opt-in /fetch reader disabled (enable with --allow-fetch).');
  }
  console.log('Request headers, API keys, and payloads are never logged. Press Ctrl+C to stop.');

  await new Promise((resolve) => {
    const shutdown = () => {
      server.close(() => resolve());
    };
    process.once('SIGINT', shutdown);
    process.once('SIGTERM', shutdown);
  });
  return 0;
}

export async function runCli(argv = process.argv.slice(2)) {
  const { positionals, flags, multiFlags } = parseArgs(argv);

  if (flags.version) {
    console.log(CLI_VERSION);
    return 0;
  }

  const command = positionals[0];
  if (!command || command === 'help' || flags.help) {
    printHelp();
    return 0;
  }

  switch (command) {
    case 'presets':
      return cmdPresets(flags);
    case 'init':
      return cmdInit(flags);
    case 'import-mohid':
      return cmdImportMohid(flags);
    case 'patch':
      return cmdPatch(flags, multiFlags);
    case 'validate':
      return cmdValidate(flags);
    case 'share-url':
      return cmdShareUrl(flags);
    case 'run':
      return await cmdRun(flags);
    case 'sweep':
      return await cmdSweep(flags);
    case 'live':
      return await cmdLive(positionals.slice(1), flags);
    case 'relay':
      return await cmdRelay(flags);
    default:
      throw new Error(`Unknown command "${command}". Run \`shel-lab --help\` for usage.`);
  }
}
