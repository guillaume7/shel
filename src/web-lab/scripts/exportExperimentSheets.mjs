#!/usr/bin/env node
/**
 * Wrapper that bundles and runs `scripts/exportExperimentSheetsCore.ts` using Vite's
 * local `esbuild` binary — zero extra dependencies required.
 */
import { execFileSync } from 'node:child_process';
import { createRequire } from 'node:module';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const require = createRequire(import.meta.url);
const esbuild = require('esbuild');

const entry = path.join(__dirname, 'exportExperimentSheetsCore.ts');
const outFile = path.join(os.tmpdir(), `shel-export-sheets-${process.pid}.mjs`);

await esbuild.build({
  entryPoints: [entry],
  outfile: outFile,
  bundle: true,
  platform: 'node',
  format: 'esm',
  target: 'node20',
  logLevel: 'silent',
});

try {
  execFileSync(process.execPath, [outFile, ...process.argv.slice(2)], {
    stdio: 'inherit',
  });
} finally {
  const { rmSync } = await import('node:fs');
  rmSync(outFile, { force: true });
}
