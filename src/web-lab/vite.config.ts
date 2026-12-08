import { execSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { defineConfig } from 'vitest/config';
import react from '@vitejs/plugin-react';
import tailwindcss from '@tailwindcss/vite';

function readBuildMeta() {
  let version = '2.3.0';
  try {
    const pkg = JSON.parse(readFileSync(new URL('./package.json', import.meta.url), 'utf-8')) as {
      version?: string;
    };
    if (pkg.version) version = pkg.version;
  } catch {
    // fallback
  }
  let gitSha = 'dev';
  try {
    gitSha = execSync('git rev-parse --short HEAD', { encoding: 'utf-8' }).trim() || 'dev';
  } catch {
    // fallback when building outside git
  }
  const buildDate = new Date().toISOString().slice(0, 10);
  return { version, gitSha, buildDate };
}

const buildMeta = readBuildMeta();

export default defineConfig({
  base: './',
  plugins: [react(), tailwindcss()],
  define: {
    __SHEL_APP_VERSION__: JSON.stringify(buildMeta.version),
    __SHEL_GIT_SHA__: JSON.stringify(buildMeta.gitSha),
    __SHEL_BUILD_DATE__: JSON.stringify(buildMeta.buildDate),
  },
  worker: {
    format: 'es',
  },
  build: {
    target: 'es2022',
    rollupOptions: {
      output: {
        manualChunks(id) {
          if (id.includes('node_modules/three/')) return 'vendor-three';
          if (id.includes('node_modules/katex/')) return 'vendor-katex';
          if (id.includes('node_modules/uplot/')) return 'vendor-uplot';
          if (id.includes('node_modules/posthog-js/')) return 'vendor-analytics';
          if (id.includes('node_modules/react/') || id.includes('node_modules/react-dom/')) {
            return 'vendor-react';
          }
          return undefined;
        },
      },
    },
  },
  test: {
    environment: 'jsdom',
    globals: true,
    include: ['src/**/*.test.{ts,tsx}'],
  },
});
