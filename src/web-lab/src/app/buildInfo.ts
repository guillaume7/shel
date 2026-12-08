/**
 * Compile-time build & version metadata injected by Vite (`vite.config.ts`).
 */

declare const __SHEL_APP_VERSION__: string | undefined;
declare const __SHEL_GIT_SHA__: string | undefined;
declare const __SHEL_BUILD_DATE__: string | undefined;

export interface ShelBuildInfo {
  version: string;
  gitSha: string;
  buildDate: string;
}

export const SHEL_BUILD_INFO: ShelBuildInfo = {
  version: typeof __SHEL_APP_VERSION__ !== 'undefined' ? __SHEL_APP_VERSION__ : '2.3.0',
  gitSha: typeof __SHEL_GIT_SHA__ !== 'undefined' ? __SHEL_GIT_SHA__ : 'dev',
  buildDate: typeof __SHEL_BUILD_DATE__ !== 'undefined' ? __SHEL_BUILD_DATE__ : '2026-12-08',
};
