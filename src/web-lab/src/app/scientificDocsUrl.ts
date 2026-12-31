/**
 * Context-aware URL resolver for the Official SHEL Scientific Documentation
 * (`v6.8.0` latest + `v6.3.0` + `legacy` 2010–2026), served alongside the Web Lab under
 * `${BASE_URL}docs/` on both GitHub Pages and Cloudflare Workers.
 */

import type { ScenarioConfig } from '../contracts/scenario';
import type { LabTab } from '../state/labStore';

export function getScientificDocsBaseUrl(version: 'v6.8.0' | 'v6.3.0' | 'legacy' = 'v6.8.0'): string {
  const meta = import.meta as ImportMeta & { env?: { BASE_URL?: string } };
  const base = (meta.env?.BASE_URL ?? '/').replace(/\/+$/, '');
  return `${base}/docs/${version}/`;
}

/**
 * Resolve the most relevant chapter of the v6.8.0 Scientific Documentation for
 * the user's current workspace tab and active simulation scenario mode.
 */
export function getContextualScientificDocsUrl(tab: LabTab, scenario: ScenarioConfig): string {
  const root = getScientificDocsBaseUrl('v6.8.0');

  if (tab === 'stencil') {
    return `${root}ch02-numerics/`;
  }
  if (tab === 'assimilation') {
    return `${root}ch09-assimilation/`;
  }
  if (tab === 'lexicon') {
    return `${root}ch01-foundations/`;
  }

  // Contextually route Atlas / Builder / Live Lab by active physical mode
  if (scenario.planetary?.enabled) {
    return (scenario.planetary.nz ?? 1) >= 2
      ? `${root}ch08-3d-planetary/`
      : `${root}ch07-2d-planetary/`;
  }
  if (scenario.stage2?.enabled) {
    if (scenario.grid.nx <= 3 && scenario.grid.ny <= 3) {
      return `${root}ch03-1d-column/`;
    }
    return `${root}ch06-3d-baroclinic/`;
  }
  if (scenario.twoLayer?.enabled) {
    return `${root}ch05-2.5d-isopycnal/`;
  }
  if (tab === 'telemetry' || tab === 'builder') {
    return `${root}ch04-2d-barotropic/`;
  }

  return root;
}
