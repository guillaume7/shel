/**
 * Optional Preset Archive (29 downgraded legacy/specialized scenarios).
 *
 * Kept cleanly in the repository as optional TypeScript imports (and exported as standalone
 * `shel-scenario/v1` JSON files under `examples/optional-presets/`) so the main Experiment Atlas
 * and Model Builder stay focused on the 15 quantitatively verified Flagship GFD experiments.
 */
import type { ScenarioConfig } from '../../contracts';
import { SCENARIO_PRESETS } from '../builder/presets';
import { FV_PRESETS } from '../fv-controls/fvPresets';
import { BAROCLINIC_PRESETS } from '../baroclinic/baroclinicPresets';
import { GFD_PRESETS } from './gfdPresets';
import { HYDRO3D_PRESETS } from './hydro3dPresets';
import { GFD_STRATIFIED_3D_PRESETS, GFD_WAVES_VORTICES_PRESETS } from './gfdAtlasPresets';
import { isFlagshipPresetId } from './flagshipCatalog';

function collectOptionalArchivePresets(): ScenarioConfig[] {
  const all: ScenarioConfig[] = [
    ...SCENARIO_PRESETS.map((m) => m.create()),
    ...FV_PRESETS,
    ...GFD_PRESETS,
    ...BAROCLINIC_PRESETS,
    ...HYDRO3D_PRESETS,
    ...GFD_WAVES_VORTICES_PRESETS,
    ...GFD_STRATIFIED_3D_PRESETS,
  ];
  const seen = new Set<string>();
  const archived: ScenarioConfig[] = [];
  for (const cfg of all) {
    if (isFlagshipPresetId(cfg.id) || seen.has(cfg.id)) continue;
    seen.add(cfg.id);
    archived.push(cfg);
  }
  return archived;
}

/** All 29 non-flagship optional scenarios available for programmatic or JSON import. */
export const OPTIONAL_ARCHIVE_PRESETS: ScenarioConfig[] = collectOptionalArchivePresets();

/** Lookup an optional archived scenario by ID (returns a fresh deep clone). */
export function getOptionalArchivePresetById(id: string): ScenarioConfig | null {
  const match = OPTIONAL_ARCHIVE_PRESETS.find((p) => p.id === id);
  return match ? structuredClone(match) : null;
}
