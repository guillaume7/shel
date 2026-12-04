/**
 * Central idempotent registration of Wave 3 feature extensions (`A1–A4`)
 * into the shared `labExtensionRegistry`.
 */

import { labExtensionRegistry } from './labExtensionRegistry';
import { registerTwinDiff } from '../features/twin-diff';
import { registerDispersionLab } from '../features/dispersion-lab';
import { registerFvPresetPack } from '../features/fv-controls';
import { registerRhsInspector } from '../features/rhs-inspector';

let registered = false;

export function registerWave3Extensions(): void {
  if (registered) return;
  registered = true;
  registerTwinDiff(labExtensionRegistry);
  registerDispersionLab(labExtensionRegistry);
  registerFvPresetPack(labExtensionRegistry);
  registerRhsInspector(labExtensionRegistry);
}
