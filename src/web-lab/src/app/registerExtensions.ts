/**
 * Central idempotent registration of Wave 3 (`A1–A4`) & Wave 4 (`B1–B4`)
 * feature extensions into the shared `labExtensionRegistry`.
 */

import { labExtensionRegistry } from './labExtensionRegistry';
import { registerTwinDiff } from '../features/twin-diff';
import { registerDispersionLab } from '../features/dispersion-lab';
import { registerFvPresetPack } from '../features/fv-controls';
import { registerRhsInspector } from '../features/rhs-inspector';
import { registerGfdAtlasPresets, registerGfdPresets } from '../features/presets-gfd';
import { registerBathyImport } from '../features/bathy-import';
import { registerMohidImport } from '../features/mohid-import';
import { registerDriftersPerturb } from '../features/drifters-perturb';
import { registerBaroclinic } from '../features/baroclinic';
import { registerPlanetaryPresets } from '../features/planetary';

let registered = false;

export function registerWave3Extensions(): void {
  if (registered) return;
  registered = true;
  // Wave 3 (A1-A4)
  registerTwinDiff(labExtensionRegistry);
  registerDispersionLab(labExtensionRegistry);
  registerFvPresetPack(labExtensionRegistry);
  registerRhsInspector(labExtensionRegistry);
  // Wave 4 (B1-B4)
  registerGfdPresets(labExtensionRegistry);
  registerBathyImport(labExtensionRegistry);
  registerDriftersPerturb(labExtensionRegistry);
  registerBaroclinic(labExtensionRegistry);
  // Wave 5C (Epic E5.2)
  registerMohidImport(labExtensionRegistry);
  // Wave 9 (GFD Atlas — 14 Tier 1 & Tier 2 experiments)
  registerGfdAtlasPresets(labExtensionRegistry);
  // v5.0 (Planetary Spherical Cubed-Sphere GFD — 7 flagship planetary benchmarks)
  registerPlanetaryPresets(labExtensionRegistry);
}
