/**
 * Registration helper for Wave 4 Stream B1 (β-Plane Gyres, Coastal/Equatorial Kelvin Waves &
 * Sustained Channel Inflow Preset Pack + GFD Analytical Scales Drawer).
 */

import {
  labExtensionRegistry,
  type LabExtensionRegistry,
} from '../../app/labExtensionRegistry';
import { GFD_PRESET_PACK_ID, GFD_PRESETS } from './gfdPresets';
import { GfdTheoryBadge } from './GfdTheoryBadge';

export const GFD_THEORY_DRAWER_ID = 'b1-gfd-theory-scales';

export function registerGfdPresets(
  registry: LabExtensionRegistry = labExtensionRegistry,
): () => void {
  const unregisterPack = registry.registerPresetPack({
    id: GFD_PRESET_PACK_ID,
    label: 'GFD Gyres, Kelvin Waves & Wakes (B1)',
    presets: GFD_PRESETS,
  });
  const unregisterDrawer = registry.registerLiveLabDrawer({
    id: GFD_THEORY_DRAWER_ID,
    label: 'GFD Scales',
    badge: 'β',
    component: GfdTheoryBadge,
  });
  return () => {
    unregisterPack();
    unregisterDrawer();
  };
}
