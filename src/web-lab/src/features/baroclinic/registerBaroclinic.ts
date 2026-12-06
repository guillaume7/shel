/**
 * Registration helper for Wave 4 Stream B4 (Two-Layer Reduced-Gravity Baroclinic Mode).
 * Registers the `B4` preset pack and `baroclinic` Live Lab drawer into `labExtensionRegistry`.
 */

import {
  labExtensionRegistry,
  type LabExtensionRegistry,
} from '../../app/labExtensionRegistry';
import { BaroclinicControlDrawer } from './BaroclinicControlDrawer';
import { BAROCLINIC_PRESETS, BAROCLINIC_PRESET_PACK_ID } from './baroclinicPresets';

export const BAROCLINIC_DRAWER_ID = 'baroclinic';

export function registerBaroclinic(
  registry: LabExtensionRegistry = labExtensionRegistry,
): () => void {
  const disposePack = registry.registerPresetPack({
    id: BAROCLINIC_PRESET_PACK_ID,
    label: 'Two-Layer Baroclinic (B4)',
    presets: BAROCLINIC_PRESETS,
  });

  const disposeDrawer = registry.registerLiveLabDrawer({
    id: BAROCLINIC_DRAWER_ID,
    label: 'Baroclinic 2-Layer',
    badge: 'η₂',
    component: BaroclinicControlDrawer,
  });

  return () => {
    disposeDrawer();
    disposePack();
  };
}
