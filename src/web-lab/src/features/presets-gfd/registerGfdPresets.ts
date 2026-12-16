/**
 * Registration helper for Wave 4 Stream B1 (β-Plane Gyres, Coastal/Equatorial Kelvin Waves &
 * Sustained Channel Inflow Preset Pack + GFD Analytical Scales Drawer).
 */

import {
  labExtensionRegistry,
  type LabExtensionRegistry,
} from '../../app/labExtensionRegistry';
import { GFD_PRESET_PACK_ID, GFD_PRESETS } from './gfdPresets';
import { HYDRO3D_PRESET_PACK_ID, HYDRO3D_PRESETS } from './hydro3dPresets';
import {
  GFD_STRATIFIED_3D_PACK_ID,
  GFD_STRATIFIED_3D_PRESETS,
  GFD_WAVES_VORTICES_PACK_ID,
  GFD_WAVES_VORTICES_PRESETS,
} from './gfdAtlasPresets';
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
  const unregister3DPack = registry.registerPresetPack({
    id: HYDRO3D_PRESET_PACK_ID,
    label: '3D Hydrostatic & 1D Mixing Benchmarks (Stage 2)',
    presets: HYDRO3D_PRESETS,
  });
  const unregisterDrawer = registry.registerLiveLabDrawer({
    id: GFD_THEORY_DRAWER_ID,
    label: 'GFD Scales',
    badge: 'β',
    component: GfdTheoryBadge,
  });
  return () => {
    unregisterPack();
    unregister3DPack();
    unregisterDrawer();
  };
}

export function registerGfdAtlasPresets(
  registry: LabExtensionRegistry = labExtensionRegistry,
): () => void {
  const unregisterWaves = registry.registerPresetPack({
    id: GFD_WAVES_VORTICES_PACK_ID,
    label: 'Rotating Waves, Vortices & KdV Solitons (Wave 9)',
    presets: GFD_WAVES_VORTICES_PRESETS,
  });
  const unregisterStratified3D = registry.registerPresetPack({
    id: GFD_STRATIFIED_3D_PACK_ID,
    label: '3D Stratified Shelf, Plumes & Overflows (Wave 9)',
    presets: GFD_STRATIFIED_3D_PRESETS,
  });
  return () => {
    unregisterWaves();
    unregisterStratified3D();
  };
}
