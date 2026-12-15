export {
  GFD_PRESETS,
  GFD_PRESET_PACK_ID,
  computeGfdAnalyticalScales,
  createCoastalKelvinPreset,
  createEquatorialKelvinPreset,
  createMunkDoubleGyrePreset,
  createStommelGyrePreset,
  createVonKarmanSustainedPreset,
  type GfdAnalyticalScales,
} from './gfdPresets';
export {
  HYDRO3D_PRESETS,
  HYDRO3D_PRESET_PACK_ID,
  createMahdinia2017GaussianVortexPreset,
  createOwsPapa1DPreset,
  createTartinville1998FreshwaterCylinderPreset,
  createVerzicco1997VortexPreset,
} from './hydro3dPresets';
export { GfdTheoryBadge, type GfdTheoryBadgeProps } from './GfdTheoryBadge';
export { GFD_THEORY_DRAWER_ID, registerGfdPresets } from './registerGfdPresets';
