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
export {
  GFD_STRATIFIED_3D_PACK_ID,
  GFD_STRATIFIED_3D_PRESETS,
  GFD_WAVES_VORTICES_PACK_ID,
  GFD_WAVES_VORTICES_PRESETS,
  createBickleyKhJetPreset,
  createBoussinesqSolitonPreset,
  createCoastalUpwellingPreset,
  createDomeOverflowPreset,
  createEkmanPumpingPreset,
  createEstuarineSaltWedgePreset,
  createInternalTideRidgePreset,
  createLockExchangeIlicakPreset,
  createLockExchangeNonHydrostaticKHPreset,
  createMatsunoGillPreset,
  createPlanetaryRossbyPreset,
  createRiverPlumeYankovskyPreset,
  createTaylorAmphidromePreset,
  createTopographicRossbyPreset,
  createVortexMergerPreset,
} from './gfdAtlasPresets';
export { GfdTheoryBadge, type GfdTheoryBadgeProps } from './GfdTheoryBadge';
export {
  GFD_THEORY_DRAWER_ID,
  registerGfdAtlasPresets,
  registerGfdPresets,
} from './registerGfdPresets';
