export { ModelBuilderWorkspace, type ModelBuilderWorkspaceProps } from './ModelBuilderWorkspace';
export { default } from './ModelBuilderWorkspace';

export { PresetGallery, type PresetGalleryProps } from './PresetGallery';
export { BathymetryKit, type BathymetryKitProps } from './BathymetryKit';
export { InitialSurfaceKit, type InitialSurfaceKitProps } from './InitialSurfaceKit';
export { PhysicsForcingKit, type PhysicsForcingKitProps } from './PhysicsForcingKit';
export { CflGuardBanner, type CflGuardBannerProps } from './CflGuardBanner';
export { CriticalParamsPanel, type CriticalParamsPanelProps } from './CriticalParamsPanel';
export { resolveCriticalSliders, type CriticalSliderSpec } from './criticalParamSliders';
export { VerticalGridPreview, type VerticalGridPreviewProps } from './VerticalGridPreview';
export {
  OpenBoundaryKit,
  buildCombinedStencilLink,
  buildStencilLinkForSide,
  type CompassSide,
  type OpenBoundaryKitProps,
} from './OpenBoundaryKit';
export { WettingDryingKit, type WettingDryingKitProps } from './WettingDryingKit';
export {
  InteractiveCanvasSculptor,
  type InteractiveCanvasSculptorProps,
  type PreviewLayer,
  type SculptTool,
} from './InteractiveCanvasSculptor';

export { SCENARIO_PRESETS, getPresetById, type PresetCategory, type ScenarioPresetMeta } from './presets';
export {
  EARTH_RADIUS_M,
  OMEGA_EARTH,
  computeStabilityMetrics,
  computeWindDragCd,
  computeWindStress,
  coriolisFromLatitude,
  latitudeFromF0,
  roundSafeDt,
  windFromSpeedAngle,
  windToSpeedAngle,
  type StabilityMetrics,
  type StabilityStatus,
} from './physics';
export {
  applyBathymetryBrush,
  applyElevationBrush,
  computeDryWetStats,
  evaluateBathymetry,
  evaluateInitialElevation,
  evaluateInitialTracer,
  evaluateInitialVelocity,
  type BathymetryBrushTool,
  type DryWetStats,
  type ElevationBrushTool,
} from './fieldSynthesis';
export {
  decodeScenarioFromUrlToken,
  encodeScenarioToUrlToken,
  parseScenarioJson,
  serializeScenarioJson,
  type ParseScenarioResult,
} from './serialization';
