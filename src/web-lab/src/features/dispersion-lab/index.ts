export {
  amplificationFactor,
  computeCfl,
  computeDiffusionNumber,
  computeDispersionCut,
  computeEnergyHalfLifeSteps,
  computeHeatmapGrid,
  computePecletNumber,
  computeStabilitySummary,
  DEFAULT_DISPERSION_PARAMS,
  discreteLaplacianK2,
  forwardEulerAmplification,
  gravityWaveSpeed,
  groupVelocityArakawa,
  groupVelocityExact,
  leapfrogAsselinAmplification,
  omegaArakawa,
  omegaArakawaPhysical,
  omegaExact,
  paramsFromScenario,
  rk2HeunAmplification,
  rossbyRadius,
  type AmplificationResult,
  type ArakawaGrid,
  type ComplexNumber,
  type CutDirection,
  type DispersionParams,
  type DispersionPoint,
  type HeatmapFieldKind,
  type HeatmapGrid,
  type StabilitySummary,
  type StabilityVerdict,
  type TimeScheme,
} from './spectralMath';

export {
  ArakawaGridCompareChart,
  type ArakawaGridCompareChartProps,
  type DispersionMetric,
} from './ArakawaGridCompareChart';

export { VonNeumannHeatmap, type VonNeumannHeatmapProps } from './VonNeumannHeatmap';
export { FormulaCard, type FormulaCardProps } from './FormulaCard';
export { DispersionLabWorkspace } from './DispersionLabWorkspace';
export {
  DISPERSION_LAB_DOM_HANDLE,
  DISPERSION_LAB_TAB_ID,
  registerDispersionLab,
} from './registerDispersionLab';
