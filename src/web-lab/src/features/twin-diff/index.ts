/**
 * Barrel exports for Wave 3 Stream A1: Twin-Engine Split-Screen A/B Diff Mode.
 */

export {
  BUILT_IN_DUEL_PRESETS,
  cloneScenarioConfig,
  createBuiltInDuelPresets,
  createCustomDuelFromScenario,
  mergeScenarioPatch,
  summarizeScenarioDiff,
  type ScenarioDiffEntry,
  type TwinDuelPreset,
} from './duelPresets';

export {
  DEFAULT_TWIN_ACTIVE_FIELDS,
  computeFieldDiff,
  createDualWorkerController,
  type DiffMetrics,
  type DualControllerState,
  type DualControllerStatus,
  type DualFrameSnapshot,
  type DualTelemetrySample,
  type DualWorkerController,
  type DualWorkerControllerOptions,
  type SimWorkerClientFactory,
} from './dualWorkerController';

export {
  TwinDiffCanvasGrid,
  type TwinDiffCanvasGridProps,
} from './TwinDiffCanvasGrid';

export {
  TwinTelemetryChart,
  type TwinTelemetryChartProps,
} from './TwinTelemetryChart';

export { TwinDiffWorkspace } from './TwinDiffWorkspace';

export { TWIN_DIFF_TAB_ID, registerTwinDiff } from './registerTwinDiff';
