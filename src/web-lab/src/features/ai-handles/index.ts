/**
 * Barrel exports for Stream X1: In-Browser AI-Friendly Handles,
 * Input/Output Data Exporters & Visual Spotlight Engine.
 */

export {
  DOM_HANDLES,
  DOM_HANDLE_IDS,
  getOwningTabForDomHandle,
  listPresentDomHandles,
  queryDomHandle,
  type CoreLabTab,
  type DomHandleId,
  type DomHandleMeta,
  type DomHandleSpace,
} from './domHandles';

export {
  TELEMETRY_CSV_COLUMNS,
  buildFieldCsv,
  buildScenarioJson,
  buildSnapshotJson,
  buildTelemetryCsv,
  escapeCsvCell,
  triggerBrowserDownload,
  type BuildFieldCsvParams,
  type BuildSnapshotJsonParams,
  type TelemetryCsvRow,
} from './exporters';

export {
  BATHYMETRY_SCULPT_OP_NAMES,
  sculptBathymetryOps,
  type BathymetrySculptOp,
  type BathymetrySculptResult,
  type ChannelStraitBathymetryOp,
  type FlattenBathymetryOp,
  type IslandCircleBathymetryOp,
  type LandRectBathymetryOp,
  type SeamountBathymetryOp,
  type SlopingBeachBathymetryOp,
  type TrenchBathymetryOp,
} from './bathymetrySculpt';

export {
  createShelLabBridge,
  validateValueAgainstSchema,
  type CreateShelLabBridgeOptions,
  type LabControlAdapter,
  type RunUntilOutcome,
  type RunUntilParams,
  type StencilOpenRequest,
  type TelemetryViewState,
} from './handleRegistry';

export {
  SHEL_RPC_REPLY_SOURCE,
  SHEL_RPC_REQUEST_SOURCE,
  mountWindowBridge,
  type MountWindowBridgeOptions,
  type ShelRpcReplyMessage,
  type ShelRpcRequestMessage,
} from './windowBridge';

export { SpotlightOverlay, type SpotlightOverlayProps } from './SpotlightOverlay';

export {
  createScientificWebHandles,
  reconstructOpenAlexAbstract,
  sanitizeShelRepoPath,
  windSpeedDirToUv,
  type ScientificWebToolsOptions,
} from './scientificWebTools';
