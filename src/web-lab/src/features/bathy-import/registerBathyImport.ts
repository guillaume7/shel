/**
 * Registers the Real-World Bathymetry & Coastline Importer into the shared
 * `labExtensionRegistry` via `registerBathymetrySourceTool`.
 */

import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';
import { BathymetryImporterPanel } from './BathymetryImporterPanel';

export const BATHY_IMPORT_TOOL_ID = 'real-bathymetry-importer';

export function registerBathyImport(registry: LabExtensionRegistry): () => void {
  return registry.registerBathymetrySourceTool({
    id: BATHY_IMPORT_TOOL_ID,
    label: 'Real-World Bathymetry Importer',
    component: BathymetryImporterPanel,
  });
}
