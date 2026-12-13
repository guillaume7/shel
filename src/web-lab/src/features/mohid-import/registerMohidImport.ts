/**
 * Registers the Native MOHID ZIP Importer into the shared `labExtensionRegistry`.
 */

import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';
import { MohidImporterPanel } from './MohidImporterPanel';

export const MOHID_IMPORT_TOOL_ID = 'mohid-zip-importer';

export function registerMohidImport(registry: LabExtensionRegistry): () => void {
  return registry.registerBathymetrySourceTool({
    id: MOHID_IMPORT_TOOL_ID,
    label: 'Native MOHID Project ZIP Importer',
    component: MohidImporterPanel,
  });
}
