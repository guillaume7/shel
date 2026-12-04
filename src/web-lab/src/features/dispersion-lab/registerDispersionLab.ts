import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';
import { DispersionLabWorkspace } from './DispersionLabWorkspace';

export const DISPERSION_LAB_TAB_ID = 'dispersion-lab';
export const DISPERSION_LAB_DOM_HANDLE = 'tab-dispersion-lab';

/**
 * Register the Wave 3 Stream A2 Interactive von Neumann Stability & Dispersion Analyzer
 * as a workspace tab in the shared LabExtensionRegistry.
 */
export function registerDispersionLab(registry: LabExtensionRegistry): () => void {
  return registry.registerWorkspaceTab({
    id: DISPERSION_LAB_TAB_ID,
    label: 'Dispersion Lab',
    badge: 'vN',
    domHandle: DISPERSION_LAB_DOM_HANDLE,
    component: DispersionLabWorkspace,
  });
}
