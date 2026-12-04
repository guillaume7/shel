/**
 * Extension registration helper for Wave 3 Stream A1 (Twin-Engine Split-Screen A/B Diff Mode).
 * Registers the `twin-diff` workspace tab into `labExtensionRegistry` without touching `App.tsx`.
 */

import {
  labExtensionRegistry,
  type LabExtensionRegistry,
} from '../../app/labExtensionRegistry';
import { TwinDiffWorkspace } from './TwinDiffWorkspace';

export const TWIN_DIFF_TAB_ID = 'twin-diff';

export function registerTwinDiff(
  registry: LabExtensionRegistry = labExtensionRegistry,
): () => void {
  return registry.registerWorkspaceTab({
    id: TWIN_DIFF_TAB_ID,
    label: 'Twin Diff',
    badge: 'A/B',
    domHandle: 'tab-twin-diff',
    component: TwinDiffWorkspace,
  });
}
