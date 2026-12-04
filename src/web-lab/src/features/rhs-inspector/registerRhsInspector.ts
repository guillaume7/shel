/**
 * Registration helper for Stream A4 (Live RHS Force-Balance Inspector).
 * Registers the `force-balance` Live Lab drawer into `labExtensionRegistry`.
 */

import {
  labExtensionRegistry,
  type LabExtensionRegistry,
} from '../../app/labExtensionRegistry';
import { ForceBalanceDrawer } from './ForceBalanceDrawer';

export function registerRhsInspector(
  registry: LabExtensionRegistry = labExtensionRegistry,
): () => void {
  return registry.registerLiveLabDrawer({
    id: 'force-balance',
    label: 'Force Balance',
    badge: 'RHS',
    component: ForceBalanceDrawer,
  });
}
