/**
 * Registration helper for Wave 4 Stream B3 (Interactive Perturbations & Lagrangian Drifters).
 * Registers the `drifters-perturb` Live Lab drawer into `labExtensionRegistry`.
 */

import {
  labExtensionRegistry,
  type LabExtensionRegistry,
} from '../../app/labExtensionRegistry';
import { DriftersPerturbDrawer } from './DriftersPerturbDrawer';

export function registerDriftersPerturb(
  registry: LabExtensionRegistry = labExtensionRegistry,
): () => void {
  return registry.registerLiveLabDrawer({
    id: 'drifters-perturb',
    label: 'Interact & Drifters',
    badge: 'LIVE',
    component: DriftersPerturbDrawer,
  });
}
