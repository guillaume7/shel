import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';
import { AssimilationWorkspace } from './AssimilationWorkspace';

export function registerAssimilation(registry: LabExtensionRegistry): void {
  registry.registerWorkspaceTab({
    id: 'assimilation',
    label: 'DA / Adjoint',
    badge: 'v5.1',
    domHandle: 'nav.tab.assimilation',
    component: AssimilationWorkspace,
  });
}
