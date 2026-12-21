import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';
import { MissionsWorkspace } from './MissionsWorkspace';

export function registerMissions(registry: LabExtensionRegistry): void {
  registry.registerWorkspaceTab({
    id: 'missions',
    label: 'Missions',
    badge: 'v5.2',
    domHandle: 'nav.tab.missions',
    component: MissionsWorkspace,
  });
}
