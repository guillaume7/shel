import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';
import { WebGpuComputeWorkspace } from './WebGpuComputeWorkspace';

export function registerWebGpu(registry: LabExtensionRegistry): void {
  registry.registerWorkspaceTab({
    id: 'webgpu',
    label: 'WebGPU',
    badge: 'v5.3',
    domHandle: 'nav.tab.webgpu',
    component: WebGpuComputeWorkspace,
  });
}
