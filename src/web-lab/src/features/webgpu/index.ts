export { WebGpuComputeWorkspace } from './WebGpuComputeWorkspace';
export { registerWebGpu } from './registerWebGpu';
export { detectWebGpuCapabilities, type WebGpuCapabilities } from './webgpuDetect';
export {
  HybridSweComputeEngine,
  type SweComputeConfig,
  type ComputeStepStats,
} from './webgpuSweEngine';
export { SWE_MOMENTUM_WGSL, SWE_CONTINUITY_WGSL } from './sweComputeWgsl';
export {
  HybridHydro3dComputeEngine,
  makeDefaultHydro3dConfig,
  type Hydro3dComputeConfig,
  type Hydro3dStepStats,
} from './webgpuHydro3dEngine';
export {
  HYDRO3D_COMMON_WGSL,
  HYDRO3D_EOS_PG_WGSL,
  HYDRO3D_MOMENTUM_WGSL,
  HYDRO3D_CONTINUITY_WGSL,
  HYDRO3D_TRACERS_WGSL,
} from './hydro3dWgsl';
