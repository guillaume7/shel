/**
 * Inspects a live WebGL/WebGL2 context (or Canvas2D fallback) to determine whether
 * rendering is truly running on a Hardware GPU vs Software WebGL (llvmpipe/SwiftShader)
 * vs Canvas2D CPU — used to display an honest visual GPU/CPU indicator badge across
 * 2D Cartesian, 3D Cartesian, and 3D Spherical Globe viewports.
 */

export interface RenderGpuBadgeInfo {
  hardwareGpu: boolean;
  label: string;
  rendererName: string;
  badgeClass: string;
}

const SOFTWARE_RENDERER_RE =
  /llvmpipe|swiftshader|software|microsoft basic render|mesa offscreen|lavapipe|subzero/i;

export function inspectWebGlGpuBadge(
  gl: WebGLRenderingContext | WebGL2RenderingContext | null | undefined,
  apiLabel: 'WebGL2' | 'WebGL' = 'WebGL',
): RenderGpuBadgeInfo {
  if (!gl) {
    return {
      hardwareGpu: false,
      label: 'CPU · Canvas2D',
      rendererName: 'Canvas2D Software Rasterizer',
      badgeClass: 'border-slate-700 bg-slate-900 text-slate-400',
    };
  }
  let rendererName = '';
  try {
    const ext = gl.getExtension('WEBGL_debug_renderer_info');
    if (ext) {
      rendererName = String(gl.getParameter(ext.UNMASKED_RENDERER_WEBGL) ?? '');
    }
    if (!rendererName) {
      rendererName = String(gl.getParameter(gl.RENDERER) ?? '');
    }
  } catch {
    rendererName = '';
  }

  const isSoftware = SOFTWARE_RENDERER_RE.test(rendererName);
  if (isSoftware) {
    return {
      hardwareGpu: false,
      label: `CPU · SW ${apiLabel}`,
      rendererName: rendererName || `Software ${apiLabel}`,
      badgeClass: 'border-amber-500/45 bg-amber-500/15 text-amber-200',
    };
  }

  return {
    hardwareGpu: true,
    label: `⚡ HW GPU · ${apiLabel}`,
    rendererName: rendererName || `Hardware ${apiLabel}`,
    badgeClass: 'border-emerald-500/55 bg-emerald-500/20 text-emerald-200',
  };
}
