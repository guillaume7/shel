/**
 * High-performance WebGL2 fragment-shader 2D scalar field renderer with automatic
 * graceful Canvas2D fallback for headless or non-WebGL2 environments.
 */

import {
  DEFAULT_DRY_COLOR,
  DEFAULT_LAND_COLOR,
  getColormapLUT,
  sampleColormap,
  type ColormapName,
} from './colormaps';

export interface Map2DRenderParams {
  nx: number;
  ny: number;
  field: Float32Array;
  wetMask?: Float32Array | null;
  staticMask?: Uint8Array | null;
  colormap: ColormapName;
  min: number;
  max: number;
  isBathymetryField?: boolean;
  showDryLandHatch?: boolean;
  /** Disable masking dry cells (e.g. when viewing wet_mask or bathymetry d) */
  maskDryCells?: boolean;
}

export interface Map2DRenderBackend {
  readonly mode: 'webgl2' | 'canvas2d';
  readonly glContext?: WebGL2RenderingContext | null;
  render(params: Map2DRenderParams): void;
  dispose(): void;
}

const VERT_SHADER = `#version 300 es
precision highp float;
in vec2 a_pos;
out vec2 v_uv;
void main() {
  v_uv = a_pos * 0.5 + 0.5;
  gl_Position = vec4(a_pos, 0.0, 1.0);
}
`;

const FRAG_SHADER = `#version 300 es
precision highp float;
precision highp sampler2D;

in vec2 v_uv;
out vec4 outColor;

uniform sampler2D u_fieldTex;
uniform sampler2D u_wetTex;
uniform sampler2D u_staticTex;
uniform sampler2D u_lutTex;

uniform vec2 u_gridSize;
uniform float u_min;
uniform float u_max;
uniform int u_topoPivot;
uniform int u_maskDry;
uniform int u_showHatch;
uniform int u_hasWet;
uniform int u_hasStatic;

float mapNormalized(float val) {
  if (u_topoPivot == 1) {
    if (val < 0.0) {
      float landSpan = max(1e-6, abs(min(u_min, -1.0)));
      float frac = clamp(abs(val) / landSpan, 0.0, 1.0);
      return clamp(0.49 * (1.0 - frac), 0.0, 0.49);
    } else {
      float oceanSpan = max(1e-6, max(u_max, 1.0));
      float frac = clamp(val / oceanSpan, 0.0, 1.0);
      return clamp(0.5 + 0.5 * frac, 0.5, 1.0);
    }
  }
  float span = u_max - u_min;
  if (abs(span) < 1e-30) return 0.5;
  return clamp((val - u_min) / span, 0.0, 1.0);
}

void main() {
  vec2 cellCoord = v_uv * u_gridSize - 0.5;
  ivec2 iMax = ivec2(u_gridSize) - ivec2(1);
  ivec2 nearCell = clamp(ivec2(floor(v_uv * u_gridSize)), ivec2(0), iMax);

  float staticVal = u_hasStatic == 1 ? texelFetch(u_staticTex, nearCell, 0).r : 1.0;
  float wetVal = u_hasWet == 1 ? texelFetch(u_wetTex, nearCell, 0).r : 1.0;

  bool isLand = (u_hasStatic == 1) && (staticVal < 0.5);
  bool isDry = (!isLand) && (u_hasWet == 1) && (wetVal < 0.5);

  if (u_maskDry == 1 && isLand) {
    vec3 base = vec3(0.184, 0.239, 0.310);
    if (u_showHatch == 1) {
      float stripe = mod(gl_FragCoord.x + gl_FragCoord.y, 8.0);
      if (stripe < 1.6) {
        base = vec3(0.278, 0.349, 0.443);
      }
    }
    outColor = vec4(base, 1.0);
    return;
  }

  if (u_maskDry == 1 && isDry) {
    vec3 base = vec3(0.565, 0.486, 0.376);
    if (u_showHatch == 1) {
      float stripe = mod(gl_FragCoord.x - gl_FragCoord.y, 7.0);
      if (stripe < 1.5) {
        base = vec3(0.710, 0.620, 0.478);
      }
    }
    outColor = vec4(base, 1.0);
    return;
  }

  // Smooth bilinear interpolation across wet neighbors, falling back to nearest at dry/land boundaries
  ivec2 c0 = clamp(ivec2(floor(cellCoord)), ivec2(0), iMax);
  ivec2 c1 = clamp(c0 + ivec2(1), ivec2(0), iMax);
  vec2 f = clamp(fract(cellCoord), 0.0, 1.0);

  float v00 = texelFetch(u_fieldTex, c0, 0).r;
  float v10 = texelFetch(u_fieldTex, ivec2(c1.x, c0.y), 0).r;
  float v01 = texelFetch(u_fieldTex, ivec2(c0.x, c1.y), 0).r;
  float v11 = texelFetch(u_fieldTex, c1, 0).r;

  bool allWet = true;
  if (u_maskDry == 1 && u_hasWet == 1) {
    float w00 = texelFetch(u_wetTex, c0, 0).r;
    float w10 = texelFetch(u_wetTex, ivec2(c1.x, c0.y), 0).r;
    float w01 = texelFetch(u_wetTex, ivec2(c0.x, c1.y), 0).r;
    float w11 = texelFetch(u_wetTex, c1, 0).r;
    allWet = (w00 >= 0.5 && w10 >= 0.5 && w01 >= 0.5 && w11 >= 0.5);
  }

  bool allFinite = !isnan(v00) && !isnan(v10) && !isnan(v01) && !isnan(v11);
  float val = (allWet && allFinite)
    ? mix(mix(v00, v10, f.x), mix(v01, v11, f.x), f.y)
    : texelFetch(u_fieldTex, nearCell, 0).r;

  if (isnan(val) || isinf(val)) {
    // Below-seabed Z-level rock / masked cell: render as distinct seabed slate-olive
    outColor = vec4(0.200, 0.255, 0.220, 1.0);
    return;
  }

  float t = mapNormalized(val);
  vec4 rgb = texture(u_lutTex, vec2(t, 0.5));
  outColor = vec4(rgb.rgb, 1.0);
}
`;

function compileShader(gl: WebGL2RenderingContext, type: number, source: string): WebGLShader | null {
  const shader = gl.createShader(type);
  if (!shader) return null;
  gl.shaderSource(shader, source);
  gl.compileShader(shader);
  if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) {
    gl.deleteShader(shader);
    return null;
  }
  return shader;
}

/**
 * Convert binary 0/1 static land/water mask into 0/255 Uint8Array for WebGL2 gl.R8
 * normalized texture upload (where UNSIGNED_BYTE 1 would otherwise sample as 1/255 < 0.5).
 */
export function packStaticMaskForR8(staticMask: Uint8Array, out?: Uint8Array): Uint8Array {
  const target = out && out.length === staticMask.length ? out : new Uint8Array(staticMask.length);
  for (let i = 0; i < staticMask.length; i++) {
    target[i] = staticMask[i] ? 255 : 0;
  }
  return target;
}

class WebGL2MapRenderer implements Map2DRenderBackend {
  readonly mode = 'webgl2' as const;

  get glContext(): WebGL2RenderingContext {
    return this.gl;
  }

  private gl: WebGL2RenderingContext;
  private program: WebGLProgram;
  private vao: WebGLVertexArrayObject | null;
  private vbo: WebGLBuffer | null;
  private fieldTex: WebGLTexture | null;
  private wetTex: WebGLTexture | null;
  private staticTex: WebGLTexture | null;
  private lutTex: WebGLTexture | null;

  private fieldDims: [number, number] = [0, 0];
  private wetDims: [number, number] = [0, 0];
  private staticDims: [number, number] = [0, 0];
  private staticScratch: Uint8Array = new Uint8Array(0);
  private lastColormap: ColormapName | null = null;
  private uniforms: Record<string, WebGLUniformLocation | null> = {};

  private constructor(
    gl: WebGL2RenderingContext,
    program: WebGLProgram,
    vao: WebGLVertexArrayObject | null,
    vbo: WebGLBuffer | null,
  ) {
    this.gl = gl;
    this.program = program;
    this.vao = vao;
    this.vbo = vbo;

    this.fieldTex = this.createDataTexture(gl.NEAREST);
    this.wetTex = this.createDataTexture(gl.NEAREST);
    this.staticTex = this.createDataTexture(gl.NEAREST);
    this.lutTex = this.createDataTexture(gl.LINEAR);

    const names = [
      'u_fieldTex',
      'u_wetTex',
      'u_staticTex',
      'u_lutTex',
      'u_gridSize',
      'u_min',
      'u_max',
      'u_topoPivot',
      'u_maskDry',
      'u_showHatch',
      'u_hasWet',
      'u_hasStatic',
    ];
    for (const name of names) {
      this.uniforms[name] = gl.getUniformLocation(program, name);
    }
  }

  static tryCreate(canvas: HTMLCanvasElement): WebGL2MapRenderer | null {
    let gl: WebGL2RenderingContext | null = null;
    try {
      gl = canvas.getContext('webgl2', {
        alpha: false,
        antialias: false,
        preserveDrawingBuffer: true,
        powerPreference: 'high-performance',
      });
    } catch {
      return null;
    }
    if (!gl) return null;

    const vs = compileShader(gl, gl.VERTEX_SHADER, VERT_SHADER);
    const fs = compileShader(gl, gl.FRAGMENT_SHADER, FRAG_SHADER);
    if (!vs || !fs) {
      if (vs) gl.deleteShader(vs);
      if (fs) gl.deleteShader(fs);
      return null;
    }

    const program = gl.createProgram();
    if (!program) {
      gl.deleteShader(vs);
      gl.deleteShader(fs);
      return null;
    }
    gl.attachShader(program, vs);
    gl.attachShader(program, fs);
    gl.linkProgram(program);
    gl.deleteShader(vs);
    gl.deleteShader(fs);

    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
      gl.deleteProgram(program);
      return null;
    }

    const vao = gl.createVertexArray();
    const vbo = gl.createBuffer();
    gl.bindVertexArray(vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, vbo);
    gl.bufferData(
      gl.ARRAY_BUFFER,
      new Float32Array([-1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, 1]),
      gl.STATIC_DRAW,
    );
    const posLoc = gl.getAttribLocation(program, 'a_pos');
    gl.enableVertexAttribArray(posLoc);
    gl.vertexAttribPointer(posLoc, 2, gl.FLOAT, false, 0, 0);
    gl.bindVertexArray(null);

    return new WebGL2MapRenderer(gl, program, vao, vbo);
  }

  private createDataTexture(filter: number): WebGLTexture | null {
    const gl = this.gl;
    const tex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, filter);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, filter);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    return tex;
  }

  render(params: Map2DRenderParams): void {
    const gl = this.gl;
    const {
      nx,
      ny,
      field,
      wetMask = null,
      staticMask = null,
      colormap,
      min,
      max,
      isBathymetryField = false,
      showDryLandHatch = true,
      maskDryCells = true,
    } = params;

    if (nx <= 0 || ny <= 0 || field.length < nx * ny) return;

    gl.viewport(0, 0, gl.canvas.width, gl.canvas.height);
    gl.useProgram(this.program);
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);

    // Upload R32F scalar field (allocate per-texture if dimensions changed)
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, this.fieldTex);
    if (this.fieldDims[0] !== nx || this.fieldDims[1] !== ny) {
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.R32F, nx, ny, 0, gl.RED, gl.FLOAT, field);
      this.fieldDims = [nx, ny];
    } else {
      gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, nx, ny, gl.RED, gl.FLOAT, field);
    }

    // Upload wet mask (allocate independently so late-arriving wetMask never calls texSubImage2D on 0x0)
    gl.activeTexture(gl.TEXTURE1);
    gl.bindTexture(gl.TEXTURE_2D, this.wetTex);
    const hasWet = Boolean(wetMask && wetMask.length >= nx * ny);
    if (hasWet && wetMask) {
      if (this.wetDims[0] !== nx || this.wetDims[1] !== ny) {
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.R32F, nx, ny, 0, gl.RED, gl.FLOAT, wetMask);
        this.wetDims = [nx, ny];
      } else {
        gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, nx, ny, gl.RED, gl.FLOAT, wetMask);
      }
    }

    // Upload static mask normalized to 0/255 so gl.R8 samples as 0.0 (land) / 1.0 (water)
    gl.activeTexture(gl.TEXTURE2);
    gl.bindTexture(gl.TEXTURE_2D, this.staticTex);
    const hasStatic = Boolean(staticMask && staticMask.length >= nx * ny);
    if (hasStatic && staticMask) {
      this.staticScratch = packStaticMaskForR8(staticMask, this.staticScratch);
      if (this.staticDims[0] !== nx || this.staticDims[1] !== ny) {
        gl.texImage2D(
          gl.TEXTURE_2D,
          0,
          gl.R8,
          nx,
          ny,
          0,
          gl.RED,
          gl.UNSIGNED_BYTE,
          this.staticScratch,
        );
        this.staticDims = [nx, ny];
      } else {
        gl.texSubImage2D(
          gl.TEXTURE_2D,
          0,
          0,
          0,
          nx,
          ny,
          gl.RED,
          gl.UNSIGNED_BYTE,
          this.staticScratch,
        );
      }
    }

    // Upload colormap LUT when changed
    gl.activeTexture(gl.TEXTURE3);
    gl.bindTexture(gl.TEXTURE_2D, this.lutTex);
    if (this.lastColormap !== colormap) {
      const lut = getColormapLUT(colormap);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 256, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, lut.rgba8);
      this.lastColormap = colormap;
    }

    gl.uniform1i(this.uniforms.u_fieldTex, 0);
    gl.uniform1i(this.uniforms.u_wetTex, 1);
    gl.uniform1i(this.uniforms.u_staticTex, 2);
    gl.uniform1i(this.uniforms.u_lutTex, 3);
    gl.uniform2f(this.uniforms.u_gridSize, nx, ny);
    gl.uniform1f(this.uniforms.u_min, min);
    gl.uniform1f(this.uniforms.u_max, max);
    gl.uniform1i(this.uniforms.u_topoPivot, colormap === 'TopoBathy' || isBathymetryField ? 1 : 0);
    gl.uniform1i(this.uniforms.u_maskDry, maskDryCells ? 1 : 0);
    gl.uniform1i(this.uniforms.u_showHatch, showDryLandHatch ? 1 : 0);
    gl.uniform1i(this.uniforms.u_hasWet, hasWet ? 1 : 0);
    gl.uniform1i(this.uniforms.u_hasStatic, hasStatic ? 1 : 0);

    gl.bindVertexArray(this.vao);
    gl.drawArrays(gl.TRIANGLES, 0, 6);
    gl.bindVertexArray(null);
  }

  dispose(): void {
    const gl = this.gl;
    if (this.fieldTex) gl.deleteTexture(this.fieldTex);
    if (this.wetTex) gl.deleteTexture(this.wetTex);
    if (this.staticTex) gl.deleteTexture(this.staticTex);
    if (this.lutTex) gl.deleteTexture(this.lutTex);
    if (this.vbo) gl.deleteBuffer(this.vbo);
    if (this.vao) gl.deleteVertexArray(this.vao);
    gl.deleteProgram(this.program);
  }
}

class Canvas2DMapRenderer implements Map2DRenderBackend {
  readonly mode = 'canvas2d' as const;

  private canvas: HTMLCanvasElement;
  private ctx: CanvasRenderingContext2D | null;
  private offscreen: HTMLCanvasElement | null = null;
  private offCtx: CanvasRenderingContext2D | null = null;
  private imageData: ImageData | null = null;

  constructor(canvas: HTMLCanvasElement) {
    this.canvas = canvas;
    try {
      this.ctx = canvas.getContext('2d');
    } catch {
      this.ctx = null;
    }
  }

  render(params: Map2DRenderParams): void {
    const ctx = this.ctx;
    if (!ctx) return;

    const {
      nx,
      ny,
      field,
      wetMask = null,
      staticMask = null,
      colormap,
      min,
      max,
      isBathymetryField = false,
      showDryLandHatch = true,
      maskDryCells = true,
    } = params;

    if (nx <= 0 || ny <= 0 || field.length < nx * ny) return;

    if (!this.offscreen || this.offscreen.width !== nx || this.offscreen.height !== ny) {
      if (typeof document !== 'undefined') {
        this.offscreen = document.createElement('canvas');
        this.offscreen.width = nx;
        this.offscreen.height = ny;
        try {
          this.offCtx = this.offscreen.getContext('2d');
        } catch {
          this.offCtx = null;
        }
        this.imageData = this.offCtx ? this.offCtx.createImageData(nx, ny) : null;
      }
    }

    if (!this.offscreen || !this.offCtx || !this.imageData) {
      // Minimal headless fallback (e.g. jsdom without canvas package)
      ctx.fillStyle = '#0f172a';
      ctx.fillRect(0, 0, this.canvas.width, this.canvas.height);
      return;
    }

    const pixels = this.imageData.data;
    const topoZeroPivot = colormap === 'TopoBathy' || isBathymetryField;

    for (let j = 0; j < ny; j++) {
      // Flip Y so j=0 (South) renders at bottom of canvas and j=ny-1 (North) at top
      const imgRow = ny - 1 - j;
      for (let i = 0; i < nx; i++) {
        const idx = j * nx + i;
        const isLand = Boolean(maskDryCells && staticMask && staticMask[idx] === 0);
        const isDry = Boolean(maskDryCells && !isLand && wetMask && wetMask[idx] < 0.5);

        let r: number;
        let g: number;
        let b: number;
        let a: number;

        if (isLand) {
          const hatch = showDryLandHatch && (i + j) % 3 === 0;
          r = hatch ? 71 : DEFAULT_LAND_COLOR[0];
          g = hatch ? 89 : DEFAULT_LAND_COLOR[1];
          b = hatch ? 113 : DEFAULT_LAND_COLOR[2];
          a = 255;
        } else if (isDry) {
          const hatch = showDryLandHatch && (i - j + 1024) % 3 === 0;
          r = hatch ? 181 : DEFAULT_DRY_COLOR[0];
          g = hatch ? 158 : DEFAULT_DRY_COLOR[1];
          b = hatch ? 122 : DEFAULT_DRY_COLOR[2];
          a = 255;
        } else {
          const val = field[idx];
          if (!Number.isFinite(val)) {
            // Below-seabed Z-level rock / masked cell: distinct seabed slate-olive
            const hatch = showDryLandHatch && (i + j) % 3 === 0;
            r = hatch ? 61 : 51;
            g = hatch ? 76 : 65;
            b = hatch ? 66 : 56;
            a = 255;
          } else {
            [r, g, b, a] = sampleColormap(colormap, val, min, max, { topoZeroPivot });
          }
        }

        const p = (imgRow * nx + i) * 4;
        pixels[p] = r;
        pixels[p + 1] = g;
        pixels[p + 2] = b;
        pixels[p + 3] = a;
      }
    }

    this.offCtx.putImageData(this.imageData, 0, 0);
    ctx.imageSmoothingEnabled = true;
    ctx.drawImage(this.offscreen, 0, 0, this.canvas.width, this.canvas.height);
  }

  dispose(): void {
    this.offscreen = null;
    this.offCtx = null;
    this.imageData = null;
    this.ctx = null;
  }
}

/**
 * Create a WebGL2 map renderer when available, or gracefully fall back to Canvas2D.
 */
export function createMap2DRenderer(
  canvas: HTMLCanvasElement,
  preferWebGL2 = true,
): Map2DRenderBackend {
  if (preferWebGL2) {
    const glRenderer = WebGL2MapRenderer.tryCreate(canvas);
    if (glRenderer) return glRenderer;
  }
  return new Canvas2DMapRenderer(canvas);
}
