import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { Box, Eye, HelpCircle, Layers, RotateCcw, Ruler, Sparkles, Wind } from 'lucide-react';
import type { FieldKey, FrameEvent, Hydro3DPropertyKey, TwoLayerConfig } from '../../contracts';
import {
  COLORMAP_NAMES,
  computeFieldRange,
  getColormapLUT,
  sampleColormap,
  type ColormapName,
} from './colormaps';
import { extractCoastlineSegments } from './contours';
import {
  FIELD_DESCRIPTORS,
  formatScientific,
  SURFACE_3D_FIELD_KEYS,
} from './fieldMetadata';
import { inspectWebGlGpuBadge, type RenderGpuBadgeInfo } from './gpuBadgeHelper';
import {
  build3DIsosurfaceMesh,
  build3DSliceCurtainMesh,
  computeHydro3DVolumeRange,
  extractHydro3DLayerSlice,
  getHydro3DVolumeArray,
  HYDRO3D_PROPERTY_KEYS,
  HYDRO3D_PROPERTY_META,
  layerZMidMeters,
  sampleHydro3DVerticalSlice2D,
} from './hydro3dVizHelpers';
import {
  build3DQuiverSegments,
  build3DStreamlineSegments,
  build3DVolumeQuiverSegments,
  build3DVolumeStreamlineSegments,
} from './surface3DVectorHelpers';
import type { TransectEndpoints } from './telemetryStore';

export type Layer3DDisplayMode = 'both' | 'l1' | 'l2';
export type Hydro3DRenderMode = 'layers' | 'isosurface' | 'surface2d';
export type Hydro3DLayerStackMode = 'stack' | 'single';

export interface Surface3DViewportProps {
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  bathymetry: Float32Array;
  staticMask: Uint8Array;
  frame: FrameEvent | null;
  activeField: FieldKey;
  onChangeField: (field: FieldKey) => void;
  onOpenLexicon: (entryId: string) => void;
  /** Optional 2-layer configuration; when enabled, renders both η₁ free surface and η₂ pycnocline in 3D. */
  twoLayer?: TwoLayerConfig | null;
  /** Optional callback notifying parent when 3D UV/streamline overlays need velocity fields streamed. */
  onVectorOverlayChange?: (enabled: boolean) => void;
  /** Wave 8 v3.1: Full 3D hydrostatic/baroclinic rendering controls. */
  stage2Enabled?: boolean;
  hydro3dColorProp?: Hydro3DPropertyKey;
  onChangeHydro3DColorProp?: (prop: Hydro3DPropertyKey) => void;
  hydro3dIsoProp?: Hydro3DPropertyKey;
  onChangeHydro3DIsoProp?: (prop: Hydro3DPropertyKey) => void;
  hydro3dLayerK?: number;
  sharedTransect?: TransectEndpoints | null;
  onChangeTransect?: (next: TransectEndpoints | null) => void;
}

type CameraPreset = 'oblique' | 'top' | 'coastal';

const WATER_VERTEX_SHADER = `
  attribute float aScalar;
  attribute float aWet;
  varying float vScalar;
  varying float vWet;
  varying vec3 vNormalWorld;
  varying vec3 vWorldPos;

  void main() {
    vScalar = aScalar;
    vWet = aWet;
    vec4 worldPos = modelMatrix * vec4(position, 1.0);
    vWorldPos = worldPos.xyz;
    vNormalWorld = normalize(mat3(modelMatrix) * normal);
    gl_Position = projectionMatrix * viewMatrix * worldPos;
  }
`;

const WATER_FRAGMENT_SHADER = `
  precision highp float;
  uniform sampler2D uLut;
  uniform float uMin;
  uniform float uMax;
  uniform float uOpacity;
  uniform vec3 uLightDir;

  varying float vScalar;
  varying float vWet;
  varying vec3 vNormalWorld;
  varying vec3 vWorldPos;

  void main() {
    if (vWet < 0.45) {
      discard;
    }
    float span = uMax - uMin;
    float t = abs(span) < 1e-30 ? 0.5 : clamp((vScalar - uMin) / span, 0.0, 1.0);
    vec3 baseColor = texture2D(uLut, vec2(t, 0.5)).rgb;

    vec3 N = normalize(vNormalWorld);
    if (!gl_FrontFacing) N = -N;
    vec3 L = normalize(uLightDir);
    vec3 V = normalize(cameraPosition - vWorldPos);
    vec3 H = normalize(L + V);

    float diff = max(dot(N, L), 0.0);
    float spec = pow(max(dot(N, H), 0.0), 42.0) * 0.28;
    float fresnel = pow(1.0 - max(dot(N, V), 0.0), 3.0) * 0.14;

    vec3 lit = baseColor * (0.48 + 0.58 * diff) + vec3(0.85, 0.95, 1.0) * (spec + fresnel);
    gl_FragColor = vec4(lit, uOpacity);
  }
`;

const STREAMLINE_VERTEX_SHADER = `
  attribute float aPhase;
  varying float vPhase;
  void main() {
    vPhase = aPhase;
    gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
  }
`;

const STREAMLINE_FRAGMENT_SHADER = `
  precision highp float;
  uniform float uTime;
  uniform vec3 uBaseColor;
  uniform vec3 uHeadColor;
  varying float vPhase;
  void main() {
    float wave = fract(vPhase * 1.4 - uTime * 0.72);
    float comet = pow(wave, 3.2);
    vec3 col = mix(uBaseColor, uHeadColor, comet);
    float alpha = 0.22 + 0.76 * comet;
    gl_FragColor = vec4(col, alpha);
  }
`;

function logSliderToExaggeration(sliderVal: number): number {
  // sliderVal in [0, 100] -> [1, 5000] logarithmically
  const minLog = Math.log10(1);
  const maxLog = Math.log10(5000);
  return Math.round(Math.pow(10, minLog + (sliderVal / 100) * (maxLog - minLog)));
}

function exaggerationToLogSlider(exag: number): number {
  const clamped = Math.max(1, Math.min(5000, exag));
  return (Math.log10(clamped) / Math.log10(5000)) * 100;
}

/**
 * Build indexed grid geometry with nx * ny vertices where index = j * nx + i
 * (j=0 South -> +Z, j=ny-1 North -> -Z, i=0 West -> -X, i=nx-1 East -> +X).
 */
function buildGridGeometry(nx: number, ny: number, widthX: number, depthZ: number): THREE.BufferGeometry {
  const count = nx * ny;
  const positions = new Float32Array(count * 3);
  const uvs = new Float32Array(count * 2);

  for (let j = 0; j < ny; j++) {
    const v = ny > 1 ? j / (ny - 1) : 0.5;
    const z = (0.5 - v) * depthZ; // j=0 South -> +depthZ/2, j=ny-1 North -> -depthZ/2
    for (let i = 0; i < nx; i++) {
      const u = nx > 1 ? i / (nx - 1) : 0.5;
      const x = (u - 0.5) * widthX;
      const idx = j * nx + i;
      positions[idx * 3] = x;
      positions[idx * 3 + 1] = 0;
      positions[idx * 3 + 2] = z;
      uvs[idx * 2] = u;
      uvs[idx * 2 + 1] = v;
    }
  }

  const indices: number[] = [];
  for (let j = 0; j < ny - 1; j++) {
    for (let i = 0; i < nx - 1; i++) {
      const a = j * nx + i;
      const b = j * nx + (i + 1);
      const c = (j + 1) * nx + i;
      const d = (j + 1) * nx + (i + 1);
      // CCW winding when viewed from +Y (above)
      indices.push(a, b, d);
      indices.push(a, d, c);
    }
  }

  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  geom.setAttribute('uv', new THREE.BufferAttribute(uvs, 2));
  geom.setIndex(indices);
  return geom;
}

interface SceneHandles {
  renderer: THREE.WebGLRenderer;
  scene: THREE.Scene;
  camera: THREE.PerspectiveCamera;
  controls: OrbitControls;
  seabedMesh: THREE.Mesh | null;
  waterMesh: THREE.Mesh | null;
  waterMaterial: THREE.ShaderMaterial | null;
  lutTexture: THREE.DataTexture | null;
  pycnoclineMesh: THREE.Mesh | null;
  pycnoclineMaterial: THREE.ShaderMaterial | null;
  pycLutTexture: THREE.DataTexture | null;
  hydro3dLayerMeshes: THREE.Mesh[];
  hydro3dIsoMesh: THREE.Mesh | null;
  hydro3dIsoMaterial: THREE.ShaderMaterial | null;
  hydro3dSliceMesh: THREE.Mesh | null;
  hydro3dSliceMaterial: THREE.ShaderMaterial | null;
  coastlineLines: THREE.LineSegments | null;
  quiversL1: THREE.LineSegments | null;
  streamlinesL1: THREE.LineSegments | null;
  quiversL2: THREE.LineSegments | null;
  streamlinesL2: THREE.LineSegments | null;
  gridHelper: THREE.GridHelper | null;
  rafId: number;
}

function updateLineSegmentsGeometry(
  lineObj: THREE.LineSegments | null,
  segments: Float32Array,
  visible: boolean,
  withPhase = false,
): void {
  if (!lineObj) return;
  if (!visible || segments.length === 0) {
    lineObj.visible = false;
    return;
  }
  const prevAttr = lineObj.geometry.getAttribute('position') as THREE.BufferAttribute | undefined;
  if (prevAttr && prevAttr.array.length === segments.length) {
    (prevAttr.array as Float32Array).set(segments);
    prevAttr.needsUpdate = true;
  } else {
    lineObj.geometry.setAttribute('position', new THREE.BufferAttribute(segments, 3));
  }
  if (withPhase) {
    const vertCount = segments.length / 3;
    const phases = new Float32Array(vertCount);
    let curveStep = 0;
    let curveSeed = 0;
    let prevEndX = NaN;
    let prevEndY = NaN;
    let prevEndZ = NaN;
    for (let s = 0; s < vertCount; s += 2) {
      const o = s * 3;
      const x0 = segments[o];
      const y0 = segments[o + 1];
      const z0 = segments[o + 2];
      const x1 = segments[o + 3];
      const y1 = segments[o + 4];
      const z1 = segments[o + 5];
      const distSq =
        (x0 - prevEndX) * (x0 - prevEndX) +
        (y0 - prevEndY) * (y0 - prevEndY) +
        (z0 - prevEndZ) * (z0 - prevEndZ);
      if (!Number.isFinite(distSq) || distSq > 1e-6) {
        curveStep = 0;
        curveSeed = (Math.sin(s * 12.9898) * 43758.5453) % 1;
        if (curveSeed < 0) curveSeed += 1;
      }
      phases[s] = curveSeed + curveStep * 0.08;
      curveStep += 1;
      phases[s + 1] = curveSeed + curveStep * 0.08;
      prevEndX = x1;
      prevEndY = y1;
      prevEndZ = z1;
    }
    lineObj.geometry.setAttribute('aPhase', new THREE.BufferAttribute(phases, 1));
  }
  lineObj.geometry.computeBoundingSphere();
  lineObj.visible = true;
}

export function Surface3DViewport({
  nx,
  ny,
  dx,
  dy,
  bathymetry,
  staticMask,
  frame,
  activeField,
  onChangeField,
  onOpenLexicon,
  twoLayer = null,
  onVectorOverlayChange,
  stage2Enabled = false,
  hydro3dColorProp: controlledColorProp,
  onChangeHydro3DColorProp,
  hydro3dIsoProp: controlledIsoProp,
  onChangeHydro3DIsoProp,
  hydro3dLayerK = 0,
  sharedTransect,
  onChangeTransect,
}: Surface3DViewportProps) {
  const twoLayerEnabled = Boolean(twoLayer?.enabled);
  const hydro3dVol = frame?.hydro3dVolume ?? null;
  const [hydro3dRenderMode, setHydro3dRenderMode] = useState<Hydro3DRenderMode>('layers');
  const hydro3dActive = stage2Enabled && hydro3dVol !== null && hydro3dRenderMode !== 'surface2d';

  const [internalColorProp, setInternalColorProp] = useState<Hydro3DPropertyKey>('temp');
  const [internalIsoProp, setInternalIsoProp] = useState<Hydro3DPropertyKey>('rho_prime');
  const activeColorProp = controlledColorProp ?? internalColorProp;
  const setActiveColorProp = useCallback(
    (next: Hydro3DPropertyKey) => {
      setInternalColorProp(next);
      onChangeHydro3DColorProp?.(next);
    },
    [onChangeHydro3DColorProp],
  );
  const activeIsoProp = controlledIsoProp ?? internalIsoProp;
  const setActiveIsoProp = useCallback(
    (next: Hydro3DPropertyKey) => {
      setInternalIsoProp(next);
      onChangeHydro3DIsoProp?.(next);
    },
    [onChangeHydro3DIsoProp],
  );

  const [hydro3dStackMode, setHydro3dStackMode] = useState<Hydro3DLayerStackMode>('stack');
  const [isoNormalizedLevel, setIsoNormalizedLevel] = useState<number>(0.45);
  const [isoMultiShell, setIsoMultiShell] = useState<boolean>(false);
  const [show3DSliceCurtain, setShow3DSliceCurtain] = useState<boolean>(false);
  const [localSliceAxis, setLocalSliceAxis] = useState<'xz' | 'yz'>('xz');

  const colorPropMeta = HYDRO3D_PROPERTY_META[activeColorProp];
  const baseDescriptor = FIELD_DESCRIPTORS[activeField];
  const useHydro3dDescriptor = stage2Enabled && hydro3dRenderMode !== 'surface2d';
  const descriptor = useMemo(
    () =>
      useHydro3dDescriptor
        ? {
            ...baseDescriptor,
            label: colorPropMeta.label,
            shortLabel: colorPropMeta.shortLabel,
            symbol: colorPropMeta.symbol,
            units: colorPropMeta.units,
            defaultColormap: colorPropMeta.defaultColormap,
            diverging: colorPropMeta.diverging,
            lexiconId: colorPropMeta.lexiconId,
          }
        : baseDescriptor,
    [baseDescriptor, colorPropMeta, useHydro3dDescriptor],
  );

  const [colormap, setColormap] = useState<ColormapName>(descriptor.defaultColormap);
  const [exaggeration, setExaggeration] = useState<number>(40);
  const [waterOpacity, setWaterOpacity] = useState<number>(0.84);
  const [wireframe, setWireframe] = useState<boolean>(false);
  const [pvAnomalyMode, setPvAnomalyMode] = useState<boolean>(true);
  const [layer3DMode, setLayer3DMode] = useState<Layer3DDisplayMode>('both');
  const [showQuivers3D, setShowQuivers3D] = useState<boolean>(false);
  const [showStreamlines3D, setShowStreamlines3D] = useState<boolean>(true);
  const [webglUnavailable, setWebglUnavailable] = useState<boolean>(false);
  const [gpuBadge, setGpuBadge] = useState<RenderGpuBadgeInfo>(() => inspectWebGlGpuBadge(null, 'WebGL'));

  const mountRef = useRef<HTMLDivElement | null>(null);
  const handlesRef = useRef<SceneHandles | null>(null);
  const seabedYRef = useRef<Float32Array>(new Float32Array(0));
  const waterYRef = useRef<Float32Array>(new Float32Array(0));
  const pycYRef = useRef<Float32Array>(new Float32Array(0));
  const bedScaleRef = useRef<number>(0.015);
  const prevFieldRef = useRef<string>(stage2Enabled ? `3d:${activeColorProp}` : activeField);
  const pvBaselineRef = useRef<Float32Array | null>(null);
  const pvAnomalyBufRef = useRef<Float32Array>(new Float32Array(0));

  useEffect(() => {
    onVectorOverlayChange?.(showQuivers3D || showStreamlines3D);
  }, [onVectorOverlayChange, showQuivers3D, showStreamlines3D]);

  // Auto-enable 3D slice curtain when user draws a transect on the 2D Map
  useEffect(() => {
    if (stage2Enabled && sharedTransect) {
      setShow3DSliceCurtain(true);
    }
  }, [sharedTransect, stage2Enabled]);

  // Sync default colormap when activeField or 3D color property changes
  useEffect(() => {
    const token = stage2Enabled ? `3d:${activeColorProp}` : activeField;
    if (prevFieldRef.current !== token) {
      prevFieldRef.current = token;
      setColormap(
        stage2Enabled
          ? HYDRO3D_PROPERTY_META[activeColorProp].defaultColormap
          : FIELD_DESCRIPTORS[activeField].defaultColormap,
      );
    }
  }, [activeColorProp, activeField, stage2Enabled]);

  // Compute physical aspect and nice vertical bedScale from bathymetry
  const domainGeomInfo = useMemo(() => {
    const aspect = (nx * dx) / Math.max(1e-6, ny * dy);
    const widthX = aspect >= 1 ? 10 : 10 * aspect;
    const depthZ = aspect >= 1 ? 10 / aspect : 10;

    let minD = Infinity;
    let maxD = -Infinity;
    for (let i = 0; i < bathymetry.length; i++) {
      const v = bathymetry[i];
      if (!Number.isFinite(v) || v <= -90) continue;
      if (v < minD) minD = v;
      if (v > maxD) maxD = v;
    }
    if (!Number.isFinite(minD) || !Number.isFinite(maxD)) {
      minD = 0;
      maxD = 100;
    }
    const maxAbsDepth = Math.max(2, Math.abs(minD), Math.abs(maxD));
    // Target ~1.8 scene units of depth relief for clear 3D readability
    const bedScale = 1.8 / maxAbsDepth;

    return { widthX, depthZ, minD, maxD, bedScale };
  }, [bathymetry, dx, dy, nx, ny]);

  bedScaleRef.current = domainGeomInfo.bedScale;

  const setCameraPreset = useCallback((preset: CameraPreset) => {
    const h = handlesRef.current;
    if (!h) return;
    h.controls.target.set(0, -0.45, 0);
    if (preset === 'oblique') {
      h.camera.position.set(8.6, 6.8, 9.2);
    } else if (preset === 'top') {
      h.camera.position.set(0.01, 13.5, 0.01);
    } else {
      h.camera.position.set(10.5, 2.3, 6.2);
    }
    h.controls.update();
  }, []);

  // Initialize Three.js WebGLRenderer, Scene, Camera, Lighting, and OrbitControls once
  useEffect(() => {
    const container = mountRef.current;
    if (!container) return;

    let renderer: THREE.WebGLRenderer;
    try {
      renderer = new THREE.WebGLRenderer({
        antialias: true,
        alpha: false,
        powerPreference: 'high-performance',
      });
      setGpuBadge(inspectWebGlGpuBadge(renderer.getContext(), 'WebGL'));
    } catch {
      setWebglUnavailable(true);
      setGpuBadge(inspectWebGlGpuBadge(null, 'WebGL'));
      return;
    }

    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setClearColor(0x020617, 1);
    const w = Math.max(120, container.clientWidth);
    const h = Math.max(120, container.clientHeight);
    renderer.setSize(w, h);
    container.innerHTML = '';
    container.appendChild(renderer.domElement);

    const scene = new THREE.Scene();

    const camera = new THREE.PerspectiveCamera(42, w / h, 0.1, 200);
    camera.position.set(8.6, 6.8, 9.2);

    const controls = new OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    controls.dampingFactor = 0.08;
    controls.target.set(0, -0.45, 0);
    controls.minDistance = 2.5;
    controls.maxDistance = 32;
    controls.update();

    // Lighting for crisp terrain relief & specular water sheen
    const hemiLight = new THREE.HemisphereLight(0xdbeafe, 0x1e293b, 0.9);
    scene.add(hemiLight);

    const dirLight = new THREE.DirectionalLight(0xffffff, 1.15);
    dirLight.position.set(9, 14, 7);
    scene.add(dirLight);

    const rimLight = new THREE.DirectionalLight(0x38bdf8, 0.35);
    rimLight.position.set(-10, 6, -8);
    scene.add(rimLight);

    const gridHelper = new THREE.GridHelper(12, 12, 0x1e293b, 0x0f172a);
    gridHelper.position.y = -2.15;
    scene.add(gridHelper);

    const quiversL1 = new THREE.LineSegments(
      new THREE.BufferGeometry(),
      new THREE.LineBasicMaterial({ color: 0xe0f2fe, transparent: true, opacity: 0.9 }),
    );
    quiversL1.visible = false;
    scene.add(quiversL1);

    const streamlinesMatL1 = new THREE.ShaderMaterial({
      vertexShader: STREAMLINE_VERTEX_SHADER,
      fragmentShader: STREAMLINE_FRAGMENT_SHADER,
      uniforms: {
        uTime: { value: 0 },
        uBaseColor: { value: new THREE.Color(0x0ea5e9) },
        uHeadColor: { value: new THREE.Color(0xe0f2fe) },
      },
      transparent: true,
      depthWrite: false,
    });
    const streamlinesL1 = new THREE.LineSegments(new THREE.BufferGeometry(), streamlinesMatL1);
    streamlinesL1.visible = false;
    scene.add(streamlinesL1);

    const quiversL2 = new THREE.LineSegments(
      new THREE.BufferGeometry(),
      new THREE.LineBasicMaterial({ color: 0xfde68a, transparent: true, opacity: 0.92 }),
    );
    quiversL2.visible = false;
    scene.add(quiversL2);

    const streamlinesMatL2 = new THREE.ShaderMaterial({
      vertexShader: STREAMLINE_VERTEX_SHADER,
      fragmentShader: STREAMLINE_FRAGMENT_SHADER,
      uniforms: {
        uTime: { value: 0 },
        uBaseColor: { value: new THREE.Color(0xd97706) },
        uHeadColor: { value: new THREE.Color(0xfef3c7) },
      },
      transparent: true,
      depthWrite: false,
    });
    const streamlinesL2 = new THREE.LineSegments(new THREE.BufferGeometry(), streamlinesMatL2);
    streamlinesL2.visible = false;
    scene.add(streamlinesL2);

    const handles: SceneHandles = {
      renderer,
      scene,
      camera,
      controls,
      seabedMesh: null,
      waterMesh: null,
      waterMaterial: null,
      lutTexture: null,
      pycnoclineMesh: null,
      pycnoclineMaterial: null,
      pycLutTexture: null,
      hydro3dLayerMeshes: [],
      hydro3dIsoMesh: null,
      hydro3dIsoMaterial: null,
      hydro3dSliceMesh: null,
      hydro3dSliceMaterial: null,
      coastlineLines: null,
      quiversL1,
      streamlinesL1,
      quiversL2,
      streamlinesL2,
      gridHelper,
      rafId: 0,
    };
    handlesRef.current = handles;

    const startMs = performance.now();
    const animate = () => {
      handles.rafId = requestAnimationFrame(animate);
      const tSec = (performance.now() - startMs) * 0.001;
      streamlinesMatL1.uniforms.uTime.value = tSec;
      streamlinesMatL2.uniforms.uTime.value = tSec;
      controls.update();
      renderer.render(scene, camera);
    };
    handles.rafId = requestAnimationFrame(animate);

    const ro =
      typeof ResizeObserver !== 'undefined'
        ? new ResizeObserver(() => {
            const rw = Math.max(120, container.clientWidth);
            const rh = Math.max(120, container.clientHeight);
            camera.aspect = rw / rh;
            camera.updateProjectionMatrix();
            renderer.setSize(rw, rh);
          })
        : null;
    ro?.observe(container);

    return () => {
      cancelAnimationFrame(handles.rafId);
      ro?.disconnect();
      controls.dispose();
      if (handles.seabedMesh) {
        handles.seabedMesh.geometry.dispose();
        (handles.seabedMesh.material as THREE.Material).dispose();
      }
      if (handles.waterMesh) {
        handles.waterMesh.geometry.dispose();
      }
      handles.waterMaterial?.dispose();
      handles.lutTexture?.dispose();
      if (handles.pycnoclineMesh) {
        handles.pycnoclineMesh.geometry.dispose();
      }
      handles.pycnoclineMaterial?.dispose();
      handles.pycLutTexture?.dispose();
      for (const m of handles.hydro3dLayerMeshes) {
        m.geometry.dispose();
      }
      if (handles.hydro3dIsoMesh) {
        handles.hydro3dIsoMesh.geometry.dispose();
      }
      handles.hydro3dIsoMaterial?.dispose();
      if (handles.hydro3dSliceMesh) {
        handles.hydro3dSliceMesh.geometry.dispose();
      }
      handles.hydro3dSliceMaterial?.dispose();
      if (handles.coastlineLines) {
        handles.coastlineLines.geometry.dispose();
        (handles.coastlineLines.material as THREE.Material).dispose();
      }
      for (const ls of [
        handles.quiversL1,
        handles.streamlinesL1,
        handles.quiversL2,
        handles.streamlinesL2,
      ]) {
        if (ls) {
          ls.geometry.dispose();
          (ls.material as THREE.Material).dispose();
        }
      }
      handles.gridHelper?.dispose();
      renderer.dispose();
      if (renderer.domElement.parentNode === container) {
        container.removeChild(renderer.domElement);
      }
      handlesRef.current = null;
    };
  }, []);

  // Rebuild Seabed & Water Surface BufferGeometries when grid/bathymetry changes
  useEffect(() => {
    const h = handlesRef.current;
    if (!h || nx < 2 || ny < 2 || bathymetry.length !== nx * ny) return;

    // Dispose prior meshes
    if (h.seabedMesh) {
      h.scene.remove(h.seabedMesh);
      h.seabedMesh.geometry.dispose();
      (h.seabedMesh.material as THREE.Material).dispose();
      h.seabedMesh = null;
    }
    if (h.waterMesh) {
      h.scene.remove(h.waterMesh);
      h.waterMesh.geometry.dispose();
      h.waterMesh = null;
    }
    if (h.waterMaterial) {
      h.waterMaterial.dispose();
      h.waterMaterial = null;
    }
    if (h.lutTexture) {
      h.lutTexture.dispose();
      h.lutTexture = null;
    }
    if (h.pycnoclineMesh) {
      h.scene.remove(h.pycnoclineMesh);
      h.pycnoclineMesh.geometry.dispose();
      h.pycnoclineMesh = null;
    }
    if (h.pycnoclineMaterial) {
      h.pycnoclineMaterial.dispose();
      h.pycnoclineMaterial = null;
    }
    if (h.pycLutTexture) {
      h.pycLutTexture.dispose();
      h.pycLutTexture = null;
    }
    for (const m of h.hydro3dLayerMeshes) {
      h.scene.remove(m);
      m.geometry.dispose();
    }
    h.hydro3dLayerMeshes = [];
    if (h.hydro3dIsoMesh) {
      h.scene.remove(h.hydro3dIsoMesh);
      h.hydro3dIsoMesh.geometry.dispose();
      h.hydro3dIsoMesh = null;
    }
    if (h.hydro3dIsoMaterial) {
      h.hydro3dIsoMaterial.dispose();
      h.hydro3dIsoMaterial = null;
    }
    if (h.hydro3dSliceMesh) {
      h.scene.remove(h.hydro3dSliceMesh);
      h.hydro3dSliceMesh.geometry.dispose();
      h.hydro3dSliceMesh = null;
    }
    if (h.hydro3dSliceMaterial) {
      h.hydro3dSliceMaterial.dispose();
      h.hydro3dSliceMaterial = null;
    }
    if (h.coastlineLines) {
      h.scene.remove(h.coastlineLines);
      h.coastlineLines.geometry.dispose();
      (h.coastlineLines.material as THREE.Material).dispose();
      h.coastlineLines = null;
    }

    const { widthX, depthZ, minD, maxD, bedScale } = domainGeomInfo;
    const count = nx * ny;

    // 1. Bathymetry Seabed Mesh
    const seabedGeom = buildGridGeometry(nx, ny, widthX, depthZ);
    const bedPos = seabedGeom.getAttribute('position') as THREE.BufferAttribute;
    const bedColors = new Float32Array(count * 3);
    const seabedY = new Float32Array(count);

    for (let idx = 0; idx < count; idx++) {
      let d = bathymetry[idx];
      const isSentinelLand = d <= -90 || (staticMask.length > idx && staticMask[idx] === 0 && d <= -50);
      if (isSentinelLand) {
        // Clamp -99 sentinel land into an attractive raised coastal plateau above z = 0
        d = -Math.max(4, Math.abs(maxD) * 0.14);
      }
      const yBed = -d * bedScale;
      seabedY[idx] = yBed;
      bedPos.setY(idx, yBed);

      const [r, g, b] = sampleColormap('TopoBathy', d, Math.min(minD, -5), Math.max(maxD, 5), {
        topoZeroPivot: true,
      });
      bedColors[idx * 3] = r / 255;
      bedColors[idx * 3 + 1] = g / 255;
      bedColors[idx * 3 + 2] = b / 255;
    }
    seabedYRef.current = seabedY;
    seabedGeom.setAttribute('color', new THREE.BufferAttribute(bedColors, 3));
    bedPos.needsUpdate = true;
    seabedGeom.computeVertexNormals();

    const seabedMat = new THREE.MeshStandardMaterial({
      vertexColors: true,
      roughness: 0.88,
      metalness: 0.04,
      side: THREE.DoubleSide,
    });
    const seabedMesh = new THREE.Mesh(seabedGeom, seabedMat);
    h.scene.add(seabedMesh);
    h.seabedMesh = seabedMesh;

    // Position grid floor slightly under deepest seabed point
    if (h.gridHelper) {
      let minBedY = 0;
      for (let i = 0; i < seabedY.length; i++) {
        if (seabedY[i] < minBedY) minBedY = seabedY[i];
      }
      h.gridHelper.position.y = minBedY - 0.35;
    }

    // 2. Live Water Surface Mesh with custom dry-cell clipping & LUT coloring shader
    const waterGeom = buildGridGeometry(nx, ny, widthX, depthZ);
    waterGeom.setAttribute('aScalar', new THREE.BufferAttribute(new Float32Array(count), 1));
    waterGeom.setAttribute('aWet', new THREE.BufferAttribute(new Float32Array(count).fill(1), 1));

    const lut = getColormapLUT(colormap);
    const lutTex = new THREE.DataTexture(new Uint8Array(lut.rgba8), 256, 1, THREE.RGBAFormat);
    lutTex.minFilter = THREE.LinearFilter;
    lutTex.magFilter = THREE.LinearFilter;
    lutTex.needsUpdate = true;

    const waterMat = new THREE.ShaderMaterial({
      vertexShader: WATER_VERTEX_SHADER,
      fragmentShader: WATER_FRAGMENT_SHADER,
      uniforms: {
        uLut: { value: lutTex },
        uMin: { value: -1 },
        uMax: { value: 1 },
        uOpacity: { value: waterOpacity },
        uLightDir: { value: new THREE.Vector3(0.55, 0.85, 0.45).normalize() },
      },
      transparent: true,
      side: THREE.DoubleSide,
      depthWrite: waterOpacity > 0.95,
      wireframe,
    });

    const waterMesh = new THREE.Mesh(waterGeom, waterMat);
    waterMesh.renderOrder = 2;
    h.scene.add(waterMesh);
    h.waterMesh = waterMesh;
    h.waterMaterial = waterMat;
    h.lutTexture = lutTex;

    // 3. Opt-in 2.5D Pycnocline Interface Mesh (Layer 1 / Layer 2 boundary η₂)
    const pycGeom = buildGridGeometry(nx, ny, widthX, depthZ);
    pycGeom.setAttribute('aScalar', new THREE.BufferAttribute(new Float32Array(count), 1));
    pycGeom.setAttribute('aWet', new THREE.BufferAttribute(new Float32Array(count).fill(1), 1));

    const pycLut = getColormapLUT('RdBu');
    const pycLutTex = new THREE.DataTexture(new Uint8Array(pycLut.rgba8), 256, 1, THREE.RGBAFormat);
    pycLutTex.minFilter = THREE.LinearFilter;
    pycLutTex.magFilter = THREE.LinearFilter;
    pycLutTex.needsUpdate = true;

    const pycMat = new THREE.ShaderMaterial({
      vertexShader: WATER_VERTEX_SHADER,
      fragmentShader: WATER_FRAGMENT_SHADER,
      uniforms: {
        uLut: { value: pycLutTex },
        uMin: { value: -15 },
        uMax: { value: 15 },
        uOpacity: { value: 0.84 },
        uLightDir: { value: new THREE.Vector3(0.45, 0.9, 0.35).normalize() },
      },
      transparent: true,
      side: THREE.DoubleSide,
      depthWrite: false,
      wireframe,
    });

    const pycMesh = new THREE.Mesh(pycGeom, pycMat);
    pycMesh.renderOrder = 1;
    pycMesh.visible = false;
    h.scene.add(pycMesh);
    h.pycnoclineMesh = pycMesh;
    h.pycnoclineMaterial = pycMat;
    h.pycLutTexture = pycLutTex;

    // 4. Wave 8 v3.1: Pool of 4 horizontal 3D Hydrostatic layer meshes sharing waterMat/lutTex
    const layerPool: THREE.Mesh[] = [];
    for (let slot = 0; slot < 4; slot++) {
      const lGeom = buildGridGeometry(nx, ny, widthX, depthZ);
      lGeom.setAttribute('aScalar', new THREE.BufferAttribute(new Float32Array(count), 1));
      lGeom.setAttribute('aWet', new THREE.BufferAttribute(new Float32Array(count).fill(1), 1));
      const lMesh = new THREE.Mesh(lGeom, waterMat);
      lMesh.renderOrder = 1 + slot;
      lMesh.visible = false;
      h.scene.add(lMesh);
      layerPool.push(lMesh);
    }
    h.hydro3dLayerMeshes = layerPool;

    // 5. Wave 8 v3.1: 3D Marching Tetrahedra Isosurface Mesh (colored by ANY 3D heatmap property via lutTex)
    const isoGeom = new THREE.BufferGeometry();
    const isoMat = new THREE.ShaderMaterial({
      vertexShader: WATER_VERTEX_SHADER,
      fragmentShader: WATER_FRAGMENT_SHADER,
      uniforms: {
        uLut: { value: lutTex },
        uMin: { value: -1 },
        uMax: { value: 1 },
        uOpacity: { value: Math.min(0.88, waterOpacity) },
        uLightDir: { value: new THREE.Vector3(0.55, 0.85, 0.45).normalize() },
      },
      transparent: true,
      side: THREE.DoubleSide,
      depthWrite: true,
      wireframe,
    });
    const isoMesh = new THREE.Mesh(isoGeom, isoMat);
    isoMesh.renderOrder = 3;
    isoMesh.visible = false;
    h.scene.add(isoMesh);
    h.hydro3dIsoMesh = isoMesh;
    h.hydro3dIsoMaterial = isoMat;

    // 6. Wave 8 v3.1: 3D Vertical 2D-Slice Curtain Mesh (synchronized with 2D Map A->B / X-Z / Y-Z slice)
    const sliceGeom = new THREE.BufferGeometry();
    const sliceMat = new THREE.ShaderMaterial({
      vertexShader: WATER_VERTEX_SHADER,
      fragmentShader: WATER_FRAGMENT_SHADER,
      uniforms: {
        uLut: { value: lutTex },
        uMin: { value: -1 },
        uMax: { value: 1 },
        uOpacity: { value: 0.96 },
        uLightDir: { value: new THREE.Vector3(0.35, 0.85, 0.45).normalize() },
      },
      transparent: true,
      side: THREE.DoubleSide,
      depthWrite: true,
      wireframe: false,
    });
    const sliceMesh = new THREE.Mesh(sliceGeom, sliceMat);
    sliceMesh.renderOrder = 4;
    sliceMesh.visible = false;
    h.scene.add(sliceMesh);
    h.hydro3dSliceMesh = sliceMesh;
    h.hydro3dSliceMaterial = sliceMat;

    // 7. Crisp 3D Regional Coastline Polygon Outline at z = 0
    const coastSegs = extractCoastlineSegments(bathymetry, staticMask, nx, ny);
    if (coastSegs.length > 0) {
      const coastPos = new Float32Array(coastSegs.length * 6);
      for (let s = 0; s < coastSegs.length; s += 1) {
        const seg = coastSegs[s];
        const x0 = (seg.x0 / (nx - 1) - 0.5) * widthX;
        const z0 = (0.5 - seg.y0 / (ny - 1)) * depthZ;
        const x1 = (seg.x1 / (nx - 1) - 0.5) * widthX;
        const z1 = (0.5 - seg.y1 / (ny - 1)) * depthZ;
        const o = s * 6;
        coastPos[o] = x0;
        coastPos[o + 1] = 0.015;
        coastPos[o + 2] = z0;
        coastPos[o + 3] = x1;
        coastPos[o + 4] = 0.015;
        coastPos[o + 5] = z1;
      }
      const coastGeom = new THREE.BufferGeometry();
      coastGeom.setAttribute('position', new THREE.BufferAttribute(coastPos, 3));
      const coastMat = new THREE.LineBasicMaterial({
        color: 0xfde047,
        transparent: true,
        opacity: 0.94,
      });
      const coastLines = new THREE.LineSegments(coastGeom, coastMat);
      coastLines.renderOrder = 5;
      h.scene.add(coastLines);
      h.coastlineLines = coastLines;
    }
  }, [bathymetry, domainGeomInfo, nx, ny, staticMask]); // colormap/opacity/wireframe updated without rebuilding geometry

  // Update LUT texture when colormap changes
  useEffect(() => {
    const h = handlesRef.current;
    if (!h?.lutTexture) return;
    const lut = getColormapLUT(colormap);
    const data = h.lutTexture.image.data as Uint8Array;
    data.set(lut.rgba8);
    h.lutTexture.needsUpdate = true;
  }, [colormap]);

  // Update material opacity & wireframe without rebuilding meshes
  useEffect(() => {
    const h = handlesRef.current;
    if (!h?.waterMaterial) return;
    // Automatically make stacked layers translucent so interior layers/isosurfaces read clearly
    const effectiveL1Alpha =
      stage2Enabled && hydro3dRenderMode === 'layers' && hydro3dStackMode === 'stack'
        ? Math.min(waterOpacity, 0.46)
        : twoLayerEnabled && layer3DMode === 'both'
          ? Math.min(waterOpacity, 0.52)
          : waterOpacity;
    h.waterMaterial.uniforms.uOpacity.value = effectiveL1Alpha;
    h.waterMaterial.depthWrite = effectiveL1Alpha > 0.95;
    h.waterMaterial.wireframe = wireframe;
    h.waterMaterial.needsUpdate = true;

    if (h.hydro3dIsoMaterial) {
      h.hydro3dIsoMaterial.uniforms.uOpacity.value = isoMultiShell
        ? Math.min(waterOpacity, 0.56)
        : Math.min(0.92, Math.max(0.45, waterOpacity));
      h.hydro3dIsoMaterial.depthWrite = !isoMultiShell && waterOpacity > 0.72;
      h.hydro3dIsoMaterial.wireframe = wireframe;
      h.hydro3dIsoMaterial.needsUpdate = true;
    }

    if (h.pycnoclineMaterial) {
      h.pycnoclineMaterial.wireframe = wireframe;
      h.pycnoclineMaterial.uniforms.uOpacity.value = layer3DMode === 'l2' ? 0.92 : 0.84;
      h.pycnoclineMaterial.needsUpdate = true;
    }
  }, [
    hydro3dRenderMode,
    hydro3dStackMode,
    isoMultiShell,
    layer3DMode,
    stage2Enabled,
    twoLayerEnabled,
    waterOpacity,
    wireframe,
  ]);

  // Resolve active 3D scalar field (for pv_t in Δq Anomaly mode, subtract background PV so waves & eddies pop)
  const resolvedScalar = useMemo<Float32Array | null>(() => {
    const raw = frame?.fields[activeField] ?? null;
    if (!raw) return null;
    if (activeField !== 'pv_t') return raw;
    const count = nx * ny;
    if (frame && frame.step === 0 && raw.length === count) {
      pvBaselineRef.current = raw.slice();
    }
    if (!pvAnomalyMode) return raw;
    if (!pvBaselineRef.current || pvBaselineRef.current.length !== count) {
      // Fallback baseline: estimate median f/d using initial observed PV when switching mid-run
      pvBaselineRef.current = raw.slice();
    }
    if (pvAnomalyBufRef.current.length !== count) {
      pvAnomalyBufRef.current = new Float32Array(count);
    }
    const out = pvAnomalyBufRef.current;
    const base = pvBaselineRef.current;
    for (let i = 0; i < count; i++) {
      out[i] = raw[i] - base[i];
    }
    return out;
  }, [activeField, frame, nx, ny, pvAnomalyMode]);

  // Reset PV baseline when grid changes
  useEffect(() => {
    pvBaselineRef.current = null;
  }, [nx, ny, bathymetry]);

  // Compute 3D volume color range and iso-property range when Stage 2 is active
  const hydro3dColorRange = useMemo(() => {
    if (!hydro3dActive || !hydro3dVol) return { min: -1, max: 1 };
    const colArr = getHydro3DVolumeArray(hydro3dVol, activeColorProp);
    return computeHydro3DVolumeRange(
      colArr,
      hydro3dVol.nx,
      hydro3dVol.ny,
      hydro3dVol.nz,
      staticMask,
      HYDRO3D_PROPERTY_META[activeColorProp].diverging,
    );
  }, [activeColorProp, hydro3dActive, hydro3dVol, staticMask]);

  const hydro3dIsoRange = useMemo(() => {
    if (!hydro3dActive || !hydro3dVol) return { min: -1, max: 1 };
    const isoArr = getHydro3DVolumeArray(hydro3dVol, activeIsoProp);
    return computeHydro3DVolumeRange(
      isoArr,
      hydro3dVol.nx,
      hydro3dVol.ny,
      hydro3dVol.nz,
      staticMask,
      false,
    );
  }, [activeIsoProp, hydro3dActive, hydro3dVol, staticMask]);

  const currentIsoValue =
    hydro3dIsoRange.min + isoNormalizedLevel * (hydro3dIsoRange.max - hydro3dIsoRange.min);

  // Compute scalar range for display colorbar + shader uniform
  const scalarRange = useMemo(() => {
    if (hydro3dActive) return hydro3dColorRange;
    const data = resolvedScalar;
    if (!data) return { min: -1, max: 1 };
    const r = computeFieldRange(data, {
      wetMask: frame?.fields.wet_mask ?? null,
      staticMask,
      ignoreDry: true,
      symmetric: activeField === 'pv_t' ? pvAnomalyMode : descriptor.diverging,
    });
    return { min: r.min, max: r.max };
  }, [
    activeField,
    descriptor.diverging,
    frame,
    hydro3dActive,
    hydro3dColorRange,
    pvAnomalyMode,
    resolvedScalar,
    staticMask,
  ]);

  // Update water surface, 2.5D pycnocline, OR full 3D layers/isosurfaces/slice curtain + 3D vectors on every frame
  useEffect(() => {
    const h = handlesRef.current;
    if (!h?.waterMesh || !h.waterMaterial || !frame) return;

    const { widthX, depthZ } = domainGeomInfo;
    const seabedY = seabedYRef.current;
    const scale = bedScaleRef.current;
    const count = nx * ny;

    // =========================================================================
    // PATH A: FULL 3D HYDROSTATIC / BAROCLINIC VOLUMETRIC RENDERING (Wave 8 v3.1)
    // =========================================================================
    if (hydro3dActive && hydro3dVol) {
      h.waterMesh.visible = false;
      if (h.pycnoclineMesh) h.pycnoclineMesh.visible = false;

      const { nz } = hydro3dVol;
      const colorVol = getHydro3DVolumeArray(hydro3dVol, activeColorProp) ?? hydro3dVol.u;
      const isoVol = getHydro3DVolumeArray(hydro3dVol, activeIsoProp) ?? colorVol;

      h.waterMaterial.uniforms.uMin.value = scalarRange.min;
      h.waterMaterial.uniforms.uMax.value = scalarRange.max;
      if (h.hydro3dIsoMaterial) {
        h.hydro3dIsoMaterial.uniforms.uMin.value = scalarRange.min;
        h.hydro3dIsoMaterial.uniforms.uMax.value = scalarRange.max;
      }
      if (h.hydro3dSliceMaterial) {
        h.hydro3dSliceMaterial.uniforms.uMin.value = scalarRange.min;
        h.hydro3dSliceMaterial.uniforms.uMax.value = scalarRange.max;
      }

      // 1. 3D Layers mode OR 3D Isosurfaces mode
      if (hydro3dRenderMode === 'layers') {
        if (h.hydro3dIsoMesh) h.hydro3dIsoMesh.visible = false;
        const clampedK = Math.max(0, Math.min(nz - 1, Math.round(hydro3dLayerK)));
        const layerSlots: number[] =
          hydro3dStackMode === 'single' || nz <= 1
            ? [clampedK]
            : Array.from(
                new Set([
                  0,
                  Math.round((nz - 1) / 3),
                  Math.round((2 * (nz - 1)) / 3),
                  nz - 1,
                ]),
              );

        for (let slot = 0; slot < h.hydro3dLayerMeshes.length; slot++) {
          const mesh = h.hydro3dLayerMeshes[slot];
          if (slot >= layerSlots.length) {
            mesh.visible = false;
            continue;
          }
          const k = layerSlots[slot];
          const layerSlice = extractHydro3DLayerSlice(colorVol, nx, ny, nz, k);
          const geom = mesh.geometry;
          const posAttr = geom.getAttribute('position') as THREE.BufferAttribute;
          const scAttr = geom.getAttribute('aScalar') as THREE.BufferAttribute;
          const wAttr = geom.getAttribute('aWet') as THREE.BufferAttribute;
          const vKind = hydro3dVol.verticalGridKind ?? 'sigma';
          const domDepth = hydro3dVol.domainDepthM || 80;

          for (let idx = 0; idx < count; idx++) {
            const isLand = staticMask.length > idx && staticMask[idx] === 0;
            const val = layerSlice[idx];
            const ok = !isLand && Number.isFinite(val);
            const yBed = seabedY.length > idx ? seabedY[idx] : -1.5;
            const dVal = bathymetry.length > idx && Number.isFinite(bathymetry[idx]) && bathymetry[idx] > 0 ? bathymetry[idx] : domDepth;
            const zPhys = layerZMidMeters(k, nz, -dVal, vKind, domDepth);
            const yLayer = ok ? zPhys * scale + 0.015 : yBed - 0.12;
            posAttr.setY(idx, yLayer);
            scAttr.setX(idx, ok ? val : 0);
            wAttr.setX(idx, ok ? 1 : 0);
          }
          posAttr.needsUpdate = true;
          scAttr.needsUpdate = true;
          wAttr.needsUpdate = true;
          geom.computeVertexNormals();
          mesh.visible = true;
        }
      } else {
        // Isosurfaces mode (Marching Tetrahedra colored by ANY chosen 3D heatmap property!)
        for (const m of h.hydro3dLayerMeshes) m.visible = false;
        if (h.hydro3dIsoMesh) {
          const levels = isoMultiShell
            ? [
                hydro3dIsoRange.min + 0.25 * (hydro3dIsoRange.max - hydro3dIsoRange.min),
                hydro3dIsoRange.min + 0.5 * (hydro3dIsoRange.max - hydro3dIsoRange.min),
                hydro3dIsoRange.min + 0.75 * (hydro3dIsoRange.max - hydro3dIsoRange.min),
              ]
            : [currentIsoValue];

          const meshes = levels.map((lv) =>
            build3DIsosurfaceMesh(
              isoVol,
              colorVol,
              nx,
              ny,
              nz,
              widthX,
              depthZ,
              bathymetry,
              scale,
              lv,
              staticMask,
              hydro3dVol.verticalGridKind ?? 'sigma',
              hydro3dVol.domainDepthM,
            ),
          );
          const totalVerts = meshes.reduce((acc, m) => acc + m.scalars.length, 0);
          if (totalVerts > 0) {
            const mergedPos = new Float32Array(totalVerts * 3);
            const mergedNorm = new Float32Array(totalVerts * 3);
            const mergedScal = new Float32Array(totalVerts);
            const mergedWets = new Float32Array(totalVerts);
            let vOff = 0;
            for (const m of meshes) {
              mergedPos.set(m.positions, vOff * 3);
              mergedNorm.set(m.normals, vOff * 3);
              mergedScal.set(m.scalars, vOff);
              mergedWets.set(m.wets, vOff);
              vOff += m.scalars.length;
            }
            const isoGeom = h.hydro3dIsoMesh.geometry;
            isoGeom.setAttribute('position', new THREE.BufferAttribute(mergedPos, 3));
            isoGeom.setAttribute('normal', new THREE.BufferAttribute(mergedNorm, 3));
            isoGeom.setAttribute('aScalar', new THREE.BufferAttribute(mergedScal, 1));
            isoGeom.setAttribute('aWet', new THREE.BufferAttribute(mergedWets, 1));
            isoGeom.computeBoundingSphere();
            h.hydro3dIsoMesh.visible = true;
          } else {
            h.hydro3dIsoMesh.visible = false;
          }
        }
      }

      // 2. Optional 3D 2D-Slice Curtain (synced with 2D Map A->B transect or X-Z / Y-Z center plane)
      if (h.hydro3dSliceMesh && show3DSliceCurtain) {
        const endpoints: TransectEndpoints =
          sharedTransect ??
          (localSliceAxis === 'xz'
            ? { x0: 0, y0: (ny - 1) * 0.5, x1: Math.max(1, nx - 1), y1: (ny - 1) * 0.5 }
            : { x0: (nx - 1) * 0.5, y0: 0, x1: (nx - 1) * 0.5, y1: Math.max(1, ny - 1) });
        const slice2D = sampleHydro3DVerticalSlice2D(
          hydro3dVol,
          activeColorProp,
          bathymetry,
          frame.fields.eta ?? null,
          staticMask,
          dx,
          dy,
          endpoints,
          64,
        );
        const curtain = build3DSliceCurtainMesh(slice2D, nx, ny, widthX, depthZ, scale);
        const sGeom = h.hydro3dSliceMesh.geometry;
        sGeom.setAttribute('position', new THREE.BufferAttribute(curtain.positions, 3));
        sGeom.setAttribute('normal', new THREE.BufferAttribute(curtain.normals, 3));
        sGeom.setAttribute('aScalar', new THREE.BufferAttribute(curtain.scalars, 1));
        sGeom.setAttribute('aWet', new THREE.BufferAttribute(curtain.wets, 1));
        sGeom.setIndex(new THREE.BufferAttribute(curtain.indices, 1));
        sGeom.computeBoundingSphere();
        h.hydro3dSliceMesh.visible = true;
      } else if (h.hydro3dSliceMesh) {
        h.hydro3dSliceMesh.visible = false;
      }

      // 3. Full 3D Volumetric Quivers (u, v, w) & 3D RK2 Streamlines (Upper Cyan + Lower Amber!)
      if (showQuivers3D || showStreamlines3D) {
        const clampedK = Math.max(0, Math.min(nz - 1, Math.round(hydro3dLayerK)));
        const upperLayers =
          hydro3dRenderMode === 'layers' && hydro3dStackMode === 'single'
            ? [clampedK]
            : [nz - 1];
        const lowerLayers =
          hydro3dRenderMode === 'layers' && hydro3dStackMode === 'single'
            ? []
            : nz >= 3
              ? [Math.max(0, Math.floor(nz / 6))]
              : [];

        const baseVec = {
          nx,
          ny,
          nz,
          widthX,
          depthZ,
          bathymetry,
          bedScale: scale,
          uVol: hydro3dVol.u,
          vVol: hydro3dVol.v,
          wVol: hydro3dVol.w,
          staticMask,
          wVerticalBoost: 30,
        };

        updateLineSegmentsGeometry(
          h.quiversL1,
          showQuivers3D ? build3DVolumeQuiverSegments({ ...baseVec, layerIndices: upperLayers }, 13) : new Float32Array(0),
          showQuivers3D,
        );
        updateLineSegmentsGeometry(
          h.streamlinesL1,
          showStreamlines3D ? build3DVolumeStreamlineSegments({ ...baseVec, layerIndices: upperLayers }, 9, 16) : new Float32Array(0),
          showStreamlines3D,
          true,
        );
        updateLineSegmentsGeometry(
          h.quiversL2,
          showQuivers3D && lowerLayers.length > 0
            ? build3DVolumeQuiverSegments({ ...baseVec, layerIndices: lowerLayers }, 12)
            : new Float32Array(0),
          showQuivers3D && lowerLayers.length > 0,
        );
        updateLineSegmentsGeometry(
          h.streamlinesL2,
          showStreamlines3D && lowerLayers.length > 0
            ? build3DVolumeStreamlineSegments({ ...baseVec, layerIndices: lowerLayers }, 8, 16)
            : new Float32Array(0),
          showStreamlines3D && lowerLayers.length > 0,
          true,
        );
      } else {
        updateLineSegmentsGeometry(h.quiversL1, new Float32Array(0), false);
        updateLineSegmentsGeometry(h.streamlinesL1, new Float32Array(0), false);
        updateLineSegmentsGeometry(h.quiversL2, new Float32Array(0), false);
        updateLineSegmentsGeometry(h.streamlinesL2, new Float32Array(0), false);
      }

      return;
    }

    // Hide Stage 2 meshes when in 2D / 2.5D mode
    for (const m of h.hydro3dLayerMeshes) m.visible = false;
    if (h.hydro3dIsoMesh) h.hydro3dIsoMesh.visible = false;
    if (h.hydro3dSliceMesh) h.hydro3dSliceMesh.visible = false;

    const eta = frame.fields.eta;
    const wetMask = frame.fields.wet_mask;
    const scalar = resolvedScalar ?? eta;
    if (!eta || eta.length !== nx * ny) return;

    const showL1 = !twoLayerEnabled || layer3DMode !== 'l2';
    const showL2 = twoLayerEnabled && layer3DMode !== 'l1';

    const geom = h.waterMesh.geometry;
    const posAttr = geom.getAttribute('position') as THREE.BufferAttribute;
    const scalarAttr = geom.getAttribute('aScalar') as THREE.BufferAttribute;
    const wetAttr = geom.getAttribute('aWet') as THREE.BufferAttribute;
    if (waterYRef.current.length !== count) {
      waterYRef.current = new Float32Array(count);
    }
    const waterY = waterYRef.current;

    for (let idx = 0; idx < count; idx++) {
      const isLand = staticMask.length > idx && staticMask[idx] === 0;
      const isWet = !isLand && (!wetMask || wetMask[idx] >= 0.5);
      wetAttr.setX(idx, isWet ? 1 : 0);

      if (isWet) {
        const yWater = eta[idx] * exaggeration * scale;
        // Ensure wet water sits at least slightly above seabed even under strong waves
        const minWaterY = seabedY.length > idx ? seabedY[idx] + 0.015 : yWater;
        const clampedY = Math.max(minWaterY, yWater);
        posAttr.setY(idx, clampedY);
        waterY[idx] = clampedY;
      } else {
        // Drop dry/land water vertices smoothly below seabed so beaches & islands emerge cleanly
        const yBed = seabedY.length > idx ? seabedY[idx] : 0;
        const droppedY = yBed - 0.12;
        posAttr.setY(idx, droppedY);
        waterY[idx] = droppedY;
      }

      scalarAttr.setX(idx, scalar && scalar.length > idx ? scalar[idx] : 0);
    }

    posAttr.needsUpdate = true;
    scalarAttr.needsUpdate = true;
    wetAttr.needsUpdate = true;
    geom.computeVertexNormals();
    h.waterMesh.visible = showL1;

    h.waterMaterial.uniforms.uMin.value = scalarRange.min;
    h.waterMaterial.uniforms.uMax.value = scalarRange.max;

    // 2.5D Pycnocline Interface Mesh (Layer 2 top surface at -h1_0 + eta2)
    const eta2 = frame.fields.eta2;
    let hasPyc = false;
    if (h.pycnoclineMesh && h.pycnoclineMaterial && showL2 && eta2 && eta2.length === count) {
      hasPyc = true;
      const pycGeom = h.pycnoclineMesh.geometry;
      const pycPos = pycGeom.getAttribute('position') as THREE.BufferAttribute;
      const pycScalar = pycGeom.getAttribute('aScalar') as THREE.BufferAttribute;
      const pycWet = pycGeom.getAttribute('aWet') as THREE.BufferAttribute;
      if (pycYRef.current.length !== count) {
        pycYRef.current = new Float32Array(count);
      }
      const pycY = pycYRef.current;

      const h1Rest = twoLayer?.upperLayerRestDepth ?? 40;
      const pycExag = Math.max(1, Math.min(6, Math.sqrt(exaggeration) * 0.45));

      let maxAbsEta2 = 1e-4;
      for (let idx = 0; idx < count; idx++) {
        const isLand = staticMask.length > idx && staticMask[idx] === 0;
        const isWet = !isLand && (!wetMask || wetMask[idx] >= 0.5);
        pycWet.setX(idx, isWet ? 1 : 0);

        const e2 = eta2[idx] ?? 0;
        if (isWet && Number.isFinite(e2)) {
          const ae2 = Math.abs(e2);
          if (ae2 > maxAbsEta2) maxAbsEta2 = ae2;
        }

        if (isWet) {
          const yRaw = (-h1Rest + e2 * pycExag) * scale;
          const yLo = seabedY.length > idx ? seabedY[idx] + 0.03 : yRaw;
          const yHi = waterY[idx] - 0.03;
          const clamped = yHi > yLo ? Math.max(yLo, Math.min(yHi, yRaw)) : 0.5 * (yLo + yHi);
          pycPos.setY(idx, clamped);
          pycY[idx] = clamped;
        } else {
          const yBed = seabedY.length > idx ? seabedY[idx] : 0;
          pycPos.setY(idx, yBed - 0.14);
          pycY[idx] = yBed - 0.14;
        }
        pycScalar.setX(idx, e2);
      }

      pycPos.needsUpdate = true;
      pycScalar.needsUpdate = true;
      pycWet.needsUpdate = true;
      pycGeom.computeVertexNormals();
      h.pycnoclineMaterial.uniforms.uMin.value = -maxAbsEta2;
      h.pycnoclineMaterial.uniforms.uMax.value = maxAbsEta2;
      h.pycnoclineMesh.visible = true;
    } else if (h.pycnoclineMesh) {
      h.pycnoclineMesh.visible = false;
    }

    // 3D UV Vector Quivers & Streamlines draped onto L1 (free surface) and L2 (pycnocline)
    const u1 = frame.fields.u_t;
    const v1 = frame.fields.v_t;
    if (showL1 && (showQuivers3D || showStreamlines3D) && u1 && v1) {
      const vecInputL1 = {
        nx,
        ny,
        widthX,
        depthZ,
        surfaceY: waterY,
        uField: u1,
        vField: v1,
        staticMask,
        wetMask,
        yOffset: 0.045,
      };
      updateLineSegmentsGeometry(
        h.quiversL1,
        showQuivers3D ? build3DQuiverSegments(vecInputL1, 15) : new Float32Array(0),
        showQuivers3D,
      );
      updateLineSegmentsGeometry(
        h.streamlinesL1,
        showStreamlines3D ? build3DStreamlineSegments(vecInputL1, 10, 16) : new Float32Array(0),
        showStreamlines3D,
        true,
      );
    } else {
      updateLineSegmentsGeometry(h.quiversL1, new Float32Array(0), false);
      updateLineSegmentsGeometry(h.streamlinesL1, new Float32Array(0), false);
    }

    const u2 = frame.fields.u2_t;
    const v2 = frame.fields.v2_t;
    if (hasPyc && (showQuivers3D || showStreamlines3D) && u2 && v2) {
      const vecInputL2 = {
        nx,
        ny,
        widthX,
        depthZ,
        surfaceY: pycYRef.current,
        uField: u2,
        vField: v2,
        staticMask,
        wetMask,
        yOffset: 0.04,
      };
      updateLineSegmentsGeometry(
        h.quiversL2,
        showQuivers3D ? build3DQuiverSegments(vecInputL2, 15) : new Float32Array(0),
        showQuivers3D,
      );
      updateLineSegmentsGeometry(
        h.streamlinesL2,
        showStreamlines3D ? build3DStreamlineSegments(vecInputL2, 10, 16) : new Float32Array(0),
        showStreamlines3D,
        true,
      );
    } else {
      updateLineSegmentsGeometry(h.quiversL2, new Float32Array(0), false);
      updateLineSegmentsGeometry(h.streamlinesL2, new Float32Array(0), false);
    }
  }, [
    activeColorProp,
    activeField,
    activeIsoProp,
    bathymetry,
    currentIsoValue,
    domainGeomInfo,
    dx,
    dy,
    exaggeration,
    frame,
    hydro3dActive,
    hydro3dIsoRange.max,
    hydro3dIsoRange.min,
    hydro3dLayerK,
    hydro3dRenderMode,
    hydro3dStackMode,
    hydro3dVol,
    isoMultiShell,
    layer3DMode,
    localSliceAxis,
    nx,
    ny,
    resolvedScalar,
    scalarRange.max,
    scalarRange.min,
    sharedTransect,
    show3DSliceCurtain,
    showQuivers3D,
    showStreamlines3D,
    staticMask,
    twoLayer?.upperLayerRestDepth,
    twoLayerEnabled,
  ]);

  const lut = getColormapLUT(colormap);

  return (
    <div className="flex h-full min-h-0 flex-col overflow-hidden rounded-lg border border-slate-800 bg-slate-900/80 shadow-lg">
      {/* Top Toolbar */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 px-2.5 py-1.5 text-xs">
        <div className="flex flex-wrap items-center gap-1.5">
          <span className="flex items-center gap-1 font-semibold text-emerald-300">
            <Box className="h-3.5 w-3.5" />
            {stage2Enabled ? '3D Volume' : '3D Surface'}
          </span>
          <span
            data-testid="surface3d-gpu-badge"
            title={`Renderer: ${gpuBadge.rendererName}`}
            className={`rounded border px-1.5 py-0.5 font-mono text-[9.5px] font-semibold ${gpuBadge.badgeClass}`}
          >
            {gpuBadge.label}
          </span>
          {stage2Enabled && hydro3dRenderMode !== 'surface2d' ? (
            <select
              aria-label="3D Surface Heatmap Property"
              data-testid="surface3d-color-prop-select"
              value={activeColorProp}
              onChange={(e) => setActiveColorProp(e.target.value as Hydro3DPropertyKey)}
              className="rounded border border-emerald-600/60 bg-slate-950 px-2 py-0.5 text-xs text-slate-100 focus:border-emerald-400 focus:outline-none"
            >
              {HYDRO3D_PROPERTY_KEYS.map((pk) => (
                <option key={pk} value={pk}>
                  Color: {HYDRO3D_PROPERTY_META[pk].shortLabel} ({HYDRO3D_PROPERTY_META[pk].units})
                </option>
              ))}
            </select>
          ) : (
            <select
              aria-label="3D Surface Color Field"
              value={activeField}
              onChange={(e) => onChangeField(e.target.value as FieldKey)}
              className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-xs text-slate-100 focus:border-emerald-500 focus:outline-none"
            >
              {SURFACE_3D_FIELD_KEYS.map((k) => (
                <option key={k} value={k}>
                  Color: {FIELD_DESCRIPTORS[k].shortLabel} ({FIELD_DESCRIPTORS[k].units})
                </option>
              ))}
            </select>
          )}

          {/* Stage 2 3D Render Mode: Layers Stack vs 3D Isosurfaces vs 2D Barotropic Surface */}
          {stage2Enabled && (
            <div
              className="inline-flex items-center overflow-hidden rounded border border-emerald-500/40 bg-slate-950 text-[10px]"
              data-testid="hydro3d-3d-mode-switcher"
            >
              <button
                type="button"
                data-testid="hydro3d-mode-layers-btn"
                onClick={() => setHydro3dRenderMode('layers')}
                className={`px-1.5 py-0.5 font-semibold transition ${
                  hydro3dRenderMode === 'layers'
                    ? 'bg-emerald-600 text-white'
                    : 'text-slate-300 hover:bg-slate-800'
                }`}
                title="Render stacked 3D horizontal layers painted with the selected heatmap property"
              >
                Layers
              </button>
              <button
                type="button"
                data-testid="hydro3d-mode-iso-btn"
                onClick={() => setHydro3dRenderMode('isosurface')}
                className={`px-1.5 py-0.5 font-semibold transition ${
                  hydro3dRenderMode === 'isosurface'
                    ? 'bg-emerald-600 text-white'
                    : 'text-slate-300 hover:bg-slate-800'
                }`}
                title="Render 3D Marching Tetrahedra isosurfaces of any property painted with any heatmap property"
              >
                Isosurfaces
              </button>
              <button
                type="button"
                data-testid="hydro3d-mode-surface2d-btn"
                onClick={() => setHydro3dRenderMode('surface2d')}
                className={`px-1.5 py-0.5 font-semibold transition ${
                  hydro3dRenderMode === 'surface2d'
                    ? 'bg-cyan-600 text-white'
                    : 'text-slate-300 hover:bg-slate-800'
                }`}
                title="Inspect 2D barotropic free-surface fields (η, speed, vorticity, PV, OW) over exposed seabed"
              >
                2D Surface
              </button>
            </div>
          )}

          {/* Stage 2 3D 2D-Slice Curtain Toggle */}
          {stage2Enabled && (
            <button
              type="button"
              data-testid="toggle-3d-slice-btn"
              onClick={() => {
                const next = !show3DSliceCurtain;
                setShow3DSliceCurtain(next);
                if (next && !sharedTransect && onChangeTransect) {
                  const midY = (ny - 1) * 0.5;
                  onChangeTransect({ x0: 0, y0: midY, x1: Math.max(1, nx - 1), y1: midY });
                }
              }}
              title="Toggle 2D vertical cross-section slice curtain inside the 3D ocean volume"
              className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 text-[11px] font-medium transition ${
                show3DSliceCurtain
                  ? 'border-amber-400/70 bg-amber-500/20 text-amber-200'
                  : 'border-slate-700 bg-slate-950 text-slate-400 hover:text-slate-200'
              }`}
            >
              <Ruler className="h-3 w-3" />
              2D Slice
            </button>
          )}
          <button
            type="button"
            onClick={() => onOpenLexicon(descriptor.lexiconId)}
            title={`Open Lexicon: ${descriptor.label}`}
            className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-emerald-300"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>

          {activeField === 'pv_t' && (
            <button
              type="button"
              onClick={() => {
                const next = !pvAnomalyMode;
                setPvAnomalyMode(next);
                setColormap(next ? 'RdBu' : 'Viridis');
              }}
              title="Toggle Dynamical PV Anomaly Δq = q(t) − q(0) vs Total Ertel PV"
              className={`rounded border px-1.5 py-0.5 text-[11px] font-semibold transition ${
                pvAnomalyMode
                  ? 'border-emerald-400 bg-emerald-500/20 text-emerald-200'
                  : 'border-slate-700 bg-slate-950 text-slate-300'
              }`}
            >
              {pvAnomalyMode ? 'Δq Anomaly' : 'Total q'}
            </button>
          )}

          <select
            aria-label="3D Colormap"
            value={colormap}
            onChange={(e) => setColormap(e.target.value as ColormapName)}
            className="rounded border border-slate-700 bg-slate-950 px-1.5 py-0.5 text-[11px] text-slate-200 focus:border-emerald-500 focus:outline-none"
          >
            {COLORMAP_NAMES.map((cm) => (
              <option key={cm} value={cm}>
                {cm}
              </option>
            ))}
          </select>

          {/* 3D UV Vector Quivers & Streamlines Toggles */}
          <button
            type="button"
            data-testid="toggle-3d-quivers-btn"
            onClick={() => setShowQuivers3D((prev) => !prev)}
            title="Toggle 3D velocity vector arrows (u, v) draped on active 3D layer(s)"
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 text-[11px] font-medium transition ${
              showQuivers3D
                ? 'border-cyan-400/70 bg-cyan-500/20 text-cyan-200'
                : 'border-slate-700 bg-slate-950 text-slate-400 hover:text-slate-200'
            }`}
          >
            <Wind className="h-3 w-3" />
            UV
          </button>

          <button
            type="button"
            data-testid="toggle-3d-streamlines-btn"
            onClick={() => setShowStreamlines3D((prev) => !prev)}
            title="Toggle 3D RK2 streamlines draped on active 3D layer(s)"
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 text-[11px] font-medium transition ${
              showStreamlines3D
                ? 'border-sky-400/70 bg-sky-500/20 text-sky-200'
                : 'border-slate-700 bg-slate-950 text-slate-400 hover:text-slate-200'
            }`}
          >
            <Sparkles className="h-3 w-3" />
            Stream
          </button>

          {/* 2.5D Dual-Layer Visibility Switcher (when 2-layer baroclinic mode is enabled) */}
          {twoLayerEnabled && (
            <div
              className="inline-flex items-center overflow-hidden rounded border border-indigo-500/40 bg-slate-950 text-[10px]"
              data-testid="layer-3d-switcher"
            >
              <span className="px-1 text-indigo-300" title="2.5D Layer Visibility">
                <Layers className="h-3 w-3" />
              </span>
              {(
                [
                  ['both', 'Both'],
                  ['l1', 'L1'],
                  ['l2', 'L2'],
                ] as const
              ).map(([mode, label]) => (
                <button
                  key={mode}
                  type="button"
                  onClick={() => setLayer3DMode(mode)}
                  className={`px-1.5 py-0.5 font-semibold transition ${
                    layer3DMode === mode
                      ? 'bg-indigo-600 text-white'
                      : 'text-slate-300 hover:bg-slate-800'
                  }`}
                >
                  {label}
                </button>
              ))}
            </div>
          )}
        </div>

        {/* Camera Presets */}
        <div className="flex items-center gap-1 text-[11px]">
          <Eye className="h-3 w-3 text-slate-500" />
          {(
            [
              ['oblique', 'Oblique'],
              ['top', 'Top'],
              ['coastal', 'Low'],
            ] as const
          ).map(([preset, label]) => (
            <button
              key={preset}
              type="button"
              onClick={() => setCameraPreset(preset)}
              className="rounded bg-slate-800/80 px-1.5 py-0.5 text-slate-300 hover:bg-slate-700 hover:text-white"
            >
              {label}
            </button>
          ))}
          <button
            type="button"
            onClick={() => setCameraPreset('oblique')}
            title="Reset 3D Camera"
            className="rounded bg-slate-800/80 p-1 text-slate-300 hover:bg-slate-700 hover:text-white"
          >
            <RotateCcw className="h-3 w-3" />
          </button>
        </div>
      </div>

      {/* Sliders Control Strip */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800/80 bg-slate-950/60 px-2.5 py-1 text-[11px]">
        {stage2Enabled ? (
          <>
            {hydro3dRenderMode === 'layers' ? (
              <div className="inline-flex items-center gap-1">
                <span className="text-slate-400">Layers:</span>
                {(['stack', 'single'] as const).map((m) => (
                  <button
                    key={m}
                    type="button"
                    onClick={() => setHydro3dStackMode(m)}
                    className={`rounded px-1.5 py-0.5 text-[10px] font-medium ${
                      hydro3dStackMode === m
                        ? 'bg-emerald-600/80 text-white'
                        : 'bg-slate-800 text-slate-300 hover:bg-slate-700'
                    }`}
                  >
                    {m === 'stack' ? '4-Layer Stack' : `Active L${hydro3dLayerK + 1}`}
                  </button>
                ))}
              </div>
            ) : (
              <div className="flex flex-wrap items-center gap-2">
                <label className="flex items-center gap-1 text-slate-300">
                  <span className="text-slate-400">Iso:</span>
                  <select
                    aria-label="3D Isosurface Property"
                    data-testid="surface3d-iso-prop-select"
                    value={activeIsoProp}
                    onChange={(e) => setActiveIsoProp(e.target.value as Hydro3DPropertyKey)}
                    className="rounded border border-slate-700 bg-slate-950 px-1.5 py-0.5 text-[10px] text-slate-100"
                  >
                    {HYDRO3D_PROPERTY_KEYS.map((pk) => (
                      <option key={pk} value={pk}>
                        {HYDRO3D_PROPERTY_META[pk].shortLabel}
                      </option>
                    ))}
                  </select>
                </label>
                {!isoMultiShell && (
                  <label className="flex items-center gap-1 text-slate-300">
                    <input
                      type="range"
                      aria-label="3D Isosurface Level"
                      min={5}
                      max={95}
                      step={2}
                      value={Math.round(isoNormalizedLevel * 100)}
                      onChange={(e) => setIsoNormalizedLevel(Number(e.target.value) / 100)}
                      className="w-20 accent-emerald-400"
                    />
                    <span className="font-mono text-[10px] text-emerald-300">
                      {formatScientific(currentIsoValue, 2)} {HYDRO3D_PROPERTY_META[activeIsoProp].units}
                    </span>
                  </label>
                )}
                <label className="flex cursor-pointer items-center gap-1 text-[10px] text-slate-300">
                  <input
                    type="checkbox"
                    checked={isoMultiShell}
                    onChange={(e) => setIsoMultiShell(e.target.checked)}
                    className="accent-emerald-400"
                  />
                  3 Shells
                </label>
              </div>
            )}

            {show3DSliceCurtain && (
              <div className="inline-flex items-center gap-1">
                <span className="text-amber-300/90">Slice:</span>
                {(['xz', 'yz'] as const).map((ax) => (
                  <button
                    key={ax}
                    type="button"
                    onClick={() => {
                      setLocalSliceAxis(ax);
                      if (onChangeTransect) {
                        onChangeTransect(
                          ax === 'xz'
                            ? { x0: 0, y0: (ny - 1) * 0.5, x1: Math.max(1, nx - 1), y1: (ny - 1) * 0.5 }
                            : { x0: (nx - 1) * 0.5, y0: 0, x1: (nx - 1) * 0.5, y1: Math.max(1, ny - 1) },
                        );
                      }
                    }}
                    className={`rounded px-1.5 py-0.5 text-[10px] font-medium ${
                      localSliceAxis === ax
                        ? 'bg-amber-600/80 text-white'
                        : 'bg-slate-800 text-slate-300 hover:bg-slate-700'
                    }`}
                  >
                    {ax === 'xz' ? 'X–Z' : 'Y–Z'}
                  </button>
                ))}
              </div>
            )}
          </>
        ) : (
          <label className="flex items-center gap-1.5 text-slate-300">
            <span className="text-slate-400">η Exag:</span>
            <input
              type="range"
              min={0}
              max={100}
              step={1}
              value={Math.round(exaggerationToLogSlider(exaggeration))}
              onChange={(e) => setExaggeration(logSliderToExaggeration(Number(e.target.value)))}
              className="w-24 accent-emerald-500"
              aria-label="Vertical exaggeration"
            />
            <span className="w-12 font-mono text-emerald-300">{exaggeration}×</span>
          </label>
        )}

        <label className="flex items-center gap-1.5 text-slate-300">
          <span className="text-slate-400">Alpha:</span>
          <input
            type="range"
            min={25}
            max={100}
            step={5}
            value={Math.round(waterOpacity * 100)}
            onChange={(e) => setWaterOpacity(Number(e.target.value) / 100)}
            className="w-16 accent-cyan-500"
            aria-label="Water opacity"
          />
          <span className="w-8 font-mono text-slate-300">{Math.round(waterOpacity * 100)}%</span>
        </label>

        <label className="flex cursor-pointer items-center gap-1 text-slate-300">
          <input
            type="checkbox"
            checked={wireframe}
            onChange={(e) => setWireframe(e.target.checked)}
            className="accent-emerald-500"
          />
          Wireframe
        </label>
      </div>

      {/* Three.js WebGL Mount */}
      <div className="relative min-h-[220px] flex-1 overflow-hidden bg-slate-950">
        {webglUnavailable ? (
          <div className="flex h-full flex-col items-center justify-center p-6 text-center text-xs text-slate-400">
            <Box className="mb-2 h-8 w-8 text-slate-600" />
            <p className="font-medium text-slate-300">WebGL context unavailable</p>
            <p className="mt-1 max-w-xs text-[11px]">
              3D Bathymetry &amp; Water Surface rendering requires WebGL. The 2D Map &amp; uPlot Telemetry
              continue running via Canvas2D fallback.
            </p>
          </div>
        ) : (
          <div ref={mountRef} className="h-full w-full" />
        )}

        <div className="pointer-events-none absolute bottom-2 left-2 rounded bg-slate-950/75 px-2 py-0.5 font-mono text-[10px] text-slate-400">
          Drag: Orbit · Right-Drag: Pan · Scroll: Zoom
          {stage2Enabled
            ? ` · ${hydro3dRenderMode === 'isosurface' ? `Iso(${HYDRO3D_PROPERTY_META[activeIsoProp].symbol})` : '3D Layers'} colored by ${HYDRO3D_PROPERTY_META[activeColorProp].symbol} · Cyan: Upper · Amber: Lower`
            : twoLayerEnabled
              ? ' · Cyan: L1 (η₁, u₁) · Amber: L2 (η₂, u₂)'
              : ' · Dry cells clipped'}
        </div>
      </div>

      {/* Colorbar Footer */}
      <div className="flex items-center gap-2 border-t border-slate-800 bg-slate-900/95 px-2.5 py-1.5 text-[11px]">
        <span className="font-mono text-slate-300">{formatScientific(scalarRange.min, 3)}</span>
        <div
          className="h-2.5 flex-1 rounded-sm ring-1 ring-slate-700"
          style={{ background: lut.cssGradient }}
        />
        <span className="font-mono text-slate-300">{formatScientific(scalarRange.max, 3)}</span>
        <span className="font-mono text-[10px] text-slate-400">{descriptor.units}</span>
      </div>
    </div>
  );
}
