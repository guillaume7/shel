import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { Box, Eye, HelpCircle, RotateCcw } from 'lucide-react';
import type { FieldKey, FrameEvent } from '../../contracts';
import {
  COLORMAP_NAMES,
  computeFieldRange,
  getColormapLUT,
  sampleColormap,
  type ColormapName,
} from './colormaps';
import {
  FIELD_DESCRIPTORS,
  formatScientific,
  SURFACE_3D_FIELD_KEYS,
} from './fieldMetadata';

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
  gridHelper: THREE.GridHelper | null;
  rafId: number;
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
}: Surface3DViewportProps) {
  const descriptor = FIELD_DESCRIPTORS[activeField];
  const [colormap, setColormap] = useState<ColormapName>(descriptor.defaultColormap);
  const [exaggeration, setExaggeration] = useState<number>(40);
  const [waterOpacity, setWaterOpacity] = useState<number>(0.84);
  const [wireframe, setWireframe] = useState<boolean>(false);
  const [pvAnomalyMode, setPvAnomalyMode] = useState<boolean>(true);
  const [webglUnavailable, setWebglUnavailable] = useState<boolean>(false);

  const mountRef = useRef<HTMLDivElement | null>(null);
  const handlesRef = useRef<SceneHandles | null>(null);
  const seabedYRef = useRef<Float32Array>(new Float32Array(0));
  const bedScaleRef = useRef<number>(0.015);
  const prevFieldRef = useRef<FieldKey>(activeField);
  const pvBaselineRef = useRef<Float32Array | null>(null);
  const pvAnomalyBufRef = useRef<Float32Array>(new Float32Array(0));

  // Sync default colormap when activeField changes
  useEffect(() => {
    if (prevFieldRef.current !== activeField) {
      prevFieldRef.current = activeField;
      setColormap(FIELD_DESCRIPTORS[activeField].defaultColormap);
    }
  }, [activeField]);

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
    } catch {
      setWebglUnavailable(true);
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

    const handles: SceneHandles = {
      renderer,
      scene,
      camera,
      controls,
      seabedMesh: null,
      waterMesh: null,
      waterMaterial: null,
      lutTexture: null,
      gridHelper,
      rafId: 0,
    };
    handlesRef.current = handles;

    const animate = () => {
      handles.rafId = requestAnimationFrame(animate);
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
    h.scene.add(waterMesh);
    h.waterMesh = waterMesh;
    h.waterMaterial = waterMat;
    h.lutTexture = lutTex;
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
    h.waterMaterial.uniforms.uOpacity.value = waterOpacity;
    h.waterMaterial.depthWrite = waterOpacity > 0.95;
    h.waterMaterial.wireframe = wireframe;
    h.waterMaterial.needsUpdate = true;
  }, [waterOpacity, wireframe]);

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

  // Compute scalar range for display colorbar + shader uniform
  const scalarRange = useMemo(() => {
    const data = resolvedScalar;
    if (!data) return { min: -1, max: 1 };
    const r = computeFieldRange(data, {
      wetMask: frame?.fields.wet_mask ?? null,
      staticMask,
      ignoreDry: true,
      symmetric: activeField === 'pv_t' ? pvAnomalyMode : descriptor.diverging,
    });
    return { min: r.min, max: r.max };
  }, [activeField, descriptor.diverging, frame, pvAnomalyMode, resolvedScalar, staticMask]);

  // Update water surface vertex heights, dry-cell clipping, and scalar attributes on every frame
  useEffect(() => {
    const h = handlesRef.current;
    if (!h?.waterMesh || !h.waterMaterial || !frame) return;

    const eta = frame.fields.eta;
    const wetMask = frame.fields.wet_mask;
    const scalar = resolvedScalar ?? eta;
    if (!eta || eta.length !== nx * ny) return;

    const geom = h.waterMesh.geometry;
    const posAttr = geom.getAttribute('position') as THREE.BufferAttribute;
    const scalarAttr = geom.getAttribute('aScalar') as THREE.BufferAttribute;
    const wetAttr = geom.getAttribute('aWet') as THREE.BufferAttribute;
    const seabedY = seabedYRef.current;
    const scale = bedScaleRef.current;
    const count = nx * ny;

    for (let idx = 0; idx < count; idx++) {
      const isLand = staticMask.length > idx && staticMask[idx] === 0;
      const isWet = !isLand && (!wetMask || wetMask[idx] >= 0.5);
      wetAttr.setX(idx, isWet ? 1 : 0);

      if (isWet) {
        const yWater = eta[idx] * exaggeration * scale;
        // Ensure wet water sits at least slightly above seabed even under strong waves
        const minWaterY = seabedY.length > idx ? seabedY[idx] + 0.015 : yWater;
        posAttr.setY(idx, Math.max(minWaterY, yWater));
      } else {
        // Drop dry/land water vertices smoothly below seabed so beaches & islands emerge cleanly
        const yBed = seabedY.length > idx ? seabedY[idx] : 0;
        posAttr.setY(idx, yBed - 0.12);
      }

      scalarAttr.setX(idx, scalar && scalar.length > idx ? scalar[idx] : 0);
    }

    posAttr.needsUpdate = true;
    scalarAttr.needsUpdate = true;
    wetAttr.needsUpdate = true;
    geom.computeVertexNormals();

    h.waterMaterial.uniforms.uMin.value = scalarRange.min;
    h.waterMaterial.uniforms.uMax.value = scalarRange.max;
  }, [activeField, exaggeration, frame, nx, ny, resolvedScalar, scalarRange.max, scalarRange.min, staticMask]);

  const lut = getColormapLUT(colormap);

  return (
    <div className="flex h-full min-h-0 flex-col rounded-lg border border-slate-800 bg-slate-900/80 shadow-lg">
      {/* Top Toolbar */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 px-2.5 py-1.5 text-xs">
        <div className="flex flex-wrap items-center gap-1.5">
          <span className="flex items-center gap-1 font-semibold text-emerald-300">
            <Box className="h-3.5 w-3.5" />
            3D Surface
          </span>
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
      <div className="flex flex-wrap items-center justify-between gap-3 border-b border-slate-800/80 bg-slate-950/60 px-2.5 py-1 text-[11px]">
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
          Drag: Orbit · Right-Drag: Pan · Scroll: Zoom · Dry cells clipped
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
