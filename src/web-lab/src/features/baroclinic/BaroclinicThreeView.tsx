/**
 * Three.js 3D Translucent Dual-Surface Baroclinic Viewport (Wave 4 Stream B4).
 *
 * Simultaneously renders three stacked layers of the ocean water column:
 * 1. Opaque textured seabed (`z = -d`)
 * 2. Glowing translucent pycnocline interface (`z = -h_{1,0} + exag * η₂`)
 * 3. Semi-transparent free surface (`z = surfaceExag * η₁`)
 *
 * Properly disposes all WebGL geometries, materials, textures, controls, and renderer on unmount.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { Eye, Layers, RotateCcw } from 'lucide-react';
import {
  computeFieldRange,
  getColormapLUT,
  sampleColormap,
} from '../telemetry/colormaps';
import { formatScientific } from '../telemetry/fieldMetadata';

export interface BaroclinicThreeViewProps {
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  bathymetry: Float32Array;
  staticMask?: Uint8Array | null;
  eta1: Float32Array | null;
  eta2: Float32Array | null;
  upperLayerRestDepth: number;
}

type CameraPreset = 'oblique' | 'cross' | 'top';

const PYCNOCLINE_VERTEX_SHADER = `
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

const PYCNOCLINE_FRAGMENT_SHADER = `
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
    float spec = pow(max(dot(N, H), 0.0), 36.0) * 0.35;
    float fresnel = pow(1.0 - max(dot(N, V), 0.0), 2.4);

    // Subtle bioluminescent pycnocline rim glow so the internal density interface stands out
    vec3 glowTint = mix(vec3(0.18, 0.85, 0.96), vec3(0.98, 0.56, 0.24), t);
    vec3 lit = baseColor * (0.55 + 0.50 * diff) + glowTint * (fresnel * 0.45 + 0.14) + vec3(1.0) * spec;
    gl_FragColor = vec4(lit, clamp(uOpacity + fresnel * 0.18, 0.15, 0.96));
  }
`;

const SURFACE_VERTEX_SHADER = `
  attribute float aWet;
  varying float vWet;
  varying vec3 vNormalWorld;
  varying vec3 vWorldPos;

  void main() {
    vWet = aWet;
    vec4 worldPos = modelMatrix * vec4(position, 1.0);
    vWorldPos = worldPos.xyz;
    vNormalWorld = normalize(mat3(modelMatrix) * normal);
    gl_Position = projectionMatrix * viewMatrix * worldPos;
  }
`;

const SURFACE_FRAGMENT_SHADER = `
  precision highp float;
  uniform float uOpacity;
  uniform vec3 uLightDir;

  varying float vWet;
  varying vec3 vNormalWorld;
  varying vec3 vWorldPos;

  void main() {
    if (vWet < 0.45) {
      discard;
    }
    vec3 N = normalize(vNormalWorld);
    if (!gl_FrontFacing) N = -N;
    vec3 L = normalize(uLightDir);
    vec3 V = normalize(cameraPosition - vWorldPos);
    vec3 H = normalize(L + V);

    float diff = max(dot(N, L), 0.0);
    float spec = pow(max(dot(N, H), 0.0), 64.0) * 0.55;
    float fresnel = pow(1.0 - max(dot(N, V), 0.0), 3.0) * 0.35;

    vec3 waterTint = vec3(0.22, 0.68, 0.92);
    vec3 lit = waterTint * (0.42 + 0.48 * diff) + vec3(0.86, 0.96, 1.0) * (spec + fresnel);
    gl_FragColor = vec4(lit, clamp(uOpacity + fresnel * 0.22, 0.08, 0.85));
  }
`;

function buildGridGeometry(
  nx: number,
  ny: number,
  widthX: number,
  depthZ: number,
): THREE.BufferGeometry {
  const count = nx * ny;
  const positions = new Float32Array(count * 3);
  const uvs = new Float32Array(count * 2);

  for (let j = 0; j < ny; j++) {
    const v = ny > 1 ? j / (ny - 1) : 0.5;
    const z = (0.5 - v) * depthZ;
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

interface DualSceneHandles {
  renderer: THREE.WebGLRenderer;
  scene: THREE.Scene;
  camera: THREE.PerspectiveCamera;
  controls: OrbitControls;
  seabedMesh: THREE.Mesh | null;
  pycnoclineMesh: THREE.Mesh | null;
  pycnoclineMaterial: THREE.ShaderMaterial | null;
  surfaceMesh: THREE.Mesh | null;
  surfaceMaterial: THREE.ShaderMaterial | null;
  lutTexture: THREE.DataTexture | null;
  gridHelper: THREE.GridHelper | null;
  rafId: number;
}

export function BaroclinicThreeView({
  nx,
  ny,
  dx,
  dy,
  bathymetry,
  staticMask = null,
  eta1,
  eta2,
  upperLayerRestDepth,
}: BaroclinicThreeViewProps) {
  const [pycnoExag, setPycnoExag] = useState<number>(3);
  const [surfaceExag, setSurfaceExag] = useState<number>(30);
  const [pycnoOpacity, setPycnoOpacity] = useState<number>(0.78);
  const [surfaceOpacity, setSurfaceOpacity] = useState<number>(0.32);
  const [wireframe, setWireframe] = useState<boolean>(false);
  const [webglUnavailable, setWebglUnavailable] = useState<boolean>(false);

  const mountRef = useRef<HTMLDivElement | null>(null);
  const handlesRef = useRef<DualSceneHandles | null>(null);
  const seabedYRef = useRef<Float32Array>(new Float32Array(0));

  const domainInfo = useMemo(() => {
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
      maxD = 200;
    }
    const maxAbsDepth = Math.max(5, Math.abs(minD), Math.abs(maxD));
    const bedScale = 2.6 / maxAbsDepth;
    return { widthX, depthZ, minD, maxD, bedScale };
  }, [bathymetry, dx, dy, nx, ny]);

  const setCameraPreset = useCallback((preset: CameraPreset) => {
    const h = handlesRef.current;
    if (!h) return;
    h.controls.target.set(0, -1.0, 0);
    if (preset === 'oblique') {
      h.camera.position.set(8.8, 5.2, 9.4);
    } else if (preset === 'cross') {
      h.camera.position.set(0.0, 0.4, 13.0);
    } else {
      h.camera.position.set(0.01, 13.5, 0.01);
    }
    h.controls.update();
  }, []);

  // Initialize Three.js renderer, scene, camera, and controls once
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
    camera.position.set(8.8, 5.2, 9.4);

    const controls = new OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    controls.dampingFactor = 0.08;
    controls.target.set(0, -1.0, 0);
    controls.minDistance = 2.5;
    controls.maxDistance = 32;
    controls.update();

    scene.add(new THREE.HemisphereLight(0xe0f2fe, 0x0f172a, 0.95));
    const dirLight = new THREE.DirectionalLight(0xffffff, 1.15);
    dirLight.position.set(8, 14, 7);
    scene.add(dirLight);
    const accentLight = new THREE.DirectionalLight(0x22d3ee, 0.45);
    accentLight.position.set(-9, 5, -7);
    scene.add(accentLight);

    const gridHelper = new THREE.GridHelper(12, 12, 0x1e293b, 0x0f172a);
    gridHelper.position.y = -2.9;
    scene.add(gridHelper);

    const handles: DualSceneHandles = {
      renderer,
      scene,
      camera,
      controls,
      seabedMesh: null,
      pycnoclineMesh: null,
      pycnoclineMaterial: null,
      surfaceMesh: null,
      surfaceMaterial: null,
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
      if (handles.pycnoclineMesh) {
        handles.pycnoclineMesh.geometry.dispose();
      }
      handles.pycnoclineMaterial?.dispose();
      if (handles.surfaceMesh) {
        handles.surfaceMesh.geometry.dispose();
      }
      handles.surfaceMaterial?.dispose();
      handles.lutTexture?.dispose();
      handles.gridHelper?.dispose();
      renderer.dispose();
      if (renderer.domElement.parentNode === container) {
        container.removeChild(renderer.domElement);
      }
      handlesRef.current = null;
    };
  }, []);

  // Build Seabed, Pycnocline, and Free-Surface meshes when grid/bathymetry change
  useEffect(() => {
    const h = handlesRef.current;
    if (!h || nx < 2 || ny < 2 || bathymetry.length !== nx * ny) return;

    // Dispose prior meshes cleanly
    if (h.seabedMesh) {
      h.scene.remove(h.seabedMesh);
      h.seabedMesh.geometry.dispose();
      (h.seabedMesh.material as THREE.Material).dispose();
      h.seabedMesh = null;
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
    if (h.surfaceMesh) {
      h.scene.remove(h.surfaceMesh);
      h.surfaceMesh.geometry.dispose();
      h.surfaceMesh = null;
    }
    if (h.surfaceMaterial) {
      h.surfaceMaterial.dispose();
      h.surfaceMaterial = null;
    }
    if (h.lutTexture) {
      h.lutTexture.dispose();
      h.lutTexture = null;
    }

    const { widthX, depthZ, minD, maxD, bedScale } = domainInfo;
    const count = nx * ny;

    // 1. Opaque Seabed Mesh (-d)
    const seabedGeom = buildGridGeometry(nx, ny, widthX, depthZ);
    const bedPos = seabedGeom.getAttribute('position') as THREE.BufferAttribute;
    const bedColors = new Float32Array(count * 3);
    const seabedY = new Float32Array(count);
    let minBedY = 0;

    for (let idx = 0; idx < count; idx++) {
      let d = bathymetry[idx];
      const isLand = d <= -90 || (staticMask && staticMask.length > idx && staticMask[idx] === 0 && d <= -50);
      if (isLand) {
        d = -Math.max(4, Math.abs(maxD) * 0.14);
      }
      const yBed = -d * bedScale;
      seabedY[idx] = yBed;
      if (yBed < minBedY) minBedY = yBed;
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
      roughness: 0.9,
      metalness: 0.05,
      side: THREE.DoubleSide,
    });
    const seabedMesh = new THREE.Mesh(seabedGeom, seabedMat);
    seabedMesh.renderOrder = 0;
    h.scene.add(seabedMesh);
    h.seabedMesh = seabedMesh;

    if (h.gridHelper) {
      h.gridHelper.position.y = minBedY - 0.35;
    }

    // 2. Glowing Translucent Pycnocline Interface Mesh (-h1_0 + eta2)
    const pycnoGeom = buildGridGeometry(nx, ny, widthX, depthZ);
    pycnoGeom.setAttribute('aScalar', new THREE.BufferAttribute(new Float32Array(count), 1));
    pycnoGeom.setAttribute('aWet', new THREE.BufferAttribute(new Float32Array(count).fill(1), 1));

    const lut = getColormapLUT('RdBu');
    const lutTex = new THREE.DataTexture(new Uint8Array(lut.rgba8), 256, 1, THREE.RGBAFormat);
    lutTex.minFilter = THREE.LinearFilter;
    lutTex.magFilter = THREE.LinearFilter;
    lutTex.needsUpdate = true;

    const pycnoMat = new THREE.ShaderMaterial({
      vertexShader: PYCNOCLINE_VERTEX_SHADER,
      fragmentShader: PYCNOCLINE_FRAGMENT_SHADER,
      uniforms: {
        uLut: { value: lutTex },
        uMin: { value: -10 },
        uMax: { value: 10 },
        uOpacity: { value: pycnoOpacity },
        uLightDir: { value: new THREE.Vector3(0.55, 0.85, 0.45).normalize() },
      },
      transparent: true,
      side: THREE.DoubleSide,
      depthWrite: false,
      wireframe,
    });
    const pycnoMesh = new THREE.Mesh(pycnoGeom, pycnoMat);
    pycnoMesh.renderOrder = 1;
    h.scene.add(pycnoMesh);
    h.pycnoclineMesh = pycnoMesh;
    h.pycnoclineMaterial = pycnoMat;
    h.lutTexture = lutTex;

    // 3. Semi-Transparent Free Surface Mesh (eta1)
    const surfGeom = buildGridGeometry(nx, ny, widthX, depthZ);
    surfGeom.setAttribute('aWet', new THREE.BufferAttribute(new Float32Array(count).fill(1), 1));
    const surfMat = new THREE.ShaderMaterial({
      vertexShader: SURFACE_VERTEX_SHADER,
      fragmentShader: SURFACE_FRAGMENT_SHADER,
      uniforms: {
        uOpacity: { value: surfaceOpacity },
        uLightDir: { value: new THREE.Vector3(0.55, 0.85, 0.45).normalize() },
      },
      transparent: true,
      side: THREE.DoubleSide,
      depthWrite: false,
      wireframe,
    });
    const surfMesh = new THREE.Mesh(surfGeom, surfMat);
    surfMesh.renderOrder = 2;
    h.scene.add(surfMesh);
    h.surfaceMesh = surfMesh;
    h.surfaceMaterial = surfMat;
  }, [bathymetry, domainInfo, nx, ny, staticMask]);

  // Update opacity & wireframe uniforms without rebuilding meshes
  useEffect(() => {
    const h = handlesRef.current;
    if (h?.pycnoclineMaterial) {
      h.pycnoclineMaterial.uniforms.uOpacity.value = pycnoOpacity;
      h.pycnoclineMaterial.wireframe = wireframe;
    }
    if (h?.surfaceMaterial) {
      h.surfaceMaterial.uniforms.uOpacity.value = surfaceOpacity;
      h.surfaceMaterial.wireframe = wireframe;
    }
  }, [pycnoOpacity, surfaceOpacity, wireframe]);

  const eta2Range = useMemo(() => {
    if (!eta2 || eta2.length !== nx * ny) return { min: -10, max: 10 };
    const r = computeFieldRange(eta2, {
      staticMask: staticMask ?? undefined,
      ignoreDry: true,
      symmetric: true,
    });
    const bound = Math.max(Math.abs(r.min), Math.abs(r.max), 0.1);
    return { min: -bound, max: bound };
  }, [eta2, nx, ny, staticMask]);

  // Update vertex heights on both surfaces whenever live frame arrays change
  useEffect(() => {
    const h = handlesRef.current;
    if (!h?.pycnoclineMesh || !h.pycnoclineMaterial || !h.surfaceMesh) return;

    const count = nx * ny;
    const { bedScale } = domainInfo;
    const seabedY = seabedYRef.current;

    const pycnoGeom = h.pycnoclineMesh.geometry;
    const pycnoPos = pycnoGeom.getAttribute('position') as THREE.BufferAttribute;
    const pycnoScalar = pycnoGeom.getAttribute('aScalar') as THREE.BufferAttribute;
    const pycnoWet = pycnoGeom.getAttribute('aWet') as THREE.BufferAttribute;

    const surfGeom = h.surfaceMesh.geometry;
    const surfPos = surfGeom.getAttribute('position') as THREE.BufferAttribute;
    const surfWet = surfGeom.getAttribute('aWet') as THREE.BufferAttribute;

    const restInterfaceY = -upperLayerRestDepth * bedScale;

    for (let idx = 0; idx < count; idx++) {
      const isLand =
        (staticMask && staticMask.length > idx && staticMask[idx] === 0) ||
        (bathymetry.length > idx && bathymetry[idx] <= 0);
      const wetVal = isLand ? 0 : 1;
      pycnoWet.setX(idx, wetVal);
      surfWet.setX(idx, wetVal);

      const e1 = eta1 && eta1.length === count ? eta1[idx] : 0;
      const e2 = eta2 && eta2.length === count ? eta2[idx] : 0;
      const yBed = seabedY.length > idx ? seabedY[idx] : -2.0;

      if (wetVal > 0.5) {
        const ySurf = Math.max(yBed + 0.06, e1 * surfaceExag * bedScale);
        const rawPycnoY = restInterfaceY + e2 * pycnoExag * bedScale;
        const yPycno = Math.max(yBed + 0.02, Math.min(ySurf - 0.03, rawPycnoY));
        surfPos.setY(idx, ySurf);
        pycnoPos.setY(idx, yPycno);
      } else {
        surfPos.setY(idx, yBed - 0.15);
        pycnoPos.setY(idx, yBed - 0.2);
      }
      pycnoScalar.setX(idx, e2);
    }

    pycnoPos.needsUpdate = true;
    pycnoScalar.needsUpdate = true;
    pycnoWet.needsUpdate = true;
    pycnoGeom.computeVertexNormals();

    surfPos.needsUpdate = true;
    surfWet.needsUpdate = true;
    surfGeom.computeVertexNormals();

    h.pycnoclineMaterial.uniforms.uMin.value = eta2Range.min;
    h.pycnoclineMaterial.uniforms.uMax.value = eta2Range.max;
  }, [
    bathymetry,
    domainInfo,
    eta1,
    eta2,
    eta2Range.max,
    eta2Range.min,
    nx,
    ny,
    pycnoExag,
    staticMask,
    surfaceExag,
    upperLayerRestDepth,
  ]);

  const lut = getColormapLUT('RdBu');

  return (
    <div className="flex flex-col rounded-lg border border-slate-800 bg-slate-950/90 shadow-inner">
      {/* Header & Camera Presets */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 px-2.5 py-1.5 text-[11px]">
        <span className="flex items-center gap-1.5 font-semibold text-cyan-300">
          <Layers className="h-3.5 w-3.5" />
          3D Dual-Surface (η₁ + η₂ + Bed)
        </span>
        <div className="flex items-center gap-1">
          <Eye className="h-3 w-3 text-slate-500" />
          {(
            [
              ['oblique', 'Oblique'],
              ['cross', 'Side'],
              ['top', 'Top'],
            ] as const
          ).map(([preset, label]) => (
            <button
              key={preset}
              type="button"
              onClick={() => setCameraPreset(preset)}
              className="rounded bg-slate-800 px-1.5 py-0.5 text-[10px] text-slate-300 hover:bg-slate-700 hover:text-white"
            >
              {label}
            </button>
          ))}
          <button
            type="button"
            onClick={() => setCameraPreset('oblique')}
            title="Reset Camera"
            className="rounded bg-slate-800 p-1 text-slate-300 hover:bg-slate-700 hover:text-white"
          >
            <RotateCcw className="h-3 w-3" />
          </button>
        </div>
      </div>

      {/* Exaggeration & Opacity Controls */}
      <div className="grid grid-cols-2 gap-x-3 gap-y-1 border-b border-slate-800/80 bg-slate-900/60 px-2.5 py-1.5 text-[10px]">
        <label className="flex items-center justify-between gap-1.5 text-slate-300">
          <span>η₂ Exag: {pycnoExag}×</span>
          <input
            type="range"
            min={1}
            max={12}
            step={1}
            value={pycnoExag}
            onChange={(e) => setPycnoExag(Number(e.target.value))}
            className="w-20 accent-amber-400"
            aria-label="Pycnocline vertical exaggeration"
          />
        </label>
        <label className="flex items-center justify-between gap-1.5 text-slate-300">
          <span>η₁ Exag: {surfaceExag}×</span>
          <input
            type="range"
            min={1}
            max={150}
            step={5}
            value={surfaceExag}
            onChange={(e) => setSurfaceExag(Number(e.target.value))}
            className="w-20 accent-sky-400"
            aria-label="Free surface vertical exaggeration"
          />
        </label>
        <label className="flex items-center justify-between gap-1.5 text-slate-300">
          <span>η₂ Alpha: {Math.round(pycnoOpacity * 100)}%</span>
          <input
            type="range"
            min={25}
            max={95}
            step={5}
            value={Math.round(pycnoOpacity * 100)}
            onChange={(e) => setPycnoOpacity(Number(e.target.value) / 100)}
            className="w-20 accent-amber-400"
            aria-label="Pycnocline opacity"
          />
        </label>
        <label className="flex items-center justify-between gap-1.5 text-slate-300">
          <span>η₁ Alpha: {Math.round(surfaceOpacity * 100)}%</span>
          <input
            type="range"
            min={10}
            max={80}
            step={5}
            value={Math.round(surfaceOpacity * 100)}
            onChange={(e) => setSurfaceOpacity(Number(e.target.value) / 100)}
            className="w-20 accent-sky-400"
            aria-label="Free surface opacity"
          />
        </label>
        <label className="col-span-2 flex cursor-pointer items-center gap-1.5 text-slate-400">
          <input
            type="checkbox"
            checked={wireframe}
            onChange={(e) => setWireframe(e.target.checked)}
            className="accent-cyan-400"
          />
          Wireframe overlay
        </label>
      </div>

      {/* Three.js Canvas Mount */}
      <div className="relative h-56 w-full overflow-hidden bg-slate-950">
        {webglUnavailable ? (
          <div className="flex h-full flex-col items-center justify-center p-4 text-center text-xs text-slate-400">
            <Layers className="mb-1.5 h-6 w-6 text-slate-600" />
            <p className="font-medium text-slate-300">WebGL context unavailable</p>
            <p className="mt-0.5 text-[10px]">
              3D Dual-Surface rendering requires WebGL; 2D baroclinic fields remain active.
            </p>
          </div>
        ) : (
          <div ref={mountRef} className="h-full w-full" />
        )}
        <div className="pointer-events-none absolute bottom-1.5 left-2 rounded bg-slate-950/75 px-1.5 py-0.5 font-mono text-[9px] text-slate-400">
          Top: η₁ surface · Mid: η₂ pycnocline · Bottom: −d seabed
        </div>
      </div>

      {/* Pycnocline Colorbar */}
      <div className="flex items-center gap-2 border-t border-slate-800 px-2.5 py-1 text-[10px]">
        <span className="font-mono text-slate-300">{formatScientific(eta2Range.min, 3)}</span>
        <div
          className="h-2 flex-1 rounded-sm ring-1 ring-slate-700"
          style={{ background: lut.cssGradient }}
        />
        <span className="font-mono text-slate-300">{formatScientific(eta2Range.max, 3)}</span>
        <span className="font-mono text-amber-300">η₂ (m)</span>
      </div>
    </div>
  );
}
