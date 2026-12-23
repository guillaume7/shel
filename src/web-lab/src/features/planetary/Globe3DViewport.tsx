import { useEffect, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { Compass, Globe2, Grid3x3, RotateCcw, Sun, Wind } from 'lucide-react';
import type {
  FrameEvent,
  PlanetaryConfigV4,
  PlanetaryFieldKey,
} from '../../contracts';
import {
  COLORMAP_NAMES,
  getColormapLUT,
  type ColormapName,
} from '../telemetry/colormaps';
import { formatScientific } from '../telemetry/fieldMetadata';
import { inspectWebGlGpuBadge, type RenderGpuBadgeInfo } from '../telemetry/gpuBadgeHelper';
import {
  buildEarthCoastlineGeometry3D,
  drawEarthCoastlinesCanvas2D,
  isEarthPlanetaryScenario,
} from './earthCoastlines';

export interface Globe3DViewportProps {
  planetary: PlanetaryConfigV4;
  frame: FrameEvent | null;
  /** Phase 2 (v5.1): Optional active vertical level index `k in 0..nz-1` for 3D planetary GCMs. */
  layerK?: number;
  levelLabels?: string[];
  onChangeLayerK?: (k: number) => void;
}

const PLANETARY_FIELD_META: Record<
  PlanetaryFieldKey,
  { label: string; unit: string; defaultColormap: ColormapName; symmetric: boolean }
> = {
  eta: { label: 'Height Anomaly η', unit: 'm', defaultColormap: 'RdBu', symmetric: true },
  vorticity: { label: 'Relative Vorticity ζ', unit: 's⁻¹', defaultColormap: 'RdBu', symmetric: true },
  pv: { label: 'Potential Vorticity PV', unit: 'm⁻¹s⁻¹', defaultColormap: 'RdBu', symmetric: true },
  speed: { label: 'Wind / Current Speed |v|', unit: 'm/s', defaultColormap: 'Turbo', symmetric: false },
  u_east: { label: 'Zonal Velocity u', unit: 'm/s', defaultColormap: 'RdBu', symmetric: true },
  v_north: { label: 'Meridional Velocity v', unit: 'm/s', defaultColormap: 'RdBu', symmetric: true },
  h: { label: 'Fluid Depth h', unit: 'm', defaultColormap: 'Viridis', symmetric: false },
  tracer: { label: 'Passive Tracer q', unit: '—', defaultColormap: 'Thermal', symmetric: false },
  topo: { label: 'Topography h_s', unit: 'm', defaultColormap: 'TopoBathy', symmetric: false },
  mask: { label: 'Ocean Mask', unit: '0/1', defaultColormap: 'TopoBathy', symmetric: false },
};

const SELECTABLE_FIELDS: PlanetaryFieldKey[] = [
  'eta',
  'vorticity',
  'pv',
  'speed',
  'u_east',
  'v_north',
  'h',
  'tracer',
  'topo',
];

const GLOBE_VERTEX_SHADER = `
  attribute float aScalar;
  attribute float aMask;
  varying float vScalar;
  varying float vMask;
  varying vec3 vNormalWorld;
  varying vec3 vWorldPos;
  varying vec3 vUnitSphere;

  void main() {
    vScalar = aScalar;
    vMask = aMask;
    vUnitSphere = normalize(position);
    vec4 worldPos = modelMatrix * vec4(position, 1.0);
    vWorldPos = worldPos.xyz;
    vNormalWorld = normalize(mat3(modelMatrix) * normal);
    gl_Position = projectionMatrix * viewMatrix * worldPos;
  }
`;

const GLOBE_FRAGMENT_SHADER = `
  precision highp float;
  uniform sampler2D uLut;
  uniform float uMin;
  uniform float uMax;
  uniform vec3 uLightDir;
  uniform float uDayNight;
  uniform vec3 uRimColor;

  varying float vScalar;
  varying float vMask;
  varying vec3 vNormalWorld;
  varying vec3 vWorldPos;
  varying vec3 vUnitSphere;

  void main() {
    vec3 N = normalize(vNormalWorld);
    vec3 L = normalize(uLightDir);
    vec3 V = normalize(cameraPosition - vWorldPos);
    vec3 H = normalize(L + V);

    vec3 baseColor;
    if (vMask < 0.5) {
      // Shaded continental landmass (emerald-slate plateau with subtle latitude snow hint)
      float polar = smoothstep(0.78, 0.94, abs(vUnitSphere.y));
      vec3 landBase = mix(vec3(0.24, 0.34, 0.27), vec3(0.76, 0.82, 0.88), polar);
      baseColor = landBase;
    } else {
      float span = uMax - uMin;
      float t = abs(span) < 1e-30 ? 0.5 : clamp((vScalar - uMin) / span, 0.0, 1.0);
      baseColor = texture2D(uLut, vec2(t, 0.5)).rgb;
    }

    // Optional substellar day/night solar terminator (substellar at +X in Three.js coords)
    float dayFactor = 1.0;
    if (uDayNight > 0.5) {
      float cosZ = dot(normalize(vUnitSphere), vec3(1.0, 0.0, 0.0));
      dayFactor = mix(0.28, 1.12, smoothstep(-0.18, 0.25, cosZ));
    }

    float diff = max(dot(N, L), 0.0);
    float spec = vMask > 0.5 ? pow(max(dot(N, H), 0.0), 36.0) * 0.16 : 0.0;
    float fresnel = pow(1.0 - max(dot(N, V), 0.0), 3.2);

    vec3 lit = baseColor * (0.45 + 0.58 * diff) * dayFactor
             + vec3(0.85, 0.94, 1.0) * spec
             + uRimColor * fresnel * 0.42;

    gl_FragColor = vec4(lit, 1.0);
  }
`;

/** Exact equiangular gnomonic cubed-sphere mapping (matching Rust `grid.rs`) into Three.js Y-up coords. */
function panelXiEtaToThreeXYZ(panel: number, xi: number, eta: number): [number, number, number] {
  const x = Math.tan(xi);
  const y = Math.tan(eta);
  const inv = 1 / Math.sqrt(1 + x * x + y * y);
  let px = 0;
  let py = 0;
  let pz = 0;
  switch (panel) {
    case 0:
      px = 1;
      py = x;
      pz = y;
      break;
    case 1:
      px = -x;
      py = 1;
      pz = y;
      break;
    case 2:
      px = -1;
      py = -x;
      pz = y;
      break;
    case 3:
      px = x;
      py = -1;
      pz = y;
      break;
    case 4:
      px = -y;
      py = x;
      pz = 1;
      break;
    default:
      px = y;
      py = x;
      pz = -1;
      break;
  }
  // Proper SO(3) map: planetary (px, py, pz) -> Three.js Y-up (px, pz, -py)
  return [px * inv, pz * inv, -py * inv];
}

/** Inverse map from planetary unit vector (px, py, pz) to (panel, xi, eta). */
function planetaryXYZToPanelXiEta(px: number, py: number, pz: number): [number, number, number] {
  const ax = Math.abs(px);
  const ay = Math.abs(py);
  const az = Math.abs(pz);
  if (ax >= ay && ax >= az) {
    return px >= 0
      ? [0, Math.atan(py / px), Math.atan(pz / px)]
      : [2, Math.atan(py / px), Math.atan(-pz / px)];
  }
  if (ay >= ax && ay >= az) {
    return py >= 0
      ? [1, Math.atan(-px / py), Math.atan(pz / py)]
      : [3, Math.atan(-px / py), Math.atan(-pz / py)];
  }
  return pz >= 0
    ? [4, Math.atan(py / pz), Math.atan(-px / pz)]
    : [5, Math.atan(-py / pz), Math.atan(-px / pz)];
}

function buildCubedSphereGeometry(nc: number): {
  geometry: THREE.BufferGeometry;
  baseUnitPos: Float32Array;
} {
  const nvSide = nc + 1;
  const vertsPerPanel = nvSide * nvSide;
  const totalVerts = 6 * vertsPerPanel;
  const baseUnitPos = new Float32Array(totalVerts * 3);
  const positions = new Float32Array(totalVerts * 3);
  const normals = new Float32Array(totalVerts * 3);
  const scalars = new Float32Array(totalVerts);
  const masks = new Float32Array(totalVerts);
  masks.fill(1);

  const dxi = (Math.PI / 2) / nc;
  for (let p = 0; p < 6; p += 1) {
    const vBase = p * vertsPerPanel;
    for (let j = 0; j <= nc; j += 1) {
      const eta = -Math.PI / 4 + j * dxi;
      for (let i = 0; i <= nc; i += 1) {
        const xi = -Math.PI / 4 + i * dxi;
        const [tx, ty, tz] = panelXiEtaToThreeXYZ(p, xi, eta);
        const vIdx = vBase + j * nvSide + i;
        baseUnitPos[vIdx * 3] = tx;
        baseUnitPos[vIdx * 3 + 1] = ty;
        baseUnitPos[vIdx * 3 + 2] = tz;
        positions[vIdx * 3] = tx;
        positions[vIdx * 3 + 1] = ty;
        positions[vIdx * 3 + 2] = tz;
        normals[vIdx * 3] = tx;
        normals[vIdx * 3 + 1] = ty;
        normals[vIdx * 3 + 2] = tz;
      }
    }
  }

  const indices = new Uint32Array(6 * nc * nc * 6);
  let ptr = 0;
  for (let p = 0; p < 6; p += 1) {
    const vBase = p * vertsPerPanel;
    for (let j = 0; j < nc; j += 1) {
      for (let i = 0; i < nc; i += 1) {
        const a = vBase + j * nvSide + i;
        const b = a + 1;
        const c = a + nvSide;
        const d = c + 1;
        indices[ptr++] = a;
        indices[ptr++] = b;
        indices[ptr++] = d;
        indices[ptr++] = a;
        indices[ptr++] = d;
        indices[ptr++] = c;
      }
    }
  }

  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  geometry.setAttribute('normal', new THREE.BufferAttribute(normals, 3));
  geometry.setAttribute('aScalar', new THREE.BufferAttribute(scalars, 1));
  geometry.setAttribute('aMask', new THREE.BufferAttribute(masks, 1));
  geometry.setIndex(new THREE.BufferAttribute(indices, 1));
  return { geometry, baseUnitPos };
}

/** Build toggleable 12-edge cubed-sphere seam wireframe on radius `r = 1.005`. */
function buildCubedSeamLines(radius = 1.006): THREE.LineSegments {
  const segsPerEdge = 32;
  const pts: number[] = [];
  const pushArc = (p: number, fixedAxis: 'xi' | 'eta', fixedVal: number) => {
    for (let k = 0; k < segsPerEdge; k += 1) {
      const a0 = -Math.PI / 4 + (k / segsPerEdge) * (Math.PI / 2);
      const a1 = -Math.PI / 4 + ((k + 1) / segsPerEdge) * (Math.PI / 2);
      const [x0, y0, z0] =
        fixedAxis === 'xi'
          ? panelXiEtaToThreeXYZ(p, fixedVal, a0)
          : panelXiEtaToThreeXYZ(p, a0, fixedVal);
      const [x1, y1, z1] =
        fixedAxis === 'xi'
          ? panelXiEtaToThreeXYZ(p, fixedVal, a1)
          : panelXiEtaToThreeXYZ(p, a1, fixedVal);
      pts.push(x0 * radius, y0 * radius, z0 * radius, x1 * radius, y1 * radius, z1 * radius);
    }
  };
  for (let p = 0; p < 6; p += 1) {
    pushArc(p, 'xi', -Math.PI / 4);
    pushArc(p, 'xi', Math.PI / 4);
    pushArc(p, 'eta', -Math.PI / 4);
    pushArc(p, 'eta', Math.PI / 4);
  }
  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.Float32BufferAttribute(pts, 3));
  const mat = new THREE.LineBasicMaterial({
    color: 0xf59e0b,
    transparent: true,
    opacity: 0.7,
  });
  return new THREE.LineSegments(geom, mat);
}

/** Build subtle lat/lon graticule lines (equator highlighted in cyan). */
function buildGraticuleGroup(radius = 1.004): THREE.Group {
  const group = new THREE.Group();
  const makeCircle = (pts: number[], color: number, opacity: number) => {
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.Float32BufferAttribute(pts, 3));
    return new THREE.LineSegments(
      g,
      new THREE.LineBasicMaterial({ color, transparent: true, opacity }),
    );
  };

  // Parallels every 30°
  for (const latDeg of [-60, -30, 0, 30, 60]) {
    const lat = (latDeg * Math.PI) / 180;
    const clat = Math.cos(lat);
    const slat = Math.sin(lat);
    const pts: number[] = [];
    const n = 96;
    for (let k = 0; k < n; k += 1) {
      const l0 = (k / n) * Math.PI * 2;
      const l1 = ((k + 1) / n) * Math.PI * 2;
      pts.push(
        radius * clat * Math.cos(l0),
        radius * slat,
        -radius * clat * Math.sin(l0),
        radius * clat * Math.cos(l1),
        radius * slat,
        -radius * clat * Math.sin(l1),
      );
    }
    group.add(makeCircle(pts, latDeg === 0 ? 0x38bdf8 : 0x64748b, latDeg === 0 ? 0.55 : 0.25));
  }

  // Meridians every 30°
  const merPts: number[] = [];
  for (let lonDeg = 0; lonDeg < 180; lonDeg += 30) {
    const lon = (lonDeg * Math.PI) / 180;
    const clon = Math.cos(lon);
    const slon = Math.sin(lon);
    const n = 64;
    for (let k = 0; k < n; k += 1) {
      const a0 = (k / n) * Math.PI * 2;
      const a1 = ((k + 1) / n) * Math.PI * 2;
      merPts.push(
        radius * Math.cos(a0) * clon,
        radius * Math.sin(a0),
        -radius * Math.cos(a0) * slon,
        radius * Math.cos(a1) * clon,
        radius * Math.sin(a1),
        -radius * Math.cos(a1) * slon,
      );
    }
  }
  group.add(makeCircle(merPts, 0x64748b, 0.22));
  return group;
}

interface SphericalFlowParticle {
  px: number;
  py: number;
  pz: number;
  age: number;
  maxAge: number;
  trail: Array<[number, number, number]>;
}

interface SphericalFlowField {
  nc: number;
  uEast: Float32Array;
  vNorth: Float32Array;
  mask: Float32Array;
  maxSpeed: number;
}

const SPHERE_PARTICLE_COUNT = 340;
const SPHERE_TRAIL_LEN = 12;

function sampleSphericalFlow(
  flow: SphericalFlowField,
  px: number,
  py: number,
  pz: number,
): [number, number, boolean] {
  const { nc, uEast, vNorth, mask } = flow;
  const dxi = (Math.PI / 2) / nc;
  const [panel, xi, eta] = planetaryXYZToPanelXiEta(px, py, pz);
  const fx = Math.max(0, Math.min(nc - 1, (xi + Math.PI / 4) / dxi - 0.5));
  const fy = Math.max(0, Math.min(nc - 1, (eta + Math.PI / 4) / dxi - 0.5));
  const i0 = Math.floor(fx);
  const j0 = Math.floor(fy);
  const i1 = Math.min(nc - 1, i0 + 1);
  const j1 = Math.min(nc - 1, j0 + 1);
  const tx = fx - i0;
  const ty = fy - j0;
  const base = panel * nc * nc;
  const c00 = base + j0 * nc + i0;
  const c10 = base + j0 * nc + i1;
  const c01 = base + j1 * nc + i0;
  const c11 = base + j1 * nc + i1;
  const m =
    (1 - tx) * (1 - ty) * (mask[c00] ?? 1) +
    tx * (1 - ty) * (mask[c10] ?? 1) +
    (1 - tx) * ty * (mask[c01] ?? 1) +
    tx * ty * (mask[c11] ?? 1);
  if (m < 0.5) return [0, 0, false];
  const u =
    (1 - tx) * (1 - ty) * (uEast[c00] ?? 0) +
    tx * (1 - ty) * (uEast[c10] ?? 0) +
    (1 - tx) * ty * (uEast[c01] ?? 0) +
    tx * ty * (uEast[c11] ?? 0);
  const v =
    (1 - tx) * (1 - ty) * (vNorth[c00] ?? 0) +
    tx * (1 - ty) * (vNorth[c10] ?? 0) +
    (1 - tx) * ty * (vNorth[c01] ?? 0) +
    tx * ty * (vNorth[c11] ?? 0);
  if (!Number.isFinite(u) || !Number.isFinite(v)) return [0, 0, false];
  return [u, v, true];
}

function spawnSphericalParticle(flow: SphericalFlowField | null): SphericalFlowParticle {
  for (let attempt = 0; attempt < 24; attempt += 1) {
    const z = Math.random() * 2 - 1;
    const r = Math.sqrt(Math.max(0, 1 - z * z));
    const phi = Math.random() * Math.PI * 2;
    const px = r * Math.cos(phi);
    const py = r * Math.sin(phi);
    const pz = z;
    if (!flow) {
      return { px, py, pz, age: 0, maxAge: 45 + Math.floor(Math.random() * 45), trail: [[px, py, pz]] };
    }
    const [u, v, wet] = sampleSphericalFlow(flow, px, py, pz);
    if (wet && Math.hypot(u, v) > 0.015 * flow.maxSpeed) {
      return { px, py, pz, age: 0, maxAge: 42 + Math.floor(Math.random() * 48), trail: [[px, py, pz]] };
    }
  }
  const z = Math.random() * 2 - 1;
  const r = Math.sqrt(Math.max(0, 1 - z * z));
  const phi = Math.random() * Math.PI * 2;
  const px = r * Math.cos(phi);
  const py = r * Math.sin(phi);
  return { px, py, pz: z, age: 0, maxAge: 45, trail: [[px, py, z]] };
}

function stepSphericalParticles(
  particles: SphericalFlowParticle[],
  flow: SphericalFlowField,
): void {
  if (flow.maxSpeed < 1e-6) return;
  const stepAngle = 0.0145; // smooth 60 FPS angular glide per animation frame
  for (let i = 0; i < particles.length; i += 1) {
    const p = particles[i];
    const [u, v, wet] = sampleSphericalFlow(flow, p.px, p.py, p.pz);
    const spd = Math.hypot(u, v);
    p.age += 1;
    if (!wet || spd < 0.012 * flow.maxSpeed || p.age > p.maxAge) {
      particles[i] = spawnSphericalParticle(flow);
      continue;
    }
    const lon = Math.atan2(p.py, p.px);
    const lat = Math.asin(Math.max(-1, Math.min(1, p.pz)));
    const slon = Math.sin(lon);
    const clon = Math.cos(lon);
    const slat = Math.sin(lat);
    const clat = Math.cos(lat);
    const vx = -slon * u - slat * clon * v;
    const vy = clon * u - slat * slon * v;
    const vz = clat * v;
    const ds = (stepAngle * Math.min(1.15, spd / flow.maxSpeed)) / Math.max(spd, 1e-9);
    let nx = p.px + vx * ds;
    let ny = p.py + vy * ds;
    let nz = p.pz + vz * ds;
    const invN = 1 / Math.hypot(nx, ny, nz);
    nx *= invN;
    ny *= invN;
    nz *= invN;
    p.px = nx;
    p.py = ny;
    p.pz = nz;
    p.trail.push([nx, ny, nz]);
    if (p.trail.length > SPHERE_TRAIL_LEN) {
      p.trail.shift();
    }
  }
}

export function Globe3DViewport({
  planetary,
  frame,
  layerK,
  levelLabels,
  onChangeLayerK,
}: Globe3DViewportProps) {
  const is3dBaroclinic = (planetary.nz ?? 0) >= 2;
  const containerRef = useRef<HTMLDivElement | null>(null);
  const [activeField, setActiveField] = useState<PlanetaryFieldKey>(() => {
    if ((planetary.nz ?? 0) >= 2) return 'tracer'; // Temperature T in 3D baroclinic mode
    if (planetary.preset === 'galewsky_jet' || planetary.preset === 'jupiter_jets') {
      return 'vorticity';
    }
    return 'eta';
  });
  const [colormap, setColormap] = useState<ColormapName>(() =>
    (planetary.nz ?? 0) >= 2 ? 'Thermal' : 'RdBu',
  );
  const [showGridSeams, setShowGridSeams] = useState(false);
  const [showGraticule, setShowGraticule] = useState(true);
  const [showStreamlines, setShowStreamlines] = useState(true);
  const [autoSpin, setAutoSpin] = useState(false);
  const [dayNight, setDayNight] = useState(
    () => planetary.preset === 'tidally_locked' || planetary.preset === 'tidally_locked_3d',
  );
  const [exag, setExag] = useState(0.04);
  const [webglUnavailable, setWebglUnavailable] = useState(false);
  const [gpuBadge, setGpuBadge] = useState<RenderGpuBadgeInfo>(() => inspectWebGlGpuBadge(null, 'WebGL'));
  const [fallbackAngles, setFallbackAngles] = useState<{ lon0: number; lat0: number }>({
    lon0: -0.5,
    lat0: 0.32,
  });
  const fallbackCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const fallbackBaseRef = useRef<HTMLCanvasElement | null>(null);
  const fallbackDragRef = useRef<{ x: number; y: number; lon0: number; lat0: number } | null>(null);
  const flowFieldRef = useRef<SphericalFlowField | null>(null);
  const particlesRef = useRef<SphericalFlowParticle[]>([]);
  const showStreamlinesRef = useRef(showStreamlines);
  showStreamlinesRef.current = showStreamlines;
  const fallbackAnglesRef = useRef(fallbackAngles);
  fallbackAnglesRef.current = fallbackAngles;
  const [rangeReadout, setRangeReadout] = useState<{ min: number; max: number }>({
    min: -1,
    max: 1,
  });

  // Reset field & lighting defaults cleanly when switching planetary presets
  useEffect(() => {
    if ((planetary.nz ?? 0) >= 2) {
      setActiveField('tracer');
      setColormap('Thermal');
    } else if (planetary.preset === 'galewsky_jet' || planetary.preset === 'jupiter_jets') {
      setActiveField('vorticity');
      setColormap('RdBu');
    } else if (planetary.preset === 'tidally_locked') {
      setActiveField('eta');
      setColormap('Thermal');
    } else {
      setActiveField('eta');
      setColormap('RdBu');
    }
    setDayNight(planetary.preset === 'tidally_locked' || planetary.preset === 'tidally_locked_3d');
  }, [planetary.preset, planetary.nz]);

  const rimColor = useMemo(() => {
    if (planetary.preset === 'jupiter_jets') return new THREE.Color(0xf59e0b);
    if (planetary.preset === 'tidally_locked') return new THREE.Color(0xf97316);
    return new THREE.Color(0x38bdf8);
  }, [planetary.preset]);

  // Persistent Three.js handles
  const sceneRef = useRef<{
    renderer: THREE.WebGLRenderer;
    scene: THREE.Scene;
    camera: THREE.PerspectiveCamera;
    controls: OrbitControls;
    globeGroup: THREE.Group;
    globeMesh: THREE.Mesh;
    baseUnitPos: Float32Array;
    material: THREE.ShaderMaterial;
    lutTex: THREE.DataTexture;
    seamLines: THREE.LineSegments;
    graticule: THREE.Group;
    coastlines: THREE.LineSegments;
    streamlines: THREE.LineSegments;
    nc: number;
  } | null>(null);

  const autoSpinRef = useRef(autoSpin);
  autoSpinRef.current = autoSpin;

  // Build / rebuild Three.js scene when `nc` changes
  const nc = frame?.planetaryFields?.nc ?? planetary.nc ?? 24;

  useEffect(() => {
    const el = containerRef.current;
    if (!el || webglUnavailable) return;

    let renderer: THREE.WebGLRenderer;
    try {
      renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
      setGpuBadge(inspectWebGlGpuBadge(renderer.getContext(), 'WebGL'));
    } catch {
      setWebglUnavailable(true);
      setGpuBadge(inspectWebGlGpuBadge(null, 'WebGL'));
      return;
    }
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setSize(el.clientWidth || 600, el.clientHeight || 420);
    renderer.setClearColor(0x020617, 1);
    el.innerHTML = '';
    el.appendChild(renderer.domElement);

    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(
      42,
      (el.clientWidth || 600) / Math.max(1, el.clientHeight || 420),
      0.1,
      50,
    );
    camera.position.set(2.2, 1.15, 2.0);

    const controls = new OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    controls.dampingFactor = 0.08;
    controls.minDistance = 1.45;
    controls.maxDistance = 6.5;

    const globeGroup = new THREE.Group();
    scene.add(globeGroup);

    // Subtle deep-space starfield background
    const starPts = new Float32Array(600 * 3);
    for (let k = 0; k < 600; k += 1) {
      const u = Math.sin(k * 12.9898) * 43758.5453;
      const v = Math.sin(k * 78.233) * 19341.231;
      const theta = (u - Math.floor(u)) * Math.PI * 2;
      const phi = Math.acos(2 * (v - Math.floor(v)) - 1);
      const rStar = 16;
      starPts[k * 3] = rStar * Math.sin(phi) * Math.cos(theta);
      starPts[k * 3 + 1] = rStar * Math.cos(phi);
      starPts[k * 3 + 2] = rStar * Math.sin(phi) * Math.sin(theta);
    }
    const starGeom = new THREE.BufferGeometry();
    starGeom.setAttribute('position', new THREE.BufferAttribute(starPts, 3));
    scene.add(
      new THREE.Points(
        starGeom,
        new THREE.PointsMaterial({ color: 0x94a3b8, size: 0.06, transparent: true, opacity: 0.55 }),
      ),
    );

    const { geometry, baseUnitPos } = buildCubedSphereGeometry(nc);
    const lut = getColormapLUT(colormap);
    // Clone lut.rgba8 so subsequent in-place `.set(...)` updates on lutTex never mutate
    // the shared global lutCache entry (which previously overwrote RdBu/Thermal with Turbo!).
    const lutTex = new THREE.DataTexture(new Uint8Array(lut.rgba8), 256, 1, THREE.RGBAFormat);
    lutTex.minFilter = THREE.LinearFilter;
    lutTex.magFilter = THREE.LinearFilter;
    lutTex.wrapS = THREE.ClampToEdgeWrapping;
    lutTex.wrapT = THREE.ClampToEdgeWrapping;
    lutTex.needsUpdate = true;

    const material = new THREE.ShaderMaterial({
      vertexShader: GLOBE_VERTEX_SHADER,
      fragmentShader: GLOBE_FRAGMENT_SHADER,
      uniforms: {
        uLut: { value: lutTex },
        uMin: { value: -1 },
        uMax: { value: 1 },
        uLightDir: { value: new THREE.Vector3(1.8, 1.2, 1.5).normalize() },
        uDayNight: { value: dayNight ? 1.0 : 0.0 },
        uRimColor: { value: rimColor.clone() },
      },
    });

    const globeMesh = new THREE.Mesh(geometry, material);
    globeGroup.add(globeMesh);

    const seamLines = buildCubedSeamLines(1.006);
    seamLines.visible = showGridSeams;
    globeGroup.add(seamLines);

    const graticule = buildGraticuleGroup(1.004);
    graticule.visible = showGraticule;
    globeGroup.add(graticule);

    const coastGeom = buildEarthCoastlineGeometry3D(1.005);
    const coastMat = new THREE.LineBasicMaterial({
      color: 0xf8fafc,
      transparent: true,
      opacity: 0.78,
    });
    const coastlines = new THREE.LineSegments(coastGeom, coastMat);
    coastlines.visible = isEarthPlanetaryScenario(planetary);
    globeGroup.add(coastlines);

    const maxSegs = SPHERE_PARTICLE_COUNT * (SPHERE_TRAIL_LEN - 1);
    const streamPosBuf = new Float32Array(maxSegs * 2 * 3);
    const streamColBuf = new Float32Array(maxSegs * 2 * 3);
    const streamGeom = new THREE.BufferGeometry();
    streamGeom.setAttribute('position', new THREE.BufferAttribute(streamPosBuf, 3));
    streamGeom.setAttribute('color', new THREE.BufferAttribute(streamColBuf, 3));
    streamGeom.setDrawRange(0, 0);
    const streamlines = new THREE.LineSegments(
      streamGeom,
      new THREE.LineBasicMaterial({
        vertexColors: true,
        transparent: true,
        opacity: 0.92,
      }),
    );
    streamlines.visible = showStreamlines;
    globeGroup.add(streamlines);

    sceneRef.current = {
      renderer,
      scene,
      camera,
      controls,
      globeGroup,
      globeMesh,
      baseUnitPos,
      material,
      lutTex,
      seamLines,
      graticule,
      coastlines,
      streamlines,
      nc,
    };

    const onResize = () => {
      const w = el.clientWidth || 600;
      const h = Math.max(1, el.clientHeight || 420);
      camera.aspect = w / h;
      camera.updateProjectionMatrix();
      renderer.setSize(w, h);
    };
    const ro = new ResizeObserver(onResize);
    ro.observe(el);

    let raf = 0;
    const rHover = 1.017;
    const animate = () => {
      raf = requestAnimationFrame(animate);
      if (autoSpinRef.current) {
        globeGroup.rotation.y += 0.004;
      }
      const flow = flowFieldRef.current;
      if (showStreamlinesRef.current && flow && flow.maxSpeed > 1e-6) {
        if (particlesRef.current.length !== SPHERE_PARTICLE_COUNT) {
          particlesRef.current = Array.from({ length: SPHERE_PARTICLE_COUNT }, () =>
            spawnSphericalParticle(flow),
          );
        }
        stepSphericalParticles(particlesRef.current, flow);
        let vertCount = 0;
        const pts = particlesRef.current;
        for (let i = 0; i < pts.length; i += 1) {
          const p = pts[i];
          const len = p.trail.length;
          if (len < 2) continue;
          const lifeFade = Math.max(0.25, Math.sin((p.age / Math.max(1, p.maxAge)) * Math.PI));
          for (let t = 1; t < len; t += 1) {
            const a = p.trail[t - 1];
            const b = p.trail[t];
            const frac0 = ((t - 1) / (len - 1)) * lifeFade;
            const frac1 = (t / (len - 1)) * lifeFade;
            const o = vertCount * 3;
            // Planetary (px, py, pz) -> Three.js Y-up (px, pz, -py)
            streamPosBuf[o] = a[0] * rHover;
            streamPosBuf[o + 1] = a[2] * rHover;
            streamPosBuf[o + 2] = -a[1] * rHover;
            streamPosBuf[o + 3] = b[0] * rHover;
            streamPosBuf[o + 4] = b[2] * rHover;
            streamPosBuf[o + 5] = -b[1] * rHover;
            // Comet-tail gradient: soft sky-blue tail -> luminous cyan-white head
            streamColBuf[o] = 0.25 + 0.65 * frac0;
            streamColBuf[o + 1] = 0.62 + 0.35 * frac0;
            streamColBuf[o + 2] = 0.85 + 0.15 * frac0;
            streamColBuf[o + 3] = 0.25 + 0.65 * frac1;
            streamColBuf[o + 4] = 0.62 + 0.35 * frac1;
            streamColBuf[o + 5] = 0.85 + 0.15 * frac1;
            vertCount += 2;
          }
        }
        streamGeom.setDrawRange(0, vertCount);
        (streamGeom.getAttribute('position') as THREE.BufferAttribute).needsUpdate = true;
        (streamGeom.getAttribute('color') as THREE.BufferAttribute).needsUpdate = true;
      }
      controls.update();
      renderer.render(scene, camera);
    };
    animate();

    return () => {
      cancelAnimationFrame(raf);
      ro.disconnect();
      controls.dispose();
      geometry.dispose();
      material.dispose();
      coastGeom.dispose();
      coastMat.dispose();
      lutTex.dispose();
      renderer.dispose();
      sceneRef.current = null;
    };
  }, [nc, webglUnavailable]);

  // Interactive Canvas2D Orthographic 3D Planetary Globe fallback when WebGL is unavailable
  useEffect(() => {
    if (!webglUnavailable) return;
    const canvas = fallbackCanvasRef.current;
    const pSnap = frame?.planetaryFields;
    if (!canvas || !pSnap) return;

    const rect = canvas.getBoundingClientRect();
    const w = Math.max(240, Math.round(rect.width || 480));
    const h = Math.max(240, Math.round(rect.height || 360));
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
    const ctx2d = canvas.getContext('2d');
    if (!ctx2d) return;

    const scalarCells = pSnap.fields[activeField];
    const maskCells = pSnap.fields.mask;
    if (!scalarCells || !maskCells) return;

    const meta = PLANETARY_FIELD_META[activeField];
    let minV = Infinity;
    let maxV = -Infinity;
    for (let k = 0; k < scalarCells.length; k += 1) {
      if (activeField !== 'topo' && activeField !== 'mask' && (maskCells[k] ?? 1) < 0.5) continue;
      const v = scalarCells[k];
      if (!Number.isFinite(v)) continue;
      if (v < minV) minV = v;
      if (v > maxV) maxV = v;
    }
    if (!Number.isFinite(minV) || !Number.isFinite(maxV)) {
      minV = -1;
      maxV = 1;
    }
    if (meta.symmetric) {
      const m = Math.max(Math.abs(minV), Math.abs(maxV), 1e-12);
      minV = -m;
      maxV = m;
    } else if (Math.abs(maxV - minV) < 1e-12) {
      maxV = minV + 1;
    }
    setRangeReadout((prev) => (prev.min === minV && prev.max === maxV ? prev : { min: minV, max: maxV }));

    const lut = getColormapLUT(colormap).rgba8;
    const img = ctx2d.createImageData(w, h);
    const data = img.data;
    const cx = w * 0.5;
    const cy = h * 0.5;
    const rad = Math.min(w, h) * 0.43;
    const invRad = 1 / rad;

    const { lon0, lat0 } = fallbackAngles;
    const clon0 = Math.cos(lon0);
    const slon0 = Math.sin(lon0);
    const clat0 = Math.cos(lat0);
    const slat0 = Math.sin(lat0);
    // Camera basis on unit sphere: forward = view center, right = east at center, up = north at center
    const fx = clat0 * clon0;
    const fy = clat0 * slon0;
    const fz = slat0;
    const rx = -slon0;
    const ry = clon0;
    const rz = 0;
    const ux = -slat0 * clon0;
    const uy = -slat0 * slon0;
    const uz = clat0;

    const n = pSnap.nc;
    const dxi = (Math.PI / 2) / n;
    const span = maxV - minV;
    const topoCells = pSnap.fields.topo;
    const overlayIce = Boolean(planetary.enableSeaIce && activeField !== 'topo' && topoCells);

    for (let py = 0; py < h; py += 1) {
      const ny = (cy - py) * invRad;
      for (let px = 0; px < w; px += 1) {
        const nx = (px - cx) * invRad;
        const r2 = nx * nx + ny * ny;
        const o = (py * w + px) * 4;
        if (r2 > 1) {
          // Deep space backdrop + subtle atmospheric limb glow
          const glow = r2 < 1.18 ? Math.exp(-(r2 - 1) * 18) * 0.35 : 0;
          data[o] = Math.round(2 + glow * 56);
          data[o + 1] = Math.round(6 + glow * 160);
          data[o + 2] = Math.round(23 + glow * 230);
          data[o + 3] = 255;
          continue;
        }
        const nz = Math.sqrt(1 - r2);
        // Planetary unit vector (gx, gy, gz)
        const gx = nx * rx + ny * ux + nz * fx;
        const gy = nx * ry + ny * uy + nz * fy;
        const gz = nx * rz + ny * uz + nz * fz;

        const [panel, xi, eta] = planetaryXYZToPanelXiEta(gx, gy, gz);
        // Smooth bilinear interpolation within cubed-sphere panel (zero blocky pixelation!)
        const fxCell = Math.max(0, Math.min(n - 1, (xi + Math.PI / 4) / dxi - 0.5));
        const fyCell = Math.max(0, Math.min(n - 1, (eta + Math.PI / 4) / dxi - 0.5));
        const i0 = Math.floor(fxCell);
        const j0 = Math.floor(fyCell);
        const i1 = Math.min(n - 1, i0 + 1);
        const j1 = Math.min(n - 1, j0 + 1);
        const tx = fxCell - i0;
        const ty = fyCell - j0;
        const pBase = panel * n * n;
        const c00 = pBase + j0 * n + i0;
        const c10 = pBase + j0 * n + i1;
        const c01 = pBase + j1 * n + i0;
        const c11 = pBase + j1 * n + i1;

        const w00 = (1 - tx) * (1 - ty);
        const w10 = tx * (1 - ty);
        const w01 = (1 - tx) * ty;
        const w11 = tx * ty;

        const m00 = maskCells[c00] ?? 1;
        const m10 = maskCells[c10] ?? 1;
        const m01 = maskCells[c01] ?? 1;
        const m11 = maskCells[c11] ?? 1;
        const maskInterp = w00 * m00 + w10 * m10 + w01 * m01 + w11 * m11;
        const oceanBlend =
          activeField === 'topo'
            ? 1
            : Math.max(0, Math.min(1, (maskInterp - 0.38) / 0.24));

        // Continental landmass shading
        const polar = Math.max(0, Math.min(1, (Math.abs(gz) - 0.78) / 0.16));
        const lr = 56 + polar * 140;
        const lg = 84 + polar * 126;
        const lb = 66 + polar * 158;

        let cr = lr;
        let cg = lg;
        let cb = lb;
        if (oceanBlend > 0.001) {
          let sSum = 0;
          let wSum = 0;
          if ((activeField === 'topo' || m00 > 0.5) && Number.isFinite(scalarCells[c00])) {
            sSum += scalarCells[c00] * w00;
            wSum += w00;
          }
          if ((activeField === 'topo' || m10 > 0.5) && Number.isFinite(scalarCells[c10])) {
            sSum += scalarCells[c10] * w10;
            wSum += w10;
          }
          if ((activeField === 'topo' || m01 > 0.5) && Number.isFinite(scalarCells[c01])) {
            sSum += scalarCells[c01] * w01;
            wSum += w01;
          }
          if ((activeField === 'topo' || m11 > 0.5) && Number.isFinite(scalarCells[c11])) {
            sSum += scalarCells[c11] * w11;
            wSum += w11;
          }
          const sv = wSum > 0 ? sSum / wSum : 0;
          const t = Math.abs(span) < 1e-30 ? 0.5 : Math.max(0, Math.min(1, (sv - minV) / span));
          const li = Math.min(255, Math.floor(t * 255)) * 4;
          let or = lut[li];
          let og = lut[li + 1];
          let ob = lut[li + 2];

          // Gleaming Snowball Earth / polar sea-ice overlay when enableSeaIce is active
          if (overlayIce && topoCells) {
            const iceV =
              w00 * (topoCells[c00] ?? 0) +
              w10 * (topoCells[c10] ?? 0) +
              w01 * (topoCells[c01] ?? 0) +
              w11 * (topoCells[c11] ?? 0);
            const iceMix = Math.max(0, Math.min(1, iceV)) * 0.88;
            or = or * (1 - iceMix) + 238 * iceMix;
            og = og * (1 - iceMix) + 247 * iceMix;
            ob = ob * (1 - iceMix) + 255 * iceMix;
          }

          cr = lr * (1 - oceanBlend) + or * oceanBlend;
          cg = lg * (1 - oceanBlend) + og * oceanBlend;
          cb = lb * (1 - oceanBlend) + ob * oceanBlend;
        }

        // Day/night terminator (substellar at planetary +X) + 3D relief hill-shading controlled by Relief slider
        let dayFactor = 1.0;
        if (dayNight) {
          const tDay = Math.max(0, Math.min(1, (gx + 0.18) / 0.43));
          dayFactor = 0.28 + 0.84 * tDay * tDay * (3 - 2 * tDay);
        }
        let reliefBump = 0;
        if (exag > 0.002) {
          const src = topoCells ?? scalarCells;
          const h00 = Number.isFinite(src[c00]) ? src[c00] : 0;
          const h10 = Number.isFinite(src[c10]) ? src[c10] : h00;
          const h01 = Number.isFinite(src[c01]) ? src[c01] : h00;
          const h11 = Number.isFinite(src[c11]) ? src[c11] : h00;
          const dhdXi = (1 - ty) * (h10 - h00) + ty * (h11 - h01);
          const dhdEta = (1 - tx) * (h01 - h00) + tx * (h11 - h10);
          const normScale = topoCells ? 1 / 1800 : 1 / Math.max(1e-6, span);
          reliefBump = Math.max(-0.55, Math.min(0.55, (dhdXi + dhdEta) * normScale * exag * 18));
        }
        const shade =
          (0.48 + 0.55 * Math.max(0, Math.min(1.25, 0.35 * nx + 0.35 * ny + 0.86 * nz + reliefBump))) *
          dayFactor;
        const rim = Math.pow(1 - nz, 3) * 0.38;

        // Optional cubed-sphere 12-edge seam highlight
        const nearSeam =
          showGridSeams &&
          (Math.abs(Math.abs(xi) - Math.PI / 4) < 0.022 ||
            Math.abs(Math.abs(eta) - Math.PI / 4) < 0.022);
        if (nearSeam) {
          data[o] = 245;
          data[o + 1] = 158;
          data[o + 2] = 11;
          data[o + 3] = 255;
        } else {
          data[o] = Math.min(255, Math.round(cr * shade + rim * 90));
          data[o + 1] = Math.min(255, Math.round(cg * shade + rim * 190));
          data[o + 2] = Math.min(255, Math.round(cb * shade + rim * 245));
          data[o + 3] = 255;
        }
      }
    }
    // Update shared flow field for 60 FPS animated spherical streamlines
    if (pSnap.fields.u_east && pSnap.fields.v_north) {
      flowFieldRef.current = {
        nc: n,
        uEast: pSnap.fields.u_east,
        vNorth: pSnap.fields.v_north,
        mask: maskCells,
        maxSpeed: frame?.planetaryTelemetry?.maxSpeed ?? frame?.telemetry.maxSpeed ?? 1,
      };
    }

    // Cache rendered globe + graticule into offscreen buffer so 60 FPS streamlines composite cleanly
    if (!fallbackBaseRef.current) {
      fallbackBaseRef.current = document.createElement('canvas');
    }
    const baseCanvas = fallbackBaseRef.current;
    if (baseCanvas.width !== w || baseCanvas.height !== h) {
      baseCanvas.width = w;
      baseCanvas.height = h;
    }
    const baseCtx = baseCanvas.getContext('2d');
    if (baseCtx) {
      baseCtx.putImageData(img, 0, 0);
      if (showGraticule) {
        baseCtx.strokeStyle = 'rgba(56, 189, 248, 0.45)';
        baseCtx.lineWidth = 1.2;
        baseCtx.beginPath();
        let started = false;
        for (let k = 0; k <= 120; k += 1) {
          const lon = (k / 120) * Math.PI * 2;
          const gx = Math.cos(lon);
          const gy = Math.sin(lon);
          const nz = gx * fx + gy * fy;
          if (nz > 0) {
            const sx = cx + (gx * rx + gy * ry) * rad;
            const sy = cy - (gx * ux + gy * uy) * rad;
            if (!started) {
              baseCtx.moveTo(sx, sy);
              started = true;
            } else {
              baseCtx.lineTo(sx, sy);
            }
          } else {
            started = false;
          }
        }
        baseCtx.stroke();
      }
      if (isEarthPlanetaryScenario(planetary)) {
        drawEarthCoastlinesCanvas2D(baseCtx, cx, cy, rad, lon0, lat0);
      }
      ctx2d.drawImage(baseCanvas, 0, 0);
    } else {
      ctx2d.putImageData(img, 0, 0);
    }
  }, [
    webglUnavailable,
    frame,
    activeField,
    colormap,
    dayNight,
    exag,
    showGridSeams,
    showGraticule,
    fallbackAngles,
  ]);

  // 60 FPS animated spherical particle streamlines on Canvas2D orthographic fallback
  useEffect(() => {
    if (!webglUnavailable) return;
    let raf = 0;
    const renderStreamlines = () => {
      raf = requestAnimationFrame(renderStreamlines);
      const canvas = fallbackCanvasRef.current;
      const baseCanvas = fallbackBaseRef.current;
      if (!canvas || !baseCanvas) return;
      const ctx2d = canvas.getContext('2d');
      if (!ctx2d) return;

      ctx2d.drawImage(baseCanvas, 0, 0);
      const flow = flowFieldRef.current;
      if (!showStreamlinesRef.current || !flow || flow.maxSpeed < 1e-6) return;

      if (particlesRef.current.length !== SPHERE_PARTICLE_COUNT) {
        particlesRef.current = Array.from({ length: SPHERE_PARTICLE_COUNT }, () =>
          spawnSphericalParticle(flow),
        );
      }
      stepSphericalParticles(particlesRef.current, flow);

      const w = canvas.width;
      const h = canvas.height;
      const cx = w * 0.5;
      const cy = h * 0.5;
      const rad = Math.min(w, h) * 0.43;
      const { lon0, lat0 } = fallbackAnglesRef.current;
      const clon0 = Math.cos(lon0);
      const slon0 = Math.sin(lon0);
      const clat0 = Math.cos(lat0);
      const slat0 = Math.sin(lat0);
      const fx = clat0 * clon0;
      const fy = clat0 * slon0;
      const fz = slat0;
      const rx = -slon0;
      const ry = clon0;
      const ux = -slat0 * clon0;
      const uy = -slat0 * slon0;
      const uz = clat0;

      ctx2d.lineCap = 'round';
      ctx2d.lineWidth = 1.3;
      const pts = particlesRef.current;
      for (let i = 0; i < pts.length; i += 1) {
        const p = pts[i];
        const len = p.trail.length;
        if (len < 2) continue;
        const lifeFade = Math.max(0.2, Math.sin((p.age / Math.max(1, p.maxAge)) * Math.PI));
        for (let t = 1; t < len; t += 1) {
          const a = p.trail[t - 1];
          const b = p.trail[t];
          const nz0 = a[0] * fx + a[1] * fy + a[2] * fz;
          const nz1 = b[0] * fx + b[1] * fy + b[2] * fz;
          if (nz0 <= 0.04 || nz1 <= 0.04) continue;
          const alpha = (t / len) * 0.82 * lifeFade;
          ctx2d.strokeStyle = `rgba(224, 242, 254, ${alpha.toFixed(3)})`;
          ctx2d.beginPath();
          ctx2d.moveTo(cx + (a[0] * rx + a[1] * ry) * rad, cy - (a[0] * ux + a[1] * uy + a[2] * uz) * rad);
          ctx2d.lineTo(cx + (b[0] * rx + b[1] * ry) * rad, cy - (b[0] * ux + b[1] * uy + b[2] * uz) * rad);
          ctx2d.stroke();
        }
      }
    };
    raf = requestAnimationFrame(renderStreamlines);
    return () => cancelAnimationFrame(raf);
  }, [webglUnavailable]);

  // Sync shader uniforms & visibility toggles without rebuilding scene
  useEffect(() => {
    const ctx = sceneRef.current;
    if (!ctx) return;
    const lut = getColormapLUT(colormap);
    (ctx.lutTex.image.data as Uint8Array).set(lut.rgba8);
    ctx.lutTex.needsUpdate = true;
    ctx.material.uniforms.uDayNight.value = dayNight ? 1.0 : 0.0;
    ctx.material.uniforms.uRimColor.value.copy(rimColor);
    ctx.seamLines.visible = showGridSeams;
    ctx.graticule.visible = showGraticule;
    ctx.coastlines.visible = isEarthPlanetaryScenario(planetary);
    ctx.streamlines.visible = showStreamlines;
  }, [colormap, dayNight, planetary, rimColor, showGridSeams, showGraticule, showStreamlines]);

  // Update cubed-sphere scalar colors, radial relief, and spherical streamlines every frame
  useEffect(() => {
    const ctx = sceneRef.current;
    const pSnap = frame?.planetaryFields;
    if (!ctx || !pSnap || pSnap.nc !== ctx.nc) return;

    const scalarCells = pSnap.fields[activeField];
    const maskCells = pSnap.fields.mask;
    const etaCells = pSnap.fields.eta;
    const topoCells = pSnap.fields.topo;
    if (!scalarCells || !maskCells) return;

    const meta = PLANETARY_FIELD_META[activeField];
    let minV = Infinity;
    let maxV = -Infinity;
    for (let k = 0; k < scalarCells.length; k += 1) {
      if (activeField !== 'topo' && activeField !== 'mask' && (maskCells[k] ?? 1) < 0.5) continue;
      const v = scalarCells[k];
      if (!Number.isFinite(v)) continue;
      if (v < minV) minV = v;
      if (v > maxV) maxV = v;
    }
    if (!Number.isFinite(minV) || !Number.isFinite(maxV)) {
      minV = -1;
      maxV = 1;
    }
    if (meta.symmetric) {
      const m = Math.max(Math.abs(minV), Math.abs(maxV), 1e-12);
      minV = -m;
      maxV = m;
    } else if (Math.abs(maxV - minV) < 1e-12) {
      maxV = minV + 1;
    }

    ctx.material.uniforms.uMin.value = minV;
    ctx.material.uniforms.uMax.value = maxV;
    setRangeReadout((prev) => (prev.min === minV && prev.max === maxV ? prev : { min: minV, max: maxV }));

    // Compute normalization for optional radial elevation relief
    let etaAmp = 0;
    if (etaCells) {
      for (let k = 0; k < etaCells.length; k += 1) {
        if ((maskCells[k] ?? 1) > 0.5 && Number.isFinite(etaCells[k])) {
          etaAmp = Math.max(etaAmp, Math.abs(etaCells[k]));
        }
      }
    }
    let topoMax = 0;
    if (topoCells) {
      for (let k = 0; k < topoCells.length; k += 1) {
        if (Number.isFinite(topoCells[k])) topoMax = Math.max(topoMax, Math.abs(topoCells[k]));
      }
    }

    const n = ctx.nc;
    const nvSide = n + 1;
    const vertsPerPanel = nvSide * nvSide;
    const geom = ctx.globeMesh.geometry;
    const posAttr = geom.getAttribute('position') as THREE.BufferAttribute;
    const scalarAttr = geom.getAttribute('aScalar') as THREE.BufferAttribute;
    const maskAttr = geom.getAttribute('aMask') as THREE.BufferAttribute;
    const posArr = posAttr.array as Float32Array;
    const scaArr = scalarAttr.array as Float32Array;
    const mskArr = maskAttr.array as Float32Array;

    for (let p = 0; p < 6; p += 1) {
      const cellBase = p * n * n;
      const vertBase = p * vertsPerPanel;
      for (let j = 0; j <= n; j += 1) {
        const j0 = Math.max(0, j - 1);
        const j1 = Math.min(n - 1, j);
        for (let i = 0; i <= n; i += 1) {
          const i0 = Math.max(0, i - 1);
          const i1 = Math.min(n - 1, i);
          const vIdx = vertBase + j * nvSide + i;

          // Average valid adjacent cells around vertex (i, j)
          let sum = 0;
          let cnt = 0;
          let mSum = 0;
          let etaSum = 0;
          let topoSum = 0;
          for (const cj of j0 === j1 ? [j0] : [j0, j1]) {
            for (const ci of i0 === i1 ? [i0] : [i0, i1]) {
              const cIdx = cellBase + cj * n + ci;
              const m = maskCells[cIdx] ?? 1;
              mSum += m;
              const sv = scalarCells[cIdx];
              if (Number.isFinite(sv) && (m > 0.5 || activeField === 'topo' || activeField === 'mask')) {
                sum += sv;
                cnt += 1;
              }
              if (etaCells && Number.isFinite(etaCells[cIdx]) && m > 0.5) {
                etaSum += etaCells[cIdx];
              }
              if (topoCells && Number.isFinite(topoCells[cIdx])) {
                topoSum += topoCells[cIdx];
              }
            }
          }
          const nCorners = (j0 === j1 ? 1 : 2) * (i0 === i1 ? 1 : 2);
          const maskAvg = mSum / nCorners;
          const isOcean = maskAvg >= 0.5 ? 1 : 0;
          mskArr[vIdx] = activeField === 'topo' ? 1 : isOcean;
          scaArr[vIdx] = cnt > 0 ? sum / cnt : 0;

          // Subtle radial height displacement (continents slightly raised, waves & mountains sculpted)
          let rScale = 1.0;
          if (isOcean < 0.5) {
            rScale = 1.0 + Math.max(0.012, exag * 0.35);
          } else if (exag > 0) {
            const etaNorm = etaAmp > 1e-6 ? (etaSum / Math.max(cnt, 1)) / etaAmp : 0;
            const topoNorm =
              topoMax > 10 && planetary.preset === 'williamson_5'
                ? (topoSum / nCorners) / topoMax
                : 0;
            rScale = 1.0 + exag * (0.65 * etaNorm + 0.85 * topoNorm);
          }
          posArr[vIdx * 3] = ctx.baseUnitPos[vIdx * 3] * rScale;
          posArr[vIdx * 3 + 1] = ctx.baseUnitPos[vIdx * 3 + 1] * rScale;
          posArr[vIdx * 3 + 2] = ctx.baseUnitPos[vIdx * 3 + 2] * rScale;
        }
      }
    }

    posAttr.needsUpdate = true;
    scalarAttr.needsUpdate = true;
    maskAttr.needsUpdate = true;

    // Feed latest velocity fields into 60 FPS animated spherical particle engine
    if (pSnap.fields.u_east && pSnap.fields.v_north) {
      flowFieldRef.current = {
        nc: n,
        uEast: pSnap.fields.u_east,
        vNorth: pSnap.fields.v_north,
        mask: maskCells,
        maxSpeed: frame?.planetaryTelemetry?.maxSpeed ?? frame?.telemetry.maxSpeed ?? 1,
      };
    }
  }, [frame, activeField, exag, showStreamlines, planetary.preset]);

  const setCameraPreset = (preset: 'oblique' | 'north' | 'equator' | 'atlantic') => {
    if (webglUnavailable) {
      if (preset === 'north') setFallbackAngles({ lon0: 0, lat0: 1.45 });
      else if (preset === 'equator') setFallbackAngles({ lon0: 0, lat0: 0 });
      else if (preset === 'atlantic') setFallbackAngles({ lon0: -0.55, lat0: 0.25 });
      else setFallbackAngles({ lon0: -0.5, lat0: 0.32 });
      return;
    }
    const ctx = sceneRef.current;
    if (!ctx) return;
    ctx.globeGroup.rotation.y = 0;
    if (preset === 'north') ctx.camera.position.set(0.05, 3.1, 0.25);
    else if (preset === 'equator') ctx.camera.position.set(3.0, 0.15, 0.0);
    else if (preset === 'atlantic') ctx.camera.position.set(2.3, 0.9, 1.8);
    else ctx.camera.position.set(2.2, 1.15, 2.0);
    ctx.controls.target.set(0, 0, 0);
    ctx.controls.update();
  };

  const lutCss = useMemo(() => getColormapLUT(colormap).cssGradient, [colormap]);
  const meta = PLANETARY_FIELD_META[activeField];
  const displayLabel =
    is3dBaroclinic && activeField === 'tracer'
      ? planetary.baroclinicMode === 'ocean_boussinesq'
        ? 'Potential Temp θ'
        : 'Temperature T'
      : is3dBaroclinic && activeField === 'pv'
        ? planetary.baroclinicMode === 'ocean_boussinesq'
          ? 'Salinity S (UNESCO-1983)'
          : 'Potential Temp θ'
        : is3dBaroclinic && activeField === 'topo' && planetary.baroclinicMode === 'ocean_boussinesq'
          ? 'Earth Bathymetry & Relief (ETOPO1)'
          : is3dBaroclinic && activeField === 'topo' && planetary.enableSeaIce
            ? 'Sea Ice Fraction'
            : is3dBaroclinic && activeField === 'topo' && planetary.enableMoisture
              ? 'Precipitation Rate'
            : is3dBaroclinic && activeField === 'eta'
              ? planetary.baroclinicMode === 'ocean_boussinesq'
                ? 'Sea Surface Height η'
                : 'Surface Pressure Δp_s'
              : meta.label;
  const displayUnit =
    is3dBaroclinic && activeField === 'pv' && planetary.baroclinicMode === 'ocean_boussinesq'
      ? 'psu'
      : is3dBaroclinic && (activeField === 'tracer' || activeField === 'pv')
        ? planetary.baroclinicMode === 'ocean_boussinesq'
          ? '°C'
          : 'K'
      : is3dBaroclinic && activeField === 'topo' && planetary.enableSeaIce
        ? '0–1'
        : is3dBaroclinic && activeField === 'topo' && planetary.enableMoisture
          ? 'mm/d'
          : is3dBaroclinic && activeField === 'eta' && planetary.baroclinicMode !== 'ocean_boussinesq'
            ? 'hPa'
            : meta.unit;

  return (
    <div className="flex h-full flex-col overflow-hidden rounded-xl border border-slate-800 bg-slate-950">
      {/* Compact Planetary Globe Toolbar */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 bg-slate-900/90 px-3 py-1.5 text-[11px]">
        <div className="flex flex-wrap items-center gap-2">
          <span className="inline-flex items-center gap-1 font-semibold text-sky-300">
            <Globe2 className="h-3.5 w-3.5" />
            3D Planetary Globe
          </span>
          <span
            data-testid="globe3d-gpu-badge"
            title={`Renderer: ${gpuBadge.rendererName}`}
            className={`rounded border px-1.5 py-0.5 font-mono text-[9.5px] font-semibold ${gpuBadge.badgeClass}`}
          >
            {gpuBadge.label}
          </span>
          <select
            value={activeField}
            onChange={(e) => {
              const next = e.target.value as PlanetaryFieldKey;
              setActiveField(next);
              setColormap(PLANETARY_FIELD_META[next].defaultColormap);
            }}
            className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-[11px] text-slate-200"
          >
            {is3dBaroclinic ? (
              <>
                <optgroup label="3D Baroclinic Level Fields">
                  {(['tracer', 'pv', 'vorticity', 'speed', 'u_east', 'v_north'] as PlanetaryFieldKey[]).map((k) => {
                    const lbl =
                      k === 'tracer'
                        ? planetary.baroclinicMode === 'ocean_boussinesq'
                          ? 'Temperature T (°C)'
                          : 'Temperature T (K)'
                        : k === 'pv'
                          ? planetary.baroclinicMode === 'ocean_boussinesq'
                            ? 'Salinity S (psu)'
                            : 'Potential Temp θ'
                          : PLANETARY_FIELD_META[k].label;
                    return (
                      <option key={k} value={k}>
                        {lbl}
                      </option>
                    );
                  })}
                </optgroup>
                <optgroup label="2D Barotropic / Surface Fields">
                  {(['eta', 'h', 'topo'] as PlanetaryFieldKey[]).map((k) => {
                    const lbl =
                      k === 'eta'
                        ? planetary.baroclinicMode === 'ocean_boussinesq'
                          ? 'Sea Surface Height η (Barotropic)'
                          : 'Surface Pressure Δp_s (Barotropic)'
                        : k === 'topo' && planetary.baroclinicMode === 'ocean_boussinesq'
                          ? 'Earth Bathymetry & Relief (ETOPO1)'
                          : k === 'topo' && planetary.enableSeaIce
                            ? 'Sea Ice Fraction (0–1)'
                            : k === 'topo' && planetary.enableMoisture
                              ? 'Precipitation (mm/day)'
                            : PLANETARY_FIELD_META[k].label;
                    return (
                      <option key={k} value={k}>
                        {lbl}
                      </option>
                    );
                  })}
                </optgroup>
              </>
            ) : (
              SELECTABLE_FIELDS.map((k) => (
                <option key={k} value={k}>
                  {PLANETARY_FIELD_META[k].label}
                </option>
              ))
            )}
          </select>
          {is3dBaroclinic && levelLabels && levelLabels.length > 0 && onChangeLayerK && (
            <select
              value={layerK ?? 0}
              onChange={(e) => onChangeLayerK(Number(e.target.value))}
              className="rounded border border-amber-500/50 bg-slate-950 px-2 py-0.5 font-mono text-[11px] text-amber-200"
              title="Select 3D vertical pressure / depth level"
            >
              {levelLabels.map((lbl, idx) => (
                <option key={idx} value={idx}>
                  L{idx + 1}: {lbl}
                </option>
              ))}
            </select>
          )}
          <select
            value={colormap}
            onChange={(e) => setColormap(e.target.value as ColormapName)}
            className="rounded border border-slate-700 bg-slate-950 px-1.5 py-0.5 text-[11px] text-slate-300"
          >
            {COLORMAP_NAMES.map((cm) => (
              <option key={cm} value={cm}>
                {cm}
              </option>
            ))}
          </select>
        </div>

        <div className="flex flex-wrap items-center gap-1.5">
          <button
            type="button"
            onClick={() => setShowStreamlines((v) => !v)}
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 ${
              showStreamlines
                ? 'border-cyan-500/60 bg-cyan-500/20 text-cyan-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
            title="Toggle spherical wind/current streamlines"
          >
            <Wind className="h-3 w-3" /> Flow
          </button>
          <button
            type="button"
            onClick={() => setShowGridSeams((v) => !v)}
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 ${
              showGridSeams
                ? 'border-amber-500/60 bg-amber-500/20 text-amber-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
            title="Show 6-face cubed-sphere panel edges"
          >
            <Grid3x3 className="h-3 w-3" /> Cube Edges
          </button>
          <button
            type="button"
            onClick={() => setShowGraticule((v) => !v)}
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 ${
              showGraticule
                ? 'border-sky-500/60 bg-sky-500/20 text-sky-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
            title="Toggle lat/lon graticule"
          >
            <Compass className="h-3 w-3" /> Lat/Lon
          </button>
          <button
            type="button"
            onClick={() => setDayNight((v) => !v)}
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 ${
              dayNight
                ? 'border-orange-500/60 bg-orange-500/20 text-orange-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
            title="Toggle substellar day/night terminator"
          >
            <Sun className="h-3 w-3" /> Day/Night
          </button>
          <button
            type="button"
            onClick={() => setAutoSpin((v) => !v)}
            className={`rounded border px-1.5 py-0.5 ${
              autoSpin
                ? 'border-indigo-500/60 bg-indigo-500/20 text-indigo-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
          >
            Spin
          </button>
          <button
            type="button"
            onClick={() => setCameraPreset('oblique')}
            className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-slate-300 hover:bg-slate-800"
            title="Reset globe camera"
          >
            <RotateCcw className="h-3 w-3" />
          </button>
        </div>
      </div>

      {/* Interactive 3D Three.js Canvas (or automatic Canvas2D Orthographic Globe fallback) */}
      <div className="relative min-h-[300px] flex-1">
        {webglUnavailable ? (
          <canvas
            ref={fallbackCanvasRef}
            className="h-full w-full cursor-grab active:cursor-grabbing"
            onPointerDown={(e) => {
              fallbackDragRef.current = {
                x: e.clientX,
                y: e.clientY,
                lon0: fallbackAngles.lon0,
                lat0: fallbackAngles.lat0,
              };
            }}
            onPointerMove={(e) => {
              const d = fallbackDragRef.current;
              if (!d) return;
              setFallbackAngles({
                lon0: d.lon0 - (e.clientX - d.x) * 0.008,
                lat0: Math.max(-1.45, Math.min(1.45, d.lat0 + (e.clientY - d.y) * 0.008)),
              });
            }}
            onPointerUp={() => {
              fallbackDragRef.current = null;
            }}
            onPointerLeave={() => {
              fallbackDragRef.current = null;
            }}
          />
        ) : (
          <div ref={containerRef} className="h-full w-full" />
        )}

        {/* Camera Quick-View Pill */}
        <div className="pointer-events-auto absolute left-2.5 top-2.5 flex items-center gap-1 rounded-lg border border-slate-800/90 bg-slate-950/80 px-1.5 py-1 text-[10px] backdrop-blur">
          {(
            [
              ['oblique', 'Oblique'],
              ['north', 'North Pole'],
              ['equator', 'Substellar / EQ'],
              ['atlantic', 'Atlantic'],
            ] as const
          ).map(([id, label]) => (
            <button
              key={id}
              type="button"
              onClick={() => setCameraPreset(id)}
              className="rounded px-1.5 py-0.5 text-slate-300 hover:bg-slate-800 hover:text-white"
            >
              {label}
            </button>
          ))}
        </div>

        {/* Radial Relief Slider + Colorbar Legend */}
        <div className="pointer-events-auto absolute bottom-2.5 left-2.5 right-2.5 flex flex-wrap items-center justify-between gap-2 rounded-lg border border-slate-800/90 bg-slate-950/85 px-2.5 py-1.5 text-[10px] backdrop-blur">
          <div className="flex items-center gap-2">
            <span className="font-mono text-slate-300">
              {displayLabel} ({displayUnit})
            </span>
            <span className="font-mono text-slate-400">{formatScientific(rangeReadout.min)}</span>
            <div className="h-2.5 w-28 rounded-sm border border-slate-700" style={{ background: lutCss }} />
            <span className="font-mono text-slate-400">{formatScientific(rangeReadout.max)}</span>
          </div>
          <label
            title="3D vertical topographic relief & hill-shading exaggeration"
            className="flex items-center gap-1.5 text-slate-400"
          >
            Relief
            <input
              type="range"
              min={0}
              max={0.12}
              step={0.01}
              value={exag}
              onChange={(e) => setExag(Number(e.target.value))}
              className="w-16 accent-sky-400"
            />
          </label>
        </div>
      </div>
    </div>
  );
}
