import {
  forwardRef,
  useCallback,
  useEffect,
  useImperativeHandle,
  useMemo,
  useRef,
  useState,
  type MouseEvent,
  type ReactNode,
} from 'react';
import {
  ChevronDown,
  ChevronUp,
  Crosshair,
  HelpCircle,
  Layers,
  MapPin,
  Ruler,
  Sparkles,
  Wind,
  X,
} from 'lucide-react';
import type {
  BoundaryKind,
  FieldKey,
  FrameEvent,
  Hydro3DPropertyKey,
  MooringProbeSpec,
  ScenarioConfig,
  SideBoundaryConfig,
} from '../../contracts';
import {
  drawEarthLandPolygons2D,
  isEarthPlanetaryScenario,
} from '../planetary/earthCoastlines';
import {
  COLORMAP_NAMES,
  computeFieldRange,
  getColormapLUT,
  type ColormapName,
} from './colormaps';
import {
  extractBathymetryContours,
  extractCoastlineLandPolygons,
  extractCoastlineSegments,
} from './contours';
import { inspectWebGlGpuBadge, type RenderGpuBadgeInfo } from './gpuBadgeHelper';
import {
  ALL_FIELD_KEYS,
  BAROCLINIC_FIELD_KEYS,
  FIELD_DESCRIPTORS,
  formatScientific,
} from './fieldMetadata';
import {
  computeHydro3DVolumeRange,
  extractHydro3DLayerSlice,
  getHydro3DVolumeArray,
  HYDRO3D_PROPERTY_KEYS,
  HYDRO3D_PROPERTY_META,
  layerDepthMeters,
  sampleHydro3DVerticalSlice2D,
} from './hydro3dVizHelpers';
import {
  bilinearSample,
  sampleTransect1D,
  type TransectEndpoints,
} from './telemetryStore';
import {
  computeNiceScaleBar,
  drawCanvasScaleBar,
  drawCanvasWindCompass,
  resolveActiveWindForcing,
} from './mapScaleWindHelpers';
import { VerticalSlice2DPanel } from './VerticalSlice2DPanel';
import {
  extractCenterColumnProfile,
  VerticalHovmollerPanel,
  type HovmollerSample,
} from './VerticalHovmollerPanel';
import {
  createMap2DRenderer,
  type Map2DRenderBackend,
} from './webgl2MapRenderer';

export type RangeMode = 'auto' | 'symmetric' | 'manual';
export type MapToolMode = 'inspect' | 'probe' | 'slicer';

export interface Map2DLayerFlags {
  quivers: boolean;
  streamlines: boolean;
  contours: boolean;
  obc: boolean;
  probes: boolean;
  dryHatch: boolean;
}

export interface Map2DViewportHandle {
  capturePngDataUrl: () => string | null;
}

export interface Map2DViewportProps {
  scenario: ScenarioConfig;
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  bathymetry: Float32Array;
  staticMask: Uint8Array;
  frame: FrameEvent | null;
  activeField: FieldKey;
  onChangeField: (field: FieldKey) => void;
  layers: Map2DLayerFlags;
  onChangeLayers: (next: Map2DLayerFlags) => void;
  probes: MooringProbeSpec[];
  onAddProbe: (ix: number, iy: number) => void;
  onRemoveProbe: (probeId: string) => void;
  onOpenLexicon: (entryId: string) => void;
  compact?: boolean;
  /** Optional aligned overlay layer rendered inside the 2D canvas frame (e.g. Wave 4 B3 DrifterCanvasOverlay). */
  canvasOverlay?: ReactNode;
  /** Wave 8 v3.1: Optional controlled 3D volumetric property & vertical layer k for Stage 2 3D models. */
  hydro3dProp?: Hydro3DPropertyKey;
  onChangeHydro3DProp?: (prop: Hydro3DPropertyKey) => void;
  /** Optional controlled decoupled scalar selector for the 2D vertical transect ('sync' follows the 2D Map). */
  hydro3dSlicePropMode?: Hydro3DPropertyKey | 'sync';
  onChangeHydro3DSlicePropMode?: (mode: Hydro3DPropertyKey | 'sync') => void;
  hydro3dLayerK?: number;
  onChangeHydro3DLayerK?: (k: number) => void;
  /** Optional synchronized transect endpoints shared between 2D Map vertical slice and 3D Map curtain. */
  sharedTransect?: TransectEndpoints | null;
  onChangeTransect?: (next: TransectEndpoints | null) => void;
}

interface StreamParticle {
  x: number; // grid coords [0, nx - 1]
  y: number; // grid coords [0, ny - 1]
  age: number;
  maxAge: number;
  trail: Array<[number, number]>;
}

interface HoverReadout {
  ix: number;
  iy: number;
  xKm: number;
  yKm: number;
  val: number;
  eta: number;
  d: number;
  H: number;
  speed: number;
  status: 'wet' | 'dry' | 'land';
}

const STREAMLINE_PARTICLE_COUNT = 480;
const STREAMLINE_TRAIL_LENGTH = 7;

function obcBadgeInfo(side: SideBoundaryConfig): {
  short: string;
  color: string;
  lexiconId: string;
} {
  const map: Record<BoundaryKind, { short: string; color: string; lexiconId: string }> = {
    radiative: { short: 'RAD', color: '#38bdf8', lexiconId: 'obc-radiative' },
    flather: { short: 'FLA', color: '#22d3ee', lexiconId: 'obc-flather' },
    neumann: { short: 'NEU', color: '#a78bfa', lexiconId: 'obc-neumann' },
    closed_noslip: { short: 'WALL-NS', color: '#94a3b8', lexiconId: 'obc-closed' },
    closed_freeslip: { short: 'WALL-FS', color: '#cbd5e1', lexiconId: 'obc-closed' },
    periodic: { short: 'PER', color: '#f472b6', lexiconId: 'obc-radiative' },
    inflow_geostrophic: { short: 'INF', color: '#34d399', lexiconId: 'obc-flather' },
  };
  return map[side.kind];
}

export const Map2DViewport = forwardRef<Map2DViewportHandle, Map2DViewportProps>(
  function Map2DViewport(
    {
      scenario,
      nx,
      ny,
      dx,
      dy,
      bathymetry,
      staticMask,
      frame,
      activeField,
      onChangeField,
      layers,
      onChangeLayers,
      probes,
      onAddProbe,
      onRemoveProbe,
      onOpenLexicon,
      compact = false,
      canvasOverlay,
      hydro3dProp: controlledHydro3dProp,
      onChangeHydro3DProp,
      hydro3dSlicePropMode: controlledSlicePropMode,
      onChangeHydro3DSlicePropMode,
      hydro3dLayerK: controlledHydro3dLayerK,
      onChangeHydro3DLayerK,
      sharedTransect,
      onChangeTransect,
    },
    ref,
  ) {
    const hydro3dEnabled = Boolean(scenario.stage2?.enabled);
    const hydro3dVol = frame?.hydro3dVolume ?? null;
    const hydro3dNz = hydro3dVol?.nz ?? scenario.stage2?.verticalGrid?.nz ?? 1;
    const [internalHydro3dProp, setInternalHydro3dProp] = useState<Hydro3DPropertyKey>('temp');
    const [internalSlicePropOverride, setInternalSlicePropOverride] = useState<
      Hydro3DPropertyKey | 'sync'
    >('sync');
    const slicePropOverride = controlledSlicePropMode ?? internalSlicePropOverride;
    const setSlicePropOverride = useCallback(
      (next: Hydro3DPropertyKey | 'sync') => {
        setInternalSlicePropOverride(next);
        onChangeHydro3DSlicePropMode?.(next);
      },
      [onChangeHydro3DSlicePropMode],
    );
    const [internalHydro3dLayerK, setInternalHydro3dLayerK] = useState<number>(() =>
      Math.max(0, (scenario.stage2?.verticalGrid?.nz ?? 1) - 1),
    );
    const activeHydro3dProp = controlledHydro3dProp ?? internalHydro3dProp;
    const setActiveHydro3dProp = useCallback(
      (next: Hydro3DPropertyKey) => {
        setInternalHydro3dProp(next);
        onChangeHydro3DProp?.(next);
      },
      [onChangeHydro3DProp],
    );
    const activeHydro3dLayerK = Math.max(
      0,
      Math.min(hydro3dNz - 1, controlledHydro3dLayerK ?? internalHydro3dLayerK),
    );
    const setActiveHydro3dLayerK = useCallback(
      (next: number) => {
        const clamped = Math.max(0, Math.min(hydro3dNz - 1, Math.round(next)));
        setInternalHydro3dLayerK(clamped);
        onChangeHydro3DLayerK?.(clamped);
      },
      [hydro3dNz, onChangeHydro3DLayerK],
    );

    // Allow switching between 3D baroclinic layer slices and 2D barotropic surface fields inside 3D models
    const [map2dSource, setMap2dSource] = useState<'3d' | '2d'>('3d');
    const useHydro3dSlice = hydro3dEnabled && map2dSource === '3d';

    // Reset default layer to top surface & 3D slice source when scenario / nz changes
    useEffect(() => {
      if (hydro3dEnabled && hydro3dNz > 0) {
        setInternalHydro3dLayerK(hydro3dNz - 1);
        setMap2dSource('3d');
      }
    }, [hydro3dEnabled, hydro3dNz, scenario.id]);

    const activeHydro3dMeta = HYDRO3D_PROPERTY_META[activeHydro3dProp];
    const baseDescriptor = FIELD_DESCRIPTORS[activeField];
    const descriptor = useMemo(
      () =>
        useHydro3dSlice
          ? {
              ...baseDescriptor,
              label: activeHydro3dMeta.label,
              shortLabel: activeHydro3dMeta.shortLabel,
              symbol: activeHydro3dMeta.symbol,
              units: activeHydro3dMeta.units,
              defaultColormap: activeHydro3dMeta.defaultColormap,
              diverging: activeHydro3dMeta.diverging,
              lexiconId: activeHydro3dMeta.lexiconId,
            }
          : baseDescriptor,
      [activeHydro3dMeta, baseDescriptor, useHydro3dSlice],
    );

    const [colormap, setColormap] = useState<ColormapName>(descriptor.defaultColormap);
    const [rangeMode, setRangeMode] = useState<RangeMode>(
      descriptor.diverging ? 'symmetric' : 'auto',
    );
    const [manualMin, setManualMin] = useState<string>('-1');
    const [manualMax, setManualMax] = useState<string>('1');
    const [toolMode, setToolMode] = useState<MapToolMode>('inspect');
    const [rendererMode, setRendererMode] = useState<'webgl2' | 'canvas2d'>('webgl2');
    const [hoverInfo, setHoverInfo] = useState<HoverReadout | null>(null);
    const [localTransect, setLocalTransect] = useState<TransectEndpoints | null>(null);
    const transect = sharedTransect !== undefined ? sharedTransect : localTransect;
    const setTransect = useCallback(
      (
        next:
          | TransectEndpoints
          | null
          | ((prev: TransectEndpoints | null) => TransectEndpoints | null),
      ) => {
        if (typeof next === 'function') {
          const updated = next(transect);
          setLocalTransect(updated);
          onChangeTransect?.(updated);
        } else {
          setLocalTransect(next);
          onChangeTransect?.(next);
        }
      },
      [onChangeTransect, transect],
    );
    const [draggingTransect, setDraggingTransect] = useState(false);
    const [exaggerateTransectEta, setExaggerateTransectEta] = useState(true);
    const [verticalHeroMode, setVerticalHeroMode] = useState<boolean>(
      () => hydro3dEnabled && ny <= 8,
    );
    const is1DColumnScenario =
      hydro3dEnabled &&
      (scenario.stage2?.baroclinic3D?.initial3dPreset === 'ows_papa' || (nx <= 10 && ny <= 10));
    const [showHovmoller, setShowHovmoller] = useState<boolean>(() => is1DColumnScenario);
    const [hovmollerProp, setHovmollerProp] = useState<Hydro3DPropertyKey>('temp');
    const [hovmollerSamples, setHovmollerSamples] = useState<HovmollerSample[]>([]);
    const lastHovmollerTimeRef = useRef<number>(-1);
    const [pvAnomalyMode, setPvAnomalyMode] = useState<boolean>(true);
    const [activeLayer2D, setActiveLayer2D] = useState<1 | 2>(1);
    const twoLayerEnabled = Boolean(scenario.twoLayer?.enabled);

    // Auto-focus full-height X-Z vertical section on 2DV tanks (ny <= 8) and auto-open z-t Hovmöller on 1D water columns
    useEffect(() => {
      setHovmollerSamples([]);
      lastHovmollerTimeRef.current = -1;
      setShowHovmoller(is1DColumnScenario);
      if (hydro3dEnabled && ny <= 8) {
        const midY = (ny - 1) * 0.5;
        setTransect({ x0: 0, y0: midY, x1: Math.max(1, nx - 1), y1: midY });
        setVerticalHeroMode(true);
      } else {
        setVerticalHeroMode(false);
      }
      // Only re-trigger when switching scenario / dimensionality
      // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [hydro3dEnabled, ny, nx, scenario.id, is1DColumnScenario]);

    // Clear Hovmöller history if user switches plotted property
    useEffect(() => {
      setHovmollerSamples([]);
      lastHovmollerTimeRef.current = -1;
    }, [hovmollerProp]);

    // Accumulate z-t center-column vertical profiles as frames advance
    useEffect(() => {
      if (!hydro3dEnabled || !showHovmoller || !hydro3dVol || !frame) return;
      const t = frame.time;
      if (frame.step <= 1 && lastHovmollerTimeRef.current > t) {
        setHovmollerSamples([]);
        lastHovmollerTimeRef.current = -1;
      }
      if (t <= lastHovmollerTimeRef.current) return;
      const depthM =
        scenario.stage2?.verticalGrid?.domainDepthM ??
        (bathymetry && bathymetry.length > 0 ? bathymetry[Math.floor(bathymetry.length / 2)] : 200);
      const sample = extractCenterColumnProfile(
        hydro3dVol,
        hovmollerProp,
        nx,
        ny,
        depthM,
        t,
        scenario.stage2?.verticalGrid?.layers,
      );
      if (!sample) return;
      lastHovmollerTimeRef.current = t;
      setHovmollerSamples((prev) => {
        const next = prev.length >= 730 ? [...prev.slice(prev.length - 729), sample] : [...prev, sample];
        return next;
      });
    }, [
      bathymetry,
      frame,
      hovmollerProp,
      hydro3dEnabled,
      hydro3dVol,
      nx,
      ny,
      scenario.stage2?.verticalGrid?.domainDepthM,
      scenario.stage2?.verticalGrid?.layers,
      showHovmoller,
    ]);

    // Keep layer selection synced when 2-layer mode toggles or user selects a layer-specific field
    useEffect(() => {
      if (!twoLayerEnabled) {
        setActiveLayer2D(1);
        return;
      }
      if (
        activeField === 'eta2' ||
        activeField === 'h2' ||
        activeField === 'u2_t' ||
        activeField === 'v2_t' ||
        activeField === 'pv_layer2'
      ) {
        setActiveLayer2D(2);
      } else if (
        activeField === 'eta' ||
        activeField === 'h1' ||
        activeField === 'u_t' ||
        activeField === 'v_t' ||
        activeField === 'pv_layer1'
      ) {
        setActiveLayer2D(1);
      }
    }, [activeField, twoLayerEnabled]);

    const handleStepLayer2D = useCallback(
      (targetLayer: 1 | 2) => {
        if (!twoLayerEnabled || targetLayer === activeLayer2D) return;
        setActiveLayer2D(targetLayer);
        if (targetLayer === 2) {
          const toLayer2: Partial<Record<FieldKey, FieldKey>> = {
            eta: 'eta2',
            H: 'h2',
            h1: 'h2',
            u_t: 'u2_t',
            v_t: 'v2_t',
            pv_t: 'pv_layer2',
            pv_layer1: 'pv_layer2',
          };
          onChangeField(toLayer2[activeField] ?? 'eta2');
        } else {
          const toLayer1: Partial<Record<FieldKey, FieldKey>> = {
            eta2: 'eta',
            h2: 'h1',
            u2_t: 'u_t',
            v2_t: 'v_t',
            pv_layer2: 'pv_layer1',
          };
          onChangeField(toLayer1[activeField] ?? 'eta');
        }
      },
      [activeField, activeLayer2D, onChangeField, twoLayerEnabled],
    );

    const [canvasSize, setCanvasSize] = useState<{ w: number; h: number }>({ w: 480, h: 480 });

    const rootRef = useRef<HTMLDivElement | null>(null);
    const containerRef = useRef<HTMLDivElement | null>(null);
    const baseCanvasRef = useRef<HTMLCanvasElement | null>(null);
    const overlayCanvasRef = useRef<HTMLCanvasElement | null>(null);
    const rendererRef = useRef<Map2DRenderBackend | null>(null);
    const particlesRef = useRef<StreamParticle[]>([]);
    const latestFrameRef = useRef<FrameEvent | null>(frame);
    latestFrameRef.current = frame;
    const pvBaselineRef = useRef<Float32Array | null>(null);
    const pvAnomalyBufRef = useRef<Float32Array>(new Float32Array(0));

    // Reset PV baseline when grid or scenario changes
    useEffect(() => {
      pvBaselineRef.current = null;
    }, [scenario.id, nx, ny, bathymetry]);

    // Sync default colormap & range mode when user switches active field, 3D property, or PV anomaly mode
    const prevFieldRef = useRef<string>(useHydro3dSlice ? `3d:${activeHydro3dProp}` : activeField);
    useEffect(() => {
      const token = useHydro3dSlice ? `3d:${activeHydro3dProp}` : activeField;
      if (prevFieldRef.current !== token) {
        prevFieldRef.current = token;
        if (hydro3dEnabled) {
          const meta = HYDRO3D_PROPERTY_META[activeHydro3dProp];
          setColormap(meta.defaultColormap);
          setRangeMode(meta.diverging ? 'symmetric' : 'auto');
        } else {
          const nextDesc = FIELD_DESCRIPTORS[activeField];
          if (activeField === 'pv_t') {
            setColormap(pvAnomalyMode ? 'RdBu' : 'Viridis');
            setRangeMode(pvAnomalyMode ? 'symmetric' : 'auto');
          } else {
            setColormap(nextDesc.defaultColormap);
            setRangeMode(nextDesc.diverging ? 'symmetric' : 'auto');
          }
        }
      }
    }, [activeField, activeHydro3dProp, hydro3dEnabled, pvAnomalyMode]);

    // Expose PNG export composite of base WebGL2/Canvas2D + HUD overlay
    useImperativeHandle(
      ref,
      () => ({
        capturePngDataUrl: () => {
          // If 2DV X–Z Vertical Section Hero Mode is active, composite its base + streamline canvases!
          const containerHidden = containerRef.current?.classList.contains('hidden');
          if (containerHidden && rootRef.current) {
            const heroCanvases = Array.from(rootRef.current.querySelectorAll('canvas')).filter(
              (c) => c !== baseCanvasRef.current && c !== overlayCanvasRef.current && c.width > 0 && c.height > 0,
            );
            if (heroCanvases.length > 0) {
              try {
                const outHero = document.createElement('canvas');
                outHero.width = heroCanvases[0].width;
                outHero.height = heroCanvases[0].height;
                const hCtx = outHero.getContext('2d');
                if (hCtx) {
                  for (const hc of heroCanvases) {
                    hCtx.drawImage(hc, 0, 0, outHero.width, outHero.height);
                  }
                  return outHero.toDataURL('image/png');
                }
                return heroCanvases[0].toDataURL('image/png');
              } catch {
                // fall through
              }
            }
          }
          const base = baseCanvasRef.current;
          const overlay = overlayCanvasRef.current;
          if (!base || !overlay) return null;
          const out = document.createElement('canvas');
          out.width = base.width;
          out.height = base.height;
          const ctx = out.getContext('2d');
          if (!ctx) return null;
          ctx.drawImage(base, 0, 0);
          ctx.drawImage(overlay, 0, 0);
          return out.toDataURL('image/png');
        },
      }),
      [],
    );

    const [gpuBadge, setGpuBadge] = useState<RenderGpuBadgeInfo>(() => inspectWebGlGpuBadge(null, 'WebGL2'));

    // Initialize WebGL2 (with Canvas2D fallback) renderer once
    useEffect(() => {
      const canvas = baseCanvasRef.current;
      if (!canvas) return;
      const backend = createMap2DRenderer(canvas, true);
      rendererRef.current = backend;
      setRendererMode(backend.mode);
      setGpuBadge(inspectWebGlGpuBadge(backend.glContext ?? null, 'WebGL2'));
      return () => {
        backend.dispose();
        rendererRef.current = null;
      };
    }, []);

    // Track container resize while preserving domain physical aspect ratio
    useEffect(() => {
      const el = containerRef.current;
      if (!el || typeof ResizeObserver === 'undefined') return;
      const update = () => {
        const rect = el.getBoundingClientRect();
        const availW = Math.max(120, Math.floor(rect.width));
        const availH = Math.max(120, Math.floor(rect.height));
        const aspect = (nx * dx) / Math.max(1e-6, ny * dy);
        let w = availW;
        let h = Math.round(w / aspect);
        if (h > availH) {
          h = availH;
          w = Math.round(h * aspect);
        }
        setCanvasSize((prev) => (prev.w === w && prev.h === h ? prev : { w, h }));
      };
      update();
      const ro = new ResizeObserver(update);
      ro.observe(el);
      return () => ro.disconnect();
    }, [nx, ny, dx, dy]);

    // Resolve active scalar data buffer (3D layer slice when Stage 2 active & 3D source selected; 2D barotropic surface otherwise)
    const activeData = useMemo<Float32Array | null>(() => {
      if (useHydro3dSlice && hydro3dVol) {
        const volArr = getHydro3DVolumeArray(hydro3dVol, activeHydro3dProp);
        if (volArr && volArr.length >= hydro3dVol.nz * nx * ny) {
          return extractHydro3DLayerSlice(volArr, nx, ny, hydro3dVol.nz, activeHydro3dLayerK);
        }
      }
      if (activeField === 'd') return bathymetry.length === nx * ny ? bathymetry : null;
      const raw = frame?.fields[activeField] ?? null;
      if (!raw) return null;
      if (activeField !== 'pv_t') return raw;

      const count = nx * ny;
      if (frame && frame.step === 0 && raw.length === count) {
        pvBaselineRef.current = raw.slice();
      }
      if (!pvAnomalyMode) return raw;

      if (!pvBaselineRef.current || pvBaselineRef.current.length !== count) {
        // Compute exact analytical resting background PV q_bg = f(y) / d(x,y) so switching mid-run works instantly
        const bg = new Float32Array(count);
        const cor = scenario.physics.coriolis;
        const yMid = 0.5 * ny * dy;
        for (let j = 0; j < ny; j++) {
          const y = (j + 0.5) * dy;
          const f = !cor.enabled
            ? 0
            : cor.mode === 'beta_plane'
              ? cor.f0 + cor.beta * (y - yMid)
              : cor.f0;
          for (let i = 0; i < nx; i++) {
            const idx = j * nx + i;
            const dVal = bathymetry.length === count ? bathymetry[idx] : 1;
            bg[idx] = dVal > 1e-6 ? f / dVal : 0;
          }
        }
        pvBaselineRef.current = bg;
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
    }, [
      activeField,
      activeHydro3dLayerK,
      activeHydro3dProp,
      bathymetry,
      dy,
      frame,
      useHydro3dSlice,
      hydro3dVol,
      nx,
      ny,
      pvAnomalyMode,
      scenario.physics.coriolis,
    ]);

    const wetMask = frame?.fields.wet_mask ?? null;
    const isBathy = activeField === 'd';
    const maskDryCells = activeField !== 'd' && activeField !== 'wet_mask';

    // Compute display value range (for 3D volumes, use the unified full-volume [min, max]
    // so every horizontal layer L1..Lnz and the X-Z vertical cross-section share the exact
    // same physical color scale — preventing per-layer rescaling from making a fresher
    // surface layer appear saltier than a deeper layer!).
    const computedRange = useMemo(() => {
      if (rangeMode === 'manual') {
        const lo = Number.parseFloat(manualMin);
        const hi = Number.parseFloat(manualMax);
        if (Number.isFinite(lo) && Number.isFinite(hi) && hi > lo) {
          return { min: lo, max: hi };
        }
      }
      if (useHydro3dSlice && hydro3dVol) {
        const volArr = getHydro3DVolumeArray(hydro3dVol, activeHydro3dProp);
        if (volArr && volArr.length >= hydro3dVol.nz * nx * ny) {
          return computeHydro3DVolumeRange(
            volArr,
            nx,
            ny,
            hydro3dVol.nz,
            staticMask,
            rangeMode === 'symmetric',
          );
        }
      }
      if (!activeData) return { min: -1, max: 1 };
      if (activeField === 'wet_mask') return { min: 0, max: 1 };
      const r = computeFieldRange(activeData, {
        wetMask: maskDryCells ? wetMask : null,
        staticMask: maskDryCells ? staticMask : null,
        ignoreDry: maskDryCells,
        symmetric: rangeMode === 'symmetric',
      });
      return { min: r.min, max: r.max };
    }, [
      activeData,
      activeField,
      activeHydro3dProp,
      hydro3dVol,
      manualMax,
      manualMin,
      maskDryCells,
      nx,
      ny,
      rangeMode,
      staticMask,
      useHydro3dSlice,
      wetMask,
    ]);

    // Sync manual inputs when switching into lock mode
    const handleSelectRangeMode = (mode: RangeMode) => {
      if (mode === 'manual') {
        setManualMin(computedRange.min.toPrecision(4));
        setManualMax(computedRange.max.toPrecision(4));
      }
      setRangeMode(mode);
    };

    // Memoized bathymetry contours (recomputed only when bathymetry changes)
    const contours = useMemo(() => {
      if (!layers.contours || bathymetry.length !== nx * ny) return [];
      return extractBathymetryContours(bathymetry, nx, ny, 7);
    }, [bathymetry, layers.contours, nx, ny]);

    const isEarthPlanetary = isEarthPlanetaryScenario(scenario.planetary);
    const isEarthOceanOnly =
      isEarthPlanetary &&
      (scenario.planetary?.baroclinicMode === 'ocean_boussinesq' ||
        scenario.planetary?.preset === 'earth_m2_tides' ||
        Boolean(scenario.planetary?.useEarthContinents));

    // For Earth Ocean planetary models, derive the exact depth-aware NOAA ETOPO1 land/seabed mask
    // from the solver's projected `wet_mask` so descending from L1 -> L6 reveals submerged shelves & ridges!
    let wetMaskChecksum = 0;
    if (isEarthOceanOnly && wetMask && wetMask.length === nx * ny) {
      for (let k = 0; k < wetMask.length; k += 7) {
        wetMaskChecksum += wetMask[k] >= 0.5 ? 1 : 0;
      }
    }
    const effectiveCoastMask = useMemo(() => {
      if (isEarthOceanOnly && wetMask && wetMask.length === nx * ny) {
        const m = new Uint8Array(nx * ny);
        for (let k = 0; k < nx * ny; k += 1) {
          m[k] = wetMask[k] >= 0.5 ? 1 : 0;
        }
        return m;
      }
      return staticMask;
      // Recompute only when depth layer mask actually changes
      // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [wetMaskChecksum, isEarthOceanOnly, nx, ny, scenario.id, staticMask]);

    // Always-on crisp coastline polygon & filled landmass (exact model ETOPO1 mask on Earth Ocean,
    // bathymetry/staticMask on regional coastal domains; atmospheric Earth uses vector outlines below)
    const useModelCoastline = !isEarthPlanetary || isEarthOceanOnly;
    const coastlineSegments = useMemo(() => {
      if (!useModelCoastline || bathymetry.length !== nx * ny) return [];
      const bField = isEarthOceanOnly
        ? Float32Array.from(effectiveCoastMask, (v) => (v ? 1 : -1))
        : bathymetry;
      return extractCoastlineSegments(bField, effectiveCoastMask, nx, ny);
    }, [bathymetry, effectiveCoastMask, isEarthOceanOnly, nx, ny, useModelCoastline]);

    const coastlineLandPolys = useMemo(() => {
      if (!useModelCoastline || bathymetry.length !== nx * ny) return [];
      const bField = isEarthOceanOnly
        ? Float32Array.from(effectiveCoastMask, (v) => (v ? 1 : -1))
        : bathymetry;
      return extractCoastlineLandPolygons(bField, effectiveCoastMask, nx, ny);
    }, [bathymetry, effectiveCoastMask, isEarthOceanOnly, nx, ny, useModelCoastline]);

    // Pre-render static filled landmass & coastline polygon into an offscreen bitmap so 60 FPS
    // streamlines only pay a single fast `drawImage` (< 0.1 ms) instead of refilling thousands of quads per frame.
    const coastCacheCanvasRef = useRef<HTMLCanvasElement | null>(null);
    useEffect(() => {
      const W = canvasSize.w;
      const H = canvasSize.h;
      if (W < 2 || H < 2) return;
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const targetW = Math.max(1, Math.round(W * dpr));
      const targetH = Math.max(1, Math.round(H * dpr));

      if (!isEarthPlanetary && coastlineSegments.length === 0) {
        coastCacheCanvasRef.current = null;
        return;
      }

      const off = coastCacheCanvasRef.current ?? document.createElement('canvas');
      if (off.width !== targetW || off.height !== targetH) {
        off.width = targetW;
        off.height = targetH;
      }
      const octx = off.getContext('2d');
      if (!octx) return;

      octx.save();
      octx.scale(dpr, dpr);
      octx.clearRect(0, 0, W, H);

      if (isEarthPlanetary) {
        // Real Natural Earth 110m cartographic coastlines & landmass overlay
        if (isEarthOceanOnly && coastlineLandPolys.length > 0 && activeField !== 'd') {
          // Subtle translucent shading of submerged abyssal shelves/ridges at deeper 3D layers (L2..L6)
          const toPxX = (gx: number) => ((gx + 0.5) / nx) * W;
          const toPxY = (gy: number) => (1 - (gy + 0.5) / ny) * H;
          octx.fillStyle = 'rgba(30, 41, 59, 0.55)';
          octx.beginPath();
          for (const poly of coastlineLandPolys) {
            octx.moveTo(toPxX(poly[0][0]), toPxY(poly[0][1]));
            for (let k = 1; k < poly.length; k += 1) {
              octx.lineTo(toPxX(poly[k][0]), toPxY(poly[k][1]));
            }
            octx.closePath();
          }
          octx.fill();
        }
        drawEarthLandPolygons2D(octx, W, H, {
          fillLand: isEarthOceanOnly && activeField !== 'd',
        });
      } else if (coastlineSegments.length > 0) {
        const toPxX = (gx: number) => ((gx + 0.5) / nx) * W;
        const toPxY = (gy: number) => (1 - (gy + 0.5) / ny) * H;
        if (coastlineLandPolys.length > 0) {
          octx.fillStyle =
            activeField === 'd'
              ? 'rgba(42, 62, 50, 0.25)'
              : 'rgba(42, 62, 50, 0.94)';
          octx.beginPath();
          for (const poly of coastlineLandPolys) {
            octx.moveTo(toPxX(poly[0][0]), toPxY(poly[0][1]));
            for (let k = 1; k < poly.length; k += 1) {
              octx.lineTo(toPxX(poly[k][0]), toPxY(poly[k][1]));
            }
            octx.closePath();
          }
          octx.fill();
        }
        octx.lineCap = 'round';
        octx.lineJoin = 'round';
        octx.strokeStyle = 'rgba(15, 23, 42, 0.85)';
        octx.lineWidth = isEarthOceanOnly ? 2.4 : 3.2;
        octx.beginPath();
        for (const seg of coastlineSegments) {
          octx.moveTo(toPxX(seg.x0), toPxY(seg.y0));
          octx.lineTo(toPxX(seg.x1), toPxY(seg.y1));
        }
        octx.stroke();
        octx.strokeStyle = isEarthOceanOnly
          ? 'rgba(241, 245, 249, 0.88)'
          : 'rgba(253, 224, 71, 0.96)';
        octx.lineWidth = isEarthOceanOnly ? 1.25 : 1.65;
        octx.stroke();
      }
      octx.restore();
      coastCacheCanvasRef.current = off;
    }, [
      activeField,
      canvasSize,
      coastlineLandPolys,
      coastlineSegments,
      isEarthOceanOnly,
      isEarthPlanetary,
      nx,
      ny,
    ]);

    // Render base scalar field via WebGL2 / Canvas2D
    useEffect(() => {
      const canvas = baseCanvasRef.current;
      const backend = rendererRef.current;
      if (!canvas || !backend || !activeData) return;

      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const targetW = Math.max(1, Math.round(canvasSize.w * dpr));
      const targetH = Math.max(1, Math.round(canvasSize.h * dpr));
      if (canvas.width !== targetW || canvas.height !== targetH) {
        canvas.width = targetW;
        canvas.height = targetH;
      }

      backend.render({
        nx,
        ny,
        field: activeData,
        wetMask,
        staticMask,
        colormap,
        min: computedRange.min,
        max: computedRange.max,
        isBathymetryField: isBathy,
        showDryLandHatch: layers.dryHatch,
        maskDryCells,
      });
    }, [
      activeData,
      canvasSize,
      colormap,
      computedRange.max,
      computedRange.min,
      isBathy,
      layers.dryHatch,
      maskDryCells,
      nx,
      ny,
      rendererMode,
      staticMask,
      wetMask,
    ]);

    // Helper: spawn a random particle on a wet cell (skipping NaN Cartesian bedrock cells)
    const spawnParticle = useCallback(
      (wet: Float32Array | null, uCheck?: Float32Array | null): StreamParticle => {
        const maxX = Math.max(0, nx - 1);
        const maxY = Math.max(0, ny - 1);
        for (let attempt = 0; attempt < 30; attempt++) {
          const x = maxX > 0 ? Math.random() * maxX : 0;
          const y = maxY > 0 ? Math.random() * maxY : 0;
          const idx = Math.floor(y) * nx + Math.floor(x);
          const isWet =
            (!staticMask.length || staticMask[idx] === 1) &&
            (!wet || wet[idx] >= 0.5) &&
            (!uCheck || Number.isFinite(uCheck[idx]));
          if (isWet) {
            return {
              x,
              y,
              age: 0,
              maxAge: 35 + Math.floor(Math.random() * 55),
              trail: [[x, y]],
            };
          }
        }
        const fx = maxX > 0 ? Math.random() * maxX : 0;
        const fy = maxY > 0 ? Math.random() * maxY : 0;
        return { x: fx, y: fy, age: 0, maxAge: 45, trail: [[fx, fy]] };
      },
      [nx, ny, staticMask],
    );

    // Reset particles when grid dimensions change
    useEffect(() => {
      const wet = latestFrameRef.current?.fields.wet_mask ?? null;
      const arr: StreamParticle[] = [];
      for (let i = 0; i < STREAMLINE_PARTICLE_COUNT; i++) {
        arr.push(spawnParticle(wet));
      }
      particlesRef.current = arr;
    }, [nx, ny, spawnParticle]);

    // Draw Canvas2D overlay (contours, sponge shading, quivers, streamlines, probes, transect)
    const drawOverlay = useCallback(
      (advanceParticles: boolean) => {
        const canvas = overlayCanvasRef.current;
        if (!canvas) return;
        const dpr = Math.min(window.devicePixelRatio || 1, 2);
        const targetW = Math.max(1, Math.round(canvasSize.w * dpr));
        const targetH = Math.max(1, Math.round(canvasSize.h * dpr));
        if (canvas.width !== targetW || canvas.height !== targetH) {
          canvas.width = targetW;
          canvas.height = targetH;
        }
        const ctx = canvas.getContext('2d');
        if (!ctx) return;

        ctx.save();
        ctx.scale(dpr, dpr);
        const W = canvasSize.w;
        const H = canvasSize.h;
        ctx.clearRect(0, 0, W, H);

        const toPxX = (gx: number) => ((gx + 0.5) / nx) * W;
        const toPxY = (gy: number) => (1 - (gy + 0.5) / ny) * H;
        const currentFrame = latestFrameRef.current;
        const currentVol = currentFrame?.hydro3dVolume ?? null;
        const isLayer2 = twoLayerEnabled && activeLayer2D === 2;
        const is3DLowerLayer =
          useHydro3dSlice && currentVol !== null && activeHydro3dLayerK < Math.floor(currentVol.nz / 2);
        const uField =
          useHydro3dSlice && currentVol
            ? extractHydro3DLayerSlice(currentVol.u, nx, ny, currentVol.nz, activeHydro3dLayerK)
            : (isLayer2 ? currentFrame?.fields.u2_t : currentFrame?.fields.u_t) ?? null;
        const vField =
          useHydro3dSlice && currentVol
            ? extractHydro3DLayerSlice(currentVol.v, nx, ny, currentVol.nz, activeHydro3dLayerK)
            : (isLayer2 ? currentFrame?.fields.v2_t : currentFrame?.fields.v_t) ?? null;
        const wet = currentFrame?.fields.wet_mask ?? null;
        const warmVectorTint = isLayer2 || is3DLowerLayer;

        // 1. Sponge Zone Shading & OBC Edge Highlight Strips (regional Cartesian only — hidden on periodic planetary sphere)
        if (layers.obc && !scenario.planetary?.enabled) {
          const sides = scenario.boundaryConditions.sides;
          const cellW = W / nx;
          const cellH = H / ny;

          const drawSponge = (x: number, y: number, w: number, h: number) => {
            ctx.save();
            ctx.fillStyle = 'rgba(168, 85, 247, 0.16)';
            ctx.fillRect(x, y, w, h);
            ctx.strokeStyle = 'rgba(192, 132, 252, 0.45)';
            ctx.setLineDash([4, 4]);
            ctx.lineWidth = 1;
            ctx.strokeRect(x + 0.5, y + 0.5, Math.max(0, w - 1), Math.max(0, h - 1));
            ctx.restore();
          };

          if (sides.north.sponge.enabled) {
            drawSponge(0, 0, W, Math.min(H * 0.4, sides.north.sponge.widthCells * cellH));
          }
          if (sides.south.sponge.enabled) {
            const sh = Math.min(H * 0.4, sides.south.sponge.widthCells * cellH);
            drawSponge(0, H - sh, W, sh);
          }
          if (sides.west.sponge.enabled) {
            drawSponge(0, 0, Math.min(W * 0.4, sides.west.sponge.widthCells * cellW), H);
          }
          if (sides.east.sponge.enabled) {
            const sw = Math.min(W * 0.4, sides.east.sponge.widthCells * cellW);
            drawSponge(W - sw, 0, sw, H);
          }

          // Border colored lines per side
          const borderEntries: Array<[SideBoundaryConfig, number, number, number, number]> = [
            [sides.north, 0, 1.5, W, 1.5],
            [sides.south, 0, H - 1.5, W, H - 1.5],
            [sides.west, 1.5, 0, 1.5, H],
            [sides.east, W - 1.5, 0, W - 1.5, H],
          ];
          for (const [side, x0, y0, x1, y1] of borderEntries) {
            const info = obcBadgeInfo(side);
            ctx.save();
            ctx.strokeStyle = info.color;
            ctx.lineWidth = 3;
            if (side.kind === 'closed_freeslip') ctx.setLineDash([6, 4]);
            ctx.beginPath();
            ctx.moveTo(x0, y0);
            ctx.lineTo(x1, y1);
            ctx.stroke();
            ctx.restore();
          }
        }

        // 2. Bathymetry Contours
        if (layers.contours && contours.length > 0) {
          for (const level of contours) {
            ctx.save();
            ctx.strokeStyle = level.isShoreline
              ? 'rgba(253, 224, 71, 0.92)'
              : 'rgba(226, 232, 240, 0.34)';
            ctx.lineWidth = level.isShoreline ? 1.8 : 0.9;
            ctx.beginPath();
            for (const seg of level.segments) {
              ctx.moveTo(toPxX(seg.x0), toPxY(seg.y0));
              ctx.lineTo(toPxX(seg.x1), toPxY(seg.y1));
            }
            ctx.stroke();
            ctx.restore();
          }
        }

        // 2b. Cached Earth Planetary Land Polygons OR Filled Regional Coastline Polygon (O(1) drawImage!)
        if (coastCacheCanvasRef.current) {
          ctx.drawImage(coastCacheCanvasRef.current, 0, 0, W, H);
        }

        // 3. Animated Advected Streamline Particles
        if (layers.streamlines && uField && vField && uField.length >= nx * ny) {
          let maxSpd = 0;
          const speedField =
            !useHydro3dSlice && !isLayer2 ? currentFrame?.fields.speed : undefined;
          if (speedField) {
            for (let k = 0; k < speedField.length; k++) {
              if (speedField[k] > maxSpd) maxSpd = speedField[k];
            }
          } else {
            for (let k = 0; k < uField.length; k++) {
              const s = Math.hypot(uField[k], vField[k]);
              if (Number.isFinite(s) && s > maxSpd) maxSpd = s;
            }
          }
          const speedNorm = Math.max(1e-4, maxSpd);
          const stepScale = 0.55 / speedNorm; // ~0.55 grid cells per frame at max speed

          const particles = particlesRef.current;
          ctx.lineCap = 'round';
          for (let pIdx = 0; pIdx < particles.length; pIdx++) {
            const p = particles[pIdx];
            if (advanceParticles) {
              const u = bilinearSample(uField, nx, ny, p.x, p.y);
              const v = ny > 1 ? bilinearSample(vField, nx, ny, p.x, p.y) : 0;
              const spd = Math.hypot(u, v);
              const nxPos = p.x + u * stepScale;
              const nyPos = ny > 1 ? p.y + v * stepScale : 0;
              p.age++;

              const invalidVel = !Number.isFinite(u) || !Number.isFinite(v) || !Number.isFinite(spd);
              const outOfBounds =
                invalidVel ||
                nxPos < 0 ||
                nxPos > Math.max(0, nx - 1) ||
                nyPos < 0 ||
                nyPos > Math.max(0, ny - 1);
              let hitDry = false;
              if (!outOfBounds) {
                const ci = Math.floor(nyPos) * nx + Math.floor(nxPos);
                if (
                  (staticMask.length && staticMask[ci] === 0) ||
                  (wet && wet[ci] < 0.5) ||
                  !Number.isFinite(uField[ci])
                ) {
                  hitDry = true;
                }
              }

              if (outOfBounds || hitDry || p.age > p.maxAge || spd < speedNorm * 0.008) {
                particles[pIdx] = spawnParticle(wet, uField);
                continue;
              }

              p.x = nxPos;
              p.y = nyPos;
              p.trail.push([p.x, p.y]);
              if (p.trail.length > STREAMLINE_TRAIL_LENGTH) {
                p.trail.shift();
              }
            }

            if (p.trail.length >= 2) {
              const lifeFade = Math.sin((p.age / Math.max(1, p.maxAge)) * Math.PI);
              for (let t = 1; t < p.trail.length; t++) {
                const alpha = (t / p.trail.length) * 0.72 * Math.max(0.2, lifeFade);
                ctx.strokeStyle = warmVectorTint
                  ? `rgba(253, 230, 138, ${alpha.toFixed(3)})`
                  : `rgba(224, 242, 254, ${alpha.toFixed(3)})`;
                ctx.lineWidth = 1.25;
                ctx.beginPath();
                ctx.moveTo(toPxX(p.trail[t - 1][0]), toPxY(p.trail[t - 1][1]));
                ctx.lineTo(toPxX(p.trail[t][0]), toPxY(p.trail[t][1]));
                ctx.stroke();
              }
            }
          }
        }

        // 4. Velocity Quiver Arrows
        if (layers.quivers && uField && vField && uField.length >= nx * ny) {
          const targetArrows = compact ? 14 : 20;
          const strideX = Math.max(1, Math.round(nx / targetArrows));
          const strideY = Math.max(1, Math.round(ny / targetArrows));

          let maxSpd = 0;
          for (let j = Math.floor(strideY / 2); j < ny; j += strideY) {
            for (let i = Math.floor(strideX / 2); i < nx; i += strideX) {
              const idx = j * nx + i;
              if (wet && wet[idx] < 0.5) continue;
              const s = Math.hypot(uField[idx], vField[idx]);
              if (s > maxSpd) maxSpd = s;
            }
          }

          if (maxSpd > 1e-6) {
            const maxLenPx = Math.min((W / nx) * strideX, (H / ny) * strideY) * 0.85;
            ctx.save();
            ctx.strokeStyle = warmVectorTint
              ? 'rgba(253, 230, 138, 0.90)'
              : 'rgba(248, 250, 252, 0.85)';
            ctx.fillStyle = warmVectorTint
              ? 'rgba(253, 230, 138, 0.90)'
              : 'rgba(248, 250, 252, 0.85)';
            ctx.lineWidth = 1.15;

            for (let j = Math.floor(strideY / 2); j < ny; j += strideY) {
              for (let i = Math.floor(strideX / 2); i < nx; i += strideX) {
                const idx = j * nx + i;
                if (staticMask.length && staticMask[idx] === 0) continue;
                if (wet && wet[idx] < 0.5) continue;
                const ux = uField[idx];
                const vy = vField[idx];
                const spd = Math.hypot(ux, vy);
                if (spd < maxSpd * 0.03) continue;

                const len = Math.max(3, (spd / maxSpd) * maxLenPx);
                const x0 = toPxX(i);
                const y0 = toPxY(j);
                const angle = Math.atan2(-vy, ux); // canvas Y points down
                const x1 = x0 + Math.cos(angle) * len;
                const y1 = y0 + Math.sin(angle) * len;

                ctx.beginPath();
                ctx.moveTo(x0, y0);
                ctx.lineTo(x1, y1);
                ctx.stroke();

                // Arrowhead
                const head = Math.min(5, Math.max(2.5, len * 0.35));
                ctx.beginPath();
                ctx.moveTo(x1, y1);
                ctx.lineTo(
                  x1 - head * Math.cos(angle - Math.PI / 6),
                  y1 - head * Math.sin(angle - Math.PI / 6),
                );
                ctx.lineTo(
                  x1 - head * Math.cos(angle + Math.PI / 6),
                  y1 - head * Math.sin(angle + Math.PI / 6),
                );
                ctx.closePath();
                ctx.fill();
              }
            }
            ctx.restore();
          }
        }

        // 5. 1D Cross-Section Slicer Line
        if (transect) {
          const ax = toPxX(transect.x0);
          const ay = toPxY(transect.y0);
          const bx = toPxX(transect.x1);
          const by = toPxY(transect.y1);

          ctx.save();
          ctx.strokeStyle = '#fbbf24';
          ctx.lineWidth = 2.2;
          ctx.setLineDash([6, 4]);
          ctx.beginPath();
          ctx.moveTo(ax, ay);
          ctx.lineTo(bx, by);
          ctx.stroke();
          ctx.setLineDash([]);

          for (const [px, py, tag] of [
            [ax, ay, 'A'],
            [bx, by, 'B'],
          ] as const) {
            ctx.fillStyle = '#0f172a';
            ctx.strokeStyle = '#fbbf24';
            ctx.lineWidth = 2;
            ctx.beginPath();
            ctx.arc(px, py, 7, 0, Math.PI * 2);
            ctx.fill();
            ctx.stroke();

            ctx.fillStyle = '#fef3c7';
            ctx.font = 'bold 9px ui-monospace, SFMono-Regular, monospace';
            ctx.textAlign = 'center';
            ctx.textBaseline = 'middle';
            ctx.fillText(tag, px, py + 0.5);
          }
          ctx.restore();
        }

        // 6. Virtual Mooring Probe Pins
        if (layers.probes && probes.length > 0) {
          for (const probe of probes) {
            const px = toPxX(probe.ix);
            const py = toPxY(probe.iy);

            ctx.save();
            // Outer halo
            ctx.strokeStyle = probe.color;
            ctx.lineWidth = 2;
            ctx.beginPath();
            ctx.arc(px, py, 7.5, 0, Math.PI * 2);
            ctx.stroke();

            // Center pin
            ctx.fillStyle = probe.color;
            ctx.beginPath();
            ctx.arc(px, py, 3.2, 0, Math.PI * 2);
            ctx.fill();

            // Label pill
            const label = probe.label;
            ctx.font = 'bold 10px ui-monospace, SFMono-Regular, monospace';
            const textW = ctx.measureText(label).width;
            const bx = Math.min(W - textW - 10, px + 9);
            const by = Math.max(10, py - 14);
            ctx.fillStyle = 'rgba(15, 23, 42, 0.88)';
            ctx.strokeStyle = probe.color;
            ctx.lineWidth = 1;
            ctx.beginPath();
            ctx.roundRect(bx, by - 8, textW + 8, 16, 4);
            ctx.fill();
            ctx.stroke();

            ctx.fillStyle = '#f8fafc';
            ctx.textAlign = 'left';
            ctx.textBaseline = 'middle';
            ctx.fillText(label, bx + 4, by);
            ctx.restore();
          }
        }

        // 7. Cartographic Spatial Scale Bar (bottom-right) & Active Wind Forcing Compass (top-right)
        const scaleSpec = computeNiceScaleBar(nx * dx, W, compact ? 84 : 112);
        if (scaleSpec && W >= 140 && H >= 80) {
          drawCanvasScaleBar(ctx, W - 8, H - 8, scaleSpec);
        }
        const activeWind = resolveActiveWindForcing(scenario, currentFrame?.time ?? 0);
        if (activeWind && W >= 180 && H >= 90) {
          drawCanvasWindCompass(ctx, W - 8, 8, activeWind);
        }

        ctx.restore();
      },
      [
        activeField,
        canvasSize,
        coastlineLandPolys,
        coastlineSegments,
        compact,
        contours,
        dx,
        layers.contours,
        layers.obc,
        layers.probes,
        layers.quivers,
        layers.streamlines,
        nx,
        ny,
        probes,
        scenario,
        spawnParticle,
        staticMask,
        transect,
        activeLayer2D,
        activeHydro3dLayerK,
        hydro3dEnabled,
        twoLayerEnabled,
      ],
    );

    // Animate streamlines at 60 FPS when enabled, otherwise render overlay cleanly on state change
    useEffect(() => {
      if (!layers.streamlines) {
        drawOverlay(false);
        return;
      }
      let rafId = 0;
      const tick = () => {
        drawOverlay(true);
        rafId = requestAnimationFrame(tick);
      };
      rafId = requestAnimationFrame(tick);
      return () => cancelAnimationFrame(rafId);
    }, [drawOverlay, layers.streamlines, frame]);

    // Convert mouse event to fractional grid coordinate
    const mouseToGrid = (e: MouseEvent<HTMLCanvasElement>): { gx: number; gy: number } | null => {
      const canvas = overlayCanvasRef.current;
      if (!canvas) return null;
      const rect = canvas.getBoundingClientRect();
      if (rect.width <= 0 || rect.height <= 0) return null;
      const fx = (e.clientX - rect.left) / rect.width;
      const fy = (e.clientY - rect.top) / rect.height;
      const gx = Math.max(0, Math.min(nx - 1, fx * nx - 0.5));
      const gy = Math.max(0, Math.min(ny - 1, (1 - fy) * ny - 0.5));
      return { gx, gy };
    };

    const handleMouseDown = (e: MouseEvent<HTMLCanvasElement>) => {
      const pos = mouseToGrid(e);
      if (!pos) return;
      if (toolMode === 'probe') {
        // Check if clicking near an existing probe -> remove it
        const hit = probes.find((p) => Math.hypot(p.ix - pos.gx, p.iy - pos.gy) < Math.max(2, nx * 0.04));
        if (hit) {
          onRemoveProbe(hit.id);
        } else {
          onAddProbe(Math.round(pos.gx), Math.round(pos.gy));
        }
      } else if (toolMode === 'slicer') {
        setTransect({ x0: pos.gx, y0: pos.gy, x1: pos.gx, y1: pos.gy });
        setDraggingTransect(true);
      }
    };

    const handleMouseMove = (e: MouseEvent<HTMLCanvasElement>) => {
      const pos = mouseToGrid(e);
      if (!pos) return;

      if (draggingTransect && toolMode === 'slicer') {
        setTransect((prev) => (prev ? { ...prev, x1: pos.gx, y1: pos.gy } : null));
      }

      const ix = Math.max(0, Math.min(nx - 1, Math.round(pos.gx)));
      const iy = Math.max(0, Math.min(ny - 1, Math.round(pos.gy)));
      const idx = iy * nx + ix;
      const d = bathymetry[idx] ?? 0;
      const eta = frame?.fields.eta?.[idx] ?? 0;
      const H = frame?.fields.H?.[idx] ?? Math.max(0, d + eta);
      const speed = frame?.fields.speed?.[idx] ?? 0;
      const val = activeData?.[idx] ?? 0;
      const isLand = staticMask.length > idx && staticMask[idx] === 0;
      const isDry = !isLand && wetMask !== null && wetMask[idx] < 0.5;
      setHoverInfo({
        ix,
        iy,
        xKm: (scenario.grid.xOrigin + ix * dx) / 1000,
        yKm: (scenario.grid.yOrigin + iy * dy) / 1000,
        val,
        eta,
        d,
        H,
        speed,
        status: isLand ? 'land' : isDry ? 'dry' : 'wet',
      });
    };

    const handleMouseUp = () => {
      if (draggingTransect) {
        setDraggingTransect(false);
        setTransect((prev) => {
          if (!prev) return null;
          if (Math.hypot(prev.x1 - prev.x0, prev.y1 - prev.y0) < 1) return null;
          return prev;
        });
      }
    };

    // Live 1D Cross-Section Slicer computation (2D models)
    const transectResult = useMemo(() => {
      if (!transect || bathymetry.length !== nx * ny) return null;
      return sampleTransect1D({
        nx,
        ny,
        dx,
        dy,
        bathymetry,
        eta: frame?.fields.eta ?? null,
        wetMask,
        scalarField: activeData,
        endpoints: transect,
        numSamples: 96,
      });
    }, [activeData, bathymetry, dx, dy, frame, nx, ny, transect, wetMask]);

    // Live 2D Vertical Cross-Section computation (supports an independent 3D scalar override,
    // e.g. 2D Map showing surface elevation η while the vertical transect shows Salinity S or Temp T!)
    const effectiveSliceProp: Hydro3DPropertyKey =
      slicePropOverride === 'sync' ? activeHydro3dProp : slicePropOverride;
    const isSliceDecoupled =
      !useHydro3dSlice ||
      (slicePropOverride !== 'sync' && slicePropOverride !== activeHydro3dProp);
    const effectiveSliceColormap: ColormapName = isSliceDecoupled
      ? HYDRO3D_PROPERTY_META[effectiveSliceProp].defaultColormap
      : colormap;

    const verticalLayersCfg = scenario.stage2?.verticalGrid?.layers;
    const verticalSlice2D = useMemo(() => {
      if (!hydro3dEnabled || !transect || !hydro3dVol) return null;
      const sliceSamples = Math.min(320, Math.max(80, nx));
      return sampleHydro3DVerticalSlice2D(
        hydro3dVol,
        effectiveSliceProp,
        bathymetry,
        frame?.fields.eta ?? null,
        staticMask,
        dx,
        dy,
        transect,
        sliceSamples,
        verticalLayersCfg,
      );
    }, [
      bathymetry,
      dx,
      dy,
      effectiveSliceProp,
      frame?.fields.eta,
      hydro3dEnabled,
      hydro3dVol,
      nx,
      staticMask,
      transect,
      verticalLayersCfg,
    ]);

    // When synced with the top 2D Map's 3D property, share the exact same full-volume color scale.
    // When decoupled (e.g. 2D Map = η, vertical transect = Salinity S), compute the full 3D volume
    // color scale for `effectiveSliceProp` so the transect uses its own faithful physical range.
    const verticalSliceRange = useMemo(() => {
      if (!isSliceDecoupled && useHydro3dSlice && hydro3dVol) return computedRange;
      if (hydro3dVol) {
        const volArr = getHydro3DVolumeArray(hydro3dVol, effectiveSliceProp);
        if (volArr && volArr.length >= hydro3dVol.nz * nx * ny) {
          const defCmap = HYDRO3D_PROPERTY_META[effectiveSliceProp].defaultColormap;
          return computeHydro3DVolumeRange(
            volArr,
            nx,
            ny,
            hydro3dVol.nz,
            staticMask,
            defCmap === 'RdBu',
          );
        }
      }
      if (rangeMode === 'manual' || !verticalSlice2D) return computedRange;
      const lo = verticalSlice2D.minVal;
      const hi = verticalSlice2D.maxVal;
      if (!Number.isFinite(lo) || !Number.isFinite(hi)) return computedRange;
      if (rangeMode === 'symmetric') {
        const m = Math.max(Math.abs(lo), Math.abs(hi), 1e-9);
        return { min: -m, max: m };
      }
      if (Math.abs(hi - lo) < 1e-12) return { min: lo - 1, max: hi + 1 };
      return { min: lo, max: hi };
    }, [
      computedRange,
      effectiveSliceProp,
      hydro3dVol,
      isSliceDecoupled,
      nx,
      ny,
      rangeMode,
      staticMask,
      useHydro3dSlice,
      verticalSlice2D,
    ]);

    const footerRange =
      hydro3dEnabled && verticalHeroMode && verticalSlice2D ? verticalSliceRange : computedRange;

    const nonHydrostaticBadge = useMemo(() => {
      const t3d = frame?.hydro3dTelemetry;
      if (!t3d?.nonHydrostaticEnabled) return undefined;
      const iters = t3d.nhLastIters ?? 0;
      const div = t3d.nhLastDivLinf ?? 0;
      return `NH Line-PCG · ${iters} iters · div ${formatScientific(div, 1)} s⁻¹`;
    }, [frame?.hydro3dTelemetry]);

    const handleSetAxisSlice = useCallback(
      (axis: 'xz' | 'yz') => {
        if (axis === 'xz') {
          const midY = (ny - 1) * 0.5;
          setTransect({ x0: 0, y0: midY, x1: Math.max(1, nx - 1), y1: midY });
        } else {
          const midX = (nx - 1) * 0.5;
          setTransect({ x0: midX, y0: 0, x1: midX, y1: Math.max(1, ny - 1) });
        }
      },
      [nx, ny, setTransect],
    );

    const lut = getColormapLUT(colormap);
    const sides = scenario.boundaryConditions.sides;

    const toggleLayer = (key: keyof Map2DLayerFlags) => {
      onChangeLayers({ ...layers, [key]: !layers[key] });
    };

    const cursorClass =
      toolMode === 'probe'
        ? 'cursor-crosshair'
        : toolMode === 'slicer'
          ? 'cursor-cell'
          : 'cursor-default';

    return (
      <div
        ref={rootRef}
        className="flex h-full min-h-0 flex-col overflow-hidden rounded-lg border border-slate-800 bg-slate-900/80 shadow-lg"
      >
        {/* Top Toolbar */}
        <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 px-2.5 py-1.5 text-xs">
          <div className="flex flex-wrap items-center gap-1.5">
            <span className="font-semibold text-cyan-300">2D Map</span>
            <span
              data-testid="map2d-gpu-badge"
              title={`Renderer: ${gpuBadge.rendererName}`}
              className={`rounded border px-1.5 py-0.5 font-mono text-[9.5px] font-semibold ${gpuBadge.badgeClass}`}
            >
              {gpuBadge.label}
            </span>
            {hydro3dEnabled ? (
              <select
                aria-label="2D 3D-Layer or Barotropic Surface Property"
                data-testid="map2d-hydro3d-prop-select"
                value={map2dSource === '3d' ? `3d:${activeHydro3dProp}` : `2d:${activeField}`}
                onChange={(e) => {
                  const val = e.target.value;
                  if (val.startsWith('2d:')) {
                    setMap2dSource('2d');
                    onChangeField(val.slice(3) as FieldKey);
                  } else {
                    setMap2dSource('3d');
                    setActiveHydro3dProp(val.slice(3) as Hydro3DPropertyKey);
                  }
                }}
                className="rounded border border-cyan-600/60 bg-slate-950 px-2 py-0.5 text-xs text-slate-100 focus:border-cyan-400 focus:outline-none"
              >
                <optgroup label="3D Baroclinic Layers (L1..Lz)">
                  {HYDRO3D_PROPERTY_KEYS.map((pk) => (
                    <option key={`3d:${pk}`} value={`3d:${pk}`}>
                      {HYDRO3D_PROPERTY_META[pk].label} ({HYDRO3D_PROPERTY_META[pk].units})
                    </option>
                  ))}
                </optgroup>
                <optgroup label="2D Barotropic Surface Fields">
                  {ALL_FIELD_KEYS.map((fk) => (
                    <option key={`2d:${fk}`} value={`2d:${fk}`}>
                      {FIELD_DESCRIPTORS[fk].label}
                    </option>
                  ))}
                </optgroup>
              </select>
            ) : (
              <select
                aria-label="2D Scalar Field"
                value={activeField}
                onChange={(e) => onChangeField(e.target.value as FieldKey)}
                className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-xs text-slate-100 focus:border-cyan-500 focus:outline-none"
              >
                <optgroup label="Core Fields">
                  {ALL_FIELD_KEYS.map((k) => (
                    <option key={k} value={k}>
                      {FIELD_DESCRIPTORS[k].label}
                    </option>
                  ))}
                </optgroup>
                {twoLayerEnabled && (
                  <optgroup label="2.5D Baroclinic Layers">
                    {BAROCLINIC_FIELD_KEYS.map((k) => (
                      <option key={k} value={k}>
                        {FIELD_DESCRIPTORS[k].label}
                      </option>
                    ))}
                  </optgroup>
                )}
              </select>
            )}

            {useHydro3dSlice && hydro3dNz > 1 && (
              <div
                data-testid="layer-3d-stepper"
                className="inline-flex items-center gap-1 rounded border border-cyan-500/50 bg-slate-950 px-1.5 py-0.5 text-[10px]"
                title="Step up/down through 3D vertical layers (surface = top layer, seabed = Layer 1)"
              >
                <button
                  type="button"
                  data-testid="layer-3d-up-btn"
                  disabled={activeHydro3dLayerK >= hydro3dNz - 1}
                  onClick={() => setActiveHydro3dLayerK(activeHydro3dLayerK + 1)}
                  title="Go Up one vertical layer (toward surface)"
                  className="rounded p-0.5 text-cyan-300 hover:bg-slate-800 disabled:opacity-35"
                  aria-label="Go up one vertical layer"
                >
                  <ChevronUp className="h-3 w-3" />
                </button>
                <span className="font-mono font-semibold text-cyan-200">
                  L{activeHydro3dLayerK + 1}/{hydro3dNz}
                  <span className="ml-1 text-slate-400">
                    ({layerDepthMeters(
                      activeHydro3dLayerK,
                      hydro3dNz,
                      hydro3dVol?.domainDepthM ?? scenario.stage2?.verticalGrid?.domainDepthM ?? 80,
                      verticalLayersCfg,
                    ).toFixed(0)}m)
                  </span>
                </span>
                <input
                  type="range"
                  aria-label="3D Vertical Layer Slider"
                  min={0}
                  max={hydro3dNz - 1}
                  value={activeHydro3dLayerK}
                  onChange={(e) => setActiveHydro3dLayerK(Number(e.target.value))}
                  className="w-14 accent-cyan-400"
                />
                <button
                  type="button"
                  data-testid="layer-3d-down-btn"
                  disabled={activeHydro3dLayerK <= 0}
                  onClick={() => setActiveHydro3dLayerK(activeHydro3dLayerK - 1)}
                  title="Go Down one vertical layer (toward seabed)"
                  className="rounded p-0.5 text-amber-300 hover:bg-slate-800 disabled:opacity-35"
                  aria-label="Go down one vertical layer"
                >
                  <ChevronDown className="h-3 w-3" />
                </button>
              </div>
            )}

            {twoLayerEnabled && (
              <div
                data-testid="layer-2d-stepper"
                className="inline-flex items-center gap-0.5 rounded border border-indigo-500/50 bg-slate-950 px-1 py-0.5 text-[10px]"
                title="Step up/down between Layer 1 (Upper Surface ρ₁) and Layer 2 (Lower Abyssal ρ₂)"
              >
                <button
                  type="button"
                  data-testid="layer-2d-up-btn"
                  disabled={activeLayer2D === 1}
                  onClick={() => handleStepLayer2D(1)}
                  title="Go Up to Layer 1 (Upper Surface ρ₁)"
                  className="rounded p-0.5 text-cyan-300 hover:bg-slate-800 disabled:opacity-35"
                  aria-label="Go up to Layer 1"
                >
                  <ChevronUp className="h-3 w-3" />
                </button>
                <span
                  className={`px-1 font-mono font-semibold ${
                    activeLayer2D === 1 ? 'text-cyan-300' : 'text-amber-300'
                  }`}
                >
                  {activeLayer2D === 1 ? 'L1 Upper' : 'L2 Lower'}
                </span>
                <button
                  type="button"
                  data-testid="layer-2d-down-btn"
                  disabled={activeLayer2D === 2}
                  onClick={() => handleStepLayer2D(2)}
                  title="Go Down to Layer 2 (Lower Abyssal ρ₂)"
                  className="rounded p-0.5 text-amber-300 hover:bg-slate-800 disabled:opacity-35"
                  aria-label="Go down to Layer 2"
                >
                  <ChevronDown className="h-3 w-3" />
                </button>
              </div>
            )}
            <button
              type="button"
              onClick={() => onOpenLexicon(descriptor.lexiconId)}
              title={`Open Lexicon: ${descriptor.label}`}
              className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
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
                  setRangeMode(next ? 'symmetric' : 'auto');
                }}
                title="Toggle between Dynamical PV Anomaly Δq = q(t) − f/d (reveals evolving eddies & waves) and Total Ertel PV q = (ζ+f)/H"
                className={`rounded border px-1.5 py-0.5 text-[11px] font-semibold transition ${
                  pvAnomalyMode
                    ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                    : 'border-slate-700 bg-slate-950 text-slate-300 hover:border-slate-500'
                }`}
              >
                {pvAnomalyMode ? 'Δq Anomaly' : 'Total q'}
              </button>
            )}

            <select
              aria-label="Colormap"
              value={colormap}
              onChange={(e) => setColormap(e.target.value as ColormapName)}
              className="rounded border border-slate-700 bg-slate-950 px-1.5 py-0.5 text-[11px] text-slate-200 focus:border-cyan-500 focus:outline-none"
            >
              {COLORMAP_NAMES.map((cm) => (
                <option key={cm} value={cm}>
                  {cm}
                </option>
              ))}
            </select>

            <div className="flex items-center overflow-hidden rounded border border-slate-700 bg-slate-950 text-[11px]">
              {(['auto', 'symmetric', 'manual'] as const).map((mode) => (
                <button
                  key={mode}
                  type="button"
                  onClick={() => handleSelectRangeMode(mode)}
                  className={`px-1.5 py-0.5 transition ${
                    rangeMode === mode
                      ? 'bg-cyan-600/80 text-white'
                      : 'text-slate-400 hover:bg-slate-800 hover:text-slate-200'
                  }`}
                >
                  {mode === 'auto' ? 'Auto' : mode === 'symmetric' ? '±Max' : 'Lock'}
                </button>
              ))}
            </div>

            {rangeMode === 'manual' && (
              <div className="flex items-center gap-1 font-mono text-[11px]">
                <input
                  type="number"
                  step="any"
                  value={manualMin}
                  onChange={(e) => setManualMin(e.target.value)}
                  className="w-16 rounded border border-slate-700 bg-slate-950 px-1 py-0.5 text-slate-100"
                  aria-label="Manual min"
                />
                <span className="text-slate-500">..</span>
                <input
                  type="number"
                  step="any"
                  value={manualMax}
                  onChange={(e) => setManualMax(e.target.value)}
                  className="w-16 rounded border border-slate-700 bg-slate-950 px-1 py-0.5 text-slate-100"
                  aria-label="Manual max"
                />
              </div>
            )}
          </div>

          {/* Interactive Tool Mode Selector */}
          <div className="flex items-center gap-1">
            {(
              [
                { id: 'inspect', label: 'Inspect', Icon: Crosshair },
                { id: 'probe', label: 'Probe', Icon: MapPin },
                { id: 'slicer', label: hydro3dEnabled ? '2D Slice' : '1D Slice', Icon: Ruler },
              ] as const
            ).map(({ id, label, Icon }) => (
              <button
                key={id}
                type="button"
                data-testid={id === 'slicer' ? 'map2d-slicer-btn' : undefined}
                onClick={() => {
                  setToolMode(id);
                  if (id === 'slicer' && hydro3dEnabled && !transect) {
                    handleSetAxisSlice('xz');
                  }
                }}
                className={`flex items-center gap-1 rounded px-2 py-0.5 text-[11px] font-medium transition ${
                  toolMode === id
                    ? 'bg-amber-500/20 text-amber-300 ring-1 ring-amber-400/50'
                    : 'bg-slate-800/70 text-slate-400 hover:text-slate-200'
                }`}
              >
                <Icon className="h-3 w-3" />
                {label}
              </button>
            ))}
            {hydro3dEnabled && (
              <button
                type="button"
                data-testid="map2d-hovmoller-btn"
                onClick={() => setShowHovmoller((prev) => !prev)}
                className={`flex items-center gap-1 rounded px-2 py-0.5 text-[11px] font-medium transition ${
                  showHovmoller
                    ? 'bg-cyan-500/20 text-cyan-300 ring-1 ring-cyan-400/50'
                    : 'bg-slate-800/70 text-slate-400 hover:text-slate-200'
                }`}
                title="Toggle Depth–Time (z–t) Hovmöller diagram"
              >
                <Layers className="h-3 w-3" />
                z–t Map
              </button>
            )}
          </div>
        </div>

        {/* Overlay Toggle Strip (hidden in full-height 2DV X-Z Hero mode where VerticalSlice2DPanel owns its controls) */}
        {!(hydro3dEnabled && verticalHeroMode && verticalSlice2D) && (
        <div className="flex flex-wrap items-center justify-between gap-1 border-b border-slate-800/80 bg-slate-950/60 px-2.5 py-1 text-[11px]">
          <div className="flex flex-wrap items-center gap-1">
            <Layers className="mr-0.5 h-3 w-3 text-slate-500" />
            {(
              [
                ['quivers', 'Quivers', Wind],
                ['streamlines', 'Streamlines', Sparkles],
                ['contours', 'Contours', null],
                ['obc', 'OBC/Sponge', null],
                ['probes', `Probes (${probes.length})`, null],
                ['dryHatch', 'Dry Hatch', null],
              ] as const
            ).map(([key, label, Icon]) => {
              const active = layers[key];
              return (
                <button
                  key={key}
                  type="button"
                  onClick={() => toggleLayer(key)}
                  className={`flex items-center gap-1 rounded px-1.5 py-0.5 transition ${
                    active
                      ? 'bg-cyan-500/20 text-cyan-200 ring-1 ring-cyan-500/40'
                      : 'text-slate-400 hover:bg-slate-800 hover:text-slate-200'
                  }`}
                >
                  {Icon && <Icon className="h-3 w-3" />}
                  {label}
                </button>
              );
            })}
          </div>

          <span className="rounded bg-slate-800 px-1.5 py-0.5 font-mono text-[10px] text-slate-400">
            {rendererMode === 'webgl2' ? 'WebGL2 R32F' : 'Canvas2D'}
          </span>
        </div>
        )}

        {/* Main Canvas Viewport Area (hidden when full-height 2DV X-Z Hero View is active) */}
        <div
          ref={containerRef}
          className={
            hydro3dEnabled && verticalHeroMode && verticalSlice2D
              ? 'hidden'
              : `relative flex ${transect ? 'min-h-[130px]' : 'min-h-[200px]'} flex-1 items-center justify-center overflow-hidden bg-slate-950 p-1.5`
          }
        >
          <div
            className="relative shadow-2xl ring-1 ring-slate-700/80"
            style={{ width: canvasSize.w, height: canvasSize.h }}
          >
            <canvas
              ref={baseCanvasRef}
              style={{ width: canvasSize.w, height: canvasSize.h }}
              className="block"
            />
            <canvas
              ref={overlayCanvasRef}
              style={{ width: canvasSize.w, height: canvasSize.h }}
              className={`absolute inset-0 block ${cursorClass}`}
              onMouseDown={handleMouseDown}
              onMouseMove={handleMouseMove}
              onMouseUp={handleMouseUp}
              onMouseLeave={() => {
                setHoverInfo(null);
                if (draggingTransect) setDraggingTransect(false);
              }}
            />

            {canvasOverlay}

            {/* OBC Side Badges */}
            {layers.obc && (
              <>
                {(
                  [
                    ['N', sides.north, 'top-1 left-1/2 -translate-x-1/2'],
                    ['S', sides.south, 'bottom-1 left-1/2 -translate-x-1/2'],
                    ['W', sides.west, 'left-1 top-1/2 -translate-y-1/2'],
                    ['E', sides.east, 'right-1 top-1/2 -translate-y-1/2'],
                  ] as const
                ).map(([dir, cfg, posClass]) => {
                  const badge = obcBadgeInfo(cfg);
                  return (
                    <button
                      key={dir}
                      type="button"
                      onClick={() => onOpenLexicon(badge.lexiconId)}
                      title={`${dir} Boundary: ${cfg.kind}${cfg.sponge.enabled ? ` + Sponge (${cfg.sponge.widthCells} cells)` : ''}${cfg.externalEta.enabled ? ' + External Tide' : ''} — click for Lexicon`}
                      className={`absolute ${posClass} pointer-events-auto flex items-center gap-1 rounded bg-slate-950/85 px-1.5 py-0.5 font-mono text-[10px] font-semibold shadow ring-1 ring-slate-700 hover:ring-cyan-400`}
                      style={{ color: badge.color }}
                    >
                      <span>{dir}:</span>
                      <span>{badge.short}</span>
                      {cfg.sponge.enabled && (
                        <span className="rounded bg-purple-500/30 px-1 text-[9px] text-purple-200">
                          SPG
                        </span>
                      )}
                      {cfg.externalEta.enabled && (
                        <span className="rounded bg-amber-500/30 px-1 text-[9px] text-amber-200">
                          ~η
                        </span>
                      )}
                    </button>
                  );
                })}
              </>
            )}
          </div>

          {/* Floating Hover Readout Pill */}
          {hoverInfo && (
            <div className="pointer-events-none absolute bottom-2 left-2 rounded bg-slate-950/90 px-2 py-1 font-mono text-[10px] text-slate-200 ring-1 ring-slate-700/80">
              <span className="text-slate-400">
                ({hoverInfo.ix},{hoverInfo.iy}) [{hoverInfo.xKm.toFixed(1)}, {hoverInfo.yKm.toFixed(1)} km]
              </span>{' '}
              <span className="text-cyan-300">
                {descriptor.shortLabel}={formatScientific(hoverInfo.val, 3)} {descriptor.units}
              </span>{' '}
              <span className="text-slate-400">
                d={hoverInfo.d.toFixed(1)}m η={hoverInfo.eta.toFixed(3)}m |u|={hoverInfo.speed.toFixed(3)}
              </span>{' '}
              <span
                className={
                  hoverInfo.status === 'wet'
                    ? 'text-emerald-400'
                    : hoverInfo.status === 'dry'
                      ? 'text-amber-300'
                      : 'text-slate-400'
                }
              >
                [{hoverInfo.status.toUpperCase()}]
              </span>
            </div>
          )}

          {/* Tool Hint Pill */}
          {toolMode !== 'inspect' && (
            <div className="pointer-events-none absolute top-2 right-2 rounded bg-amber-950/85 px-2 py-0.5 text-[10px] text-amber-200 ring-1 ring-amber-500/40">
              {toolMode === 'probe'
                ? 'Click map to place/remove mooring pin'
                : hydro3dEnabled
                  ? 'Drag across domain to draw 2D vertical cross-section A→B'
                  : 'Drag across domain to draw 1D cross-section'}
            </div>
          )}
        </div>

        {/* Inline Live 2D Vertical Cross-Section (3D models, supports full-height X-Z Hero Mode) OR 1D Cross-Section */}
        {hydro3dEnabled && verticalSlice2D ? (
          <VerticalSlice2DPanel
            slice={verticalSlice2D}
            propKey={effectiveSliceProp}
            colormap={effectiveSliceColormap}
            rangeMin={verticalSliceRange.min}
            rangeMax={verticalSliceRange.max}
            activeLayerK={activeHydro3dLayerK}
            expanded={verticalHeroMode}
            onToggleExpanded={() => setVerticalHeroMode((prev) => !prev)}
            nonHydrostaticBadge={nonHydrostaticBadge}
            windForcing={resolveActiveWindForcing(scenario, frame?.time ?? 0)}
            showStreamlines={layers.streamlines}
            onToggleStreamlines={() => toggleLayer('streamlines')}
            onSelectLayerK={setActiveHydro3dLayerK}
            onPresetAxis={handleSetAxisSlice}
            slicePropMode={slicePropOverride}
            onChangeSlicePropMode={setSlicePropOverride}
            decoupledColorbar={isSliceDecoupled}
            onClose={() => {
              setVerticalHeroMode(false);
              setTransect(null);
            }}
          />
        ) : transect && transectResult ? (
          <div className="border-t border-slate-800 bg-slate-950/90 px-2.5 py-2">
            <div className="mb-1 flex items-center justify-between text-[11px]">
              <div className="flex items-center gap-2">
                <span className="font-semibold text-amber-300">
                  1D Cross-Section A→B ({(transectResult.totalLengthMeters / 1000).toFixed(2)} km)
                </span>
                <span className="font-mono text-[10px] text-slate-400">
                  η ∈ [{formatScientific(transectResult.minEta, 2)}, {formatScientific(transectResult.maxEta, 2)}] m
                </span>
              </div>
              <div className="flex items-center gap-2">
                <label className="flex cursor-pointer items-center gap-1 text-[10px] text-slate-300">
                  <input
                    type="checkbox"
                    checked={exaggerateTransectEta}
                    onChange={(e) => setExaggerateTransectEta(e.target.checked)}
                    className="accent-cyan-500"
                  />
                  Amplify η wave
                </label>
                <button
                  type="button"
                  onClick={() => setTransect(null)}
                  className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-white"
                  title="Close 1D Cross-Section"
                >
                  <X className="h-3.5 w-3.5" />
                </button>
              </div>
            </div>
            <TransectSvgChart
              result={transectResult}
              exaggerateEta={exaggerateTransectEta}
            />
          </div>
        ) : null}

        {/* Live Depth–Time (z–t) Hovmöller Diagram for 1D water columns & 3D thermocline evolution */}
        {hydro3dEnabled && showHovmoller ? (
          <VerticalHovmollerPanel
            samples={hovmollerSamples}
            propKey={hovmollerProp}
            onChangePropKey={setHovmollerProp}
            depthMeters={
              scenario.stage2?.verticalGrid?.domainDepthM ??
              (bathymetry && bathymetry.length > 0
                ? bathymetry[Math.floor(bathymetry.length / 2)]
                : 200)
            }
            onClose={() => setShowHovmoller(false)}
          />
        ) : null}

        {/* Colorbar Footer */}
        <div className="flex items-center gap-2 border-t border-slate-800 bg-slate-900/95 px-2.5 py-1.5 text-[11px]">
          <span className="font-mono text-slate-300">
            {formatScientific(footerRange.min, 3)}
          </span>
          <div
            className="h-2.5 flex-1 rounded-sm ring-1 ring-slate-700"
            style={{ background: lut.cssGradient }}
          />
          <span className="font-mono text-slate-300">
            {formatScientific(footerRange.max, 3)}
          </span>
          <span className="font-mono text-[10px] text-slate-400">{descriptor.units}</span>
          {layers.dryHatch && (
            <span className="hidden items-center gap-1.5 pl-2 text-[10px] text-slate-400 sm:flex">
              <span className="inline-block h-2.5 w-2.5 rounded-xs bg-[#947f62] ring-1 ring-amber-200/40" />
              Dry
              <span className="inline-block h-2.5 w-2.5 rounded-xs bg-[#2f3d4f] ring-1 ring-slate-500/50" />
              Land
            </span>
          )}
        </div>
      </div>
    );
  },
);

function TransectSvgChart({
  result,
  exaggerateEta,
}: {
  result: ReturnType<typeof sampleTransect1D>;
  exaggerateEta: boolean;
}) {
  const W = 520;
  const H = 104;
  const padL = 42;
  const padR = 12;
  const padT = 10;
  const padB = 18;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const bedMin = Math.min(...result.points.map((p) => p.zBed), -1);
  const bedMax = Math.max(...result.points.map((p) => p.zBed), 0);
  const depthSpan = Math.max(1, bedMax - bedMin);
  const etaAmp = Math.max(
    1e-4,
    Math.max(Math.abs(result.minEta), Math.abs(result.maxEta)),
  );
  const etaScale = exaggerateEta ? Math.min(200, (depthSpan * 0.22) / etaAmp) : 1;

  const zMin = Math.min(bedMin, result.minEta * etaScale) - depthSpan * 0.06;
  const zMax = Math.max(bedMax, result.maxEta * etaScale, depthSpan * 0.12) + depthSpan * 0.08;
  const zSpan = Math.max(1e-3, zMax - zMin);

  const sx = (frac: number) => padL + frac * plotW;
  const sy = (z: number) => padT + ((zMax - z) / zSpan) * plotH;

  // Build seabed polygon & water surface polyline
  const bedPts = result.points.map((p) => `${sx(p.frac).toFixed(1)},${sy(p.zBed).toFixed(1)}`);
  const bedArea = `M ${sx(0).toFixed(1)},${(padT + plotH).toFixed(1)} L ${bedPts.join(' L ')} L ${sx(1).toFixed(1)},${(padT + plotH).toFixed(1)} Z`;

  // Water polygon (only across wet segments)
  const waterPolys: string[] = [];
  const waterLines: string[] = [];
  let segStart = -1;
  for (let i = 0; i <= result.points.length; i++) {
    const isWet = i < result.points.length && result.points[i].wet;
    if (isWet && segStart === -1) {
      segStart = i;
    } else if (!isWet && segStart !== -1) {
      const slice = result.points.slice(segStart, i);
      if (slice.length >= 2) {
        const top = slice.map(
          (p) => `${sx(p.frac).toFixed(1)},${sy(p.eta * etaScale).toFixed(1)}`,
        );
        const bot = [...slice]
          .reverse()
          .map((p) => `${sx(p.frac).toFixed(1)},${sy(p.zBed).toFixed(1)}`);
        waterPolys.push(`M ${top.join(' L ')} L ${bot.join(' L ')} Z`);
        waterLines.push(`M ${top.join(' L ')}`);
      }
      segStart = -1;
    }
  }

  const zeroY = sy(0);

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="h-[104px] w-full select-none">
      {/* Grid & z=0 reference */}
      <rect
        x={padL}
        y={padT}
        width={plotW}
        height={plotH}
        fill="#020617"
        stroke="#1e293b"
      />
      {zeroY >= padT && zeroY <= padT + plotH && (
        <line
          x1={padL}
          y1={zeroY}
          x2={padL + plotW}
          y2={zeroY}
          stroke="#334155"
          strokeDasharray="3 3"
        />
      )}

      {/* Water column fill */}
      {waterPolys.map((d, idx) => (
        <path key={idx} d={d} fill="rgba(34, 211, 238, 0.28)" />
      ))}

      {/* Seabed fill */}
      <path d={bedArea} fill="#5c4d3c" stroke="#a88f70" strokeWidth={1.3} />

      {/* Free surface line */}
      {waterLines.map((d, idx) => (
        <path key={idx} d={d} fill="none" stroke="#38bdf8" strokeWidth={1.8} />
      ))}

      {/* Axis Labels */}
      <text x={padL - 4} y={padT + 8} textAnchor="end" fill="#94a3b8" fontSize={9} fontFamily="monospace">
        {zMax.toFixed(0)}m
      </text>
      <text x={padL - 4} y={padT + plotH} textAnchor="end" fill="#94a3b8" fontSize={9} fontFamily="monospace">
        {zMin.toFixed(0)}m
      </text>
      <text x={padL} y={H - 4} textAnchor="start" fill="#fbbf24" fontSize={9} fontFamily="monospace">
        A (0 km)
      </text>
      <text x={padL + plotW} y={H - 4} textAnchor="end" fill="#fbbf24" fontSize={9} fontFamily="monospace">
        B ({(result.totalLengthMeters / 1000).toFixed(1)} km)
      </text>
      {exaggerateEta && etaScale > 1.05 && (
        <text x={padL + plotW - 4} y={padT + 10} textAnchor="end" fill="#38bdf8" fontSize={8.5} fontFamily="monospace">
          η ×{etaScale.toFixed(0)}
        </text>
      )}
    </svg>
  );
}
