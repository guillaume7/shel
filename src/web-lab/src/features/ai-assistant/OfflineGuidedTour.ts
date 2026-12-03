/**
 * Deterministic Offline Interactive Spotlight Tour (`OfflineGuidedTour.ts`).
 *
 * Works 100% offline with NO API key required — directly drives SHEL's `X1`
 * `lab.navigate`, `lab.highlightElement`, and `lab.clearHighlights` handles
 * across all 4 workspace spaces.
 */

import type { AiHandleResult, ShelLabAiBridge } from '../../contracts/aiHandles';

export type ShelSpaceTab = 'builder' | 'telemetry' | 'stencil' | 'lexicon';

export interface OfflineTourStep {
  id: string;
  space: ShelSpaceTab;
  spaceLabel: string;
  domHandle: string;
  title: string;
  message: string;
  durationMs: number;
}

export const OFFLINE_TOUR_STEPS: OfflineTourStep[] = [
  {
    id: 'tour-builder-presets',
    space: 'builder',
    spaceLabel: '1. Model Builder',
    domHandle: 'builder.presets',
    title: '1. Start in Model Builder & Presets',
    message:
      'Pick a canonical Geophysical Fluid Dynamics preset (Coastal Tsunami, Geostrophic Adjustment, Channel Seiche, or Dam Break) or customize grid resolution, bathymetry, and physics.',
    durationMs: 12000,
  },
  {
    id: 'tour-builder-cfl',
    space: 'builder',
    spaceLabel: '1. Model Builder',
    domHandle: 'builder.cfl-banner',
    title: '2. Real-Time CFL & Rossby Stability Guard',
    message:
      'SHEL computes gravity-wave speed c = sqrt(gH), the CFL Courant number, and Rossby deformation radius live before you launch so your explicit solver stays stable.',
    durationMs: 12000,
  },
  {
    id: 'tour-builder-obc',
    space: 'builder',
    spaceLabel: '1. Model Builder',
    domHandle: 'builder.obc-compass',
    title: '3. Open Boundary Conditions Compass',
    message:
      'Configure North, South, East, and West boundaries independently — compare reflective Closed walls, Periodic wrap, Sommerfeld Radiation, and Flather tidal/radiating OBCs.',
    durationMs: 12000,
  },
  {
    id: 'tour-live-map2d',
    space: 'telemetry',
    spaceLabel: '2. Live Lab & Telemetry',
    domHandle: 'telemetry.map2d',
    title: '4. Live Rust/WASM 2D & 3D Flow Simulation',
    message:
      'Watch sea-surface elevation, current speed, relative vorticity, and passive tracers evolve at 60 FPS, place virtual tide gauges, and slice cross-basin transects.',
    durationMs: 12000,
  },
  {
    id: 'tour-live-export',
    space: 'telemetry',
    spaceLabel: '2. Live Lab & Telemetry',
    domHandle: 'telemetry.export',
    title: '5. Reproducible Data & Scenario Export',
    message:
      'Export Scenario JSON, time-series Telemetry CSV, full 2D field slices, or copy a #scenario= URL to reproduce any simulation instantaneously.',
    durationMs: 12000,
  },
  {
    id: 'tour-stencil-canvas',
    space: 'stencil',
    spaceLabel: '3. C-Grid Stencil Lab',
    domHandle: 'stencil.canvas',
    title: '6. Interactive Arakawa C-Grid Stencil Lab',
    message:
      'Inspect how elevation (eta), zonal velocity (u), and meridional velocity (v) stagger on the C-grid, and explore discrete flux & boundary-condition formulas.',
    durationMs: 12000,
  },
  {
    id: 'tour-lexicon-search',
    space: 'lexicon',
    spaceLabel: '4. Lexicon',
    domHandle: 'lexicon.search',
    title: '7. Equations & Physics Lexicon',
    message:
      'Search every shallow-water governing equation, dimensionless number, and numerical scheme rendered with crisp KaTeX math.',
    durationMs: 12000,
  },
];

export class OfflineGuidedTourController {
  private readonly bridge: ShelLabAiBridge;
  private readonly steps: OfflineTourStep[];
  private readonly settleDelayMs: number;
  private currentIndex = -1;

  constructor(
    bridge: ShelLabAiBridge,
    options?: { steps?: OfflineTourStep[]; settleDelayMs?: number },
  ) {
    this.bridge = bridge;
    this.steps = options?.steps ?? OFFLINE_TOUR_STEPS;
    this.settleDelayMs = options?.settleDelayMs ?? 90;
  }

  get totalSteps(): number {
    return this.steps.length;
  }

  get activeIndex(): number {
    return this.currentIndex;
  }

  get currentStep(): OfflineTourStep | null {
    if (this.currentIndex < 0 || this.currentIndex >= this.steps.length) return null;
    return this.steps[this.currentIndex];
  }

  async goToStep(index: number): Promise<{
    step: OfflineTourStep | null;
    navResult?: AiHandleResult;
    highlightResult?: AiHandleResult;
  }> {
    if (index < 0 || index >= this.steps.length) {
      await this.stop();
      return { step: null };
    }

    this.currentIndex = index;
    const step = this.steps[index];

    const navResult = await this.bridge.invoke('lab.navigate', { tab: step.space });

    if (this.settleDelayMs > 0) {
      await new Promise((resolve) => setTimeout(resolve, this.settleDelayMs));
    }

    const highlightResult = await this.bridge.invoke('lab.highlightElement', {
      domHandle: step.domHandle,
      title: step.title,
      message: step.message,
      durationMs: step.durationMs,
    });

    return { step, navResult, highlightResult };
  }

  async start(): Promise<OfflineTourStep | null> {
    const res = await this.goToStep(0);
    return res.step;
  }

  async next(): Promise<OfflineTourStep | null> {
    if (this.currentIndex + 1 >= this.steps.length) {
      await this.stop();
      return null;
    }
    const res = await this.goToStep(this.currentIndex + 1);
    return res.step;
  }

  async previous(): Promise<OfflineTourStep | null> {
    const prevIdx = Math.max(0, this.currentIndex - 1);
    const res = await this.goToStep(prevIdx);
    return res.step;
  }

  async stop(): Promise<void> {
    this.currentIndex = -1;
    try {
      await this.bridge.invoke('lab.clearHighlights', {});
    } catch {
      // Ignore if clearHighlights handle is not registered
    }
  }
}
