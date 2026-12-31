/**
 * Canonical catalog of `data-shel-handle` DOM identifiers across the SHEL Web Lab.
 *
 * Used by:
 * - Stream X1 Visual Spotlight Engine & `lab.describe` / `lab.highlightElement`
 * - Stream X2 CLI / Playwright live browser automation
 * - Stream X4 Built-in BYOK AI Assistant guided tours
 */

export type DomHandleSpace = 'nav' | 'atlas' | 'builder' | 'telemetry' | 'stencil' | 'lexicon';
export type CoreLabTab = 'atlas' | 'builder' | 'telemetry' | 'stencil' | 'lexicon';

export interface DomHandleMeta {
  readonly id: string;
  readonly space: DomHandleSpace;
  /** Owning workspace tab (`null` for top-level persistent navigation chrome). */
  readonly tab: CoreLabTab | null;
  readonly label: string;
  readonly description: string;
}

export const DOM_HANDLES = {
  // Top navigation chrome (always visible)
  'nav.tab.atlas': {
    id: 'nav.tab.atlas',
    space: 'nav',
    tab: null,
    label: 'Experiment Atlas Tab',
    description: 'Browse all 35 curated GFD experiments with visual previews and learning objectives.',
  },
  'nav.tab.builder': {
    id: 'nav.tab.builder',
    space: 'nav',
    tab: null,
    label: 'Model Builder Tab',
    description: 'Switch to the Model Builder & Scenario Setup workspace.',
  },
  'nav.tab.telemetry': {
    id: 'nav.tab.telemetry',
    space: 'nav',
    tab: null,
    label: 'Live Lab Tab',
    description: 'Switch to the Live Lab 2D/3D simulation & telemetry workspace.',
  },
  'nav.tab.stencil': {
    id: 'nav.tab.stencil',
    space: 'nav',
    tab: null,
    label: 'Stencil Lab Tab',
    description: 'Switch to the Arakawa C-Grid Stencil & Numerical Method Builder workspace.',
  },
  'nav.tab.lexicon': {
    id: 'nav.tab.lexicon',
    space: 'nav',
    tab: null,
    label: 'Lexicon Tab',
    description: 'Switch to the GFD & Numerical Methods KaTeX Lexicon.',
  },
  'nav.share': {
    id: 'nav.share',
    space: 'nav',
    tab: null,
    label: 'Share Scenario URL',
    description: 'Copy a reproducible #scenario= URL link to the clipboard.',
  },
  'nav.ai-assistant': {
    id: 'nav.ai-assistant',
    space: 'nav',
    tab: null,
    label: 'AI Assistant Drawer',
    description: 'Toggle the built-in BYOK AI Lab Assistant drawer.',
  },

  // Model Builder workspace
  'builder.presets': {
    id: 'builder.presets',
    space: 'builder',
    tab: 'builder',
    label: 'Scenario Presets',
    description: 'Gallery of curated SHEL benchmark, GFD, and coastal scenarios.',
  },
  'builder.grid': {
    id: 'builder.grid',
    space: 'builder',
    tab: 'builder',
    label: 'Grid Geometry',
    description: 'Horizontal grid dimensions (nx, ny) and spacing (dx, dy).',
  },
  'builder.time': {
    id: 'builder.time',
    space: 'builder',
    tab: 'builder',
    label: 'Time Stepping',
    description: 'Time step dt, total steps, integrator scheme, and Asselin filter parameter.',
  },
  'builder.cfl-banner': {
    id: 'builder.cfl-banner',
    space: 'builder',
    tab: 'builder',
    label: 'CFL & Stability Banner',
    description: 'Live gravity-wave CFL, viscous diffusion number, Rossby radius, and safe dt recovery.',
  },
  'builder.bathymetry': {
    id: 'builder.bathymetry',
    space: 'builder',
    tab: 'builder',
    label: 'Bathymetry Controls',
    description: 'Seabed depth preset selector and parametric topography controls.',
  },
  'builder.sculptor': {
    id: 'builder.sculptor',
    space: 'builder',
    tab: 'builder',
    label: 'Interactive Bathymetry Sculptor',
    description: '2D canvas brush tools for raising/lowering seabed, islands, and trenches.',
  },
  'builder.surface-ic': {
    id: 'builder.surface-ic',
    space: 'builder',
    tab: 'builder',
    label: 'Initial Surface & Velocity',
    description: 'Initial elevation eta0, velocity field, and passive tracer configuration.',
  },
  'builder.physics': {
    id: 'builder.physics',
    space: 'builder',
    tab: 'builder',
    label: 'Physics Parameters',
    description: 'Coriolis rotation, horizontal viscosity, nonlinear advection, bottom drag, and wind.',
  },
  'builder.stage2-rigid-lid-on': {
    id: 'builder.stage2-rigid-lid-on',
    space: 'builder',
    tab: 'builder',
    label: '3D Rigid-Lid Mode (ON)',
    description: 'Enable rigid-lid Boussinesq divergence projection (barotropicCoupling = false) for 3D baroclinic experiments.',
  },
  'builder.stage2-rigid-lid-off': {
    id: 'builder.stage2-rigid-lid-off',
    space: 'builder',
    tab: 'builder',
    label: '3D Free-Surface Mode (Rigid-Lid OFF)',
    description: 'Disable rigid lid and couple 2D free-surface barotropic elevation (barotropicCoupling = true) with 3D baroclinic flow.',
  },
  'builder.obc-compass': {
    id: 'builder.obc-compass',
    space: 'builder',
    tab: 'builder',
    label: 'Boundary Condition Compass',
    description: 'North/South/East/West boundary kinds, Flather tidal forcing, and sponge layers.',
  },
  'builder.wetdry': {
    id: 'builder.wetdry',
    space: 'builder',
    tab: 'builder',
    label: 'Wetting & Drying',
    description: 'Mass-conserving coastal inundation threshold hDry, hMin, and drag ramp depth.',
  },
  'builder.launch': {
    id: 'builder.launch',
    space: 'builder',
    tab: 'builder',
    label: 'Launch Simulation',
    description: 'Initialize the WASM engine and open the Live Lab workspace.',
  },

  // Live Lab (Telemetry) workspace
  'telemetry.transport': {
    id: 'telemetry.transport',
    space: 'telemetry',
    tab: 'telemetry',
    label: 'Transport Controls',
    description: 'Play, pause, single-step, reset, and speed controls for the live simulation.',
  },
  'telemetry.map2d': {
    id: 'telemetry.map2d',
    space: 'telemetry',
    tab: 'telemetry',
    label: '2D Field Viewport',
    description: 'Interactive 2D WebGL2/Canvas heatmap viewport with mooring probes and transect line.',
  },
  'telemetry.map2d.field': {
    id: 'telemetry.map2d.field',
    space: 'telemetry',
    tab: 'telemetry',
    label: '2D Field Selector',
    description: 'Select the physical scalar field rendered in the 2D viewport.',
  },
  'telemetry.map2d.colormap': {
    id: 'telemetry.map2d.colormap',
    space: 'telemetry',
    tab: 'telemetry',
    label: '2D Colormap Selector',
    description: 'Select the scientific colormap LUT for the 2D viewport.',
  },
  'telemetry.map2d.overlays': {
    id: 'telemetry.map2d.overlays',
    space: 'telemetry',
    tab: 'telemetry',
    label: '2D Vector & Contour Overlays',
    description: 'Toggle velocity quivers, streamlines, and bathymetry contour overlays.',
  },
  'telemetry.surface3d': {
    id: 'telemetry.surface3d',
    space: 'telemetry',
    tab: 'telemetry',
    label: '3D Surface Viewport',
    description: 'Interactive Three.js 3D free-surface and seabed terrain viewport.',
  },
  'telemetry.surface3d.field': {
    id: 'telemetry.surface3d.field',
    space: 'telemetry',
    tab: 'telemetry',
    label: '3D Field Selector',
    description: 'Select the scalar field draped over the 3D water surface.',
  },
  'telemetry.probes': {
    id: 'telemetry.probes',
    space: 'telemetry',
    tab: 'telemetry',
    label: 'Mooring Probes',
    description: 'Virtual tide-gauge and current-meter mooring probes.',
  },
  'telemetry.transect': {
    id: 'telemetry.transect',
    space: 'telemetry',
    tab: 'telemetry',
    label: '1D Cross-Section Transect',
    description: 'Cross-sectional seabed and free-surface slice across the domain.',
  },
  'telemetry.charts': {
    id: 'telemetry.charts',
    space: 'telemetry',
    tab: 'telemetry',
    label: 'Time-Series Telemetry Charts',
    description: 'Live energy, volume, enstrophy, Okubo-Weiss, and probe time-series plots.',
  },
  'telemetry.export': {
    id: 'telemetry.export',
    space: 'telemetry',
    tab: 'telemetry',
    label: 'Data Export Controls',
    description: 'Export scenario JSON, telemetry CSV, 2D field CSV, and bundled snapshot archives.',
  },

  // C-Grid Stencil Lab workspace
  'stencil.equation': {
    id: 'stencil.equation',
    space: 'stencil',
    tab: 'stencil',
    label: 'Stencil Equation Selector',
    description: 'Choose continuity, u-momentum, v-momentum, or passive tracer equation.',
  },
  'stencil.topology': {
    id: 'stencil.topology',
    space: 'stencil',
    tab: 'stencil',
    label: 'Cell Topology Selector',
    description: 'Choose interior, closed wall, open boundary, or wet-dry cell topology.',
  },
  'stencil.bc-scheme': {
    id: 'stencil.bc-scheme',
    space: 'stencil',
    tab: 'stencil',
    label: 'Boundary Scheme Selector',
    description: 'Select wall slip mode or open boundary radiation/Flather scheme.',
  },
  'stencil.canvas': {
    id: 'stencil.canvas',
    space: 'stencil',
    tab: 'stencil',
    label: 'Arakawa C-Grid Canvas',
    description: 'Interactive staggered T/U/V/W cell stencil diagram with flux arrows.',
  },
  'stencil.formula': {
    id: 'stencil.formula',
    space: 'stencil',
    tab: 'stencil',
    label: 'Discretized Formula Panel',
    description: 'KaTeX discretized stencil equation and pseudocode breakdown.',
  },
  'stencil.apply': {
    id: 'stencil.apply',
    space: 'stencil',
    tab: 'stencil',
    label: 'Apply Numerical Method',
    description: 'Apply the configured numerical scheme patch to the active scenario.',
  },

  // GFD Lexicon workspace
  'lexicon.search': {
    id: 'lexicon.search',
    space: 'lexicon',
    tab: 'lexicon',
    label: 'Lexicon Search',
    description: 'Search equations, variables, algorithms, and SHEL secret recipes.',
  },
  'lexicon.categories': {
    id: 'lexicon.categories',
    space: 'lexicon',
    tab: 'lexicon',
    label: 'Lexicon Categories',
    description: 'Filter lexicon entries by scientific and numerical category.',
  },
  'lexicon.entry': {
    id: 'lexicon.entry',
    space: 'lexicon',
    tab: 'lexicon',
    label: 'Lexicon Entry Reader',
    description: 'Detailed KaTeX reference article with code links and stencil presets.',
  },
  'obc.wbb.panel': {
    id: 'obc.wbb.panel',
    space: 'builder',
    tab: 'builder',
    label: 'Track 5 WBB OBC Diagnostic & Sponge γ* Tuner',
    description: 'Prognostic and diagnostic WBB OBC tuner panel for 2D, 2.5D, and 3D non-planetary modes.',
  },
  'obc.wbb.diagnose': {
    id: 'obc.wbb.diagnose',
    space: 'builder',
    tab: 'builder',
    label: 'WBB OBC Regime & Virtual-Wall Diagnosis',
    description: 'Live regime classification, topographic steepness, dry/wet mask separation, and virtual-wall warning.',
  },
  'obc.wbb.gamma': {
    id: 'obc.wbb.gamma',
    space: 'builder',
    tab: 'builder',
    label: 'Recommended Impedance-Matched Sponge γ*',
    description: 'Optimal raised-cosine sponge damping gamma* and width W computed from CFL_OBC and alpha_topo.',
  },
  'obc.wbb.apply': {
    id: 'obc.wbb.apply',
    space: 'builder',
    tab: 'builder',
    label: 'Apply WBB Optimal OBC & Sponge γ*',
    description: 'One-click button applying WBB-recommended OBC kind, tangential radiation, sponge width, and gamma*.',
  },
} as const satisfies Record<string, DomHandleMeta>;

export type DomHandleId = keyof typeof DOM_HANDLES;

export const DOM_HANDLE_IDS: readonly DomHandleId[] = Object.keys(DOM_HANDLES) as DomHandleId[];

function escapeAttributeValue(value: string): string {
  if (typeof CSS !== 'undefined' && typeof CSS.escape === 'function') {
    return CSS.escape(value);
  }
  return value.replace(/\\/g, '\\\\').replace(/"/g, '\\"');
}

/**
 * Determine which workspace tab owns a given `data-shel-handle` identifier.
 * Returns `null` for persistent chrome (`nav.*`) or unknown prefixes.
 */
export function getOwningTabForDomHandle(handleId: string): string | null {
  const known = (DOM_HANDLES as Record<string, DomHandleMeta | undefined>)[handleId];
  if (known) return known.tab;

  const prefix = handleId.split('.')[0];
  if (prefix === 'builder' || prefix === 'telemetry' || prefix === 'stencil' || prefix === 'lexicon') {
    return prefix;
  }
  return null;
}

/**
 * Query a mounted DOM element carrying `[data-shel-handle="<id>"]`.
 * Returns `null` safely in non-DOM environments or when the element is not currently mounted.
 */
export function queryDomHandle(id: string, root?: ParentNode | null): HTMLElement | null {
  const scope = root ?? (typeof document !== 'undefined' ? document : null);
  if (!scope || !id) return null;
  try {
    const escaped = escapeAttributeValue(id);
    const el = scope.querySelector(`[data-shel-handle="${escaped}"]`);
    return el instanceof HTMLElement ? el : null;
  } catch {
    return null;
  }
}

/**
 * List all unique `data-shel-handle` IDs currently present in the DOM (in document order).
 */
export function listPresentDomHandles(root?: ParentNode | null): string[] {
  const scope = root ?? (typeof document !== 'undefined' ? document : null);
  if (!scope) return [];

  const nodes = scope.querySelectorAll('[data-shel-handle]');
  const seen = new Set<string>();
  const result: string[] = [];
  for (let i = 0; i < nodes.length; i++) {
    const value = nodes[i].getAttribute('data-shel-handle')?.trim();
    if (value && !seen.has(value)) {
      seen.add(value);
      result.push(value);
    }
  }
  return result;
}
