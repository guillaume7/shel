import { useEffect, useMemo, useState } from 'react';
import { AlertTriangle, BookOpen, Code2, Compass, Layers, Sliders } from 'lucide-react';
import {
  BOUNDARY_BIT,
  type AdvectionScheme,
  type LexiconStencilLink,
  type OpenBcScheme,
  type ScenarioConfig,
  type StencilProperty,
  type StencilQuery,
  type StencilSubTerm,
  type TopologyClass,
  type WallSlipMode,
} from '../../contracts';
import { KatexMath } from '../lexicon/KatexMath';
import { LEXICON_BY_ID } from '../lexicon/lexiconData';
import { trackStencilExplored } from '../../telemetry/analytics';
import { ArakawaCGridCanvas } from './ArakawaCGridCanvas';
import { BoundaryCompass } from './BoundaryCompass';
import { Hydro3DStencilPanel } from './Hydro3DStencilPanel';
import { MethodBuilderPanel } from './MethodBuilderPanel';
import { buildStencilSpec, getValidSubTerms } from './stencilGenerator';

export interface StencilLabWorkspaceProps {
  scenario: ScenarioConfig;
  initialPreset?: LexiconStencilLink | null;
  onOpenLexicon: (entryId: string) => void;
  onApplyMethodToScenario: (patch: Partial<ScenarioConfig>) => void;
}

const PROPERTY_TABS: Array<{ id: StencilProperty; label: string; badge: string }> = [
  { id: 'waterlevel_continuity', label: 'Water Level (Continuity)', badge: 'η · T' },
  { id: 'momentum_u', label: 'Zonal Momentum (u)', badge: 'u · U' },
  { id: 'momentum_v', label: 'Meridional Momentum (v)', badge: 'v · V' },
  { id: 'tracer', label: 'Passive Tracer (C)', badge: 'C · T' },
];

const TOPOLOGY_TABS: Array<{ id: TopologyClass; label: string; hint: string }> = [
  { id: 'inner', label: 'Inner (0)', hint: 'Unbounded' },
  { id: 'closed', label: 'Closed (1–15)', hint: '15 wall masks' },
  { id: 'open', label: 'Open (1–15)', hint: '15 OBC masks' },
  { id: 'dry_wet', label: 'Dry / Wet (1–15)', hint: 'Flood gating' },
];

const SUBTERM_LABELS: Record<StencilSubTerm, string> = {
  full: 'Full Operator',
  pressure_gradient: 'Pressure Gradient',
  advection: 'Flux Advection',
  viscosity: 'H_old Viscosity',
  coriolis: 'Coriolis (Cor2/4/6)',
  forcings: 'Wind & Bottom Drag',
  upwind_advection: 'Upwind Advection',
  diffusion: 'Diffusive Flux',
  adaptive_dt: 'Adaptive dttr',
};

const OPEN_BC_LABELS: Record<OpenBcScheme, string> = {
  radiative: 'Radiative GWE',
  flather: 'Flather',
  neumann: 'Neumann',
  radiatetan: 'Radiative Tan',
  sponge: 'Sponge Layer',
};

const ADVECTION_SCHEME_OPTIONS: Array<{ value: AdvectionScheme; label: string }> = [
  { value: 'centered_flux_matlab', label: 'Centered Flux (SHEL 3×3)' },
  { value: 'upwind_first', label: 'U1 (1D · 3×3)' },
  { value: 'muscl', label: 'MUSCL-TVD (1D · 5×5)' },
  { value: 'beckers_u3', label: 'Beckers U3 (1D · 5×5)' },
  { value: 'beckers_u5', label: 'Beckers U5 (1D · 7×7)' },
  { value: 'u1_2d', label: 'U1-2D (CTU · 3×3)' },
  { value: 'muscl_2d', label: 'MUSCL-2D (GL2 · 5×5)' },
  { value: 'u3_2d', label: 'U3-2D (3×3 GL2 · 5×5)' },
  { value: 'u5_2d', label: 'U5-2D (5×5 GL3 · 7×7)' },
];

export function StencilLabWorkspace({
  scenario,
  initialPreset,
  onOpenLexicon,
  onApplyMethodToScenario,
}: StencilLabWorkspaceProps) {
  const [query, setQuery] = useState<StencilQuery>(() => ({
    property: initialPreset?.property ?? 'waterlevel_continuity',
    subTerm: 'full',
    topology: initialPreset?.topology ?? 'inner',
    boundaryMask:
      initialPreset?.topology && initialPreset.topology !== 'inner'
        ? (initialPreset.boundaryMask || BOUNDARY_BIT.EAST)
        : 0,
    wallSlip: initialPreset?.wallSlip ?? 'noslip',
    openBcScheme: initialPreset?.openBcScheme ?? 'radiative',
    advectionScheme: scenario.physics.advection.scheme ?? 'centered_flux_matlab',
    coriolisOrder: 2,
  }));

  const [labMode, setLabMode] = useState<'2d' | '3d'>('2d');
  const [hoveredId, setHoveredId] = useState<string | null>(null);
  const [selectedId, setSelectedId] = useState<string | null>(null);
  const [showMethodBuilder, setShowMethodBuilder] = useState<boolean>(true);

  useEffect(() => {
    if (!initialPreset) return;
    setQuery((prev) => ({
      property: initialPreset.property,
      subTerm: 'full',
      topology: initialPreset.topology,
      boundaryMask:
        initialPreset.topology === 'inner'
          ? 0
          : (initialPreset.boundaryMask & 15) || BOUNDARY_BIT.EAST,
      wallSlip: initialPreset.wallSlip ?? prev.wallSlip,
      openBcScheme: initialPreset.openBcScheme ?? prev.openBcScheme,
    }));
    setHoveredId(null);
    setSelectedId(null);
  }, [initialPreset]);

  const validSubTerms = useMemo(() => getValidSubTerms(query.property), [query.property]);
  const stencil = useMemo(() => buildStencilSpec(query), [query]);

  useEffect(() => {
    trackStencilExplored(query);
  }, [query]);

  const updateQuery = (patch: Partial<StencilQuery>) => {
    setQuery((prev) => {
      const nextProperty = patch.property ?? prev.property;
      const nextTopology = patch.topology ?? prev.topology;
      const validSubs = getValidSubTerms(nextProperty);
      const candidateSub = patch.subTerm ?? prev.subTerm;
      const nextSubTerm = validSubs.includes(candidateSub) ? candidateSub : 'full';

      let nextMask = patch.boundaryMask ?? prev.boundaryMask;
      if (nextTopology === 'inner') {
        nextMask = 0;
      } else if ((nextMask & 15) === 0) {
        nextMask = BOUNDARY_BIT.EAST;
      }

      return {
        property: nextProperty,
        subTerm: nextSubTerm,
        topology: nextTopology,
        boundaryMask: nextMask & 15,
        wallSlip: patch.wallSlip ?? prev.wallSlip,
        openBcScheme: patch.openBcScheme ?? prev.openBcScheme,
        advectionScheme: patch.advectionScheme ?? prev.advectionScheme,
        coriolisOrder: patch.coriolisOrder ?? prev.coriolisOrder,
      };
    });
    setHoveredId(null);
    setSelectedId(null);
  };

  return (
    <div className="flex h-full min-h-0 flex-col bg-slate-950 text-slate-100">
      {/* Top Control Header */}
      <div className="space-y-3 border-b border-slate-800 bg-slate-900/75 px-5 py-3.5">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div className="flex items-center gap-2.5">
            <Compass className="h-5 w-5 text-violet-400" />
            <div>
              <h2 className="text-sm font-semibold tracking-wide text-slate-100">
                Arakawa C-Grid Stencil Lab &amp; Numerical Method Builder
              </h2>
              <p className="text-xs text-slate-400">
                {labMode === '2d'
                  ? 'Inspect all 4 properties across inner, 15 closed (no-slip / free-slip), 15 open (5 OBC schemes), and 15 dry-wet topologies.'
                  : 'Inspect 3D hydrostatic baroclinic schemes: Beckers n-th order advection (U1–U5/MP5 + SSP-RK3), 4th-order Kronecker Coriolis, div-free U/V CV, hydrostatic PG & SPD Thomas vertical diffusion.'}
              </p>
            </div>
          </div>

          <div className="flex flex-wrap items-center gap-2">
            {/* 2D SWE vs 3D Baroclinic Mode Switch */}
            <div
              data-shel-handle="stencil.mode-switch"
              className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-950 p-1 text-xs"
            >
              <button
                type="button"
                onClick={() => setLabMode('2d')}
                className={`rounded-md px-2.5 py-1 font-medium transition ${
                  labMode === '2d'
                    ? 'bg-violet-600 text-white shadow'
                    : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                2D SWE (484 Stencils)
              </button>
              <button
                type="button"
                onClick={() => setLabMode('3d')}
                className={`rounded-md px-2.5 py-1 font-medium transition ${
                  labMode === '3d'
                    ? 'bg-cyan-500 text-slate-950 font-semibold shadow'
                    : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                3D Baroclinic (Beckers &amp; CSR)
              </button>
            </div>

            {labMode === '2d' && (
              <button
                type="button"
                onClick={() => setShowMethodBuilder((v) => !v)}
                className={`inline-flex items-center gap-1.5 rounded-md border px-3 py-1.5 text-xs font-medium transition ${
                  showMethodBuilder
                    ? 'border-violet-400 bg-violet-500/20 text-violet-200'
                    : 'border-slate-700 bg-slate-900 text-slate-300 hover:border-slate-500'
                }`}
              >
                <Sliders className="h-3.5 w-3.5" />
                {showMethodBuilder ? 'Hide Method Builder' : 'Show Method Builder'}
              </button>
            )}
          </div>
        </div>

        {/* Row 1 & Row 2: 2D Stencil Selectors */}
        {labMode === '2d' && (
          <>
        <div data-shel-handle="stencil.equation" className="flex flex-wrap items-center gap-1.5">
          {PROPERTY_TABS.map((p) => {
            const active = query.property === p.id;
            return (
              <button
                key={p.id}
                type="button"
                onClick={() => updateQuery({ property: p.id })}
                className={`inline-flex items-center gap-2 rounded-lg border px-3 py-1.5 text-xs font-medium transition ${
                  active
                    ? 'border-cyan-400 bg-cyan-500/20 text-white shadow'
                    : 'border-slate-800 bg-slate-950 text-slate-400 hover:border-slate-700 hover:text-slate-200'
                }`}
              >
                <span>{p.label}</span>
                <span className="rounded bg-slate-900 px-1.5 py-0.5 font-mono text-[10px] text-cyan-300">
                  {p.badge}
                </span>
              </button>
            );
          })}
        </div>

        {/* Row 2: Topology + Slip / Open BC + Sub-Term selectors */}
        <div className="flex flex-wrap items-center gap-3">
          {/* Topology Class */}
          <div data-shel-handle="stencil.topology" className="flex flex-wrap items-center gap-1 rounded-lg border border-slate-800 bg-slate-950 p-1">
            {TOPOLOGY_TABS.map((t) => {
              const active = query.topology === t.id;
              return (
                <button
                  key={t.id}
                  type="button"
                  onClick={() => updateQuery({ topology: t.id })}
                  className={`rounded-md px-2.5 py-1 text-xs font-medium transition ${
                    active
                      ? 'bg-violet-600 text-white'
                      : 'text-slate-400 hover:bg-slate-900 hover:text-slate-200'
                  }`}
                >
                  {t.label}
                </button>
              );
            })}
          </div>

          {/* Conditional Closed Wall Slip Selector */}
          {query.topology === 'closed' && (
            <div className="flex items-center gap-1 rounded-lg border border-amber-500/30 bg-amber-500/10 p-1">
              {(['noslip', 'freeslip'] as WallSlipMode[]).map((mode) => (
                <button
                  key={mode}
                  type="button"
                  onClick={() => updateQuery({ wallSlip: mode })}
                  className={`rounded-md px-2.5 py-1 text-xs font-medium transition ${
                    query.wallSlip === mode
                      ? 'bg-amber-500 text-slate-950 font-semibold'
                      : 'text-amber-200 hover:bg-amber-500/20'
                  }`}
                >
                  {mode === 'noslip' ? 'No-Slip Wall' : 'Free-Slip Wall'}
                </button>
              ))}
            </div>
          )}

          {/* Conditional Open BC Scheme Selector */}
          {query.topology === 'open' && (
            <div data-shel-handle="stencil.bc-scheme" className="flex flex-wrap items-center gap-1 rounded-lg border border-cyan-500/30 bg-cyan-500/10 p-1">
              {(Object.keys(OPEN_BC_LABELS) as OpenBcScheme[]).map((scheme) => (
                <button
                  key={scheme}
                  type="button"
                  onClick={() => updateQuery({ openBcScheme: scheme })}
                  className={`rounded-md px-2.5 py-1 text-xs font-medium transition ${
                    query.openBcScheme === scheme
                      ? 'bg-cyan-500 text-slate-950 font-semibold'
                      : 'text-cyan-200 hover:bg-cyan-500/20'
                  }`}
                >
                  {OPEN_BC_LABELS[scheme]}
                </button>
              ))}
            </div>
          )}

          {/* Sub-Term Selector (when multiple sub-terms exist and not overridden by open-BC formula) */}
          {validSubTerms.length > 1 && (
            <div className="flex flex-wrap items-center gap-1">
              <span className="text-[11px] text-slate-500">Term:</span>
              {validSubTerms.map((sub) => (
                <button
                  key={sub}
                  type="button"
                  onClick={() => updateQuery({ subTerm: sub })}
                  className={`rounded border px-2 py-0.5 text-[11px] transition ${
                    query.subTerm === sub
                      ? 'border-emerald-400 bg-emerald-500/20 text-emerald-200'
                      : 'border-slate-800 bg-slate-900 text-slate-400 hover:border-slate-700 hover:text-slate-200'
                  }`}
                >
                  {SUBTERM_LABELS[sub]}
                </button>
              ))}
            </div>
          )}

          {/* Adaptive Advection Scheme Selector (1D U1–U5 & Full 2D U1-2D–U5-2D) */}
          {query.property !== 'waterlevel_continuity' && (
            <div data-shel-handle="stencil.advection-scheme" className="flex items-center gap-1.5">
              <span className="text-[11px] text-slate-500">Scheme:</span>
              <select
                value={query.advectionScheme ?? 'centered_flux_matlab'}
                onChange={(e) =>
                  updateQuery({
                    advectionScheme: e.target.value as AdvectionScheme,
                    subTerm: query.property === 'tracer' ? 'upwind_advection' : 'advection',
                  })
                }
                aria-label="Advection Stencil Scheme"
                className="rounded border border-cyan-500/40 bg-slate-900 px-2 py-0.5 text-[11px] font-medium text-cyan-200 focus:border-cyan-400 focus:outline-none"
              >
                {ADVECTION_SCHEME_OPTIONS.map((opt) => (
                  <option key={opt.value} value={opt.value}>
                    {opt.label}
                  </option>
                ))}
              </select>
            </div>
          )}

          {/* Kronecker Coriolis Order Selector (Cor2 2×2, Cor4 4×4, Cor6 6×6) */}
          {(query.property === 'momentum_u' || query.property === 'momentum_v') && (
            <div
              data-shel-handle="stencil.coriolis-order"
              className="flex items-center gap-1 rounded-lg border border-amber-500/30 bg-amber-500/10 p-0.5"
            >
              <span className="px-1.5 text-[10px] font-semibold text-amber-300">Coriolis:</span>
              {([2, 4, 6] as const).map((ord) => {
                const active = query.subTerm === 'coriolis' && (query.coriolisOrder ?? 2) === ord;
                return (
                  <button
                    key={ord}
                    type="button"
                    onClick={() => updateQuery({ subTerm: 'coriolis', coriolisOrder: ord })}
                    className={`rounded px-2 py-0.5 text-[11px] font-medium transition ${
                      active
                        ? 'bg-amber-500 text-slate-950 font-semibold'
                        : 'text-amber-200 hover:bg-amber-500/20'
                    }`}
                  >
                    Cor{ord} ({ord}×{ord})
                  </button>
                );
              })}
            </div>
          )}
        </div>
          </>
        )}
      </div>

      {/* Main Workspace Grid */}
      <div className="min-h-0 flex-1 overflow-y-auto p-5">
        {labMode === '3d' ? (
          <Hydro3DStencilPanel
            scenario={scenario}
            onApplyMethodToScenario={onApplyMethodToScenario}
          />
        ) : (
        <div
          className={`grid grid-cols-1 gap-5 ${
            showMethodBuilder ? 'xl:grid-cols-12' : 'lg:grid-cols-12'
          }`}
        >
          {/* Left Column: Boundary Compass + Stencil Contributors Table */}
          <div className={showMethodBuilder ? 'space-y-4 xl:col-span-3' : 'space-y-4 lg:col-span-4'}>
            <BoundaryCompass
              topology={query.topology}
              boundaryMask={query.boundaryMask}
              onChangeMask={(mask) => updateQuery({ boundaryMask: mask })}
            />

            {/* Interactive Stencil Contributors List */}
            <div className="space-y-2 rounded-xl border border-slate-800 bg-slate-900/70 p-3.5">
              <div className="flex items-center justify-between">
                <h3 className="flex items-center gap-1.5 text-xs font-semibold tracking-wider text-slate-300 uppercase">
                  <Layers className="h-3.5 w-3.5 text-cyan-400" />
                  Stencil Contributors ({stencil.contributors.length})
                </h3>
                <span className="text-[10px] text-slate-500">Hover to highlight</span>
              </div>
              <div className="max-h-80 space-y-1.5 overflow-y-auto pr-1">
                {stencil.contributors.map((c) => {
                  const isFocused = (hoveredId ?? selectedId) === c.id;
                  return (
                    <button
                      key={c.id}
                      type="button"
                      onMouseEnter={() => setHoveredId(c.id)}
                      onMouseLeave={() => setHoveredId(null)}
                      onClick={() => setSelectedId(selectedId === c.id ? null : c.id)}
                      className={`w-full rounded-lg border px-2.5 py-2 text-left text-xs transition ${
                        isFocused
                          ? 'border-cyan-400 bg-slate-800'
                          : c.active
                            ? 'border-slate-800 bg-slate-950/80 hover:border-slate-700'
                            : 'border-rose-900/50 bg-slate-950/40 opacity-75 hover:opacity-100'
                      }`}
                    >
                      <div className="flex items-center justify-between gap-2">
                        <span className="font-mono font-bold text-slate-100">
                          {c.symbol}
                          <span className="ml-1 font-normal text-slate-400">{c.indexLabel}</span>
                        </span>
                        <div className="flex items-center gap-1">
                          <span className="rounded bg-slate-900 px-1 py-0.5 font-mono text-[10px] text-slate-300">
                            {c.grid}·{c.timeLevel}
                          </span>
                          <span
                            className={`rounded px-1 py-0.5 font-mono text-[10px] ${
                              c.active
                                ? 'bg-emerald-500/20 text-emerald-300'
                                : 'bg-rose-500/20 text-rose-300'
                            }`}
                          >
                            {c.active ? (c.sign > 0 ? '+' : c.sign < 0 ? '-' : '·') : '0'}
                          </span>
                        </div>
                      </div>
                      <div className="mt-0.5 text-[11px] text-slate-400">{c.role}</div>
                      {c.maskFactor && (
                        <div className="mt-0.5 font-mono text-[10px] text-amber-300/90">
                          {c.maskFactor}
                        </div>
                      )}
                    </button>
                  );
                })}
              </div>
            </div>
          </div>

          {/* Center Column: Interactive SVG Canvas + KaTeX Equation + Pseudocode + Lexicon Links */}
          <div className={showMethodBuilder ? 'space-y-4 xl:col-span-6' : 'space-y-4 lg:col-span-8'}>
            <div data-shel-handle="stencil.canvas">
              <ArakawaCGridCanvas
                stencil={stencil}
                hoveredId={hoveredId}
                selectedId={selectedId}
                onHoverChange={setHoveredId}
                onSelectChange={setSelectedId}
              />
            </div>

            {/* Exact Discrete KaTeX Formula Card */}
            <div data-shel-handle="stencil.formula" className="space-y-3 rounded-xl border border-slate-800 bg-slate-900/70 p-4">
              <div className="flex items-center justify-between">
                <h3 className="text-xs font-semibold tracking-wider text-slate-300 uppercase">
                  Exact SHEL Discrete Stencil — {stencil.title}
                </h3>
              </div>

              <div className="rounded-lg border border-slate-800 bg-slate-950 px-4 py-3">
                <KatexMath latex={stencil.latexFormula} display />
              </div>

              {stencil.secretRecipeNote && (
                <div className="flex gap-2.5 rounded-lg border border-amber-500/35 bg-amber-500/10 p-3 text-xs leading-relaxed text-amber-100">
                  <AlertTriangle className="mt-0.5 h-4 w-4 shrink-0 text-amber-400" />
                  <span>{stencil.secretRecipeNote}</span>
                </div>
              )}

              {/* Reference Pseudocode */}
              <div className="space-y-1.5">
                <div className="flex items-center gap-1.5 text-[11px] font-semibold tracking-wider text-slate-400 uppercase">
                  <Code2 className="h-3.5 w-3.5 text-emerald-400" />
                  Canonical SHEL Reference Stencil
                </div>
                <pre className="overflow-x-auto rounded-lg border border-slate-800 bg-slate-950 p-3 font-mono text-[11px] leading-relaxed text-emerald-300">
                  {stencil.pseudocode}
                </pre>
              </div>

              {/* Linked Lexicon Entries */}
              <div className="space-y-1.5 pt-1">
                <div className="flex items-center gap-1.5 text-[11px] font-semibold tracking-wider text-slate-400 uppercase">
                  <BookOpen className="h-3.5 w-3.5 text-amber-400" />
                  Deep-Linked Lexicon References
                </div>
                <div className="flex flex-wrap gap-1.5">
                  {stencil.lexiconIds.map((id) => {
                    const entry = LEXICON_BY_ID.get(id);
                    return (
                      <button
                        key={id}
                        type="button"
                        onClick={() => onOpenLexicon(id)}
                        className="rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1 text-xs text-cyan-200 transition hover:border-cyan-400 hover:bg-slate-800"
                      >
                        ? {entry?.title ?? id}
                      </button>
                    );
                  })}
                </div>
              </div>
            </div>
          </div>

          {/* Right Column: Numerical Method Builder Kit */}
          {showMethodBuilder && (
            <div data-shel-handle="stencil.apply" className="xl:col-span-3">
              <MethodBuilderPanel
                scenario={scenario}
                onInspectStencil={updateQuery}
                onOpenLexicon={onOpenLexicon}
                onApplyMethodToScenario={onApplyMethodToScenario}
              />
            </div>
          )}
        </div>
        )}
      </div>
    </div>
  );
}
