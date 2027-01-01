import { useEffect, useState } from 'react';
import { Eye, HelpCircle, Play, Sliders } from 'lucide-react';
import {
  BOUNDARY_BIT,
  type AdvectionScheme,
  type BottomFrictionScheme,
  type BoundaryKind,
  INTEGRATOR_LABELS,
  type IntegratorKind,
  type OpenBoundaryNumerics,
  type ScenarioConfig,
  type StencilQuery,
  type ViscosityScheme,
} from '../../contracts';

export interface MethodBuilderPanelProps {
  scenario: ScenarioConfig;
  onInspectStencil: (partial: Partial<StencilQuery>) => void;
  onOpenLexicon: (entryId: string) => void;
  onApplyMethodToScenario: (patch: Partial<ScenarioConfig>) => void;
}

type SideKey = 'north' | 'east' | 'south' | 'west';

const BOUNDARY_KIND_OPTIONS: Array<{ value: BoundaryKind; label: string }> = [
  { value: 'radiative', label: 'Open Radiative (GWE)' },
  { value: 'flather', label: 'Open Flather' },
  { value: 'neumann', label: 'Open Neumann' },
  { value: 'closed_noslip', label: 'Closed No-Slip' },
  { value: 'closed_freeslip', label: 'Closed Free-Slip' },
];

export function MethodBuilderPanel({
  scenario,
  onInspectStencil,
  onOpenLexicon,
  onApplyMethodToScenario,
}: MethodBuilderPanelProps) {
  const [integrator, setIntegrator] = useState<IntegratorKind>(scenario.time.integrator);
  const [asselinNu, setAsselinNu] = useState<number>(scenario.time.asselinNu);
  const [advEnabled, setAdvEnabled] = useState<boolean>(scenario.physics.advection.enabled);
  const [advScheme, setAdvScheme] = useState<AdvectionScheme>(scenario.physics.advection.scheme);
  const [viscEnabled, setViscEnabled] = useState<boolean>(scenario.physics.viscosity.enabled);
  const [viscScheme, setViscScheme] = useState<ViscosityScheme>(scenario.physics.viscosity.scheme);
  const [viscNu, setViscNu] = useState<number>(scenario.physics.viscosity.nu);
  const [corEnabled, setCorEnabled] = useState<boolean>(scenario.physics.coriolis.enabled);
  const [frictionScheme, setFrictionScheme] = useState<BottomFrictionScheme>(
    scenario.physics.bottomFriction.scheme,
  );
  const [openNumerics, setOpenNumerics] = useState<OpenBoundaryNumerics>(
    scenario.boundaryConditions.openBoundaryNumerics,
  );
  const [sides, setSides] = useState<Record<SideKey, BoundaryKind>>({
    north: scenario.boundaryConditions.sides.north.kind,
    east: scenario.boundaryConditions.sides.east.kind,
    south: scenario.boundaryConditions.sides.south.kind,
    west: scenario.boundaryConditions.sides.west.kind,
  });
  const [tanRad, setTanRad] = useState<boolean>(
    scenario.boundaryConditions.sides.east.tangentialRadiation,
  );
  const [spongeEnabled, setSpongeEnabled] = useState<boolean>(
    scenario.boundaryConditions.sides.east.sponge.enabled,
  );
  const [wetDryEnabled, setWetDryEnabled] = useState<boolean>(scenario.wettingDrying.enabled);
  const [hDry, setHDry] = useState<number>(scenario.wettingDrying.hDry);
  const [tracerEnabled, setTracerEnabled] = useState<boolean>(scenario.tracer.enabled);
  const [tracerK, setTracerK] = useState<number>(scenario.tracer.diffusivityK);

  useEffect(() => {
    setIntegrator(scenario.time.integrator);
    setAsselinNu(scenario.time.asselinNu);
    setAdvEnabled(scenario.physics.advection.enabled);
    setAdvScheme(scenario.physics.advection.scheme);
    setViscEnabled(scenario.physics.viscosity.enabled);
    setViscScheme(scenario.physics.viscosity.scheme);
    setViscNu(scenario.physics.viscosity.nu);
    setCorEnabled(scenario.physics.coriolis.enabled);
    setFrictionScheme(scenario.physics.bottomFriction.scheme);
    setOpenNumerics(scenario.boundaryConditions.openBoundaryNumerics);
    setSides({
      north: scenario.boundaryConditions.sides.north.kind,
      east: scenario.boundaryConditions.sides.east.kind,
      south: scenario.boundaryConditions.sides.south.kind,
      west: scenario.boundaryConditions.sides.west.kind,
    });
    setTanRad(scenario.boundaryConditions.sides.east.tangentialRadiation);
    setSpongeEnabled(scenario.boundaryConditions.sides.east.sponge.enabled);
    setWetDryEnabled(scenario.wettingDrying.enabled);
    setHDry(scenario.wettingDrying.hDry);
    setTracerEnabled(scenario.tracer.enabled);
    setTracerK(scenario.tracer.diffusivityK);
  }, [scenario]);

  const handleInspectSide = (side: SideKey) => {
    const bit =
      side === 'north'
        ? BOUNDARY_BIT.NORTH
        : side === 'east'
          ? BOUNDARY_BIT.EAST
          : side === 'south'
            ? BOUNDARY_BIT.SOUTH
            : BOUNDARY_BIT.WEST;
    const kind = sides[side];
    const isHorizontalAxis = side === 'east' || side === 'west';
    if (kind === 'closed_noslip' || kind === 'closed_freeslip') {
      onInspectStencil({
        property: isHorizontalAxis ? 'momentum_u' : 'momentum_v',
        subTerm: 'full',
        topology: 'closed',
        boundaryMask: bit,
        wallSlip: kind === 'closed_noslip' ? 'noslip' : 'freeslip',
      });
    } else {
      onInspectStencil({
        property:
          kind === 'radiative'
            ? 'waterlevel_continuity'
            : isHorizontalAxis
              ? 'momentum_u'
              : 'momentum_v',
        subTerm: 'full',
        topology: 'open',
        boundaryMask: bit,
        openBcScheme: spongeEnabled
          ? 'sponge'
          : kind === 'radiative' || kind === 'flather' || kind === 'neumann'
            ? kind
            : 'flather',
      });
    }
  };

  const handleApply = () => {
    const anyNoslip = Object.values(sides).some((k) => k === 'closed_noslip');
    const buildSide = (side: SideKey) => {
      const prev = scenario.boundaryConditions.sides[side];
      const kind = sides[side];
      const isOpen = kind === 'radiative' || kind === 'flather' || kind === 'neumann';
      return {
        ...prev,
        kind,
        tangentialRadiation: isOpen ? tanRad : false,
        sponge: { ...prev.sponge, enabled: isOpen ? spongeEnabled : false },
      };
    };

    const patch: Partial<ScenarioConfig> = {
      time: {
        ...scenario.time,
        integrator,
        asselinNu,
      },
      physics: {
        ...scenario.physics,
        advection: { enabled: advEnabled, scheme: advScheme },
        viscosity: { enabled: viscEnabled, scheme: viscScheme, nu: viscNu },
        coriolis: { ...scenario.physics.coriolis, enabled: corEnabled },
        bottomFriction: { ...scenario.physics.bottomFriction, scheme: frictionScheme },
      },
      boundaryConditions: {
        ...scenario.boundaryConditions,
        openBoundaryNumerics: openNumerics,
        noslipWalls: anyNoslip,
        sides: {
          north: buildSide('north'),
          east: buildSide('east'),
          south: buildSide('south'),
          west: buildSide('west'),
        },
      },
      wettingDrying: {
        ...scenario.wettingDrying,
        enabled: wetDryEnabled,
        hDry,
      },
      tracer: {
        ...scenario.tracer,
        enabled: tracerEnabled,
        diffusivityK: tracerK,
      },
    };

    onApplyMethodToScenario(patch);
  };

  return (
    <div className="space-y-4 rounded-xl border border-slate-800 bg-slate-900/70 p-4">
      <div className="flex items-center justify-between gap-2 border-b border-slate-800 pb-3">
        <div className="flex items-center gap-2">
          <Sliders className="h-4 w-4 text-violet-400" />
          <div>
            <h3 className="text-xs font-semibold tracking-wider text-slate-100 uppercase">
              Numerical Method Recipe Builder
            </h3>
            <p className="text-[11px] text-slate-400">
              Assemble solver operators, inspect live stencils, and push straight to the WASM Lab.
            </p>
          </div>
        </div>
      </div>

      {/* 1. Time Integrator */}
      <div className="space-y-2 rounded-lg border border-slate-800 bg-slate-950/70 p-3">
        <div className="flex items-center justify-between">
          <span className="text-xs font-semibold text-slate-200">Time Integrator</span>
          <div className="flex items-center gap-1.5">
            <button
              type="button"
              onClick={() => onOpenLexicon('algo-leapfrog-asselin')}
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-amber-300"
              title="Open Lexicon: Leapfrog + Asselin"
            >
              <HelpCircle className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>
        <div className="grid grid-cols-2 gap-1.5">
          {(Object.keys(INTEGRATOR_LABELS) as IntegratorKind[]).map((opt) => (
            <button
              key={opt}
              type="button"
              onClick={() => setIntegrator(opt)}
              className={`rounded border px-2 py-1.5 text-left text-[11px] font-medium transition ${
                integrator === opt
                  ? 'border-cyan-500 bg-cyan-500/20 text-cyan-200'
                  : 'border-slate-800 bg-slate-900 text-slate-400 hover:border-slate-700'
              }`}
            >
              {INTEGRATOR_LABELS[opt]}
            </button>
          ))}
        </div>
        {(integrator === 'leapfrog_asselin' || integrator === 'leapfrog_asselin_matlab_start') && (
          <label className="flex items-center justify-between gap-2 pt-1 text-[11px] text-slate-400">
            <span>Asselin ν_A ({asselinNu.toFixed(2)})</span>
            <input
              type="range"
              min={0}
              max={0.25}
              step={0.01}
              value={asselinNu}
              onChange={(e) => setAsselinNu(Number(e.target.value))}
              className="w-28 accent-cyan-400"
            />
          </label>
        )}
      </div>

      {/* 2. Spatial Operators (Advection, Viscosity, Coriolis, Friction) */}
      <div className="space-y-2.5 rounded-lg border border-slate-800 bg-slate-950/70 p-3">
        <span className="text-xs font-semibold text-slate-200">Momentum Operators</span>

        {/* Advection */}
        <div className="flex items-center justify-between gap-2 text-[11px]">
          <label className="flex items-center gap-1.5 text-slate-300">
            <input
              type="checkbox"
              checked={advEnabled}
              onChange={(e) => setAdvEnabled(e.target.checked)}
              className="accent-cyan-400"
            />
            Advection
          </label>
          <div className="flex items-center gap-1">
            <select
              value={advScheme}
              disabled={!advEnabled}
              onChange={(e) => {
                const next = e.target.value as AdvectionScheme;
                setAdvScheme(next);
                onInspectStencil({
                  property: 'momentum_u',
                  subTerm: 'advection',
                  topology: 'inner',
                  boundaryMask: 0,
                  advectionScheme: next,
                });
              }}
              className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[11px] text-slate-200 disabled:opacity-40"
            >
              <option value="centered_flux_matlab">Centered Flux (SHEL)</option>
              <option value="upwind_first">1st-Order Upwind (1D)</option>
              <option value="muscl">2nd-Order MUSCL-TVD (1D)</option>
              <option value="beckers_u3">3rd-Order Beckers U3 (1D)</option>
              <option value="beckers_u5">5th-Order Beckers U5 (1D)</option>
              <option value="u1_2d">U1-2D (CTU)</option>
              <option value="muscl_2d">MUSCL-2D (GL2)</option>
              <option value="u3_2d">U3-2D (3×3 GL2)</option>
              <option value="u5_2d">U5-2D (5×5 GL3)</option>
            </select>
            <button
              type="button"
              onClick={() =>
                onInspectStencil({
                  property: 'momentum_u',
                  subTerm: 'advection',
                  topology: 'inner',
                  boundaryMask: 0,
                  advectionScheme: advScheme,
                })
              }
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
              title="Inspect Advection Stencil"
            >
              <Eye className="h-3.5 w-3.5" />
            </button>
            <button
              type="button"
              onClick={() => onOpenLexicon('algo-flux-advection')}
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-amber-300"
              title="Open Lexicon: Flux Advection"
            >
              <HelpCircle className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>

        {/* Viscosity */}
        <div className="flex items-center justify-between gap-2 text-[11px]">
          <label className="flex items-center gap-1.5 text-slate-300">
            <input
              type="checkbox"
              checked={viscEnabled}
              onChange={(e) => setViscEnabled(e.target.checked)}
              className="accent-cyan-400"
            />
            Viscosity ν
          </label>
          <div className="flex items-center gap-1">
            <select
              value={viscScheme}
              disabled={!viscEnabled}
              onChange={(e) => setViscScheme(e.target.value as ViscosityScheme)}
              className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[11px] text-slate-200 disabled:opacity-40"
            >
              <option value="laplacian_matlab">Laplacian (H_old)</option>
              <option value="biharmonic">Biharmonic</option>
            </select>
            <input
              type="number"
              min={0}
              step={10}
              disabled={!viscEnabled}
              value={viscNu}
              onChange={(e) => setViscNu(Math.max(0, Number(e.target.value)))}
              aria-label="Viscosity nu"
              className="w-16 rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 font-mono text-[11px] text-slate-200 disabled:opacity-40"
            />
            <button
              type="button"
              onClick={() =>
                onInspectStencil({
                  property: 'momentum_u',
                  subTerm: 'viscosity',
                  topology: 'closed',
                  boundaryMask: BOUNDARY_BIT.NORTH,
                  wallSlip: 'noslip',
                })
              }
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
              title="Inspect Viscosity Stencil"
            >
              <Eye className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>

        {/* Coriolis & Friction */}
        <div className="flex items-center justify-between gap-2 text-[11px]">
          <label className="flex items-center gap-1.5 text-slate-300">
            <input
              type="checkbox"
              checked={corEnabled}
              onChange={(e) => setCorEnabled(e.target.checked)}
              className="accent-cyan-400"
            />
            4-Pt Coriolis
          </label>
          <div className="flex items-center gap-1">
            <select
              value={frictionScheme}
              onChange={(e) => setFrictionScheme(e.target.value as BottomFrictionScheme)}
              aria-label="Bottom friction scheme"
              className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[11px] text-slate-200"
            >
              <option value="none">Friction: None</option>
              <option value="loglaw_matlab">Friction: Log-Law + Limiter</option>
              <option value="linear">Friction: Linear Drag</option>
            </select>
            <button
              type="button"
              onClick={() =>
                onInspectStencil({
                  property: 'momentum_u',
                  subTerm: 'coriolis',
                  topology: 'inner',
                  boundaryMask: 0,
                })
              }
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
              title="Inspect Coriolis Stencil"
            >
              <Eye className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>
      </div>

      {/* 3. 4-Side Open/Closed Boundary Conditions */}
      <div className="space-y-2 rounded-lg border border-slate-800 bg-slate-950/70 p-3">
        <div className="flex items-center justify-between">
          <span className="text-xs font-semibold text-slate-200">4-Side Boundary Conditions</span>
          <div className="flex items-center gap-1">
            <select
              value={openNumerics}
              onChange={(e) => setOpenNumerics(e.target.value as OpenBoundaryNumerics)}
              aria-label="Open boundary numerics"
              className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[10px] text-cyan-200"
            >
              <option value="matlab">OBC: Canonical MATLAB</option>
              <option value="legacy">OBC: Legacy Python</option>
            </select>
            <button
              type="button"
              onClick={() => onOpenLexicon('recipe-obc-order')}
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-amber-300"
              title="Open Lexicon: SHEL OBC Sequence"
            >
              <HelpCircle className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>

        <div className="space-y-1.5">
          {(['north', 'east', 'south', 'west'] as const).map((side) => (
            <div key={side} className="flex items-center justify-between gap-2 text-[11px]">
              <span className="w-12 font-mono text-slate-400 uppercase">{side}</span>
              <select
                value={sides[side]}
                onChange={(e) =>
                  setSides((prev) => ({ ...prev, [side]: e.target.value as BoundaryKind }))
                }
                aria-label={`${side} boundary condition`}
                className="flex-1 rounded border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-slate-200"
              >
                {BOUNDARY_KIND_OPTIONS.map((opt) => (
                  <option key={opt.value} value={opt.value}>
                    {opt.label}
                  </option>
                ))}
              </select>
              <button
                type="button"
                onClick={() => handleInspectSide(side)}
                className="rounded border border-slate-800 bg-slate-900 p-1 text-slate-400 hover:border-cyan-500/50 hover:text-cyan-300"
                title={`Inspect ${side.toUpperCase()} stencil`}
              >
                <Eye className="h-3.5 w-3.5" />
              </button>
            </div>
          ))}
        </div>

        <div className="flex flex-wrap items-center gap-3 pt-1 text-[11px] text-slate-300">
          <label className="flex items-center gap-1.5">
            <input
              type="checkbox"
              checked={tanRad}
              onChange={(e) => setTanRad(e.target.checked)}
              className="accent-cyan-400"
            />
            Tangential Radiation
          </label>
          <label className="flex items-center gap-1.5">
            <input
              type="checkbox"
              checked={spongeEnabled}
              onChange={(e) => setSpongeEnabled(e.target.checked)}
              className="accent-cyan-400"
            />
            Sponge Layer
          </label>
        </div>
      </div>

      {/* 4. Wetting & Drying + Passive Tracer */}
      <div className="space-y-2 rounded-lg border border-slate-800 bg-slate-950/70 p-3 text-[11px]">
        <div className="flex items-center justify-between gap-2">
          <label className="flex items-center gap-1.5 text-slate-200">
            <input
              type="checkbox"
              checked={wetDryEnabled}
              onChange={(e) => setWetDryEnabled(e.target.checked)}
              className="accent-orange-400"
            />
            Wetting &amp; Drying (H_dry)
          </label>
          <div className="flex items-center gap-1">
            <input
              type="number"
              min={0.005}
              max={0.5}
              step={0.01}
              disabled={!wetDryEnabled}
              value={hDry}
              onChange={(e) => setHDry(Math.max(0.005, Number(e.target.value)))}
              aria-label="Dry depth threshold"
              className="w-16 rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 font-mono text-[11px] text-slate-200 disabled:opacity-40"
            />
            <button
              type="button"
              onClick={() =>
                onInspectStencil({
                  property: 'waterlevel_continuity',
                  subTerm: 'full',
                  topology: 'dry_wet',
                  boundaryMask: BOUNDARY_BIT.EAST,
                })
              }
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-orange-300"
              title="Inspect Dry/Wet Stencil"
            >
              <Eye className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>

        <div className="flex items-center justify-between gap-2">
          <label className="flex items-center gap-1.5 text-slate-200">
            <input
              type="checkbox"
              checked={tracerEnabled}
              onChange={(e) => setTracerEnabled(e.target.checked)}
              className="accent-emerald-400"
            />
            Upwind Tracer (K)
          </label>
          <div className="flex items-center gap-1">
            <input
              type="number"
              min={0}
              step={10}
              disabled={!tracerEnabled}
              value={tracerK}
              onChange={(e) => setTracerK(Math.max(0, Number(e.target.value)))}
              aria-label="Tracer diffusivity K"
              className="w-16 rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 font-mono text-[11px] text-slate-200 disabled:opacity-40"
            />
            <button
              type="button"
              onClick={() =>
                onInspectStencil({
                  property: 'tracer',
                  subTerm: 'full',
                  topology: 'inner',
                  boundaryMask: 0,
                })
              }
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-emerald-300"
              title="Inspect Tracer Stencil"
            >
              <Eye className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>
      </div>

      {/* Primary Apply CTA */}
      <button
        type="button"
        onClick={handleApply}
        className="flex w-full items-center justify-center gap-2 rounded-lg bg-gradient-to-r from-cyan-600 to-violet-600 px-4 py-2.5 text-xs font-semibold text-white shadow-lg shadow-cyan-950/50 transition hover:from-cyan-500 hover:to-violet-500"
      >
        <Play className="h-3.5 w-3.5" />
        Apply Method to Scenario &amp; Run →
      </button>
    </div>
  );
}
