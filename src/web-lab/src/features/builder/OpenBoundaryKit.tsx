import { useState } from 'react';
import { ArrowUpRight, Compass, CopyCheck, HelpCircle, Waves } from 'lucide-react';
import {
  BOUNDARY_BIT,
  type BoundaryKind,
  type LexiconStencilLink,
  type OpenBcScheme,
  type OpenBoundaryNumerics,
  type ScenarioConfig,
  type SideBoundaryConfig,
} from '../../contracts';
import { WbbObcTunerPanel } from '../wbb-obc-tuner';

export type CompassSide = 'north' | 'south' | 'east' | 'west';

export interface OpenBoundaryKitProps {
  scenario: ScenarioConfig;
  onChangeScenario: (next: ScenarioConfig) => void;
  onOpenLexicon: (entryId: string) => void;
  onOpenStencil: (preset: LexiconStencilLink) => void;
}

const SIDE_BIT: Record<CompassSide, number> = {
  north: BOUNDARY_BIT.NORTH,
  east: BOUNDARY_BIT.EAST,
  south: BOUNDARY_BIT.SOUTH,
  west: BOUNDARY_BIT.WEST,
};

const BOUNDARY_META: Record<
  BoundaryKind,
  { label: string; short: string; colorClass: string; lexiconId: string; isOpen: boolean }
> = {
  closed_noslip: {
    label: 'Closed Wall (No-Slip)',
    short: 'NO-SLIP',
    colorClass: 'border-amber-500/50 bg-amber-500/15 text-amber-200',
    lexiconId: 'obc-closed',
    isOpen: false,
  },
  closed_freeslip: {
    label: 'Closed Wall (Free-Slip)',
    short: 'FREE-SLIP',
    colorClass: 'border-sky-500/50 bg-sky-500/15 text-sky-200',
    lexiconId: 'obc-closed',
    isOpen: false,
  },
  radiative: {
    label: 'Open: GWE Sommerfeld Radiative',
    short: 'RADIATIVE',
    colorClass: 'border-emerald-500/50 bg-emerald-500/15 text-emerald-200',
    lexiconId: 'obc-radiative',
    isOpen: true,
  },
  flather: {
    label: 'Open: GWE + Flather Normal u/v',
    short: 'FLATHER',
    colorClass: 'border-cyan-500/50 bg-cyan-500/15 text-cyan-200',
    lexiconId: 'obc-flather',
    isOpen: true,
  },
  neumann: {
    label: 'Open: GWE + Neumann Zero-Grad',
    short: 'NEUMANN',
    colorClass: 'border-violet-500/50 bg-violet-500/15 text-violet-200',
    lexiconId: 'obc-neumann',
    isOpen: true,
  },
  periodic: {
    label: 'Periodic Wrap (Channel)',
    short: 'PERIODIC',
    colorClass: 'border-pink-500/50 bg-pink-500/15 text-pink-200',
    lexiconId: 'obc-radiative',
    isOpen: true,
  },
  inflow_geostrophic: {
    label: 'Open: Geostrophic Background Inflow',
    short: 'INFLOW',
    colorClass: 'border-teal-500/50 bg-teal-500/15 text-teal-200',
    lexiconId: 'obc-flather',
    isOpen: true,
  },
};

const TIDAL_CONSTITUENTS = [
  { label: 'M2 (12.42h)', periodSec: 44714 },
  { label: 'S2 (12.00h)', periodSec: 43200 },
  { label: 'K1 (23.93h)', periodSec: 86164 },
  { label: 'Fast Lab (30m)', periodSec: 1800 },
];

export function buildStencilLinkForSide(side: CompassSide, cfg: SideBoundaryConfig): LexiconStencilLink {
  const mask = SIDE_BIT[side];
  if (cfg.kind === 'closed_noslip' || cfg.kind === 'closed_freeslip') {
    return {
      property: side === 'east' || side === 'west' ? 'momentum_u' : 'momentum_v',
      topology: 'closed',
      boundaryMask: mask,
      wallSlip: cfg.kind === 'closed_noslip' ? 'noslip' : 'freeslip',
    };
  }
  const openBcScheme: OpenBcScheme = cfg.sponge.enabled
    ? 'sponge'
    : cfg.kind === 'flather'
      ? 'flather'
      : cfg.kind === 'neumann'
        ? 'neumann'
        : cfg.tangentialRadiation
          ? 'radiatetan'
          : 'radiative';
  return {
    property:
      openBcScheme === 'radiative' || openBcScheme === 'sponge'
        ? 'waterlevel_continuity'
        : side === 'east' || side === 'west'
          ? 'momentum_u'
          : 'momentum_v',
    topology: 'open',
    boundaryMask: mask,
    openBcScheme,
  };
}

export function buildCombinedStencilLink(scenario: ScenarioConfig): LexiconStencilLink {
  const { sides } = scenario.boundaryConditions;
  let openMask = 0;
  let closedMask = 0;
  let dominantScheme: OpenBcScheme = 'radiative';
  for (const s of ['north', 'east', 'south', 'west'] as CompassSide[]) {
    const cfg = sides[s];
    if (BOUNDARY_META[cfg.kind].isOpen) {
      openMask |= SIDE_BIT[s];
      if (cfg.kind === 'flather') dominantScheme = 'flather';
      else if (cfg.kind === 'neumann' && dominantScheme === 'radiative') dominantScheme = 'neumann';
    } else {
      closedMask |= SIDE_BIT[s];
    }
  }
  if (openMask > 0) {
    return {
      property: dominantScheme === 'flather' ? 'momentum_u' : 'waterlevel_continuity',
      topology: 'open',
      boundaryMask: openMask,
      openBcScheme: dominantScheme,
    };
  }
  return {
    property: 'momentum_u',
    topology: 'closed',
    boundaryMask: closedMask || 15,
    wallSlip: scenario.boundaryConditions.noslipWalls ? 'noslip' : 'freeslip',
  };
}

export function OpenBoundaryKit({
  scenario,
  onChangeScenario,
  onOpenLexicon,
  onOpenStencil,
}: OpenBoundaryKitProps) {
  const [selectedSide, setSelectedSide] = useState<CompassSide>('west');
  const bc = scenario.boundaryConditions;
  const activeCfg = bc.sides[selectedSide];
  const isOpen = BOUNDARY_META[activeCfg.kind].isOpen;

  const updateSide = (side: CompassSide, patch: Partial<SideBoundaryConfig>) => {
    onChangeScenario({
      ...scenario,
      boundaryConditions: {
        ...bc,
        sides: {
          ...bc.sides,
          [side]: { ...bc.sides[side], ...patch },
        },
      },
    });
  };

  const applyToAllFour = () => {
    const template: SideBoundaryConfig = {
      kind: activeCfg.kind,
      tangentialRadiation: activeCfg.tangentialRadiation,
      sponge: { ...activeCfg.sponge },
      externalEta: { ...activeCfg.externalEta },
    };
    onChangeScenario({
      ...scenario,
      boundaryConditions: {
        ...bc,
        noslipWalls: activeCfg.kind === 'closed_noslip' ? true : activeCfg.kind === 'closed_freeslip' ? false : bc.noslipWalls,
        sides: {
          north: { ...template, sponge: { ...template.sponge }, externalEta: { ...template.externalEta } },
          south: { ...template, sponge: { ...template.sponge }, externalEta: { ...template.externalEta } },
          east: { ...template, sponge: { ...template.sponge }, externalEta: { ...template.externalEta } },
          west: { ...template, sponge: { ...template.sponge }, externalEta: { ...template.externalEta } },
        },
      },
    });
  };

  const renderEdgeButton = (side: CompassSide, label: string) => {
    const cfg = bc.sides[side];
    const meta = BOUNDARY_META[cfg.kind];
    const active = selectedSide === side;
    return (
      <button
        type="button"
        onClick={() => setSelectedSide(side)}
        data-testid={`obc-side-${side}`}
        className={`flex flex-col items-center justify-center rounded-lg border px-2 py-2 text-center transition ${
          active
            ? 'border-cyan-400 bg-cyan-950/50 ring-1 ring-cyan-400/60'
            : 'border-slate-800 bg-slate-900/80 hover:border-slate-600'
        }`}
      >
        <span className="text-[10px] font-bold uppercase tracking-wider text-slate-400">{label}</span>
        <span className={`mt-1 rounded border px-1.5 py-0.5 font-mono text-[10px] font-semibold ${meta.colorClass}`}>
          {meta.short}
        </span>
        {(cfg.sponge.enabled || cfg.externalEta.enabled) && (
          <div className="mt-1 flex gap-1 font-mono text-[9px]">
            {cfg.sponge.enabled && <span className="rounded bg-purple-500/20 px-1 text-purple-300">SPG</span>}
            {cfg.externalEta.enabled && <span className="rounded bg-cyan-500/20 px-1 text-cyan-300">TIDE</span>}
          </div>
        )}
      </button>
    );
  };

  return (
    <div className="space-y-4">
      {/* Header + SHEL Secret Recipe Link */}
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div className="flex items-center gap-1.5">
          <Compass className="h-4 w-4 text-cyan-400" />
          <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
            4-Edge Open & Closed Boundary Kit
          </h3>
        </div>
        <div className="flex items-center gap-1.5">
          <button
            type="button"
            onClick={() => onOpenLexicon('secret-obc-order')}
            className="inline-flex items-center gap-1 rounded border border-amber-500/40 bg-amber-500/10 px-2 py-0.5 text-[11px] font-medium text-amber-200 hover:bg-amber-500/20"
            title="Read SHEL OBC Secret Recipe (η → refresh H_new → momentum order)"
          >
            <HelpCircle className="h-3 w-3" />
            SHEL OBC Order
          </button>
          <button
            type="button"
            onClick={() => onOpenStencil(buildCombinedStencilLink(scenario))}
            className="inline-flex items-center gap-1 rounded bg-violet-600/80 px-2 py-0.5 text-[11px] font-medium text-white hover:bg-violet-500"
          >
            Inspect 4-Side Stencil
            <ArrowUpRight className="h-3 w-3" />
          </button>
        </div>
      </div>

      {/* Visual 4-Edge Compass Grid */}
      <div className="rounded-lg border border-slate-800 bg-slate-950/70 p-3">
        <div className="mx-auto grid max-w-sm grid-cols-3 grid-rows-3 gap-2">
          <div />
          {renderEdgeButton('north', 'North (j=ny-1)')}
          <div />
          {renderEdgeButton('west', 'West (i=0)')}
          <div className="flex flex-col items-center justify-center rounded-lg border border-dashed border-slate-700 bg-slate-900/50 p-2 text-center">
            <span className="font-mono text-[10px] text-slate-400">DOMAIN</span>
            <span className="font-mono text-xs font-bold text-slate-200">
              {scenario.grid.nx}×{scenario.grid.ny}
            </span>
            <button
              type="button"
              onClick={applyToAllFour}
              className="mt-1.5 inline-flex items-center gap-1 rounded bg-slate-800 px-1.5 py-0.5 text-[10px] text-cyan-300 hover:bg-cyan-600 hover:text-white"
              title={`Copy ${selectedSide.toUpperCase()} settings to all 4 edges`}
            >
              <CopyCheck className="h-3 w-3" />
              All 4
            </button>
          </div>
          {renderEdgeButton('east', 'East (i=nx-1)')}
          <div />
          {renderEdgeButton('south', 'South (j=0)')}
          <div />
        </div>
      </div>

      {/* Selected Side Detailed Configurator */}
      <div className="space-y-3 rounded-lg border border-cyan-500/30 bg-slate-950/70 p-3">
        <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 pb-2">
          <div className="flex items-center gap-2">
            <span className="rounded bg-cyan-500/20 px-2 py-0.5 font-mono text-xs font-bold uppercase text-cyan-200">
              {selectedSide} Edge
            </span>
            <span className="font-mono text-[10px] text-slate-400">bitmask = {SIDE_BIT[selectedSide]}</span>
          </div>
          <div className="flex items-center gap-1.5">
            <button
              type="button"
              onClick={() => onOpenStencil(buildStencilLinkForSide(selectedSide, activeCfg))}
              className="inline-flex items-center gap-1 rounded border border-violet-500/50 bg-violet-500/15 px-2 py-0.5 text-[11px] font-medium text-violet-200 hover:bg-violet-500/25"
            >
              Inspect Stencil →
            </button>
            <button
              type="button"
              onClick={applyToAllFour}
              className="rounded border border-slate-700 bg-slate-800 px-2 py-0.5 text-[11px] text-slate-200 hover:bg-slate-700"
            >
              Apply to All 4 Sides
            </button>
          </div>
        </div>

        {/* Boundary Kind Selector + Lexicon '?' buttons */}
        <div className="space-y-1.5">
          <div className="flex items-center justify-between text-[11px] text-slate-400">
            <span>Boundary Condition Scheme</span>
            <div className="flex items-center gap-2">
              <button
                type="button"
                onClick={() => onOpenLexicon('obc-radiative')}
                className="text-[10px] text-emerald-300 hover:underline"
              >
                ? Radiative
              </button>
              <button
                type="button"
                onClick={() => onOpenLexicon('obc-flather')}
                className="text-[10px] text-cyan-300 hover:underline"
              >
                ? Flather
              </button>
              <button
                type="button"
                onClick={() => onOpenLexicon('obc-neumann')}
                className="text-[10px] text-violet-300 hover:underline"
              >
                ? Neumann
              </button>
            </div>
          </div>

          <div className="grid grid-cols-1 gap-1.5 sm:grid-cols-2">
            {(Object.keys(BOUNDARY_META) as BoundaryKind[]).map((kind) => {
              const meta = BOUNDARY_META[kind];
              const selected = activeCfg.kind === kind;
              return (
                <button
                  key={kind}
                  type="button"
                  onClick={() =>
                    updateSide(selectedSide, {
                      kind,
                      tangentialRadiation: kind === 'radiative' || kind === 'flather' ? activeCfg.tangentialRadiation : false,
                    })
                  }
                  className={`flex items-center justify-between rounded border px-2.5 py-1.5 text-left text-[11px] font-medium transition ${
                    selected
                      ? meta.colorClass
                      : 'border-slate-800 bg-slate-900 text-slate-300 hover:border-slate-600'
                  }`}
                >
                  <span>{meta.label}</span>
                  <span className="font-mono text-[9px] opacity-80">{meta.short}</span>
                </button>
              );
            })}
          </div>
        </div>

        {/* Open-Boundary Specific Controls */}
        {isOpen && (
          <div className="space-y-3 border-t border-slate-800 pt-2.5">
            {/* Tangential Radiation */}
            <label className="flex cursor-pointer items-center justify-between text-xs text-slate-200">
              <span>
                Tangential Radiation (<code className="font-mono text-cyan-300">radiatetan</code>)
              </span>
              <input
                type="checkbox"
                checked={activeCfg.tangentialRadiation}
                onChange={(e) => updateSide(selectedSide, { tangentialRadiation: e.target.checked })}
                className="h-4 w-4 accent-cyan-400"
              />
            </label>

            {/* Sponge Layer */}
            <div className="rounded border border-slate-800 bg-slate-900/60 p-2.5 space-y-2">
              <div className="flex items-center justify-between">
                <label className="flex cursor-pointer items-center gap-2 text-xs font-medium text-purple-200">
                  <input
                    type="checkbox"
                    checked={activeCfg.sponge.enabled}
                    onChange={(e) =>
                      updateSide(selectedSide, {
                        sponge: { ...activeCfg.sponge, enabled: e.target.checked },
                      })
                    }
                    className="h-3.5 w-3.5 accent-purple-400"
                  />
                  Sponge Relaxation Zone
                </label>
                <button
                  type="button"
                  onClick={() => onOpenLexicon('obc-sponge')}
                  className="rounded p-0.5 text-slate-400 hover:text-purple-300"
                  title="Open Sponge Layer in Lexicon"
                >
                  <HelpCircle className="h-3.5 w-3.5" />
                </button>
              </div>
              {activeCfg.sponge.enabled && (
                <div className="grid grid-cols-2 gap-2">
                  <label className="block space-y-1 text-[11px] text-slate-300">
                    <div className="flex justify-between">
                      <span>Width</span>
                      <span className="font-mono text-purple-300">{activeCfg.sponge.widthCells} cells</span>
                    </div>
                    <input
                      type="range"
                      min={2}
                      max={16}
                      step={1}
                      value={activeCfg.sponge.widthCells}
                      onChange={(e) =>
                        updateSide(selectedSide, {
                          sponge: { ...activeCfg.sponge, widthCells: Number(e.target.value) },
                        })
                      }
                      className="w-full accent-purple-400"
                    />
                  </label>
                  <label className="block space-y-1 text-[11px] text-slate-300">
                    <div className="flex justify-between">
                      <span>Damping γ</span>
                      <span className="font-mono text-purple-300">{activeCfg.sponge.gamma.toFixed(3)}</span>
                    </div>
                    <input
                      type="range"
                      min={0.005}
                      max={0.25}
                      step={0.005}
                      value={activeCfg.sponge.gamma}
                      onChange={(e) =>
                        updateSide(selectedSide, {
                          sponge: { ...activeCfg.sponge, gamma: Number(e.target.value) },
                        })
                      }
                      className="w-full accent-purple-400"
                    />
                  </label>
                </div>
              )}
            </div>

            {/* External Tidal Forcing η_ext(t) */}
            <div className="rounded border border-slate-800 bg-slate-900/60 p-2.5 space-y-2">
              <label className="flex cursor-pointer items-center gap-2 text-xs font-medium text-cyan-200">
                <input
                  type="checkbox"
                  checked={activeCfg.externalEta.enabled}
                  onChange={(e) =>
                    updateSide(selectedSide, {
                      externalEta: { ...activeCfg.externalEta, enabled: e.target.checked },
                    })
                  }
                  className="h-3.5 w-3.5 accent-cyan-400"
                />
                <Waves className="h-3.5 w-3.5 text-cyan-400" />
                External Tidal Forcing η_ext(t) = A sin(2πt/T + φ)
              </label>

              {activeCfg.externalEta.enabled && (
                <div className="space-y-2">
                  <div className="flex flex-wrap gap-1">
                    {TIDAL_CONSTITUENTS.map((tc) => (
                      <button
                        key={tc.label}
                        type="button"
                        onClick={() =>
                          updateSide(selectedSide, {
                            externalEta: { ...activeCfg.externalEta, periodSec: tc.periodSec },
                          })
                        }
                        className={`rounded border px-1.5 py-0.5 font-mono text-[10px] ${
                          activeCfg.externalEta.periodSec === tc.periodSec
                            ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                            : 'border-slate-700 bg-slate-950 text-slate-400 hover:text-white'
                        }`}
                      >
                        {tc.label}
                      </button>
                    ))}
                  </div>
                  <div className="grid grid-cols-3 gap-2 text-[11px]">
                    <label className="space-y-1">
                      <span className="text-[10px] text-slate-400">Amplitude (m)</span>
                      <input
                        type="number"
                        step={0.1}
                        min={0}
                        max={10}
                        value={activeCfg.externalEta.amplitude}
                        onChange={(e) =>
                          updateSide(selectedSide, {
                            externalEta: { ...activeCfg.externalEta, amplitude: Math.max(0, Number(e.target.value)) },
                          })
                        }
                        className="w-full rounded border border-slate-700 bg-slate-950 px-2 py-1 font-mono text-xs text-slate-100"
                      />
                    </label>
                    <label className="space-y-1">
                      <span className="text-[10px] text-slate-400">Period T (s)</span>
                      <input
                        type="number"
                        step={100}
                        min={60}
                        value={activeCfg.externalEta.periodSec}
                        onChange={(e) =>
                          updateSide(selectedSide, {
                            externalEta: { ...activeCfg.externalEta, periodSec: Math.max(60, Number(e.target.value)) },
                          })
                        }
                        className="w-full rounded border border-slate-700 bg-slate-950 px-2 py-1 font-mono text-xs text-slate-100"
                      />
                    </label>
                    <label className="space-y-1">
                      <span className="text-[10px] text-slate-400">Phase φ (rad)</span>
                      <input
                        type="number"
                        step={0.1}
                        value={activeCfg.externalEta.phaseRad}
                        onChange={(e) =>
                          updateSide(selectedSide, {
                            externalEta: { ...activeCfg.externalEta, phaseRad: Number(e.target.value) },
                          })
                        }
                        className="w-full rounded border border-slate-700 bg-slate-950 px-2 py-1 font-mono text-xs text-slate-100"
                      />
                    </label>
                  </div>
                </div>
              )}
            </div>
          </div>
        )}
      </div>

      {/* Global Open Boundary Numerics Mode */}
      <div className="flex flex-wrap items-center justify-between gap-2 rounded-lg border border-slate-800 bg-slate-950/60 px-3 py-2 text-xs">
        <label className="flex items-center gap-2 text-slate-300">
          <span>OBC Numerics:</span>
          <select
            value={bc.openBoundaryNumerics}
            onChange={(e) =>
              onChangeScenario({
                ...scenario,
                boundaryConditions: {
                  ...bc,
                  openBoundaryNumerics: e.target.value as OpenBoundaryNumerics,
                },
              })
            }
            className="rounded border border-slate-700 bg-slate-900 px-2 py-0.5 text-xs text-slate-100"
          >
            <option value="matlab">Canonical SHEL MATLAB (eta → H_new → u)</option>
            <option value="legacy">Legacy Python</option>
          </select>
        </label>

        <label className="flex cursor-pointer items-center gap-2 text-slate-300">
          <input
            type="checkbox"
            checked={bc.noslipWalls}
            onChange={(e) =>
              onChangeScenario({
                ...scenario,
                boundaryConditions: { ...bc, noslipWalls: e.target.checked },
              })
            }
            className="h-3.5 w-3.5 accent-amber-400"
          />
          <span>No-slip interior land walls</span>
        </label>
      </div>

      {/* Track 5 Extended WBB OBC Diagnostic & Prognostic Sponge γ* Tuner */}
      <WbbObcTunerPanel
        scenario={scenario}
        onChangeScenario={onChangeScenario}
        onOpenLexicon={onOpenLexicon}
      />
    </div>
  );
}
