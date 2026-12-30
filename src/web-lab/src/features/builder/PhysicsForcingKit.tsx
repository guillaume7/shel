import { INTEGRATOR_LABELS } from '../../contracts/scenario';
import { useRef, useState } from 'react';
import { Clock, Globe2, Grid3X3, HelpCircle, Layers, Sliders, Wind } from 'lucide-react';
import type {
  AdvectionScheme,
  BottomFrictionScheme,
  CoriolisMode,
  IntegratorKind,
  ScenarioConfig,
  ViscosityScheme,
  WindScheme,
} from '../../contracts';
import { FvSolverControlsCard } from '../fv-controls';
import { CflGuardBanner } from './CflGuardBanner';
import {
  computeWindStress,
  coriolisFromLatitude,
  latitudeFromF0,
  windFromSpeedAngle,
  windToSpeedAngle,
  type StabilityMetrics,
} from './physics';

export interface PhysicsForcingKitProps {
  scenario: ScenarioConfig;
  metrics: StabilityMetrics;
  onChangeScenario: (next: ScenarioConfig) => void;
  onOpenLexicon: (entryId: string) => void;
}

export function PhysicsForcingKit({
  scenario,
  metrics,
  onChangeScenario,
  onOpenLexicon,
}: PhysicsForcingKitProps) {
  const { grid, time, physics } = scenario;
  const { coriolis, viscosity, advection, bottomFriction, wind } = physics;

  const updateGrid = (patch: Partial<ScenarioConfig['grid']>) => {
    const nextGrid = { ...grid, ...patch };
    const sizeChanged = nextGrid.nx !== grid.nx || nextGrid.ny !== grid.ny;
    onChangeScenario({
      ...scenario,
      grid: nextGrid,
      ...(sizeChanged
        ? {
            bathymetry: {
              ...scenario.bathymetry,
              preset: scenario.bathymetry.preset === 'custom' ? 'flat' : scenario.bathymetry.preset,
              customDepth: undefined,
            },
            initialElevation: {
              ...scenario.initialElevation,
              preset: scenario.initialElevation.preset === 'custom' ? 'flat' : scenario.initialElevation.preset,
              customEta: undefined,
            },
            tracer: {
              ...scenario.tracer,
              initPreset: scenario.tracer.initPreset === 'custom' ? 'cylinder' : scenario.tracer.initPreset,
              customTracer: undefined,
            },
          }
        : {}),
    });
  };

  const updateTime = (patch: Partial<ScenarioConfig['time']>) => {
    onChangeScenario({ ...scenario, time: { ...time, ...patch } });
  };

  const updatePhysics = (patch: Partial<ScenarioConfig['physics']>) => {
    onChangeScenario({ ...scenario, physics: { ...physics, ...patch } });
  };

  const latDeg = coriolis.latitudeDeg ?? latitudeFromF0(coriolis.f0);

  const handleLatitudeChange = (newLat: number) => {
    const { f0, beta } = coriolisFromLatitude(newLat);
    updatePhysics({
      coriolis: {
        ...coriolis,
        latitudeDeg: Number(newLat.toFixed(1)),
        f0,
        beta: coriolis.mode === 'beta_plane' ? beta : 0,
      },
    });
  };

  const handleCoriolisMode = (mode: CoriolisMode) => {
    const { beta } = coriolisFromLatitude(latDeg);
    updatePhysics({
      coriolis: {
        ...coriolis,
        mode,
        beta: mode === 'beta_plane' ? beta : 0,
      },
    });
  };

  const windStress = computeWindStress(wind.uWind, wind.vWind, wind.rhoAir, wind.scheme);
  const windPolar = windToSpeedAngle(wind.uWind, wind.vWind);

  return (
    <div className="space-y-4">
      <CflGuardBanner
        metrics={metrics}
        dt={time.dt}
        onApplySafeDt={(safeDt) => updateTime({ dt: safeDt })}
        onOpenLexicon={onOpenLexicon}
      />

      {/* 1. Grid & Time Stepping */}
      <section className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-1.5">
            <Grid3X3 className="h-4 w-4 text-cyan-400" />
            <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Grid Resolution & Time Integration
            </h3>
          </div>
          <button
            type="button"
            onClick={() => onOpenLexicon('algo-asselin')}
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
            title="Open Leapfrog + Robert-Asselin time stepping in Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>

        <div className="grid grid-cols-2 gap-2 sm:grid-cols-4">
          <NumericField
            label="nx (West-East)"
            value={grid.nx}
            min={1}
            max={512}
            step={1}
            onChange={(v) => updateGrid({ nx: Math.max(1, Math.min(512, Math.round(v))) })}
          />
          <NumericField
            label="ny (South-North)"
            value={grid.ny}
            min={1}
            max={512}
            step={1}
            onChange={(v) => updateGrid({ ny: Math.max(1, Math.min(512, Math.round(v))) })}
          />
          <NumericField
            label="Δx (m)"
            value={grid.dx}
            min={1}
            max={100000}
            step={10}
            onChange={(v) => updateGrid({ dx: Math.max(1, v) })}
          />
          <NumericField
            label="Δy (m)"
            value={grid.dy}
            min={1}
            max={100000}
            step={10}
            onChange={(v) => updateGrid({ dy: Math.max(1, v) })}
          />
        </div>

        <div className="grid grid-cols-2 gap-2 sm:grid-cols-4">
          <NumericField
            label="Δt (s)"
            value={time.dt}
            min={0.01}
            max={3600}
            step={0.5}
            onChange={(v) => updateTime({ dt: Math.max(0.01, v) })}
          />
          <NumericField
            label="Total Steps"
            value={time.numSteps}
            min={10}
            max={50000}
            step={50}
            onChange={(v) => updateTime({ numSteps: Math.max(10, Math.round(v)) })}
          />
          <NumericField
            label="Asselin ν_A"
            value={time.asselinNu}
            min={0}
            max={0.4}
            step={0.01}
            onChange={(v) => updateTime({ asselinNu: Math.max(0, Math.min(0.4, v)) })}
          />
          <label className="block space-y-1">
            <span className="flex items-center gap-1 text-[10px] text-slate-400">
              <Clock className="h-3 w-3" />
              Integrator
            </span>
            <select
              value={time.integrator}
              onChange={(e) => updateTime({ integrator: e.target.value as IntegratorKind })}
              className="w-full rounded border border-slate-700 bg-slate-900 px-2 py-1 text-xs text-slate-100"
            >
              {Object.entries(INTEGRATOR_LABELS).map(([value, label]) => (
                <option key={value} value={value}>{label}</option>
              ))}
            </select>
          </label>
        </div>

        <div className="flex flex-wrap items-center justify-between gap-2 border-t border-slate-800/80 pt-2 font-mono text-[11px] text-slate-400">
          <span>
            Domain: <strong className="text-slate-200">{((grid.nx * grid.dx) / 1000).toFixed(2)}</strong> ×{' '}
            <strong className="text-slate-200">{((grid.ny * grid.dy) / 1000).toFixed(2)}</strong> km
          </span>
          <span>
            Sim Duration:{' '}
            <strong className="text-cyan-300">{((time.dt * time.numSteps) / 3600).toFixed(2)} h</strong> (
            {(time.dt * time.numSteps).toFixed(0)} s)
          </span>
        </div>
      </section>

      {/* 2. Gravity, Density & Coriolis Builder */}
      <section className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-1.5">
            <Globe2 className="h-4 w-4 text-indigo-400" />
            <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Gravity, Density & Coriolis Builder
            </h3>
          </div>
          <button
            type="button"
            onClick={() => onOpenLexicon('var-f')}
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
            title="Open Coriolis parameter f0 & beta-plane in Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>

        <div className="grid grid-cols-2 gap-2">
          <NumericField
            label="Gravity g (m/s²)"
            value={physics.gravity}
            min={0.1}
            max={25}
            step={0.01}
            onChange={(v) => updatePhysics({ gravity: Math.max(0.1, v) })}
          />
          <NumericField
            label="Water Density ρ₀ (kg/m³)"
            value={physics.rho0}
            min={950}
            max={1100}
            step={1}
            onChange={(v) => updatePhysics({ rho0: Math.max(900, v) })}
          />
        </div>

        <div className="rounded border border-slate-800 bg-slate-900/60 p-2.5 space-y-2.5">
          <div className="flex flex-wrap items-center justify-between gap-2">
            <label className="flex cursor-pointer items-center gap-2 text-xs font-medium text-slate-200">
              <input
                type="checkbox"
                checked={coriolis.enabled}
                onChange={(e) => updatePhysics({ coriolis: { ...coriolis, enabled: e.target.checked } })}
                className="h-4 w-4 rounded accent-indigo-400"
              />
              Enable Earth Rotation (Coriolis)
            </label>

            {coriolis.enabled && (
              <div className="inline-flex rounded border border-slate-700 bg-slate-950 p-0.5 text-[11px]">
                {(['f_plane', 'beta_plane'] as const).map((m) => (
                  <button
                    key={m}
                    type="button"
                    onClick={() => handleCoriolisMode(m)}
                    className={`rounded px-2 py-0.5 font-medium transition ${
                      coriolis.mode === m ? 'bg-indigo-600 text-white' : 'text-slate-400 hover:text-white'
                    }`}
                  >
                    {m === 'f_plane' ? 'f-plane' : 'β-plane'}
                  </button>
                ))}
              </div>
            )}
          </div>

          {coriolis.enabled && (
            <>
              <label className="block space-y-1">
                <div className="flex items-center justify-between text-[11px]">
                  <span className="text-slate-300">Latitude φ (South −90° to North +90°)</span>
                  <span className="font-mono text-indigo-300">
                    {latDeg >= 0 ? `${latDeg.toFixed(1)}° N` : `${Math.abs(latDeg).toFixed(1)}° S`}
                  </span>
                </div>
                <input
                  type="range"
                  min={-90}
                  max={90}
                  step={0.5}
                  value={latDeg}
                  onChange={(e) => handleLatitudeChange(Number(e.target.value))}
                  className="w-full accent-indigo-400"
                />
              </label>

              <div className="grid grid-cols-2 gap-2">
                <NumericField
                  label="f₀ (1/s)"
                  value={Number(coriolis.f0.toExponential(4))}
                  step={1e-5}
                  onChange={(v) =>
                    updatePhysics({
                      coriolis: { ...coriolis, f0: v, latitudeDeg: Number(latitudeFromF0(v).toFixed(1)) },
                    })
                  }
                />
                <NumericField
                  label="β (1/(m·s))"
                  value={Number(coriolis.beta.toExponential(4))}
                  step={1e-12}
                  disabled={coriolis.mode === 'f_plane'}
                  onChange={(v) => updatePhysics({ coriolis: { ...coriolis, beta: v } })}
                />
              </div>

              {metrics.inertialPeriodHours !== null && (
                <div className="flex items-center justify-between font-mono text-[10px] text-slate-400">
                  <span>Inertial period T_f = 2π/|f₀|</span>
                  <span className="text-indigo-300">{metrics.inertialPeriodHours.toFixed(2)} h</span>
                </div>
              )}
            </>
          )}
        </div>
      </section>

      {/* 3. Viscosity, Advection & Bottom Friction */}
      <section className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-1.5">
            <Sliders className="h-4 w-4 text-emerald-400" />
            <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Momentum Operators & Bottom Drag
            </h3>
          </div>
          <button
            type="button"
            onClick={() => onOpenLexicon('eq-momentum')}
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
            title="Open momentum equations & operators in Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>

        <div className="grid grid-cols-1 gap-2 sm:grid-cols-2">
          {/* Viscosity */}
          <div className="rounded border border-slate-800 bg-slate-900/60 p-2.5 space-y-2">
            <label className="flex cursor-pointer items-center gap-2 text-xs font-medium text-slate-200">
              <input
                type="checkbox"
                checked={viscosity.enabled}
                onChange={(e) => updatePhysics({ viscosity: { ...viscosity, enabled: e.target.checked } })}
                className="h-3.5 w-3.5 accent-emerald-400"
              />
              Horizontal Viscosity ν
            </label>
            {viscosity.enabled && (
              <>
                <NumericField
                  label="Viscosity ν (m²/s)"
                  value={viscosity.nu}
                  min={0}
                  max={50000}
                  step={5}
                  onChange={(v) => updatePhysics({ viscosity: { ...viscosity, nu: Math.max(0, v) } })}
                />
                <select
                  value={viscosity.scheme}
                  onChange={(e) =>
                    updatePhysics({ viscosity: { ...viscosity, scheme: e.target.value as ViscosityScheme } })
                  }
                  className="w-full rounded border border-slate-700 bg-slate-950 px-2 py-1 text-[11px] text-slate-200"
                >
                  <option value="laplacian_matlab">Laplacian (SHEL MATLAB)</option>
                  <option value="biharmonic">Biharmonic (−∇⁴)</option>
                </select>
                <div className="flex items-center justify-between gap-1 pt-0.5">
                  <label className="flex cursor-pointer items-center gap-2 text-[11px] text-slate-300">
                    <input
                      type="checkbox"
                      checked={Boolean(viscosity.noslipWallStress)}
                      onChange={(e) =>
                        updatePhysics({
                          viscosity: { ...viscosity, noslipWallStress: e.target.checked },
                        })
                      }
                      className="h-3 w-3 accent-cyan-400"
                    />
                    <span>No-slip wall shear stress (island wakes)</span>
                  </label>
                  <button
                    type="button"
                    onClick={() => onOpenLexicon('recipe-noslip-wall-shear')}
                    className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
                    title="Inspect Secret Recipe #6: True No-Slip Wall Shear Stress"
                  >
                    <HelpCircle className="h-3 w-3" />
                  </button>
                </div>
              </>
            )}
          </div>

          {/* Advection */}
          <div className="rounded border border-slate-800 bg-slate-900/60 p-2.5 space-y-2">
            <label className="flex cursor-pointer items-center gap-2 text-xs font-medium text-slate-200">
              <input
                type="checkbox"
                checked={advection.enabled}
                onChange={(e) => updatePhysics({ advection: { ...advection, enabled: e.target.checked } })}
                className="h-3.5 w-3.5 accent-emerald-400"
              />
              Nonlinear Advection
            </label>
            {advection.enabled && (
              <select
                value={advection.scheme}
                onChange={(e) =>
                  updatePhysics({ advection: { ...advection, scheme: e.target.value as AdvectionScheme } })
                }
                className="w-full rounded border border-slate-700 bg-slate-950 px-2 py-1 text-[11px] text-slate-200"
              >
                <option value="centered_flux_matlab">Centered Flux (SHEL MATLAB)</option>
                <option value="upwind_first">1st-Order Upwind (1D)</option>
                <option value="muscl">2nd-Order MUSCL-TVD (1D)</option>
                <option value="beckers_u3">3rd-Order Beckers U3 (1D)</option>
                <option value="beckers_u5">5th-Order Beckers U5 / 2.5D Cor4 (1D)</option>
                <option value="u1_2d">U1-2D: Corner-Transport Upwind (CTU)</option>
                <option value="muscl_2d">MUSCL-2D: Planar MC + 2-pt GL</option>
                <option value="u3_2d">U3-2D: 3-Row Deconv + 2-pt GL</option>
                <option value="u5_2d">U5-2D: 5×5 Tensor Deconv + 3-pt GL</option>
              </select>
            )}
            <div className="flex items-center justify-between gap-1 border-t border-slate-800/80 pt-1.5">
              <label className="flex cursor-pointer items-center gap-2 text-[11px] text-slate-300">
                <input
                  type="checkbox"
                  checked={Boolean(physics.boussinesqDispersion)}
                  onChange={(e) => updatePhysics({ boussinesqDispersion: e.target.checked })}
                  className="h-3 w-3 accent-amber-400"
                />
                <span>Boussinesq dispersion (KdV solitons)</span>
              </label>
              <button
                type="button"
                onClick={() => onOpenLexicon('algo-boussinesq-dispersion')}
                className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
                title="Inspect Peregrine (1967) Boussinesq Dispersion & KdV Solitary Waves in Lexicon"
              >
                <HelpCircle className="h-3 w-3" />
              </button>
            </div>
          </div>
        </div>

        {/* Bottom Friction */}
        <div className="rounded border border-slate-800 bg-slate-900/60 p-2.5 space-y-2">
          <div className="flex items-center justify-between gap-2">
            <span className="text-xs font-medium text-slate-200">Bottom Friction Scheme</span>
            <select
              value={bottomFriction.scheme}
              onChange={(e) =>
                updatePhysics({
                  bottomFriction: { ...bottomFriction, scheme: e.target.value as BottomFrictionScheme },
                })
              }
              className="rounded border border-slate-700 bg-slate-950 px-2 py-1 text-[11px] text-slate-200"
            >
              <option value="none">None (Inviscid Bed)</option>
              <option value="linear">Linear Rayleigh Drag (r)</option>
              <option value="loglaw_matlab">Log-Law Quadratic (SHEL MATLAB)</option>
            </select>
          </div>
          {bottomFriction.scheme === 'linear' && (
            <NumericField
              label="Linear Drag r (1/s)"
              value={bottomFriction.linearDragR}
              min={0}
              max={0.1}
              step={1e-4}
              onChange={(v) =>
                updatePhysics({ bottomFriction: { ...bottomFriction, linearDragR: Math.max(0, v) } })
              }
            />
          )}
          {bottomFriction.scheme === 'loglaw_matlab' && (
            <div className="grid grid-cols-2 gap-2">
              <NumericField
                label="Roughness l_b (m)"
                value={bottomFriction.roughnessLb}
                min={0.0001}
                max={0.5}
                step={0.005}
                onChange={(v) =>
                  updatePhysics({ bottomFriction: { ...bottomFriction, roughnessLb: Math.max(1e-4, v) } })
                }
              />
              <NumericField
                label="von Kármán κ"
                value={bottomFriction.karman}
                min={0.1}
                max={1}
                step={0.01}
                onChange={(v) =>
                  updatePhysics({ bottomFriction: { ...bottomFriction, karman: Math.max(0.1, v) } })
                }
              />
            </div>
          )}
        </div>
      </section>

      {/* 3b. 3D Hydrostatic Baroclinic Numerics (Beckers Vandermonde & Kronecker Coriolis) */}
      {scenario.stage2?.enabled && (() => {
        const s2 = scenario.stage2;
        const advOrder = (s2.advectionOrder3d ?? 3) as 1 | 2 | 3 | 5;
        const corOrder = (s2.coriolisOrder3d ?? 2) as 2 | 4;
        const updateStage2 = (patch: Partial<NonNullable<ScenarioConfig['stage2']>>) => {
          onChangeScenario({
            ...scenario,
            stage2: {
              ...s2,
              ...patch,
            },
          });
        };
        const orderMeta: Record<1 | 2 | 3 | 5, { short: string; detail: string }> = {
          1: {
            short: 'n=1 Upwind',
            detail: '1st-order Donor-Cell Upwind (diffusive baseline, 1-cell stencil)',
          },
          2: {
            short: 'n=2 MC-TVD',
            detail: '2nd-order MUSCL-TVD (Monotonized Central limiter + SSP-RK3)',
          },
          3: {
            short: 'n=3 U3 / Koren',
            detail: '3rd-order Beckers Vandermonde U3 (momentum, C4 + biharmonic) + Koren DST3FL (T/S) + SSP-RK3',
          },
          5: {
            short: 'n=5 U5 / MP5',
            detail: '5th-order Beckers Vandermonde U5 (momentum, C6 + 6th-order hyper-dissipation) + Suresh–Huynh MP5 (T/S) + SSP-RK3',
          },
        };
        return (
          <section
            data-shel-handle="builder.stage2-numerics"
            className="space-y-3 rounded-lg border border-cyan-500/35 bg-cyan-950/15 p-3"
          >
            <div className="flex items-center justify-between gap-2">
              <div className="flex items-center gap-1.5">
                <Layers className="h-4 w-4 text-cyan-400" />
                <h3 className="text-xs font-semibold uppercase tracking-wider text-cyan-200">
                  3D Hydrostatic Numerics (Beckers Vandermonde)
                </h3>
              </div>
              <div className="flex items-center gap-1.5">
                <span className="rounded bg-cyan-500/15 px-1.5 py-0.5 font-mono text-[10px] text-cyan-300">
                  CSR 3D · nz={s2.verticalGrid?.nz ?? 20}
                </span>
                <button
                  type="button"
                  onClick={() => onOpenLexicon('algo-beckers-vandermonde')}
                  className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
                  title="Open Beckers n-th Order Vandermonde & Kronecker Coriolis in Lexicon"
                >
                  <HelpCircle className="h-3.5 w-3.5" />
                </button>
              </div>
            </div>

            {/* Advection Order Toggle */}
            <div className="space-y-1.5">
              <div className="flex items-center justify-between text-[11px]">
                <span className="font-medium text-slate-200">3D Advection Order (Unsplit SSP-RK3)</span>
                <span className="font-mono text-[10px] text-cyan-300">order = {advOrder}</span>
              </div>
              <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-4">
                {([1, 2, 3, 5] as const).map((ord) => {
                  const active = advOrder === ord;
                  return (
                    <button
                      key={ord}
                      type="button"
                      data-shel-handle={`builder.advection-order-${ord}`}
                      onClick={() => updateStage2({ advectionOrder3d: ord })}
                      className={`rounded-md border px-2 py-1.5 text-[11px] font-medium transition ${
                        active
                          ? 'border-cyan-400 bg-cyan-500/25 text-white shadow-sm'
                          : 'border-slate-700 bg-slate-900/80 text-slate-400 hover:border-slate-600 hover:text-slate-200'
                      }`}
                    >
                      {orderMeta[ord].short}
                    </button>
                  );
                })}
              </div>
              <p className="text-[10px] leading-relaxed text-slate-400">
                {orderMeta[advOrder].detail}
              </p>
            </div>

            {/* Coriolis Order Toggle */}
            <div className="space-y-1.5">
              <div className="flex items-center justify-between text-[11px]">
                <span className="font-medium text-slate-200">3D C-Grid Coriolis Stencil</span>
                <span className="font-mono text-[10px] text-indigo-300">
                  {corOrder === 4 ? 'I_x^(4) ⊗ I_y^(4) (16-pt)' : 'I_x^(2) ⊗ I_y^(2) (4-pt)'}
                </span>
              </div>
              <div className="grid grid-cols-2 gap-1.5">
                {([2, 4] as const).map((ord) => {
                  const active = corOrder === ord;
                  return (
                    <button
                      key={ord}
                      type="button"
                      data-shel-handle={`builder.coriolis-order-${ord}`}
                      onClick={() => updateStage2({ coriolisOrder3d: ord })}
                      className={`rounded-md border px-2.5 py-1.5 text-[11px] font-medium transition ${
                        active
                          ? 'border-indigo-400 bg-indigo-500/25 text-white shadow-sm'
                          : 'border-slate-700 bg-slate-900/80 text-slate-400 hover:border-slate-600 hover:text-slate-200'
                      }`}
                    >
                      {ord === 2 ? '2nd-Order Bilinear (4-pt)' : '4th-Order Kronecker Skew-Sym (16-pt)'}
                    </button>
                  );
                })}
              </div>
            </div>

            {/* Non-Hydrostatic 3D/2DV Poisson Pressure Projection Toggle */}
            <div className="space-y-1.5 border-t border-cyan-500/20 pt-2">
              <div className="flex items-center justify-between text-[11px]">
                <span className="font-medium text-slate-200">Vertical Pressure Closure</span>
                <span className="font-mono text-[10px] text-amber-300">
                  {s2.nonHydrostatic ? 'Full Non-Hydrostatic (Line-PCG q)' : 'Hydrostatic (∂p/∂z = −ρg)'}
                </span>
              </div>
              <div className="grid grid-cols-2 gap-1.5">
                <button
                  type="button"
                  data-shel-handle="builder.stage2-hydrostatic"
                  onClick={() => updateStage2({ nonHydrostatic: false })}
                  className={`rounded-md border px-2.5 py-1.5 text-[11px] font-medium transition ${
                    !s2.nonHydrostatic
                      ? 'border-cyan-400 bg-cyan-500/25 text-white shadow-sm'
                      : 'border-slate-700 bg-slate-900/80 text-slate-400 hover:border-slate-600 hover:text-slate-200'
                  }`}
                >
                  Hydrostatic (Diagnostic w)
                </button>
                <button
                  type="button"
                  data-shel-handle="builder.stage2-nonhydrostatic"
                  onClick={() => updateStage2({ nonHydrostatic: true })}
                  className={`rounded-md border px-2.5 py-1.5 text-[11px] font-medium transition ${
                    s2.nonHydrostatic
                      ? 'border-amber-400 bg-amber-500/25 text-white shadow-sm'
                      : 'border-slate-700 bg-slate-900/80 text-slate-400 hover:border-slate-600 hover:text-slate-200'
                  }`}
                >
                  Full Non-Hydrostatic (3D Poisson q)
                </button>
              </div>
              <p className="text-[10px] leading-relaxed text-slate-400">
                {s2.nonHydrostatic
                  ? 'Prognostic vertical momentum w* + Line-PCG 3D Poisson projection q (Marshall et al. 1997) resolving overturning Kelvin–Helmholtz billows & breaking internal waves.'
                  : 'Classical hydrostatic approximation (Dw/Dt = 0); toggle Non-Hydrostatic ON for fine-aspect-ratio (Δx ~ Δz) overturning plumes and billows.'}
              </p>
            </div>

            {/* 3D Baroclinic Surface Lid Mode (Free Surface vs. Rigid Lid) */}
            <div className="space-y-1.5 border-t border-cyan-500/20 pt-2">
              <div className="flex items-center justify-between text-[11px]">
                <span className="font-medium text-slate-200">3D Surface Lid Mode</span>
                <span className="font-mono text-[10px] text-emerald-300">
                  {s2.barotropicCoupling === false
                    ? 'Rigid Lid (∂η/∂t = 0, 2D div-free projection)'
                    : 'Free Surface (Coupled 2D/3D barotropic)'}
                </span>
              </div>
              <div className="grid grid-cols-2 gap-1.5">
                <button
                  type="button"
                  data-shel-handle="builder.stage2-rigid-lid-off"
                  onClick={() => updateStage2({ barotropicCoupling: true })}
                  className={`rounded-md border px-2.5 py-1.5 text-[11px] font-medium transition ${
                    s2.barotropicCoupling !== false
                      ? 'border-cyan-400 bg-cyan-500/25 text-white shadow-sm'
                      : 'border-slate-700 bg-slate-900/80 text-slate-400 hover:border-slate-600 hover:text-slate-200'
                  }`}
                >
                  Free Surface (Coupled)
                </button>
                <button
                  type="button"
                  data-shel-handle="builder.stage2-rigid-lid-on"
                  onClick={() => updateStage2({ barotropicCoupling: false })}
                  className={`rounded-md border px-2.5 py-1.5 text-[11px] font-medium transition ${
                    s2.barotropicCoupling === false
                      ? 'border-emerald-400 bg-emerald-500/25 text-white shadow-sm'
                      : 'border-slate-700 bg-slate-900/80 text-slate-400 hover:border-slate-600 hover:text-slate-200'
                  }`}
                >
                  Rigid Lid (Rotating-Tank)
                </button>
              </div>
              <p className="text-[10px] leading-relaxed text-slate-400">
                {s2.barotropicCoupling === false
                  ? 'Rigid-lid Boussinesq mode (barotropicCoupling = false): removes fast external gravity waves via 2D divergence-free transport projection, ideal for baroclinic vortices (Tartinville 1998, Verzicco 1997, Mahdinia 2017).'
                  : 'Coupled free-surface mode (barotropicCoupling = true): evolves 2D surface elevation η(x, y, t) alongside 3D baroclinic currents for tides, storm surges, and internal tides.'}
              </p>
            </div>

            {/* 3D Momentum Advection & Explicit Diffusion Knobs */}
            <div className="grid grid-cols-1 gap-2 border-t border-cyan-500/20 pt-2 sm:grid-cols-3">
              <label className="flex cursor-pointer items-center gap-2 rounded border border-slate-800 bg-slate-900/60 px-2.5 py-1.5 text-[11px] text-slate-200">
                <input
                  type="checkbox"
                  checked={s2.momentumAdvection3d !== false}
                  onChange={(e) => updateStage2({ momentumAdvection3d: e.target.checked })}
                  className="h-3.5 w-3.5 accent-cyan-400"
                />
                <span>3D Momentum Adv.</span>
              </label>
              <NumericField
                label="3D Horiz. ν_h (m²/s)"
                value={s2.horizontalViscosityNu ?? 0}
                min={0}
                max={1000}
                step={0.5}
                onChange={(v) => updateStage2({ horizontalViscosityNu: Math.max(0, v) })}
              />
              {s2.baroclinic3D?.enabled && (
                <NumericField
                  label="3D Tracer K_h (m²/s)"
                  value={s2.baroclinic3D.horizontalDiffusivityK ?? 0}
                  min={0}
                  max={1000}
                  step={0.5}
                  onChange={(v) =>
                    updateStage2({
                      baroclinic3D: {
                        ...s2.baroclinic3D!,
                        horizontalDiffusivityK: Math.max(0, v),
                      },
                    })
                  }
                />
              )}
            </div>
          </section>
        );
      })()}

      {/* 4. Interactive Wind-Rose Vector Dial */}
      <section className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex items-center justify-between">
          <label className="flex cursor-pointer items-center gap-2">
            <input
              type="checkbox"
              checked={wind.enabled}
              onChange={(e) => updatePhysics({ wind: { ...wind, enabled: e.target.checked } })}
              className="h-4 w-4 rounded accent-cyan-400"
            />
            <Wind className="h-4 w-4 text-cyan-400" />
            <span className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Surface Wind Forcing <span className="font-mono text-cyan-300">(u_w, v_w)</span>
            </span>
          </label>
          <select
            value={wind.scheme}
            disabled={!wind.enabled}
            onChange={(e) => updatePhysics({ wind: { ...wind, scheme: e.target.value as WindScheme } })}
            className="rounded border border-slate-700 bg-slate-900 px-2 py-0.5 text-[11px] text-slate-200 disabled:opacity-50"
          >
            <option value="matlab_piecewise">SHEL Piecewise C_d(|U|)</option>
            <option value="constant_cd">Constant C_d (1.3×10⁻³)</option>
          </select>
        </div>

        {wind.enabled && (
          <div className="flex flex-col items-center gap-3 sm:flex-row">
            <WindRoseDial
              uWind={wind.uWind}
              vWind={wind.vWind}
              onChange={(uWind, vWind) => updatePhysics({ wind: { ...wind, uWind, vWind } })}
            />
            <div className="flex-1 space-y-2 w-full">
              <div className="grid grid-cols-2 gap-2">
                <NumericField
                  label="u_wind (East, m/s)"
                  value={wind.uWind}
                  min={-35}
                  max={35}
                  step={0.5}
                  onChange={(v) => updatePhysics({ wind: { ...wind, uWind: v } })}
                />
                <NumericField
                  label="v_wind (North, m/s)"
                  value={wind.vWind}
                  min={-35}
                  max={35}
                  step={0.5}
                  onChange={(v) => updatePhysics({ wind: { ...wind, vWind: v } })}
                />
              </div>

              <div className="grid grid-cols-2 gap-2">
                <NumericField
                  label="Speed |U₁₀| (m/s)"
                  value={Number(windPolar.speed.toFixed(2))}
                  min={0}
                  max={35}
                  step={0.5}
                  onChange={(spd) => {
                    const next = windFromSpeedAngle(Math.max(0, spd), windPolar.compassDeg);
                    updatePhysics({ wind: { ...wind, ...next } });
                  }}
                />
                <NumericField
                  label="Heading (° toward)"
                  value={Math.round(windPolar.compassDeg)}
                  min={0}
                  max={359}
                  step={5}
                  onChange={(deg) => {
                    const next = windFromSpeedAngle(windPolar.speed, deg);
                    updatePhysics({ wind: { ...wind, ...next } });
                  }}
                />
              </div>

              <div className="rounded border border-slate-800 bg-slate-900/70 px-2.5 py-1.5 font-mono text-[10px] text-slate-300 flex flex-wrap justify-between gap-2">
                <span>
                  C_d = <strong className="text-cyan-300">{(windStress.cd * 1e3).toFixed(2)}×10⁻³</strong>
                </span>
                <span>
                  |τ_w| = <strong className="text-emerald-300">{windStress.tauMag.toFixed(4)}</strong> Pa
                </span>
              </div>
            </div>
          </div>
        )}
      </section>

      {/* 5. Shock-Capturing Finite-Volume Godunov Solver (Wave 3 A3) */}
      <FvSolverControlsCard scenario={scenario} onChangeScenario={onChangeScenario} />
    </div>
  );
}

interface WindRoseDialProps {
  uWind: number;
  vWind: number;
  onChange: (uWind: number, vWind: number) => void;
}

function WindRoseDial({ uWind, vWind, onChange }: WindRoseDialProps) {
  const svgRef = useRef<SVGSVGElement | null>(null);
  const [dragging, setDragging] = useState(false);
  const maxSpeed = 25;
  const cx = 64;
  const cy = 64;
  const radius = 50;

  const updateFromClient = (clientX: number, clientY: number) => {
    const svg = svgRef.current;
    if (!svg) return;
    const rect = svg.getBoundingClientRect();
    const dx = ((clientX - rect.left) / rect.width) * 128 - cx;
    const dy = ((clientY - rect.top) / rect.height) * 128 - cy;
    const dist = Math.min(radius, Math.hypot(dx, dy));
    const speed = (dist / radius) * maxSpeed;
    const u = Number(((dx / radius) * maxSpeed).toFixed(1));
    const v = Number(((-dy / radius) * maxSpeed).toFixed(1));
    if (speed < 0.2) onChange(0, 0);
    else onChange(Math.max(-35, Math.min(35, u)), Math.max(-35, Math.min(35, v)));
  };

  const tipX = cx + Math.max(-radius, Math.min(radius, (uWind / maxSpeed) * radius));
  const tipY = cy - Math.max(-radius, Math.min(radius, (vWind / maxSpeed) * radius));

  return (
    <svg
      ref={svgRef}
      viewBox="0 0 128 128"
      className="h-32 w-32 shrink-0 cursor-crosshair select-none rounded-full border border-slate-700 bg-slate-900"
      onPointerDown={(e) => {
        e.currentTarget.setPointerCapture(e.pointerId);
        setDragging(true);
        updateFromClient(e.clientX, e.clientY);
      }}
      onPointerMove={(e) => {
        if (dragging) updateFromClient(e.clientX, e.clientY);
      }}
      onPointerUp={() => setDragging(false)}
      aria-label="Interactive wind rose vector dial"
    >
      {/* Concentric speed rings (10, 20, 25 m/s) */}
      <circle cx={cx} cy={cy} r={radius * 0.4} fill="none" stroke="#1e293b" strokeWidth="1" />
      <circle cx={cx} cy={cy} r={radius * 0.8} fill="none" stroke="#1e293b" strokeWidth="1" />
      <circle cx={cx} cy={cy} r={radius} fill="none" stroke="#334155" strokeWidth="1" strokeDasharray="3 3" />
      <line x1={cx - radius} y1={cy} x2={cx + radius} y2={cy} stroke="#1e293b" strokeWidth="1" />
      <line x1={cx} y1={cy - radius} x2={cx} y2={cy + radius} stroke="#1e293b" strokeWidth="1" />

      {/* Compass letters */}
      <text x={cx} y={11} textAnchor="middle" fill="#94a3b8" fontSize="9" fontWeight="bold">
        N
      </text>
      <text x={cx} y={123} textAnchor="middle" fill="#94a3b8" fontSize="9" fontWeight="bold">
        S
      </text>
      <text x={120} y={cy + 3} textAnchor="middle" fill="#94a3b8" fontSize="9" fontWeight="bold">
        E
      </text>
      <text x={8} y={cy + 3} textAnchor="middle" fill="#94a3b8" fontSize="9" fontWeight="bold">
        W
      </text>

      {/* Wind vector */}
      <line x1={cx} y1={cy} x2={tipX} y2={tipY} stroke="#22d3ee" strokeWidth="2.5" strokeLinecap="round" />
      <circle cx={cx} cy={cy} r={3} fill="#64748b" />
      <circle cx={tipX} cy={tipY} r={5} fill="#22d3ee" stroke="#0f172a" strokeWidth="1.5" />
    </svg>
  );
}

interface NumericFieldProps {
  label: string;
  value: number;
  min?: number;
  max?: number;
  step?: number;
  disabled?: boolean;
  onChange: (value: number) => void;
}

function NumericField({ label, value, min, max, step = 1, disabled = false, onChange }: NumericFieldProps) {
  return (
    <label className="block space-y-1">
      <span className="block truncate text-[10px] text-slate-400">{label}</span>
      <input
        type="number"
        value={Number.isFinite(value) ? value : 0}
        min={min}
        max={max}
        step={step}
        disabled={disabled}
        onChange={(e) => {
          const parsed = Number(e.target.value);
          if (Number.isFinite(parsed)) onChange(parsed);
        }}
        className="w-full rounded border border-slate-700 bg-slate-900 px-2 py-1 font-mono text-xs text-slate-100 focus:border-cyan-500 focus:outline-none disabled:opacity-40"
      />
    </label>
  );
}
