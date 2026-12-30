import { Droplets, FlaskConical, HelpCircle, Navigation, Waves } from 'lucide-react';
import type { ElevationPreset, ScenarioConfig, TracerPreset, VelocityPreset } from '../../contracts';
import type { PreviewLayer, SculptTool } from './InteractiveCanvasSculptor';

export interface InitialSurfaceKitProps {
  scenario: ScenarioConfig;
  activeTool: SculptTool;
  onChangeTool: (tool: SculptTool) => void;
  onChangeLayer: (layer: PreviewLayer) => void;
  onChangeScenario: (next: ScenarioConfig) => void;
  onOpenLexicon: (entryId: string) => void;
}

const ELEVATION_PRESETS: Array<{ id: ElevationPreset; label: string }> = [
  { id: 'flat', label: 'Flat' },
  { id: 'gaussian', label: 'Gaussian Pulse' },
  { id: 'dipole', label: 'Dipole Pair' },
  { id: 'vortex_merger', label: 'Co-Rotating Pair' },
  { id: 'solitary_wave', label: 'KdV Soliton' },
  { id: 'dam_break', label: 'Dam Break' },
  { id: 'plane_wave', label: 'Plane Wave' },
  { id: 'geostrophic_from_u', label: 'Geostrophic η(u₀)' },
  { id: 'custom', label: 'Custom Painted' },
];

const VELOCITY_PRESETS: Array<{ id: VelocityPreset; label: string; desc: string }> = [
  { id: 'zero', label: 'Rest (0, 0)', desc: 'Fluid starts from rest' },
  { id: 'geostrophic_gyre', label: 'Geostrophic Gyre', desc: 'Balanced swirl around η₀' },
  { id: 'uniform_jet', label: 'Uniform Jet', desc: 'Constant (u₀, v₀) inflow' },
  { id: 'bickley_jet', label: 'Bickley Shear Jet', desc: 'sech²(y/L) K–H unstable jet' },
  { id: 'solitary_wave', label: 'KdV Soliton u₀', desc: 'Matched nonlinear wave speed' },
  { id: 'solid_body', label: 'Solid-Body Rotation', desc: 'Uniform vorticity 2Ω' },
];

const TRACER_PRESETS: Array<{ id: TracerPreset; label: string }> = [
  { id: 'cylinder', label: 'Cylinder Patch' },
  { id: 'gaussian', label: 'Gaussian Plume' },
  { id: 'stripe', label: 'Dye Stripe' },
  { id: 'custom', label: 'Custom' },
];

export function InitialSurfaceKit({
  scenario,
  activeTool,
  onChangeTool,
  onChangeLayer,
  onChangeScenario,
  onOpenLexicon,
}: InitialSurfaceKitProps) {
  const lx = scenario.grid.nx * scenario.grid.dx;
  const ly = scenario.grid.ny * scenario.grid.dy;
  const domainMin = Math.min(lx, ly);

  const elev = scenario.initialElevation;
  const vel = scenario.initialVelocity;
  const tr = scenario.tracer;

  const setElevPreset = (preset: ElevationPreset) => {
    const defaults: Record<ElevationPreset, Record<string, number>> = {
      flat: { eta0: 0 },
      gaussian: { amp: 0.5, sigma: Math.round(domainMin * 0.12) },
      dipole: { amp: 0.5, sigma: Math.round(domainMin * 0.1), separation: Math.round(domainMin * 0.22) },
      dam_break: { amp: 1.2, xFrac: 0.45, etaRight: 0 },
      plane_wave: { amp: 0.6, wavelength: Math.round(lx * 0.35), angleDeg: 0, localized: 1, sigma: Math.round(lx * 0.14) },
      geostrophic_from_u: {},
      coastal_kelvin_pulse: { amp: 0.4, sigma: Math.round(domainMin * 0.1) },
      equatorial_kelvin: { amp: 0.4, sigma: Math.round(domainMin * 0.12) },
      vortex_merger: { amp: 0.4, sigma: Math.round(domainMin * 0.09), sep: Math.round(domainMin * 0.22) },
      solitary_wave: { amp: 0.22, x0: Math.round(lx * 0.25) },
      turbulent_eddies: { amp: 0.35, k_min: 5, k_max: 10, seed: 42 },
      custom: elev.params,
    };
    onChangeScenario({
      ...scenario,
      initialElevation: {
        preset,
        params: defaults[preset],
        customEta: preset === 'custom' ? elev.customEta : undefined,
      },
    });
    onChangeLayer('elevation');
  };

  const setElevParam = (key: string, value: number) => {
    onChangeScenario({
      ...scenario,
      initialElevation: {
        ...elev,
        params: { ...elev.params, [key]: value },
      },
    });
  };

  const setVelPreset = (preset: VelocityPreset) => {
    const defaults: Record<VelocityPreset, Record<string, number>> = {
      zero: {},
      geostrophic_gyre: { sigma: Math.round(domainMin * 0.14) },
      uniform_jet: { u0: 0.25, v0: 0 },
      bickley_jet: { u0: 0.8, jet_width: Math.round(ly * 0.12), pert_amp: 0.06, pert_mode: 3 },
      solitary_wave: {},
      solid_body: { omega: 2e-5 },
    };
    onChangeScenario({
      ...scenario,
      initialVelocity: { preset, params: defaults[preset] },
    });
  };

  const setVelParam = (key: string, value: number) => {
    onChangeScenario({
      ...scenario,
      initialVelocity: { ...vel, params: { ...vel.params, [key]: value } },
    });
  };

  const setTracerPatch = (patch: Partial<ScenarioConfig['tracer']>) => {
    onChangeScenario({
      ...scenario,
      tracer: { ...tr, ...patch },
    });
    if (patch.enabled === true) {
      onChangeLayer('tracer');
    }
  };

  const setTracerParam = (key: string, value: number) => {
    setTracerPatch({ params: { ...tr.params, [key]: value } });
  };

  return (
    <div className="space-y-4">
      {/* 1. Initial Free-Surface η0 */}
      <section className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-1.5">
            <Waves className="h-4 w-4 text-sky-400" />
            <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Initial Surface <span className="font-mono text-sky-300">η₀(x, y)</span>
            </h3>
          </div>
          <div className="flex items-center gap-1">
            <button
              type="button"
              onClick={() => {
                onChangeLayer('elevation');
                onChangeTool(activeTool === 'water_bump' ? 'inspect' : 'water_bump');
              }}
              className={`inline-flex items-center gap-1 rounded px-2 py-0.5 text-[11px] font-medium transition ${
                activeTool === 'water_bump' || activeTool === 'water_trough'
                  ? 'bg-sky-600 text-white'
                  : 'border border-sky-500/40 bg-sky-500/15 text-sky-200 hover:bg-sky-500/25'
              }`}
            >
              <Droplets className="h-3 w-3" />
              Drop Wave Brush
            </button>
            <button
              type="button"
              onClick={() => onOpenLexicon('var-eta')}
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
              title="Open surface elevation η in Lexicon"
            >
              <HelpCircle className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>

        <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-4">
          {ELEVATION_PRESETS.map((p) => (
            <button
              key={p.id}
              type="button"
              onClick={() => setElevPreset(p.id)}
              className={`rounded border px-2 py-1 text-[11px] font-medium transition ${
                elev.preset === p.id
                  ? 'border-sky-400 bg-sky-600/25 text-sky-100'
                  : 'border-slate-800 bg-slate-900 text-slate-300 hover:border-slate-600'
              }`}
            >
              {p.label}
            </button>
          ))}
        </div>

        {(elev.preset === 'gaussian' ||
          elev.preset === 'dipole' ||
          elev.preset === 'dam_break' ||
          elev.preset === 'plane_wave') && (
          <div className="space-y-2 pt-1">
            <RangeControl
              label="Amplitude A"
              value={elev.params.amp ?? 0.5}
              min={-2.5}
              max={2.5}
              step={0.05}
              unit="m"
              onChange={(v) => setElevParam('amp', v)}
            />
            {(elev.preset === 'gaussian' || elev.preset === 'dipole') && (
              <RangeControl
                label="Width σ"
                value={elev.params.sigma ?? Math.round(domainMin * 0.12)}
                min={Math.max(10, scenario.grid.dx)}
                max={Math.round(domainMin * 0.5)}
                step={Math.max(1, Math.round(scenario.grid.dx * 0.25))}
                unit="m"
                onChange={(v) => setElevParam('sigma', v)}
              />
            )}
            {elev.preset === 'dam_break' && (
              <RangeControl
                label="Dam Split Position"
                value={elev.params.xFrac ?? 0.45}
                min={0.15}
                max={0.85}
                step={0.05}
                unit="Lx"
                onChange={(v) => setElevParam('xFrac', v)}
              />
            )}
            {elev.preset === 'plane_wave' && (
              <>
                <RangeControl
                  label="Wavelength λ"
                  value={elev.params.wavelength ?? Math.round(lx * 0.35)}
                  min={Math.max(20, scenario.grid.dx * 4)}
                  max={lx}
                  step={Math.max(1, Math.round(scenario.grid.dx))}
                  unit="m"
                  onChange={(v) => setElevParam('wavelength', v)}
                />
                <RangeControl
                  label="Propagation Angle"
                  value={elev.params.angleDeg ?? 0}
                  min={-180}
                  max={180}
                  step={5}
                  unit="°"
                  onChange={(v) => setElevParam('angleDeg', v)}
                />
              </>
            )}
          </div>
        )}

        {elev.preset === 'geostrophic_from_u' && (
          <p className="rounded border border-sky-500/30 bg-sky-950/30 px-2.5 py-1.5 text-[11px] text-sky-200">
            Integrates <code className="font-mono">∂η/∂y = -(f₀/g) u₀</code> across wet cells (SHEL{' '}
            <code className="font-mono">makeGeostLevelFromU</code>) using the Initial Velocity preset below.
          </p>
        )}
      </section>

      {/* 2. Initial Velocity Field */}
      <section className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-1.5">
            <Navigation className="h-4 w-4 text-emerald-400" />
            <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Initial Velocity <span className="font-mono text-emerald-300">(u₀, v₀)</span>
            </h3>
          </div>
          <button
            type="button"
            onClick={() => onOpenLexicon('eq-geostrophic')}
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
            title="Open geostrophic balance in Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>

        <div className="grid grid-cols-2 gap-1.5">
          {VELOCITY_PRESETS.map((p) => (
            <button
              key={p.id}
              type="button"
              onClick={() => setVelPreset(p.id)}
              className={`rounded border px-2 py-1.5 text-left transition ${
                vel.preset === p.id
                  ? 'border-emerald-400 bg-emerald-600/20 text-emerald-100'
                  : 'border-slate-800 bg-slate-900 text-slate-300 hover:border-slate-600'
              }`}
            >
              <div className="text-[11px] font-semibold">{p.label}</div>
              <div className="text-[10px] text-slate-400">{p.desc}</div>
            </button>
          ))}
        </div>

        {vel.preset === 'uniform_jet' && (
          <div className="grid grid-cols-2 gap-2">
            <RangeControl
              label="Zonal u₀"
              value={vel.params.u0 ?? 0.2}
              min={-2}
              max={2}
              step={0.01}
              unit="m/s"
              onChange={(v) => setVelParam('u0', v)}
            />
            <RangeControl
              label="Meridional v₀"
              value={vel.params.v0 ?? 0}
              min={-2}
              max={2}
              step={0.01}
              unit="m/s"
              onChange={(v) => setVelParam('v0', v)}
            />
          </div>
        )}

        {vel.preset === 'solid_body' && (
          <RangeControl
            label="Angular Speed Ω"
            value={(vel.params.omega ?? 2e-5) * 1e5}
            min={-10}
            max={10}
            step={0.5}
            unit="×10⁻⁵ s⁻¹"
            onChange={(v) => setVelParam('omega', v * 1e-5)}
          />
        )}
      </section>

      {/* 3. Passive Tracer Release Kit */}
      <section className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
        <div className="flex items-center justify-between">
          <label className="flex cursor-pointer items-center gap-2">
            <input
              type="checkbox"
              checked={tr.enabled}
              onChange={(e) => setTracerPatch({ enabled: e.target.checked })}
              className="h-4 w-4 rounded accent-fuchsia-400"
            />
            <FlaskConical className="h-4 w-4 text-fuchsia-400" />
            <span className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Passive Tracer Release <span className="font-mono text-fuchsia-300">C(x, y, t)</span>
            </span>
          </label>
          <button
            type="button"
            onClick={() => onOpenLexicon('eq-tracer')}
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
            title="Open passive tracer advection-diffusion equation in Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>

        {tr.enabled && (
          <div className="space-y-3 pt-1">
            <div className="grid grid-cols-4 gap-1.5">
              {TRACER_PRESETS.map((p) => (
                <button
                  key={p.id}
                  type="button"
                  onClick={() => {
                    setTracerPatch({ initPreset: p.id });
                    onChangeLayer('tracer');
                  }}
                  className={`rounded border px-2 py-1 text-[11px] font-medium transition ${
                    tr.initPreset === p.id
                      ? 'border-fuchsia-400 bg-fuchsia-600/25 text-fuchsia-100'
                      : 'border-slate-800 bg-slate-900 text-slate-300 hover:border-slate-600'
                  }`}
                >
                  {p.label}
                </button>
              ))}
            </div>

            <RangeControl
              label="Diffusivity K"
              value={tr.diffusivityK}
              min={0}
              max={Math.max(500, Math.round(scenario.grid.dx * 0.35))}
              step={Math.max(1, Math.round(scenario.grid.dx * 0.005))}
              unit="m²/s"
              onChange={(v) => setTracerPatch({ diffusivityK: v })}
            />

            <div className="flex items-center justify-between gap-2 text-[11px]">
              <span className="flex items-center gap-1 text-slate-400">
                Tracer Advection
                <button
                  type="button"
                  onClick={() => onOpenLexicon('algo-tvd-mc-tracer')}
                  className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
                  title="Inspect 2nd-Order MUSCL-TVD (MC + SSP-RK2) tracer scheme"
                >
                  <HelpCircle className="h-3 w-3" />
                </button>
              </span>
              <select
                value={tr.advectionScheme ?? 'tvd_mc'}
                onChange={(e) =>
                  setTracerPatch({
                    advectionScheme: e.target.value as
                      | 'tvd_mc'
                      | 'upwind_first'
                      | 'koren_u3'
                      | 'mp5'
                      | 'u1_2d'
                      | 'muscl_2d'
                      | 'u3_2d'
                      | 'u5_2d',
                  })
                }
                className="rounded border border-slate-700 bg-slate-950 px-2 py-1 text-[11px] text-slate-200"
              >
                <option value="mp5">5th-Order Beckers MP5 + SSP-RK3 (1D, Crisp)</option>
                <option value="u5_2d">5th-Order MP5-2D (5×5 Tensor + 3-pt GL)</option>
                <option value="koren_u3">3rd-Order Koren U3 + SSP-RK3 (1D)</option>
                <option value="u3_2d">3rd-Order Koren U3-2D (3×3 + 2-pt GL)</option>
                <option value="tvd_mc">2nd-Order TVD-MC + SSP-RK2 (1D)</option>
                <option value="muscl_2d">2nd-Order MUSCL-2D (Planar MC + 2-pt GL)</option>
                <option value="u1_2d">1st-Order U1-2D / CTU (Relaxed 2D CFL)</option>
                <option value="upwind_first">1st-Order Upwind (1D Legacy MATLAB)</option>
              </select>
            </div>

            <div className="grid grid-cols-2 gap-2">
              <RangeControl
                label={tr.initPreset === 'stripe' ? 'Stripe Width' : 'Patch Radius'}
                value={
                  tr.initPreset === 'stripe'
                    ? (tr.params.width ?? Math.round(lx * 0.12))
                    : (tr.params.radius ?? Math.round(domainMin * 0.15))
                }
                min={Math.max(10, scenario.grid.dx)}
                max={Math.round(domainMin * 0.45)}
                step={Math.max(1, Math.round(scenario.grid.dx * 0.25))}
                unit="m"
                onChange={(v) => setTracerParam(tr.initPreset === 'stripe' ? 'width' : 'radius', v)}
              />
              <RangeControl
                label="Peak Concentration c₀"
                value={tr.params.c0 ?? 1.0}
                min={0.1}
                max={5.0}
                step={0.1}
                unit=""
                onChange={(v) => setTracerParam('c0', v)}
              />
            </div>

            <div className="grid grid-cols-2 gap-2">
              <RangeControl
                label="Center X Offset"
                value={tr.params.x_offset ?? 0}
                min={-Math.round(lx * 0.4)}
                max={Math.round(lx * 0.4)}
                step={Math.max(1, Math.round(scenario.grid.dx * 0.5))}
                unit="m"
                onChange={(v) => setTracerParam('x_offset', v)}
              />
              <RangeControl
                label="Center Y Offset"
                value={tr.params.y_offset ?? 0}
                min={-Math.round(ly * 0.4)}
                max={Math.round(ly * 0.4)}
                step={Math.max(1, Math.round(scenario.grid.dy * 0.5))}
                unit="m"
                onChange={(v) => setTracerParam('y_offset', v)}
              />
            </div>
          </div>
        )}
      </section>
    </div>
  );
}

interface RangeControlProps {
  label: string;
  value: number;
  min: number;
  max: number;
  step: number;
  unit: string;
  onChange: (value: number) => void;
}

function RangeControl({ label, value, min, max, step, unit, onChange }: RangeControlProps) {
  return (
    <label className="block space-y-1">
      <div className="flex items-center justify-between text-[11px]">
        <span className="text-slate-300">{label}</span>
        <span className="font-mono text-cyan-300">
          {Number.isInteger(step) ? Math.round(value) : value.toFixed(2)}
          {unit ? ` ${unit}` : ''}
        </span>
      </div>
      <input
        type="range"
        min={min}
        max={max}
        step={step}
        value={value}
        onChange={(e) => onChange(Number(e.target.value))}
        className="w-full accent-cyan-400"
      />
    </label>
  );
}
