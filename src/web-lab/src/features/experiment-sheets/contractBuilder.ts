/**
 * Canonical Experiment Setup Contract Builder.
 *
 * Projects any SHEL `ScenarioConfig` into a univocal, model-agnostic
 * `ExperimentSetupContract` (`shel-experiment-contract/v1`) relative to the
 * canonical baseline defaults for its inferred `ExperimentMode`.
 */

import {
  EXPERIMENT_CONTRACT_SCHEMA,
  EXPERIMENT_MODE_META,
  INTEGRATOR_LABELS,
  type DerivedScaleRow,
  type ExperimentMode,
  type ExperimentParameterRow,
  type ExperimentParamValue,
  type ExperimentSectionId,
  type ExperimentSetupContract,
  type ModelCrosswalkRow,
  type ScenarioConfig,
  type SideBoundaryConfig,
} from '../../contracts';
import { createModeBaselineScenario, inferExperimentMode } from './modeDefaults';

// ---------------------------------------------------------------------------
// Formatting & Comparison Helpers
// ---------------------------------------------------------------------------

export function formatParamValue(val: ExperimentParamValue): string {
  if (typeof val === 'boolean') return val ? 'Enabled' : 'Disabled';
  if (typeof val === 'string') return val;
  if (!Number.isFinite(val)) return String(val);
  if (val === 0) return '0';
  const abs = Math.abs(val);
  if (abs >= 1e5 || abs < 1e-3) {
    return val.toExponential(4).replace(/\.?0+e/, 'e').replace(/e\+/, 'e');
  }
  const rounded = Number(val.toPrecision(6));
  return String(rounded);
}

function valuesEqual(a: ExperimentParamValue, b: ExperimentParamValue): boolean {
  if (typeof a === 'number' && typeof b === 'number') {
    if (a === b) return true;
    const scale = Math.max(1, Math.abs(a), Math.abs(b));
    return Math.abs(a - b) <= 1e-12 * scale;
  }
  return a === b;
}

function formatDurationHuman(seconds: number): string {
  if (!Number.isFinite(seconds) || seconds <= 0) return '0 s';
  if (seconds < 180) return `${Number(seconds.toPrecision(4))} s`;
  if (seconds < 7200) return `${(seconds / 60).toFixed(1)} min (${Math.round(seconds)} s)`;
  if (seconds < 172800) return `${(seconds / 3600).toFixed(2)} h (${Math.round(seconds)} s)`;
  return `${(seconds / 86400).toFixed(2)} d (${Math.round(seconds)} s)`;
}

function formatRecordParams(params: Record<string, number> | undefined): string {
  if (!params) return 'none';
  const entries = Object.entries(params)
    .filter(([, v]) => typeof v === 'number' && Number.isFinite(v))
    .sort(([a], [b]) => a.localeCompare(b));
  if (entries.length === 0) return 'none';
  return entries.map(([k, v]) => `${k}=${formatParamValue(v)}`).join(', ');
}

function formatSideSummary(side: SideBoundaryConfig): string {
  const parts: string[] = [side.kind];
  if (side.tangentialRadiation && (side.kind === 'flather' || side.kind === 'radiative')) {
    parts.push('tanRad');
  }
  if (side.sponge.enabled) {
    parts.push(`sponge(w=${side.sponge.widthCells}, γ=${formatParamValue(side.sponge.gamma)})`);
  }
  if (side.externalEta.enabled) {
    parts.push(
      `extEta(A=${formatParamValue(side.externalEta.amplitude)}m, T=${formatParamValue(side.externalEta.periodSec)}s, φ=${formatParamValue(side.externalEta.phaseRad)})`,
    );
  }
  return parts.join('; ');
}

/**
 * Deterministic 64-bit FNV-1a hex fingerprint (two 32-bit lanes) over the canonical
 * mode + parameter key/value pairs. Zero external crypto dependencies; identical in
 * browser, Node, and test environments.
 */
export function computeContractFingerprint(
  mode: ExperimentMode,
  parameters: readonly ExperimentParameterRow[],
): string {
  const canonical = [
    EXPERIMENT_CONTRACT_SCHEMA,
    `mode=${mode}`,
    ...parameters.map((p) => `${p.key}=${typeof p.value}:${String(p.value)}`),
  ].join('\n');

  let h1 = 0x811c9dc5;
  let h2 = 0x050c5d1f;
  for (let i = 0; i < canonical.length; i++) {
    const c = canonical.charCodeAt(i);
    h1 ^= c;
    h1 = Math.imul(h1, 0x01000193) >>> 0;
    h2 ^= c + ((i * 31) & 0xff);
    h2 = Math.imul(h2, 0x01000193) >>> 0;
  }
  const hex = h1.toString(16).padStart(8, '0') + h2.toString(16).padStart(8, '0');
  return `shel-exp-${hex}`;
}

// ---------------------------------------------------------------------------
// Parameter Row Collector
// ---------------------------------------------------------------------------

interface RowSpec {
  key: string;
  section: ExperimentSectionId;
  label: string;
  symbol?: string;
  symbolLatex?: string;
  units: string;
  value: ExperimentParamValue;
  defaultValue: ExperimentParamValue;
  note?: string;
}

function makeRow(spec: RowSpec): ExperimentParameterRow {
  const isDefault = valuesEqual(spec.value, spec.defaultValue);
  return {
    key: spec.key,
    section: spec.section,
    label: spec.label,
    ...(spec.symbol ? { symbol: spec.symbol } : {}),
    ...(spec.symbolLatex ? { symbolLatex: spec.symbolLatex } : {}),
    units: spec.units,
    value: spec.value,
    defaultValue: spec.defaultValue,
    formattedValue: formatParamValue(spec.value),
    formattedDefault: formatParamValue(spec.defaultValue),
    isDefault,
    ...(spec.note ? { note: spec.note } : {}),
  };
}

// ---------------------------------------------------------------------------
// Mode-Specific Parameter Extractors
// ---------------------------------------------------------------------------

function extractCartesianDomainRows(
  sc: ScenarioConfig,
  base: ScenarioConfig,
  mode: ExperimentMode,
): ExperimentParameterRow[] {
  const rows: ExperimentParameterRow[] = [];
  if (mode !== '1d_column') {
    rows.push(
      makeRow({
        key: 'domain.nx',
        section: 'domain',
        label: 'Zonal grid cells',
        symbol: 'Nₓ',
        symbolLatex: 'N_x',
        units: 'cells',
        value: sc.grid.nx,
        defaultValue: base.grid.nx,
      }),
      makeRow({
        key: 'domain.ny',
        section: 'domain',
        label: 'Meridional grid cells',
        symbol: 'Nᵧ',
        symbolLatex: 'N_y',
        units: 'cells',
        value: sc.grid.ny,
        defaultValue: base.grid.ny,
      }),
      makeRow({
        key: 'domain.dx',
        section: 'domain',
        label: 'Zonal grid spacing',
        symbol: 'Δx',
        symbolLatex: '\\Delta x',
        units: 'm',
        value: sc.grid.dx,
        defaultValue: base.grid.dx,
      }),
      makeRow({
        key: 'domain.dy',
        section: 'domain',
        label: 'Meridional grid spacing',
        symbol: 'Δy',
        symbolLatex: '\\Delta y',
        units: 'm',
        value: sc.grid.dy,
        defaultValue: base.grid.dy,
      }),
    );
    if (sc.grid.xOrigin !== 0 || sc.grid.yOrigin !== 0 || base.grid.xOrigin !== 0 || base.grid.yOrigin !== 0) {
      rows.push(
        makeRow({
          key: 'domain.origin',
          section: 'domain',
          label: 'Cartesian origin (x₀, y₀)',
          symbol: '(x₀, y₀)',
          symbolLatex: '(x_0, y_0)',
          units: 'm',
          value: `(${formatParamValue(sc.grid.xOrigin)}, ${formatParamValue(sc.grid.yOrigin)})`,
          defaultValue: `(${formatParamValue(base.grid.xOrigin)}, ${formatParamValue(base.grid.yOrigin)})`,
        }),
      );
    }
  } else {
    rows.push(
      makeRow({
        key: 'domain.column_stencil',
        section: 'domain',
        label: 'Nominal horizontal stencil',
        symbol: 'Nₓ × Nᵧ',
        symbolLatex: 'N_x \\times N_y',
        units: 'cells',
        value: `${sc.grid.nx}×${sc.grid.ny}`,
        defaultValue: `${base.grid.nx}×${base.grid.ny}`,
        note: 'Horizontally homogeneous 1D water column',
      }),
    );
  }

  if (mode === '1d_column' || mode === '3d_baroclinic') {
    const vg = sc.stage2?.verticalGrid;
    const bvg = base.stage2?.verticalGrid;
    rows.push(
      makeRow({
        key: 'domain.vertical.coordinate',
        section: 'domain',
        label: 'Vertical coordinate',
        units: '—',
        value: vg?.kind ?? 'sigma',
        defaultValue: bvg?.kind ?? 'sigma',
      }),
      makeRow({
        key: 'domain.vertical.nz',
        section: 'domain',
        label: 'Vertical layers',
        symbol: 'N_z',
        symbolLatex: 'N_z',
        units: 'layers',
        value: vg?.nz ?? bvg?.nz ?? 16,
        defaultValue: bvg?.nz ?? 16,
      }),
      makeRow({
        key: 'domain.vertical.depth',
        section: 'domain',
        label: 'Reference column depth',
        symbol: 'H_dom',
        symbolLatex: 'H_{\\mathrm{dom}}',
        units: 'm',
        value: vg?.domainDepthM ?? sc.bathymetry.params.depth0 ?? bvg?.domainDepthM ?? 100,
        defaultValue: bvg?.domainDepthM ?? 100,
      }),
      makeRow({
        key: 'domain.vertical.csr_packing',
        section: 'domain',
        label: 'CSR active-water packing',
        units: '—',
        value: sc.stage2?.csrActiveWaterPacking ?? true,
        defaultValue: base.stage2?.csrActiveWaterPacking ?? true,
      }),
    );
  }

  if (mode === '2.5d_isopycnal') {
    const tl = sc.twoLayer;
    const btl = base.twoLayer!;
    const depth0 = sc.bathymetry.params.depth0 ?? base.bathymetry.params.depth0 ?? 200;
    const h1 = tl?.upperLayerRestDepth ?? btl.upperLayerRestDepth;
    const h2 = Math.max(0, depth0 - h1);
    const bh1 = btl.upperLayerRestDepth;
    const bh2 = Math.max(0, (base.bathymetry.params.depth0 ?? 200) - bh1);
    rows.push(
      makeRow({
        key: 'domain.isopycnal.num_layers',
        section: 'domain',
        label: 'Active isopycnal layers',
        symbol: 'N_L',
        symbolLatex: 'N_L',
        units: 'layers',
        value: 2,
        defaultValue: 2,
      }),
      makeRow({
        key: 'domain.isopycnal.layer_densities',
        section: 'domain',
        label: 'Isopycnal layer densities [ρ₁, ρ₂]',
        symbol: 'ρ_k',
        symbolLatex: '\\rho_k',
        units: 'kg/m³',
        value: `[${formatParamValue(tl?.rho1 ?? btl.rho1)}, ${formatParamValue(tl?.rho2 ?? btl.rho2)}]`,
        defaultValue: `[${formatParamValue(btl.rho1)}, ${formatParamValue(btl.rho2)}]`,
      }),
      makeRow({
        key: 'domain.isopycnal.rest_thicknesses',
        section: 'domain',
        label: 'Resting layer thicknesses [h₁₀, h₂₀]',
        symbol: 'h_{k,0}',
        symbolLatex: 'h_{k,0}',
        units: 'm',
        value: `[${formatParamValue(h1)}, ${formatParamValue(h2)}]`,
        defaultValue: `[${formatParamValue(bh1)}, ${formatParamValue(bh2)}]`,
      }),
    );
  }

  return rows;
}

function extractPlanetaryDomainRows(
  sc: ScenarioConfig,
  base: ScenarioConfig,
  mode: '2d_planetary' | '3d_planetary',
): ExperimentParameterRow[] {
  const p = sc.planetary!;
  const bp = base.planetary!;
  const rows: ExperimentParameterRow[] = [
    makeRow({
      key: 'domain.planetary.nc',
      section: 'domain',
      label: 'Cubed-sphere panel resolution',
      symbol: 'N_c',
      symbolLatex: 'N_c',
      units: 'cells/edge',
      value: p.nc,
      defaultValue: bp.nc,
      note: `6 × ${p.nc} × ${p.nc} = ${(6 * p.nc * p.nc).toLocaleString()} horizontal cells`,
    }),
    makeRow({
      key: 'domain.planetary.radius',
      section: 'domain',
      label: 'Planetary mean radius',
      symbol: 'R',
      symbolLatex: 'R',
      units: 'm',
      value: p.radiusM,
      defaultValue: bp.radiusM,
    }),
    makeRow({
      key: 'domain.planetary.mean_depth',
      section: 'domain',
      label: 'Reference fluid depth',
      symbol: 'H₀',
      symbolLatex: 'H_0',
      units: 'm',
      value: p.meanDepthM,
      defaultValue: bp.meanDepthM,
    }),
  ];

  if (mode === '3d_planetary') {
    rows.push(
      makeRow({
        key: 'domain.planetary.nz',
        section: 'domain',
        label: 'Vertical levels',
        symbol: 'N_z',
        symbolLatex: 'N_z',
        units: 'levels',
        value: p.nz ?? bp.nz ?? 6,
        defaultValue: bp.nz ?? 6,
      }),
      makeRow({
        key: 'domain.planetary.baroclinic_mode',
        section: 'domain',
        label: '3D planetary regime',
        units: '—',
        value: p.baroclinicMode ?? 'atmosphere_sigma',
        defaultValue: bp.baroclinicMode ?? 'atmosphere_sigma',
      }),
    );
  }

  return rows;
}

function extractTimeAndNumericsRows(
  sc: ScenarioConfig,
  base: ScenarioConfig,
  mode: ExperimentMode,
): ExperimentParameterRow[] {
  const rows: ExperimentParameterRow[] = [];

  const integratorVal =
    mode === '2d_planetary' || mode === '3d_planetary'
      ? 'SSP-RK3 (Cubed-Sphere)'
      : mode === '2.5d_isopycnal'
        ? 'SSP-RK3 (2-Layer)'
        : INTEGRATOR_LABELS[sc.time.integrator] ?? sc.time.integrator;
  const integratorDef =
    mode === '2d_planetary' || mode === '3d_planetary'
      ? 'SSP-RK3 (Cubed-Sphere)'
      : mode === '2.5d_isopycnal'
        ? 'SSP-RK3 (2-Layer)'
        : INTEGRATOR_LABELS[base.time.integrator] ?? base.time.integrator;

  rows.push(
    makeRow({
      key: 'time.integrator',
      section: 'time_numerics',
      label: 'Time integrator',
      units: '—',
      value: integratorVal,
      defaultValue: integratorDef,
    }),
    makeRow({
      key: 'time.dt',
      section: 'time_numerics',
      label: 'Time step',
      symbol: 'Δt',
      symbolLatex: '\\Delta t',
      units: 's',
      value: sc.time.dt,
      defaultValue: base.time.dt,
    }),
    makeRow({
      key: 'time.num_steps',
      section: 'time_numerics',
      label: 'Total integration steps',
      symbol: 'N_steps',
      symbolLatex: 'N_{\\mathrm{steps}}',
      units: 'steps',
      value: sc.time.numSteps,
      defaultValue: base.time.numSteps,
    }),
  );

  if (mode === '2d_barotropic') {
    if (
      sc.time.integrator === 'leapfrog_asselin' ||
      sc.time.integrator === 'leapfrog_asselin_matlab_start' ||
      sc.time.asselinNu !== base.time.asselinNu
    ) {
      rows.push(
        makeRow({
          key: 'time.asselin_nu',
          section: 'time_numerics',
          label: 'Robert–Asselin filter coefficient',
          symbol: 'ν_A',
          symbolLatex: '\\nu_A',
          units: '—',
          value: sc.time.asselinNu,
          defaultValue: base.time.asselinNu,
        }),
      );
    }
    if (sc.finiteVolume || sc.time.integrator === 'fv_hll' || sc.time.integrator === 'fv_rusanov') {
      rows.push(
        makeRow({
          key: 'numerics.fv.reconstruction',
          section: 'time_numerics',
          label: 'FV reconstruction',
          units: '—',
          value: sc.finiteVolume?.reconstruction ?? 'muscl_minmod',
          defaultValue: 'piecewise_constant',
        }),
        makeRow({
          key: 'numerics.fv.well_balanced',
          section: 'time_numerics',
          label: 'Hydrostatic well-balancing',
          units: '—',
          value: sc.finiteVolume?.wellBalanced ?? true,
          defaultValue: false,
        }),
      );
    }
  }

  if (mode === '1d_column' || mode === '3d_baroclinic') {
    const s2 = sc.stage2!;
    const bs2 = base.stage2!;
    rows.push(
      makeRow({
        key: 'numerics.3d.precision_mode',
        section: 'time_numerics',
        label: 'Floating-point precision mode',
        units: '—',
        value: s2.precisionMode ?? 'mixed_f64_f32',
        defaultValue: bs2.precisionMode ?? 'mixed_f64_f32',
      }),
      makeRow({
        key: 'numerics.3d.precision_cure_mode',
        section: 'time_numerics',
        label: 'Mixed-precision RPE cure',
        units: '—',
        value: s2.precisionCureMode ?? 'none',
        defaultValue: bs2.precisionCureMode ?? 'none',
      }),
    );
    if (mode === '3d_baroclinic') {
      rows.push(
        makeRow({
          key: 'numerics.3d.non_hydrostatic',
          section: 'time_numerics',
          label: 'Non-hydrostatic Poisson solver',
          units: '—',
          value: s2.nonHydrostatic ?? false,
          defaultValue: bs2.nonHydrostatic ?? false,
        }),
        makeRow({
          key: 'numerics.3d.barotropic_coupling',
          section: 'time_numerics',
          label: 'Free-surface barotropic coupling',
          units: '—',
          value: s2.barotropicCoupling ?? false,
          defaultValue: bs2.barotropicCoupling ?? false,
          note: s2.barotropicCoupling ? 'Free surface' : 'Rigid-lid projection',
        }),
        makeRow({
          key: 'numerics.3d.advection_order',
          section: 'time_numerics',
          label: '3D advection order (Beckers)',
          symbol: 'p_adv',
          symbolLatex: 'p_{\\mathrm{adv}}',
          units: '—',
          value: s2.advectionOrder3d ?? 3,
          defaultValue: bs2.advectionOrder3d ?? 3,
        }),
        makeRow({
          key: 'numerics.3d.coriolis_order',
          section: 'time_numerics',
          label: '3D C-grid Coriolis order',
          symbol: 'p_cor',
          symbolLatex: 'p_{\\mathrm{cor}}',
          units: '—',
          value: s2.coriolisOrder3d ?? 2,
          defaultValue: bs2.coriolisOrder3d ?? 2,
        }),
        makeRow({
          key: 'numerics.3d.cubic_spline_pg',
          section: 'time_numerics',
          label: '4th-order cubic-spline baroclinic PG',
          units: '—',
          value: s2.cubicSplinePg ?? true,
          defaultValue: bs2.cubicSplinePg ?? true,
        }),
      );
    }
  }

  if (mode === '3d_planetary') {
    const p = sc.planetary!;
    const bp = base.planetary!;
    rows.push(
      makeRow({
        key: 'numerics.planetary.semi_implicit_barotropic',
        section: 'time_numerics',
        label: 'Semi-implicit barotropic Helmholtz',
        units: '—',
        value: p.semiImplicitBarotropic ?? false,
        defaultValue: bp.semiImplicitBarotropic ?? false,
      }),
    );
  }

  return rows;
}

function extractPhysicsRows(
  sc: ScenarioConfig,
  base: ScenarioConfig,
  mode: ExperimentMode,
): ExperimentParameterRow[] {
  const rows: ExperimentParameterRow[] = [];

  if (mode === '2d_planetary' || mode === '3d_planetary') {
    const p = sc.planetary!;
    const bp = base.planetary!;
    rows.push(
      makeRow({
        key: 'physics.gravity',
        section: 'physics',
        label: 'Gravitational acceleration',
        symbol: 'g',
        symbolLatex: 'g',
        units: 'm/s²',
        value: p.gravityMs2,
        defaultValue: bp.gravityMs2,
      }),
      makeRow({
        key: 'physics.planetary.omega',
        section: 'physics',
        label: 'Planetary angular rotation rate',
        symbol: 'Ω',
        symbolLatex: '\\Omega',
        units: 'rad/s',
        value: p.omegaRadS,
        defaultValue: bp.omegaRadS,
      }),
      makeRow({
        key: 'physics.planetary.hyperdiff',
        section: 'physics',
        label: '4th-order hyperdiffusion coeff.',
        symbol: 'ν₄*',
        symbolLatex: '\\nu_4^*',
        units: '—',
        value: p.hyperdiffCoeff ?? 0,
        defaultValue: bp.hyperdiffCoeff ?? 0,
      }),
      makeRow({
        key: 'physics.planetary.rayleigh_drag',
        section: 'physics',
        label: 'Linear Rayleigh drag rate',
        symbol: 'r_R',
        symbolLatex: 'r_R',
        units: 's⁻¹',
        value: p.rayleighDragS1 ?? 0,
        defaultValue: bp.rayleighDragS1 ?? 0,
      }),
      makeRow({
        key: 'physics.planetary.quadratic_drag',
        section: 'physics',
        label: 'Quadratic bottom drag',
        symbol: 'C_d',
        symbolLatex: 'C_d',
        units: '—',
        value: p.quadraticDragCd ?? 0,
        defaultValue: bp.quadraticDragCd ?? 0,
      }),
    );

    if (mode === '3d_planetary') {
      rows.push(
        makeRow({
          key: 'physics.planetary.ref_pressure',
          section: 'physics',
          label: 'Reference surface pressure',
          symbol: 'p_ref',
          symbolLatex: 'p_{\\mathrm{ref}}',
          units: 'Pa',
          value: p.refPressurePa ?? bp.refPressurePa ?? 1e5,
          defaultValue: bp.refPressurePa ?? 1e5,
        }),
        makeRow({
          key: 'physics.planetary.gas_constant_rd',
          section: 'physics',
          label: 'Dry-air gas constant',
          symbol: 'R_d',
          symbolLatex: 'R_d',
          units: 'J/(kg·K)',
          value: p.gasConstantRd ?? bp.gasConstantRd ?? 287.05,
          defaultValue: bp.gasConstantRd ?? 287.05,
        }),
        makeRow({
          key: 'physics.planetary.specific_heat_cp',
          section: 'physics',
          label: 'Specific heat at constant p',
          symbol: 'c_p',
          symbolLatex: 'c_p',
          units: 'J/(kg·K)',
          value: p.specificHeatCp ?? bp.specificHeatCp ?? 1004.5,
          defaultValue: bp.specificHeatCp ?? 1004.5,
        }),
        makeRow({
          key: 'physics.planetary.delta_ty',
          section: 'physics',
          label: 'Equator–pole thermal contrast',
          symbol: 'ΔT_y',
          symbolLatex: '\\Delta T_y',
          units: 'K',
          value: p.deltaTempYK ?? bp.deltaTempYK ?? 60,
          defaultValue: bp.deltaTempYK ?? 60,
        }),
        makeRow({
          key: 'physics.planetary.delta_theta_z',
          section: 'physics',
          label: 'Vertical static stability',
          symbol: 'Δθ_z',
          symbolLatex: '\\Delta \\theta_z',
          units: 'K',
          value: p.deltaThetaZK ?? bp.deltaThetaZK ?? 10,
          defaultValue: bp.deltaThetaZK ?? 10,
        }),
      );
    }
    return rows;
  }

  // Non-planetary Cartesian modes (1D, 2D, 2.5D, 3D)
  rows.push(
    makeRow({
      key: 'physics.gravity',
      section: 'physics',
      label: 'Gravitational acceleration',
      symbol: 'g',
      symbolLatex: 'g',
      units: 'm/s²',
      value: sc.physics.gravity,
      defaultValue: base.physics.gravity,
    }),
    makeRow({
      key: 'physics.rho0',
      section: 'physics',
      label: 'Reference fluid density',
      symbol: 'ρ₀',
      symbolLatex: '\\rho_0',
      units: 'kg/m³',
      value: sc.physics.rho0,
      defaultValue: base.physics.rho0,
    }),
    makeRow({
      key: 'physics.coriolis.enabled',
      section: 'physics',
      label: 'Coriolis rotation',
      units: '—',
      value: sc.physics.coriolis.enabled,
      defaultValue: base.physics.coriolis.enabled,
    }),
    makeRow({
      key: 'physics.coriolis.mode',
      section: 'physics',
      label: 'Coriolis plane approximation',
      units: '—',
      value: sc.physics.coriolis.enabled ? sc.physics.coriolis.mode : 'none',
      defaultValue: base.physics.coriolis.enabled ? base.physics.coriolis.mode : 'none',
    }),
    makeRow({
      key: 'physics.coriolis.f0',
      section: 'physics',
      label: 'Coriolis parameter',
      symbol: 'f₀',
      symbolLatex: 'f_0',
      units: 's⁻¹',
      value: sc.physics.coriolis.enabled ? sc.physics.coriolis.f0 : 0,
      defaultValue: base.physics.coriolis.enabled ? base.physics.coriolis.f0 : 0,
    }),
    makeRow({
      key: 'physics.coriolis.beta',
      section: 'physics',
      label: 'Meridional PV gradient',
      symbol: 'β',
      symbolLatex: '\\beta',
      units: 'm⁻¹·s⁻¹',
      value: sc.physics.coriolis.enabled ? sc.physics.coriolis.beta : 0,
      defaultValue: base.physics.coriolis.enabled ? base.physics.coriolis.beta : 0,
    }),
  );

  if (mode === '2d_barotropic' || mode === '2.5d_isopycnal') {
    rows.push(
      makeRow({
        key: 'physics.advection.enabled',
        section: 'physics',
        label: 'Nonlinear momentum advection',
        units: '—',
        value: sc.physics.advection.enabled,
        defaultValue: base.physics.advection.enabled,
      }),
      makeRow({
        key: 'physics.advection.scheme',
        section: 'physics',
        label: 'Momentum advection scheme',
        units: '—',
        value: sc.physics.advection.enabled ? sc.physics.advection.scheme : 'none',
        defaultValue: base.physics.advection.enabled ? base.physics.advection.scheme : 'none',
      }),
      makeRow({
        key: 'physics.viscosity.enabled',
        section: 'physics',
        label: 'Horizontal eddy viscosity',
        units: '—',
        value: sc.physics.viscosity.enabled,
        defaultValue: base.physics.viscosity.enabled,
      }),
      makeRow({
        key: 'physics.viscosity.nu',
        section: 'physics',
        label: 'Horizontal viscosity coefficient',
        symbol: 'ν_H',
        symbolLatex: '\\nu_H',
        units: 'm²/s',
        value: sc.physics.viscosity.enabled ? sc.physics.viscosity.nu : 0,
        defaultValue: base.physics.viscosity.enabled ? base.physics.viscosity.nu : 0,
      }),
      makeRow({
        key: 'physics.viscosity.scheme',
        section: 'physics',
        label: 'Viscosity operator',
        units: '—',
        value: sc.physics.viscosity.enabled ? sc.physics.viscosity.scheme : 'none',
        defaultValue: base.physics.viscosity.enabled ? base.physics.viscosity.scheme : 'none',
      }),
    );

    if (sc.physics.viscosity.noslipWallStress) {
      rows.push(
        makeRow({
          key: 'physics.viscosity.noslip_wall_stress',
          section: 'physics',
          label: 'Dirichlet no-slip wall shear stress',
          units: '—',
          value: true,
          defaultValue: false,
        }),
      );
    }

    if (mode === '2d_barotropic' && sc.physics.boussinesqDispersion) {
      rows.push(
        makeRow({
          key: 'physics.boussinesq_dispersion',
          section: 'physics',
          label: 'Peregrine Boussinesq dispersion',
          units: '—',
          value: true,
          defaultValue: false,
        }),
      );
    }

    if (mode === '2.5d_isopycnal') {
      rows.push(
        makeRow({
          key: 'physics.isopycnal.interfacial_drag',
          section: 'physics',
          label: 'Interfacial friction coefficient',
          symbol: 'r_int',
          symbolLatex: 'r_{\\mathrm{int}}',
          units: 's⁻¹',
          value: sc.twoLayer?.interfacialDrag ?? 0,
          defaultValue: base.twoLayer?.interfacialDrag ?? 0,
        }),
      );
    }
  }

  // Bottom friction (all Cartesian modes)
  rows.push(
    makeRow({
      key: 'physics.bottom_friction.scheme',
      section: 'physics',
      label: 'Bottom friction closure',
      units: '—',
      value: sc.physics.bottomFriction.scheme,
      defaultValue: base.physics.bottomFriction.scheme,
    }),
  );
  if (
    sc.physics.bottomFriction.scheme === 'linear' ||
    base.physics.bottomFriction.scheme === 'linear'
  ) {
    rows.push(
      makeRow({
        key: 'physics.bottom_friction.linear_r',
        section: 'physics',
        label: 'Linear bottom drag coefficient',
        symbol: 'r_b',
        symbolLatex: 'r_b',
        units: 's⁻¹',
        value: sc.physics.bottomFriction.scheme === 'linear' ? sc.physics.bottomFriction.linearDragR : 0,
        defaultValue:
          base.physics.bottomFriction.scheme === 'linear' ? base.physics.bottomFriction.linearDragR : 0,
      }),
    );
  }
  if (sc.physics.bottomFriction.scheme === 'loglaw_matlab') {
    rows.push(
      makeRow({
        key: 'physics.bottom_friction.roughness_lb',
        section: 'physics',
        label: 'Bottom roughness length',
        symbol: 'z₀',
        symbolLatex: 'z_0',
        units: 'm',
        value: sc.physics.bottomFriction.roughnessLb,
        defaultValue: base.physics.bottomFriction.roughnessLb,
      }),
    );
  }

  // 1D / 3D baroclinic vertical mixing, EOS, 3D viscosity & diffusivity
  if (mode === '1d_column' || mode === '3d_baroclinic') {
    const s2 = sc.stage2!;
    const bs2 = base.stage2!;
    const vm = s2.verticalMixing;
    const bvm = bs2.verticalMixing;
    const bc = s2.baroclinic3D;
    const bbc = bs2.baroclinic3D;

    rows.push(
      makeRow({
        key: 'physics.3d.eos',
        section: 'physics',
        label: 'Equation of state (EOS)',
        units: '—',
        value: bc?.eos ?? 'unesco_1983',
        defaultValue: bbc?.eos ?? 'unesco_1983',
      }),
      makeRow({
        key: 'physics.3d.vertical_mixing.scheme',
        section: 'physics',
        label: 'Vertical turbulence closure',
        units: '—',
        value: vm?.scheme ?? bvm?.scheme ?? 'pacanowski_philander',
        defaultValue: bvm?.scheme ?? 'pacanowski_philander',
      }),
      makeRow({
        key: 'physics.3d.vertical_mixing.nu_v0',
        section: 'physics',
        label: 'Background vertical viscosity',
        symbol: 'ν_v0',
        symbolLatex: '\\nu_{v0}',
        units: 'm²/s',
        value: vm?.nuV0 ?? bvm?.nuV0 ?? 1e-4,
        defaultValue: bvm?.nuV0 ?? 1e-4,
      }),
      makeRow({
        key: 'physics.3d.vertical_mixing.nu_vmax',
        section: 'physics',
        label: 'Maximum vertical viscosity',
        symbol: 'ν_v,max',
        symbolLatex: '\\nu_{v,\\max}',
        units: 'm²/s',
        value: vm?.nuVMax ?? bvm?.nuVMax ?? 5e-3,
        defaultValue: bvm?.nuVMax ?? 5e-3,
      }),
      makeRow({
        key: 'physics.3d.vertical_mixing.kv_bg',
        section: 'physics',
        label: 'Background vertical diffusivity',
        symbol: 'K_v,bg',
        symbolLatex: 'K_{v,\\mathrm{bg}}',
        units: 'm²/s',
        value: vm?.kvBg ?? bvm?.kvBg ?? 1e-5,
        defaultValue: bvm?.kvBg ?? 1e-5,
      }),
      makeRow({
        key: 'physics.3d.vertical_mixing.implicit_thomas',
        section: 'physics',
        label: 'Implicit Thomas vertical diffusion',
        units: '—',
        value: vm?.implicitThomasVertical ?? true,
        defaultValue: bvm?.implicitThomasVertical ?? true,
      }),
    );

    if (mode === '3d_baroclinic') {
      rows.push(
        makeRow({
          key: 'physics.3d.horizontal_viscosity',
          section: 'physics',
          label: '3D horizontal viscosity',
          symbol: 'ν_H,3D',
          symbolLatex: '\\nu_{H,\\mathrm{3D}}',
          units: 'm²/s',
          value: s2.horizontalViscosityNu ?? 0,
          defaultValue: bs2.horizontalViscosityNu ?? 0,
        }),
        makeRow({
          key: 'physics.3d.horizontal_diffusivity',
          section: 'physics',
          label: '3D horizontal T/S diffusivity',
          symbol: 'K_H,3D',
          symbolLatex: 'K_{H,\\mathrm{3D}}',
          units: 'm²/s',
          value: bc?.horizontalDiffusivityK ?? 0,
          defaultValue: bbc?.horizontalDiffusivityK ?? 0,
        }),
        makeRow({
          key: 'physics.3d.momentum_advection',
          section: 'physics',
          label: '3D momentum advection',
          units: '—',
          value: s2.momentumAdvection3d ?? true,
          defaultValue: bs2.momentumAdvection3d ?? true,
        }),
        makeRow({
          key: 'physics.3d.scalar_advection',
          section: 'physics',
          label: '3D T/S scalar advection',
          units: '—',
          value: bc?.advectionEnabled ?? true,
          defaultValue: bbc?.advectionEnabled ?? true,
        }),
      );
    }
  }

  return rows;
}

function extractBoundariesAndForcingRows(
  sc: ScenarioConfig,
  base: ScenarioConfig,
  mode: ExperimentMode,
): ExperimentParameterRow[] {
  const rows: ExperimentParameterRow[] = [];

  if (mode === '2d_planetary' || mode === '3d_planetary') {
    const p = sc.planetary!;
    const bp = base.planetary!;
    rows.push(
      makeRow({
        key: 'forcing.planetary.continents',
        section: 'boundaries_forcing',
        label: 'Earth continental mask & topography',
        units: '—',
        value: p.useEarthContinents ?? false,
        defaultValue: bp.useEarthContinents ?? false,
      }),
      makeRow({
        key: 'forcing.planetary.m2_tides',
        section: 'boundaries_forcing',
        label: 'Astronomical M₂ tidal potential',
        units: '—',
        value: p.enableM2Tides ?? false,
        defaultValue: bp.enableM2Tides ?? false,
      }),
      makeRow({
        key: 'forcing.planetary.rad_relax_tau',
        section: 'boundaries_forcing',
        label: 'Radiative relaxation timescale',
        symbol: 'τ_rad',
        symbolLatex: '\\tau_{\\mathrm{rad}}',
        units: 's',
        value: p.radRelaxTauS ?? 0,
        defaultValue: bp.radRelaxTauS ?? 0,
      }),
    );

    if (mode === '2d_planetary') {
      rows.push(
        makeRow({
          key: 'forcing.planetary.day_night_dh',
          section: 'boundaries_forcing',
          label: 'Day–night equilibrium height contrast',
          symbol: 'Δh_eq',
          symbolLatex: '\\Delta h_{\\mathrm{eq}}',
          units: 'm',
          value: p.dayNightDeltaHM ?? 0,
          defaultValue: bp.dayNightDeltaHM ?? 0,
        }),
      );
    } else {
      rows.push(
        makeRow({
          key: 'forcing.planetary.wind_stress',
          section: 'boundaries_forcing',
          label: 'Surface wind stress amplitude',
          symbol: 'τ₀',
          symbolLatex: '\\tau_0',
          units: 'Pa',
          value: p.windStressPa ?? 0,
          defaultValue: bp.windStressPa ?? 0,
        }),
        makeRow({
          key: 'forcing.planetary.moisture',
          section: 'boundaries_forcing',
          label: 'Prognostic moisture & latent heat',
          units: '—',
          value: p.enableMoisture ?? false,
          defaultValue: bp.enableMoisture ?? false,
        }),
        makeRow({
          key: 'forcing.planetary.sea_ice',
          section: 'boundaries_forcing',
          label: 'Thermodynamic sea ice & albedo feedback',
          units: '—',
          value: p.enableSeaIce ?? false,
          defaultValue: bp.enableSeaIce ?? false,
        }),
        makeRow({
          key: 'forcing.planetary.solar_multiplier',
          section: 'boundaries_forcing',
          label: 'Relative solar constant',
          symbol: 'S/S₀',
          symbolLatex: 'S/S_0',
          units: '—',
          value: p.solarMultiplier ?? 1.0,
          defaultValue: bp.solarMultiplier ?? 1.0,
        }),
      );
    }
    return rows;
  }

  // Lateral boundary conditions (Cartesian modes)
  if (mode !== '1d_column') {
    const sides = sc.boundaryConditions.sides;
    const bsides = base.boundaryConditions.sides;
    rows.push(
      makeRow({
        key: 'bc.north',
        section: 'boundaries_forcing',
        label: 'North boundary',
        units: '—',
        value: formatSideSummary(sides.north),
        defaultValue: formatSideSummary(bsides.north),
      }),
      makeRow({
        key: 'bc.south',
        section: 'boundaries_forcing',
        label: 'South boundary',
        units: '—',
        value: formatSideSummary(sides.south),
        defaultValue: formatSideSummary(bsides.south),
      }),
      makeRow({
        key: 'bc.east',
        section: 'boundaries_forcing',
        label: 'East boundary',
        units: '—',
        value: formatSideSummary(sides.east),
        defaultValue: formatSideSummary(bsides.east),
      }),
      makeRow({
        key: 'bc.west',
        section: 'boundaries_forcing',
        label: 'West boundary',
        units: '—',
        value: formatSideSummary(sides.west),
        defaultValue: formatSideSummary(bsides.west),
      }),
      makeRow({
        key: 'bc.noslip_walls',
        section: 'boundaries_forcing',
        label: 'Solid wall slip condition',
        units: '—',
        value: sc.boundaryConditions.noslipWalls ? 'no-slip' : 'free-slip',
        defaultValue: base.boundaryConditions.noslipWalls ? 'no-slip' : 'free-slip',
      }),
    );
  }

  // Surface wind forcing
  rows.push(
    makeRow({
      key: 'forcing.wind.enabled',
      section: 'boundaries_forcing',
      label: 'Surface wind stress',
      units: '—',
      value: sc.physics.wind.enabled,
      defaultValue: base.physics.wind.enabled,
    }),
  );
  if (sc.physics.wind.enabled || base.physics.wind.enabled) {
    rows.push(
      makeRow({
        key: 'forcing.wind.vector',
        section: 'boundaries_forcing',
        label: '10 m wind velocity (U_w, V_w)',
        symbol: '(U_w, V_w)',
        symbolLatex: '(U_w, V_w)',
        units: 'm/s',
        value: `(${formatParamValue(sc.physics.wind.uWind)}, ${formatParamValue(sc.physics.wind.vWind)})`,
        defaultValue: `(${formatParamValue(base.physics.wind.uWind)}, ${formatParamValue(base.physics.wind.vWind)})`,
      }),
      makeRow({
        key: 'forcing.wind.scheme',
        section: 'boundaries_forcing',
        label: 'Wind drag parameterization',
        units: '—',
        value: sc.physics.wind.scheme,
        defaultValue: base.physics.wind.scheme,
      }),
    );
  }
  if (sc.windPattern && sc.windPattern.kind !== 'uniform') {
    rows.push(
      makeRow({
        key: 'forcing.wind.pattern',
        section: 'boundaries_forcing',
        label: 'Spatial wind stress curl pattern',
        symbol: 'τ₀',
        symbolLatex: '\\tau_0',
        units: 'Pa',
        value: `${sc.windPattern.kind} (τ₀=${formatParamValue(sc.windPattern.tau0)} Pa${sc.windPattern.gyreLobes ? `, lobes=${sc.windPattern.gyreLobes}` : ''})`,
        defaultValue: 'uniform',
      }),
    );
  }
  if (sc.backgroundInflow?.enabled) {
    rows.push(
      makeRow({
        key: 'forcing.background_inflow',
        section: 'boundaries_forcing',
        label: 'Background channel inflow',
        symbol: '(U₀, V₀)',
        symbolLatex: '(U_0, V_0)',
        units: 'm/s',
        value: `(${formatParamValue(sc.backgroundInflow.u0)}, ${formatParamValue(sc.backgroundInflow.v0 ?? 0)})${sc.backgroundInflow.geostrophicEta ? ', geostrophic η' : ''}`,
        defaultValue: 'Disabled',
      }),
    );
  }

  // 1D / 3D surface heat & solar flux
  if (mode === '1d_column' || mode === '3d_baroclinic') {
    const bc = sc.stage2?.baroclinic3D;
    const bbc = base.stage2?.baroclinic3D;
    rows.push(
      makeRow({
        key: 'forcing.3d.surface_heat_flux',
        section: 'boundaries_forcing',
        label: 'Net surface heat flux',
        symbol: 'Q_net',
        symbolLatex: 'Q_{\\mathrm{net}}',
        units: 'W/m²',
        value: bc?.surfaceHeatFluxWM2 ?? 0,
        defaultValue: bbc?.surfaceHeatFluxWM2 ?? 0,
      }),
      makeRow({
        key: 'forcing.3d.solar_irradiance',
        section: 'boundaries_forcing',
        label: 'Surface solar shortwave irradiance',
        symbol: 'I₀',
        symbolLatex: 'I_0',
        units: 'W/m²',
        value: bc?.solarIrradianceWM2 ?? 0,
        defaultValue: bbc?.solarIrradianceWM2 ?? 0,
      }),
      makeRow({
        key: 'forcing.3d.coare_heat_flux',
        section: 'boundaries_forcing',
        label: 'COARE bulk air–sea flux',
        units: '—',
        value: bc?.coareHeatFlux ?? false,
        defaultValue: bbc?.coareHeatFlux ?? false,
      }),
    );
  }

  // Optional V3 forcings (tides, rivers, atmosphere series)
  if (sc.tidalForcing) {
    const constituents = sc.tidalForcing.constituents
      ?.map((c) => `${c.name}(${formatParamValue(c.amplitudeM)}m)`)
      .join(', ');
    rows.push(
      makeRow({
        key: 'forcing.tidal_boundary',
        section: 'boundaries_forcing',
        label: 'Open-boundary tidal forcing',
        units: '—',
        value: `${sc.tidalForcing.mode} on [${sc.tidalForcing.edges.join(',')}]${constituents ? `: ${constituents}` : ''}`,
        defaultValue: 'Disabled',
      }),
    );
  }
  if (sc.riverDischarges && sc.riverDischarges.length > 0) {
    rows.push(
      makeRow({
        key: 'forcing.rivers',
        section: 'boundaries_forcing',
        label: 'River / point discharges',
        units: 'count',
        value: `${sc.riverDischarges.length} (${sc.riverDischarges.map((r) => r.name).join(', ')})`,
        defaultValue: 'None',
      }),
    );
  }
  if (sc.atmosphereSeries) {
    rows.push(
      makeRow({
        key: 'forcing.atmosphere_series',
        section: 'boundaries_forcing',
        label: 'Time-varying meteorological forcing',
        units: 'samples',
        value: `${sc.atmosphereSeries.timesSec.length} samples${sc.atmosphereSeries.invertedBarometer ? ' + inverted barometer' : ''}`,
        defaultValue: 'None',
      }),
    );
  }

  return rows;
}

function extractInitialConditionsRows(
  sc: ScenarioConfig,
  base: ScenarioConfig,
  mode: ExperimentMode,
): ExperimentParameterRow[] {
  const rows: ExperimentParameterRow[] = [];

  if (mode === '2d_planetary' || mode === '3d_planetary') {
    const p = sc.planetary!;
    const bp = base.planetary!;
    rows.push(
      makeRow({
        key: 'ic.planetary.preset',
        section: 'initial_conditions',
        label: 'Planetary benchmark initial state',
        units: '—',
        value: p.preset,
        defaultValue: bp.preset,
      }),
    );
    if (mode === '2d_planetary' && (p.tiltAlphaDeg !== undefined || bp.tiltAlphaDeg !== undefined)) {
      rows.push(
        makeRow({
          key: 'ic.planetary.tilt_alpha',
          section: 'initial_conditions',
          label: 'Solid-body flow tilt angle',
          symbol: 'α',
          symbolLatex: '\\alpha',
          units: 'deg',
          value: p.tiltAlphaDeg ?? 0,
          defaultValue: bp.tiltAlphaDeg ?? 0,
        }),
      );
    }
    return rows;
  }

  // Bathymetry
  rows.push(
    makeRow({
      key: 'ic.bathymetry.preset',
      section: 'initial_conditions',
      label: 'Bathymetry geometry',
      units: '—',
      value: sc.bathymetry.preset,
      defaultValue: base.bathymetry.preset,
    }),
    makeRow({
      key: 'ic.bathymetry.params',
      section: 'initial_conditions',
      label: 'Bathymetry parameters',
      symbol: 'H(x,y)',
      symbolLatex: 'H(x,y)',
      units: 'SI',
      value: formatRecordParams(sc.bathymetry.params),
      defaultValue: formatRecordParams(base.bathymetry.params),
    }),
  );

  // Free surface & velocity (2D, 2.5D, 3D)
  if (mode !== '1d_column') {
    rows.push(
      makeRow({
        key: 'ic.elevation.preset',
        section: 'initial_conditions',
        label: 'Initial free-surface preset',
        symbol: 'η₀',
        symbolLatex: '\\eta_0',
        units: '—',
        value: sc.initialElevation.preset,
        defaultValue: base.initialElevation.preset,
      }),
      makeRow({
        key: 'ic.elevation.params',
        section: 'initial_conditions',
        label: 'Initial free-surface parameters',
        units: 'SI',
        value: formatRecordParams(sc.initialElevation.params),
        defaultValue: formatRecordParams(base.initialElevation.params),
      }),
      makeRow({
        key: 'ic.velocity.preset',
        section: 'initial_conditions',
        label: 'Initial velocity preset',
        symbol: 'u₀',
        symbolLatex: '\\mathbf{u}_0',
        units: '—',
        value: sc.initialVelocity.preset,
        defaultValue: base.initialVelocity.preset,
      }),
    );
    if (Object.keys(sc.initialVelocity.params ?? {}).length > 0) {
      rows.push(
        makeRow({
          key: 'ic.velocity.params',
          section: 'initial_conditions',
          label: 'Initial velocity parameters',
          units: 'SI',
          value: formatRecordParams(sc.initialVelocity.params),
          defaultValue: formatRecordParams(base.initialVelocity.params),
        }),
      );
    }
  }

  // 2.5D initial interface
  if (mode === '2.5d_isopycnal') {
    const tl = sc.twoLayer!;
    const btl = base.twoLayer!;
    rows.push(
      makeRow({
        key: 'ic.isopycnal.preset',
        section: 'initial_conditions',
        label: 'Initial pycnocline interface preset',
        units: '—',
        value: tl.initialInterfacePreset,
        defaultValue: btl.initialInterfacePreset,
      }),
      makeRow({
        key: 'ic.isopycnal.amp',
        section: 'initial_conditions',
        label: 'Interface displacement amplitude',
        symbol: 'η₂,0',
        symbolLatex: '\\eta_{2,0}',
        units: 'm',
        value: tl.interfaceAmp,
        defaultValue: btl.interfaceAmp,
      }),
      makeRow({
        key: 'ic.isopycnal.sigma',
        section: 'initial_conditions',
        label: 'Interface horizontal length scale',
        symbol: 'σ_int',
        symbolLatex: '\\sigma_{\\mathrm{int}}',
        units: 'm',
        value: tl.interfaceSigma,
        defaultValue: btl.interfaceSigma,
      }),
    );
  }

  // 1D / 3D baroclinic initial T, S, stratification & vortex parameters
  if (mode === '1d_column' || mode === '3d_baroclinic') {
    const bc = sc.stage2?.baroclinic3D;
    const bbc = base.stage2?.baroclinic3D;
    rows.push(
      makeRow({
        key: 'ic.3d.preset',
        section: 'initial_conditions',
        label: '3D/1D baroclinic initial profile',
        units: '—',
        value: bc?.initial3dPreset ?? 'stratified_linear',
        defaultValue: bbc?.initial3dPreset ?? 'stratified_linear',
      }),
      makeRow({
        key: 'ic.3d.temp0',
        section: 'initial_conditions',
        label: 'Reference temperature',
        symbol: 'T₀',
        symbolLatex: 'T_0',
        units: '°C',
        value: bc?.initialTempC ?? bbc?.initialTempC ?? 12.0,
        defaultValue: bbc?.initialTempC ?? 12.0,
      }),
      makeRow({
        key: 'ic.3d.salt0',
        section: 'initial_conditions',
        label: 'Reference salinity',
        symbol: 'S₀',
        symbolLatex: 'S_0',
        units: 'PSU',
        value: bc?.initialSaltPsu ?? bbc?.initialSaltPsu ?? 35.0,
        defaultValue: bbc?.initialSaltPsu ?? 35.0,
      }),
      makeRow({
        key: 'ic.3d.delta_temp',
        section: 'initial_conditions',
        label: 'Vertical temperature stratification',
        symbol: 'ΔT',
        symbolLatex: '\\Delta T',
        units: '°C',
        value: bc?.tempStratDeltaC ?? 0,
        defaultValue: bbc?.tempStratDeltaC ?? 0,
      }),
      makeRow({
        key: 'ic.3d.delta_salt',
        section: 'initial_conditions',
        label: 'Vertical salinity stratification',
        symbol: 'ΔS',
        symbolLatex: '\\Delta S',
        units: 'PSU',
        value: bc?.saltStratDeltaPsu ?? 0,
        defaultValue: bbc?.saltStratDeltaPsu ?? 0,
      }),
    );

    if (bc?.pycnoclineDepthM !== undefined || bbc?.pycnoclineDepthM !== undefined) {
      rows.push(
        makeRow({
          key: 'ic.3d.pycnocline_depth',
          section: 'initial_conditions',
          label: 'Pycnocline depth',
          symbol: 'z_pyc',
          symbolLatex: 'z_{\\mathrm{pyc}}',
          units: 'm',
          value: bc?.pycnoclineDepthM ?? 0,
          defaultValue: bbc?.pycnoclineDepthM ?? 0,
        }),
      );
    }
    if (bc?.pycnoclineWidthM !== undefined || bbc?.pycnoclineWidthM !== undefined) {
      rows.push(
        makeRow({
          key: 'ic.3d.pycnocline_width',
          section: 'initial_conditions',
          label: 'Pycnocline thickness',
          symbol: 'd_pyc',
          symbolLatex: 'd_{\\mathrm{pyc}}',
          units: 'm',
          value: bc?.pycnoclineWidthM ?? 0,
          defaultValue: bbc?.pycnoclineWidthM ?? 0,
        }),
      );
    }
    if (bc?.vortexRadiusM !== undefined) {
      rows.push(
        makeRow({
          key: 'ic.3d.vortex_radius',
          section: 'initial_conditions',
          label: 'Initial vortex / lens radius',
          symbol: 'R₀',
          symbolLatex: 'R_0',
          units: 'm',
          value: bc.vortexRadiusM,
          defaultValue: 0,
        }),
      );
    }
    if (bc?.vortexThicknessM !== undefined) {
      rows.push(
        makeRow({
          key: 'ic.3d.vortex_thickness',
          section: 'initial_conditions',
          label: 'Initial vortex / lens thickness',
          symbol: 'h₀',
          symbolLatex: 'h_0',
          units: 'm',
          value: bc.vortexThicknessM,
          defaultValue: 0,
        }),
      );
    }
    if (bc?.vortexDeltaTC !== undefined) {
      rows.push(
        makeRow({
          key: 'ic.3d.vortex_delta_t',
          section: 'initial_conditions',
          label: 'Vortex temperature anomaly',
          symbol: 'ΔT_v',
          symbolLatex: '\\Delta T_v',
          units: '°C',
          value: bc.vortexDeltaTC,
          defaultValue: 0,
        }),
      );
    }
    if (bc?.perturbMode !== undefined) {
      rows.push(
        makeRow({
          key: 'ic.3d.perturb_mode',
          section: 'initial_conditions',
          label: 'Azimuthal perturbation mode / amp',
          symbol: 'm, ε',
          symbolLatex: 'm, \\varepsilon',
          units: '—',
          value: `m=${bc.perturbMode}, ε=${formatParamValue(bc.perturbAmp ?? 0)}`,
          defaultValue: 'none',
        }),
      );
    }
  }

  // Wetting & drying (2D, 2.5D, 3D)
  if (mode === '2d_barotropic' || sc.wettingDrying.enabled) {
    rows.push(
      makeRow({
        key: 'ic.wetting_drying.enabled',
        section: 'initial_conditions',
        label: 'Wetting & drying shoreline',
        units: '—',
        value: sc.wettingDrying.enabled,
        defaultValue: base.wettingDrying.enabled,
      }),
    );
    if (sc.wettingDrying.enabled) {
      rows.push(
        makeRow({
          key: 'ic.wetting_drying.thresholds',
          section: 'initial_conditions',
          label: 'Wet–dry depth thresholds (h_dry, h_min)',
          symbol: 'h_dry, h_min',
          symbolLatex: 'h_{\\mathrm{dry}}, h_{\\min}',
          units: 'm',
          value: `(${formatParamValue(sc.wettingDrying.hDry)}, ${formatParamValue(sc.wettingDrying.hMin)})`,
          defaultValue: `(${formatParamValue(base.wettingDrying.hDry)}, ${formatParamValue(base.wettingDrying.hMin)})`,
        }),
      );
    }
  }

  // Passive tracer
  if (mode === '2d_barotropic' || sc.tracer.enabled) {
    rows.push(
      makeRow({
        key: 'ic.tracer.enabled',
        section: 'initial_conditions',
        label: 'Passive scalar tracer',
        units: '—',
        value: sc.tracer.enabled,
        defaultValue: base.tracer.enabled,
      }),
    );
    if (sc.tracer.enabled) {
      rows.push(
        makeRow({
          key: 'ic.tracer.scheme',
          section: 'initial_conditions',
          label: 'Tracer advection scheme',
          units: '—',
          value: sc.tracer.advectionScheme ?? 'tvd_mc',
          defaultValue: base.tracer.advectionScheme ?? 'tvd_mc',
        }),
        makeRow({
          key: 'ic.tracer.diffusivity',
          section: 'initial_conditions',
          label: 'Tracer horizontal diffusivity',
          symbol: 'K_C',
          symbolLatex: 'K_C',
          units: 'm²/s',
          value: sc.tracer.diffusivityK,
          defaultValue: base.tracer.diffusivityK,
        }),
        makeRow({
          key: 'ic.tracer.init',
          section: 'initial_conditions',
          label: 'Initial tracer distribution',
          units: '—',
          value: `${sc.tracer.initPreset} (${formatRecordParams(sc.tracer.params)})`,
          defaultValue: `${base.tracer.initPreset} (${formatRecordParams(base.tracer.params)})`,
        }),
      );
    }
  }

  return rows;
}

function extractCoupledDiagnosticsRows(sc: ScenarioConfig): ExperimentParameterRow[] {
  const rows: ExperimentParameterRow[] = [];

  if (sc.waterQuality?.enabled) {
    rows.push(
      makeRow({
        key: 'coupled.water_quality',
        section: 'coupled_diagnostics',
        label: 'Pelagic biogeochemistry (WaterQuality)',
        units: '—',
        value: `Enabled (K=${formatParamValue(sc.waterQuality.diffusivityK ?? 0)} m²/s)`,
        defaultValue: 'Disabled',
      }),
    );
  }
  if (sc.sediments?.enabled) {
    rows.push(
      makeRow({
        key: 'coupled.sediments',
        section: 'coupled_diagnostics',
        label: 'Cohesive sediments (Krone/Partheniades)',
        units: '—',
        value: `Enabled (w_s=${formatParamValue(sc.sediments.settlingVelocityMs ?? 0)} m/s)`,
        defaultValue: 'Disabled',
      }),
    );
  }
  if (sc.lagrangian?.enabled) {
    rows.push(
      makeRow({
        key: 'coupled.lagrangian',
        section: 'coupled_diagnostics',
        label: 'Lagrangian particle / oil weathering',
        units: '—',
        value: sc.lagrangian.oil?.enabled ? 'Enabled + Oil weathering' : 'Enabled',
        defaultValue: 'Disabled',
      }),
    );
  }
  if (sc.drifters?.enabled) {
    rows.push(
      makeRow({
        key: 'coupled.drifters',
        section: 'coupled_diagnostics',
        label: 'Lagrangian drifters',
        units: '—',
        value: `${sc.drifters.initPattern} (max ${sc.drifters.maxCount})`,
        defaultValue: 'Disabled',
      }),
    );
  }
  if (sc.dyeEmitters && sc.dyeEmitters.some((e) => e.enabled)) {
    const active = sc.dyeEmitters.filter((e) => e.enabled);
    rows.push(
      makeRow({
        key: 'coupled.dye_emitters',
        section: 'coupled_diagnostics',
        label: 'Continuous dye emitters',
        units: 'count',
        value: active.length,
        defaultValue: 0,
      }),
    );
  }
  if (sc.rhsDiagnostics?.enabled) {
    rows.push(
      makeRow({
        key: 'coupled.rhs_diagnostics',
        section: 'coupled_diagnostics',
        label: 'Online momentum RHS term budget',
        units: '—',
        value: true,
        defaultValue: false,
      }),
    );
  }
  if (sc.fluxBoxes && sc.fluxBoxes.length > 0) {
    rows.push(
      makeRow({
        key: 'coupled.flux_boxes',
        section: 'coupled_diagnostics',
        label: 'Online C-grid flux boxes',
        units: 'count',
        value: sc.fluxBoxes.length,
        defaultValue: 0,
      }),
    );
  }
  if (sc.mooringProbes && sc.mooringProbes.length > 0) {
    rows.push(
      makeRow({
        key: 'coupled.mooring_probes',
        section: 'coupled_diagnostics',
        label: 'Mooring time-series probes',
        units: 'count',
        value: sc.mooringProbes.length,
        defaultValue: 0,
      }),
    );
  }

  return rows;
}

// ---------------------------------------------------------------------------
// Derived Physical Scales & Cross-Model Equivalence Table
// ---------------------------------------------------------------------------

function computeDerivedScales(sc: ScenarioConfig, mode: ExperimentMode): DerivedScaleRow[] {
  const scales: DerivedScaleRow[] = [];
  const totalSec = sc.time.dt * sc.time.numSteps;
  scales.push({
    key: 'derived.duration',
    label: 'Total simulated duration',
    symbol: 'T_end',
    symbolLatex: 'T_{\\mathrm{end}}',
    units: 's',
    value: formatDurationHuman(totalSec),
  });

  if (mode === '2d_planetary' || mode === '3d_planetary') {
    const p = sc.planetary!;
    const cellsHoriz = 6 * p.nc * p.nc;
    const dxEq = (Math.PI * p.radiusM) / (2 * p.nc);
    const c0 = Math.sqrt(p.gravityMs2 * Math.max(1, p.meanDepthM));
    const cfl = (c0 * sc.time.dt) / dxEq;
    scales.push(
      {
        key: 'derived.planetary.cells',
        label: 'Total active cells',
        symbol: 'N_cells',
        symbolLatex: 'N_{\\mathrm{cells}}',
        units: 'cells',
        value:
          mode === '3d_planetary'
            ? `${(cellsHoriz * (p.nz ?? 6)).toLocaleString()} (6×${p.nc}²×${p.nz ?? 6})`
            : `${cellsHoriz.toLocaleString()} (6×${p.nc}²)`,
      },
      {
        key: 'derived.planetary.dx_eq',
        label: 'Equatorial cell spacing',
        symbol: 'Δx_eq',
        symbolLatex: '\\Delta x_{\\mathrm{eq}}',
        units: 'km',
        value: (dxEq / 1000).toFixed(1),
      },
      {
        key: 'derived.planetary.c0',
        label: 'External gravity-wave speed',
        symbol: 'c₀',
        symbolLatex: 'c_0',
        units: 'm/s',
        value: c0.toFixed(2),
      },
      {
        key: 'derived.planetary.cfl',
        label: 'Nominal gravity-wave CFL',
        symbol: 'CFL₀',
        symbolLatex: '\\mathrm{CFL}_0',
        units: '—',
        value: cfl.toFixed(3),
      },
    );
    return scales;
  }

  const depth0 =
    sc.stage2?.verticalGrid?.domainDepthM ??
    sc.bathymetry.params.depth0 ??
    sc.bathymetry.params.h0 ??
    100;
  const lx = sc.grid.nx * sc.grid.dx;
  const ly = sc.grid.ny * sc.grid.dy;
  const c0 = Math.sqrt(sc.physics.gravity * Math.max(1e-3, depth0));
  const f0 = sc.physics.coriolis.enabled ? Math.abs(sc.physics.coriolis.f0) : 0;

  if (mode !== '1d_column') {
    scales.push({
      key: 'derived.extent',
      label: 'Horizontal domain extent',
      symbol: 'Lₓ × Lᵧ',
      symbolLatex: 'L_x \\times L_y',
      units: 'km',
      value: `${(lx / 1000).toFixed(2)} × ${(ly / 1000).toFixed(2)}`,
    });
  }

  if (mode === '1d_column' || mode === '3d_baroclinic') {
    const nz = sc.stage2?.verticalGrid?.nz ?? 16;
    scales.push({
      key: 'derived.dz',
      label: 'Mean vertical layer thickness',
      symbol: 'Δz̄',
      symbolLatex: '\\overline{\\Delta z}',
      units: 'm',
      value: (depth0 / Math.max(1, nz)).toFixed(2),
    });
  }

  if (mode === '2.5d_isopycnal' && sc.twoLayer) {
    const gPrime =
      (sc.physics.gravity * Math.abs(sc.twoLayer.rho2 - sc.twoLayer.rho1)) /
      Math.max(1, sc.twoLayer.rho2);
    const h1 = sc.twoLayer.upperLayerRestDepth;
    const h2 = Math.max(1e-3, depth0 - h1);
    const hEff = (h1 * h2) / Math.max(1e-3, h1 + h2);
    const c1 = Math.sqrt(gPrime * hEff);
    scales.push(
      {
        key: 'derived.g_prime',
        label: 'Reduced gravity',
        symbol: "g'",
        symbolLatex: "g'",
        units: 'm/s²',
        value: gPrime.toExponential(3),
      },
      {
        key: 'derived.c1',
        label: '1st baroclinic wave speed',
        symbol: 'c₁',
        symbolLatex: 'c_1',
        units: 'm/s',
        value: c1.toFixed(3),
      },
    );
    if (f0 > 0) {
      scales.push({
        key: 'derived.rd1',
        label: '1st internal Rossby radius',
        symbol: 'R_{d,1}',
        symbolLatex: 'R_{d,1}',
        units: 'km',
        value: (c1 / f0 / 1000).toFixed(2),
      });
    }
  } else {
    scales.push({
      key: 'derived.c0',
      label: 'Barotropic gravity-wave speed',
      symbol: 'c₀',
      symbolLatex: 'c_0',
      units: 'm/s',
      value: c0.toFixed(2),
    });
    if (f0 > 0 && mode !== '1d_column') {
      scales.push({
        key: 'derived.rd0',
        label: 'Barotropic Rossby radius',
        symbol: 'R_d',
        symbolLatex: 'R_d',
        units: 'km',
        value: (c0 / f0 / 1000).toFixed(1),
      });
    }
  }

  if (mode !== '1d_column') {
    const minD = Math.min(sc.grid.dx, sc.grid.dy);
    const cfl = (c0 * sc.time.dt) / Math.max(1e-6, minD);
    scales.push({
      key: 'derived.cfl',
      label: 'Barotropic wave CFL',
      symbol: 'CFL₀',
      symbolLatex: '\\mathrm{CFL}_0',
      units: '—',
      value: cfl.toFixed(3),
    });
  }

  return scales;
}

export function buildModelCrosswalk(mode: ExperimentMode): ModelCrosswalkRow[] {
  const commonGrid: ModelCrosswalkRow = {
    concept: 'Horizontal stagger',
    shel: 'Arakawa C-grid (η/T center, u/v faces)',
    roms: 'Arakawa C-grid (ρ, u, v, ψ)',
    mohid: 'Arakawa C-grid (Z, U, V)',
    nemo: 'Arakawa C-grid (T, U, V, F)',
  };

  switch (mode) {
    case '1d_column':
      return [
        {
          concept: 'Vertical coordinate',
          shel: 'σ / Cartesian z (N_z layers)',
          roms: 'S-coordinate (N levels, 1D column)',
          mohid: 'Sigma / Cartesian (Geometry_1.dat)',
          nemo: 'z / z* 1D column (C1D)',
        },
        {
          concept: 'Turbulence closure',
          shel: 'GOTM k–ε / MY2.5 / Pacanowski–Philander',
          roms: 'GLS (k–ε, k–kl) / MY2.5 / LMD',
          mohid: 'GOTM k–ε / k–ω / Parabolic',
          nemo: 'TKE / GLS (k–ε, MY2.5)',
        },
        {
          concept: 'Equation of state',
          shel: 'UNESCO-1983 / TEOS-10 / Linear',
          roms: 'Jackett & McDougall / Linear',
          mohid: 'UNESCO-1983 / Linear',
          nemo: 'TEOS-10 / EOS-80 / Linear',
        },
      ];
    case '2d_barotropic':
      return [
        commonGrid,
        {
          concept: 'Open boundary (OBC)',
          shel: 'Flather / Radiative / Sponge',
          roms: 'Flather + Chapman / RadNud',
          mohid: 'Flather / Radiation (Hydrodynamic)',
          nemo: 'Flather (BDY) / Orlanski',
        },
        {
          concept: 'Wetting & drying',
          shel: 'h_dry / h_min depth threshold',
          roms: 'WET_DRY (Dcrit)',
          mohid: 'MIN_DEPTH / Intertidal',
          nemo: 'ln_wd_il / rn_wdmin',
        },
      ];
    case '2.5d_isopycnal':
      return [
        commonGrid,
        {
          concept: 'Vertical representation',
          shel: 'N_L stacked isopycnal layers (ρ_k, h_k)',
          roms: 'Multi-layer ρ-class / S-coord equivalent',
          mohid: 'Multi-layer density-stratified equivalent',
          nemo: 'Isopycnal / MOM6 / MICOM native layers',
        },
        {
          concept: 'Layer advection',
          shel: 'Beckers U5/MP5 + SSP-RK3',
          roms: 'U3 / HSIMT / MPDATA',
          mohid: 'TVD / Upwind',
          nemo: 'FCT / UBS / TVD',
        },
      ];
    case '3d_baroclinic':
      return [
        commonGrid,
        {
          concept: 'Vertical coordinate',
          shel: 'σ, Cartesian z, or σ-top hybrid (CSR)',
          roms: 'Terrain-following s-coordinate',
          mohid: 'Sigma / Cartesian / Hybrid',
          nemo: 'z-partial-step (zps) / s-coordinate',
        },
        {
          concept: 'Baroclinic PG',
          shel: '4th-order cubic-spline Density-Jacobian',
          roms: 'Shchepetkin & McWilliams (2003) DJ',
          mohid: 'Hydrostatic pressure gradient',
          nemo: 'Standard / s-coord pressure Jacobian',
        },
        {
          concept: 'Free-surface / Rigid-lid',
          shel: 'barotropicCoupling (true=FS, false=RL)',
          roms: 'Split-explicit free surface',
          mohid: 'Semi-implicit free surface',
          nemo: 'Split-explicit / filtered free surface',
        },
      ];
    case '2d_planetary':
    case '3d_planetary':
      return [
        {
          concept: 'Spherical mesh',
          shel: 'Equiangular Gnomonic Cubed-Sphere (6×N_c²)',
          roms: 'Curvilinear spherical (ξ, η)',
          mohid: 'Lat–Lon spherical grid',
          nemo: 'Tripolar ORCA / Cubed-Sphere (MITgcm/FV3)',
        },
        {
          concept: 'Horizontal dissipation',
          shel: '4th-order hyperdiffusion (ν₄*)',
          roms: 'Biharmonic viscosity (visc4)',
          mohid: 'Smagorinsky / Biharmonic',
          nemo: 'Biharmonic (rn_ahm_0_blp)',
        },
        {
          concept: '3D vertical coord.',
          shel: mode === '3d_planetary' ? 'σ-Atmosphere or Boussinesq Ocean' : 'Single barotropic layer',
          roms: 'Terrain-following s-coordinate',
          mohid: 'Sigma / Cartesian z',
          nemo: 'z* / s-coordinate (ocean) / σ-p (GCM)',
        },
      ];
  }
}

// ---------------------------------------------------------------------------
// Public Builders
// ---------------------------------------------------------------------------

export interface BuildExperimentContractOptions {
  modeOverride?: ExperimentMode;
  generatedAtIso?: string;
}

/**
 * Build the univocal `ExperimentSetupContract` for any SHEL `ScenarioConfig`.
 */
export function buildExperimentContract(
  scenario: ScenarioConfig,
  options: BuildExperimentContractOptions = {},
): ExperimentSetupContract {
  const mode = options.modeOverride ?? inferExperimentMode(scenario);
  const baseline = createModeBaselineScenario(mode);
  const modeMeta = EXPERIMENT_MODE_META[mode];

  const isPlanetary = mode === '2d_planetary' || mode === '3d_planetary';

  const parameters: ExperimentParameterRow[] = [
    ...(isPlanetary
      ? extractPlanetaryDomainRows(scenario, baseline, mode)
      : extractCartesianDomainRows(scenario, baseline, mode)),
    ...extractTimeAndNumericsRows(scenario, baseline, mode),
    ...extractPhysicsRows(scenario, baseline, mode),
    ...extractBoundariesAndForcingRows(scenario, baseline, mode),
    ...extractInitialConditionsRows(scenario, baseline, mode),
    ...extractCoupledDiagnosticsRows(scenario),
  ];

  const modifiedParameters = parameters.filter((p) => !p.isDefault).length;
  const fingerprint = computeContractFingerprint(mode, parameters);

  return {
    schemaVersion: EXPERIMENT_CONTRACT_SCHEMA,
    fingerprint,
    mode,
    modeMeta,
    experimentId: scenario.id,
    title: scenario.name,
    description: scenario.description,
    ...(scenario.teaches ? { teaches: scenario.teaches } : {}),
    isModeBaseline: scenario.id === baseline.id && modifiedParameters === 0,
    totalParameters: parameters.length,
    modifiedParameters,
    parameters,
    derivedScales: computeDerivedScales(scenario, mode),
    modelCrosswalk: buildModelCrosswalk(mode),
    generatedAtIso: options.generatedAtIso ?? new Date().toISOString(),
  };
}

/**
 * Build the pure canonical Mode Baseline `ExperimentSetupContract` for any of the 6 modes.
 */
export function buildModeBaselineContract(
  mode: ExperimentMode,
  options: { generatedAtIso?: string } = {},
): ExperimentSetupContract {
  const baseline = createModeBaselineScenario(mode);
  return buildExperimentContract(baseline, {
    modeOverride: mode,
    generatedAtIso: options.generatedAtIso,
  });
}
