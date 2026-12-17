import type { ScenarioConfig } from '../../contracts';
import { computeGfdAnalyticalScales, type GfdAnalyticalScales } from '../presets-gfd/gfdPresets';

export interface CriticalSliderSpec {
  id: string;
  label: string;
  symbol: string;
  unit: string;
  min: number;
  max: number;
  step: number;
  value: number;
  /** Formatted display value (e.g. '300', '1.00×10⁻⁴', '0.62') */
  displayValue: string;
  /** Live dimensionless / physical feedback badge (e.g. 'Vortex Street (47 < Re < 250)') */
  regimeHint?: string;
  /** Optional Lexicon entry ID for clickable '?' jump link */
  lexiconId?: string;
  /** Pure updater returning a new ScenarioConfig when the slider moves */
  apply: (scenario: ScenarioConfig, nextValue: number) => ScenarioConfig;
}

function clamp(v: number, lo: number, hi: number): number {
  return Math.max(lo, Math.min(hi, v));
}

function fmtLen(m: number | null): string {
  if (m === null || !Number.isFinite(m)) return '—';
  if (m >= 1000) return `${(m / 1000).toFixed(m >= 100_000 ? 0 : 1)} km`;
  return `${m.toFixed(1)} m`;
}

function fmtSci(v: number): string {
  if (Math.abs(v) < 1e-18) return '0';
  return v.toExponential(2);
}

/**
 * Resolve 2–4 dynamic critical-parameter sliders tailored to the active use-case
 * (covering all 44 curated presets plus any custom newly built model).
 */
export function resolveCriticalSliders(
  scenario: ScenarioConfig,
  precomputedScales?: GfdAnalyticalScales,
): CriticalSliderSpec[] {
  const scales = precomputedScales ?? computeGfdAnalyticalScales(scenario);
  const sliders: CriticalSliderSpec[] = [];
  const p = scenario.bathymetry.params;
  const isStage2 = Boolean(scenario.stage2?.enabled);
  const bc3d = isStage2 && scenario.stage2?.baroclinic3D?.enabled ? scenario.stage2.baroclinic3D : null;
  const preset3d = bc3d?.initial3dPreset;

  // -------------------------------------------------------------------------
  // 1. VON KARMAN ISLAND WAKE (Direct Reynolds Number Re slider!)
  // -------------------------------------------------------------------------
  if (
    scenario.id === 'b1-von-karman-sustained' ||
    (scenario.bathymetry.preset === 'island' && scenario.backgroundInflow?.enabled)
  ) {
    const radius = Math.max(scenario.grid.dx, p.radius ?? 24 * scenario.grid.dx * 0.5);
    const D = 2 * radius;
    const u0 = Math.max(0.05, Math.abs(scenario.backgroundInflow?.u0 ?? 0.5));
    const currentRe = clamp(scales.reynoldsNumber ?? 100, 10, 500);
    const reRegime =
      currentRe < 47
        ? 'Steady laminar wake (Re < 47)'
        : currentRe <= 260
          ? 'Von Kármán vortex street'
          : 'High-Re chaotic filament shedding';

    sliders.push({
      id: 'crit-reynolds',
      label: 'Reynolds Number',
      symbol: 'Re',
      unit: '',
      min: 10,
      max: 500,
      step: 5,
      value: Math.round(currentRe / 5) * 5,
      displayValue: `${Math.round(currentRe)}`,
      regimeHint: `${reRegime} · ν=${(scenario.physics.viscosity.nu || 0).toFixed(2)} m²/s`,
      lexiconId: 'dim-reynolds',
      apply: (s, nextRe) => {
        const curR = Math.max(s.grid.dx, s.bathymetry.params.radius ?? radius);
        const curU = Math.max(0.05, Math.abs(s.backgroundInflow?.u0 ?? u0));
        const nextNu = (curU * 2 * curR) / Math.max(5, nextRe);
        return {
          ...s,
          physics: {
            ...s.physics,
            viscosity: { ...s.physics.viscosity, enabled: true, nu: Number(nextNu.toPrecision(4)) },
          },
        };
      },
    });

    sliders.push({
      id: 'crit-inflow-u0',
      label: 'Inflow Speed',
      symbol: 'U₀',
      unit: 'm/s',
      min: 0.1,
      max: 1.2,
      step: 0.05,
      value: clamp(u0, 0.1, 1.2),
      displayValue: `${u0.toFixed(2)} m/s`,
      regimeHint: scales.strouhalPeriodSec
        ? `T_shed ≈ ${scales.strouhalPeriodSec.toFixed(0)} s · Fr=${scales.froudeNumber.toFixed(3)}`
        : undefined,
      lexiconId: 'dim-mach-froude',
      apply: (s, nextU0) => ({
        ...s,
        backgroundInflow: {
          enabled: true,
          u0: nextU0,
          v0: s.backgroundInflow?.v0 ?? 0,
          geostrophicEta: s.backgroundInflow?.geostrophicEta ?? false,
        },
      }),
    });

    const minR = Math.round(scenario.grid.dx * 3);
    const maxR = Math.round(scenario.grid.dx * 22);
    sliders.push({
      id: 'crit-island-radius',
      label: 'Island Radius',
      symbol: 'R',
      unit: 'm',
      min: minR,
      max: maxR,
      step: Math.max(1, Math.round(scenario.grid.dx * 0.5)),
      value: clamp(radius, minR, maxR),
      displayValue: fmtLen(radius),
      regimeHint: `D/Δx = ${(D / scenario.grid.dx).toFixed(1)} cells`,
      apply: (s, nextR) => ({
        ...s,
        bathymetry: {
          ...s.bathymetry,
          params: { ...s.bathymetry.params, radius: nextR },
        },
      }),
    });

    return sliders;
  }

  // -------------------------------------------------------------------------
  // 2. STOMMEL / MUNK WIND-DRIVEN BETA-PLANE GYRES
  // -------------------------------------------------------------------------
  if (
    scenario.id === 'b1-stommel-gyre' ||
    scenario.id === 'b1-munk-double-gyre' ||
    (scenario.windPattern &&
      (scenario.windPattern.kind === 'single_gyre_cosine' ||
        scenario.windPattern.kind === 'double_gyre_sinusoidal'))
  ) {
    const beta11 = (scenario.physics.coriolis.beta || 0) * 1e11;
    sliders.push({
      id: 'crit-beta',
      label: 'Planetary β',
      symbol: 'β',
      unit: '×10⁻¹¹ m⁻¹s⁻¹',
      min: 0,
      max: 5.0,
      step: 0.1,
      value: clamp(beta11, 0, 5.0),
      displayValue: `${beta11.toFixed(1)}×10⁻¹¹`,
      regimeHint:
        beta11 < 0.05
          ? 'f-plane (symmetric gyre — no WBC)'
          : `δ_S=${fmtLen(scales.stommelWidthM)} · δ_M=${fmtLen(scales.munkWidthM)}`,
      lexiconId: 'var-f-beta',
      apply: (s, nextBeta11) => ({
        ...s,
        physics: {
          ...s.physics,
          coriolis: {
            ...s.physics.coriolis,
            enabled: true,
            mode: nextBeta11 > 0 ? 'beta_plane' : 'f_plane',
            beta: Number((nextBeta11 * 1e-11).toPrecision(4)),
          },
        },
      }),
    });

    if (scenario.id === 'b1-munk-double-gyre' || scenario.physics.bottomFriction.scheme !== 'linear') {
      const nu = scenario.physics.viscosity.nu || 50000;
      const nuMax = Math.max(100000, Math.round(nu * 3));
      sliders.push({
        id: 'crit-munk-nu',
        label: 'Eddy Viscosity',
        symbol: 'ν',
        unit: 'm²/s',
        min: 1000,
        max: nuMax,
        step: 1000,
        value: clamp(nu, 1000, nuMax),
        displayValue: `${Math.round(nu)} m²/s`,
        regimeHint: `Munk δ_M = ${fmtLen(scales.munkWidthM)} (${(scales.cellsPerMunkWidth ?? 0).toFixed(1)} Δx)`,
        lexiconId: 'dim-reynolds',
        apply: (s, nextNu) => ({
          ...s,
          physics: {
            ...s.physics,
            viscosity: { ...s.physics.viscosity, enabled: true, nu: nextNu },
          },
        }),
      });
    } else {
      const dragR = (scenario.physics.bottomFriction.linearDragR || 2e-3) * 1e3;
      sliders.push({
        id: 'crit-stommel-r',
        label: 'Linear Drag',
        symbol: 'r',
        unit: '×10⁻³ m/s',
        min: 0.2,
        max: 8.0,
        step: 0.2,
        value: clamp(dragR, 0.2, 8.0),
        displayValue: `${dragR.toFixed(1)}×10⁻³`,
        regimeHint: `Stommel δ_S = ${fmtLen(scales.stommelWidthM)} (${(scales.cellsPerStommelWidth ?? 0).toFixed(1)} Δx)`,
        lexiconId: 'dim-ekman',
        apply: (s, nextR) => ({
          ...s,
          physics: {
            ...s.physics,
            bottomFriction: {
              ...s.physics.bottomFriction,
              scheme: 'linear',
              linearDragR: Number((nextR * 1e-3).toPrecision(4)),
            },
          },
        }),
      });
    }

    const tau0 = scenario.windPattern?.tau0 ?? 0.12;
    sliders.push({
      id: 'crit-wind-tau0',
      label: 'Wind Stress',
      symbol: 'τ₀',
      unit: 'N/m²',
      min: 0.02,
      max: 0.4,
      step: 0.01,
      value: clamp(tau0, 0.02, 0.4),
      displayValue: `${tau0.toFixed(2)} N/m²`,
      regimeHint: `Ro = ${scales.rossbyNumber !== null ? scales.rossbyNumber.toExponential(1) : '—'}`,
      lexiconId: 'dim-rossby',
      apply: (s, nextTau) => ({
        ...s,
        windPattern: s.windPattern ? { ...s.windPattern, tau0: nextTau } : { kind: 'single_gyre_cosine', tau0: nextTau },
      }),
    });

    return sliders;
  }

  // -------------------------------------------------------------------------
  // 3. 1D VERTICAL MIXING (OWS PAPA)
  // -------------------------------------------------------------------------
  if (preset3d === 'ows_papa') {
    const uWind = scenario.physics.wind.uWind ?? 14;
    sliders.push({
      id: 'crit-papa-wind',
      label: 'Storm Wind Speed',
      symbol: 'U₁₀',
      unit: 'm/s',
      min: 0,
      max: 28,
      step: 0.5,
      value: clamp(uWind, 0, 28),
      displayValue: `${uWind.toFixed(1)} m/s`,
      regimeHint: `Ri = ${scales.richardsonNumber !== null ? scales.richardsonNumber.toFixed(2) : '—'}`,
      lexiconId: 'dim-richardson',
      apply: (s, nextW) => ({
        ...s,
        physics: { ...s.physics, wind: { ...s.physics.wind, enabled: nextW > 0, uWind: nextW } },
      }),
    });

    const qNet = bc3d?.surfaceHeatFluxWM2 ?? -200;
    sliders.push({
      id: 'crit-papa-qnet',
      label: 'Surface Heat Flux',
      symbol: 'Q_net',
      unit: 'W/m²',
      min: -450,
      max: 200,
      step: 10,
      value: clamp(qNet, -450, 200),
      displayValue: `${qNet > 0 ? '+' : ''}${Math.round(qNet)} W/m²`,
      regimeHint: qNet < 0 ? 'Convective cooling & MLD deepening' : 'Restratifying surface heating',
      apply: (s, nextQ) => ({
        ...s,
        stage2: s.stage2
          ? {
              ...s.stage2,
              baroclinic3D: s.stage2.baroclinic3D
                ? { ...s.stage2.baroclinic3D, surfaceHeatFluxWM2: nextQ }
                : undefined,
            }
          : undefined,
      }),
    });

    const f4 = (scenario.physics.coriolis.f0 || 1.117e-4) * 1e4;
    sliders.push({
      id: 'crit-f0',
      label: 'Coriolis Parameter',
      symbol: 'f₀',
      unit: '×10⁻⁴ s⁻¹',
      min: 0.2,
      max: 1.45,
      step: 0.05,
      value: clamp(f4, 0.2, 1.45),
      displayValue: `${f4.toFixed(2)}×10⁻⁴`,
      regimeHint: `Inertial period T_i = ${((2 * Math.PI) / (Math.max(0.05, f4) * 1e-4) / 3600).toFixed(1)} h`,
      lexiconId: 'dim-ekman',
      apply: (s, nextF4) => ({
        ...s,
        physics: {
          ...s.physics,
          coriolis: { ...s.physics.coriolis, enabled: true, f0: Number((nextF4 * 1e-4).toPrecision(4)) },
        },
      }),
    });

    return sliders;
  }

  // -------------------------------------------------------------------------
  // 4. 2DV NON-HYDROSTATIC SILL LEE WAVES & HYDRAULIC JUMP
  // -------------------------------------------------------------------------
  if (preset3d === 'lee_waves_sill') {
    const u0 = bc3d?.vortexPeakSpeedMs ?? 0.42;
    const frT = scales.internalFroudeNumber ?? 0.62;
    const frHint =
      frT < 0.35
        ? `Fr_t=${frT.toFixed(2)} (upstream blocking)`
        : frT <= 1.05
          ? `Fr_t=${frT.toFixed(2)} (lee waves + hydraulic jump)`
          : `Fr_t=${frT.toFixed(2)} (supercritical shooting flow)`;

    sliders.push({
      id: 'crit-sill-u0',
      label: 'Baroclinic Inflow',
      symbol: 'U₀',
      unit: 'm/s',
      min: 0.1,
      max: 1.0,
      step: 0.02,
      value: clamp(u0, 0.1, 1.0),
      displayValue: `${u0.toFixed(2)} m/s`,
      regimeHint: frHint,
      lexiconId: 'dim-mach-froude',
      apply: (s, nextU) => ({
        ...s,
        stage2: s.stage2
          ? {
              ...s.stage2,
              baroclinic3D: s.stage2.baroclinic3D
                ? { ...s.stage2.baroclinic3D, vortexPeakSpeedMs: nextU }
                : undefined,
            }
          : undefined,
      }),
    });

    const dT = bc3d?.tempStratDeltaC ?? 10.0;
    sliders.push({
      id: 'crit-sill-dt',
      label: 'Stratification',
      symbol: 'ΔT',
      unit: '°C',
      min: 2,
      max: 20,
      step: 0.5,
      value: clamp(dT, 2, 20),
      displayValue: `${dT.toFixed(1)} °C`,
      regimeHint: `N = ${scales.buoyancyFreqS1 ? scales.buoyancyFreqS1.toExponential(2) : '—'} s⁻¹`,
      lexiconId: 'dim-richardson',
      apply: (s, nextDT) => ({
        ...s,
        stage2: s.stage2
          ? {
              ...s.stage2,
              baroclinic3D: s.stage2.baroclinic3D
                ? { ...s.stage2.baroclinic3D, tempStratDeltaC: nextDT }
                : undefined,
            }
          : undefined,
      }),
    });

    const sillH = p.amp ?? 45;
    sliders.push({
      id: 'crit-sill-h',
      label: 'Sill Height',
      symbol: 'h_m',
      unit: 'm',
      min: 10,
      max: Math.round(scales.depthMeanM * 0.7),
      step: 1,
      value: clamp(sillH, 10, Math.round(scales.depthMeanM * 0.7)),
      displayValue: `${Math.round(sillH)} m`,
      regimeHint: `h_m/H = ${(sillH / scales.depthMeanM).toFixed(2)}`,
      apply: (s, nextH) => ({
        ...s,
        bathymetry: { ...s.bathymetry, params: { ...s.bathymetry.params, amp: nextH } },
      }),
    });

    return sliders;
  }

  // -------------------------------------------------------------------------
  // 5. 3D BAROCLINIC VORTICES (Verzicco, Mahdinia, Tartinville)
  // -------------------------------------------------------------------------
  if (
    preset3d === 'verzicco_cylinder' ||
    preset3d === 'mahdinia_gaussian' ||
    preset3d === 'tartinville_cylinder'
  ) {
    const f4 = (scenario.physics.coriolis.f0 || 1.0e-4) * 1e4;
    sliders.push({
      id: 'crit-vortex-f0',
      label: 'Coriolis Parameter',
      symbol: 'f₀',
      unit: '×10⁻⁴ s⁻¹',
      min: 0.2,
      max: 2.0,
      step: 0.05,
      value: clamp(f4, 0.2, 2.0),
      displayValue: `${f4.toFixed(2)}×10⁻⁴`,
      regimeHint: `R_d1=${fmtLen(scales.internalRossbyRadiusM)} · Bu=${scales.burgerNumber !== null ? scales.burgerNumber.toFixed(2) : '—'}`,
      lexiconId: 'dim-burger',
      apply: (s, nextF4) => ({
        ...s,
        physics: {
          ...s.physics,
          coriolis: { ...s.physics.coriolis, enabled: true, f0: Number((nextF4 * 1e-4).toPrecision(4)) },
        },
      }),
    });

    if (preset3d === 'tartinville_cylinder') {
      const dS = bc3d?.saltStratDeltaPsu ?? 1.1;
      sliders.push({
        id: 'crit-vortex-ds',
        label: 'Salinity Anomaly',
        symbol: 'ΔS',
        unit: 'psu',
        min: 0.3,
        max: 4.0,
        step: 0.1,
        value: clamp(dS, 0.3, 4.0),
        displayValue: `${dS.toFixed(1)} psu`,
        regimeHint: `Bu = ${scales.burgerNumber !== null ? scales.burgerNumber.toFixed(2) : '—'} (m=2 @ Bu~0.7)`,
        lexiconId: 'dim-burger',
        apply: (s, nextDS) => ({
          ...s,
          stage2: s.stage2
            ? {
                ...s.stage2,
                baroclinic3D: s.stage2.baroclinic3D
                  ? { ...s.stage2.baroclinic3D, saltStratDeltaPsu: nextDS }
                  : undefined,
              }
            : undefined,
        }),
      });
    } else {
      const isMahd = preset3d === 'mahdinia_gaussian';
      const dT = isMahd ? (bc3d?.tempStratDeltaC ?? 6.0) : (bc3d?.vortexDeltaTC ?? 3.5);
      sliders.push({
        id: 'crit-vortex-dt',
        label: isMahd ? 'Background Stratification' : 'Warm-Lens Anomaly',
        symbol: 'ΔT',
        unit: '°C',
        min: 0.5,
        max: 12.0,
        step: 0.25,
        value: clamp(dT, 0.5, 12.0),
        displayValue: `${dT.toFixed(2)} °C`,
        regimeHint: `c₁=${scales.internalWaveSpeedMs ? scales.internalWaveSpeedMs.toFixed(2) : '—'} m/s · Bu=${scales.burgerNumber !== null ? scales.burgerNumber.toFixed(2) : '—'}`,
        lexiconId: 'dim-burger',
        apply: (s, nextDT) => ({
          ...s,
          stage2: s.stage2
            ? {
                ...s.stage2,
                baroclinic3D: s.stage2.baroclinic3D
                  ? isMahd
                    ? { ...s.stage2.baroclinic3D, tempStratDeltaC: nextDT }
                    : { ...s.stage2.baroclinic3D, vortexDeltaTC: nextDT }
                  : undefined,
              }
            : undefined,
        }),
      });
    }

    const r0 = bc3d?.vortexRadiusM ?? 4000;
    const minR = Math.round(scenario.grid.dx * 2);
    const maxR = Math.round(scenario.grid.dx * Math.min(scenario.grid.nx, scenario.grid.ny) * 0.35);
    sliders.push({
      id: 'crit-vortex-r0',
      label: 'Vortex Radius',
      symbol: 'R₀',
      unit: 'm',
      min: minR,
      max: Math.max(minR + 500, maxR),
      step: Math.max(100, Math.round(scenario.grid.dx * 0.25)),
      value: clamp(r0, minR, Math.max(minR + 500, maxR)),
      displayValue: fmtLen(r0),
      regimeHint: `Ro=${scales.rossbyNumber !== null ? scales.rossbyNumber.toFixed(2) : '—'} · δ=${scales.aspectRatio.toFixed(3)}`,
      lexiconId: 'dim-rossby',
      apply: (s, nextR0) => ({
        ...s,
        stage2: s.stage2
          ? {
              ...s.stage2,
              baroclinic3D: s.stage2.baroclinic3D
                ? { ...s.stage2.baroclinic3D, vortexRadiusM: nextR0 }
                : undefined,
            }
          : undefined,
      }),
    });

    return sliders;
  }

  // -------------------------------------------------------------------------
  // 6. OTHER 3D / 2DV BAROCLINIC PRESETS (Lock-Exchange, Soliton, Holmboe, Upwelling, Eady, Taylor, etc.)
  // -------------------------------------------------------------------------
  if (bc3d) {
    if (scenario.physics.coriolis.enabled) {
      const f4 = (scenario.physics.coriolis.f0 || 1.0e-4) * 1e4;
      sliders.push({
        id: 'crit-3d-f0',
        label: 'Coriolis Parameter',
        symbol: 'f₀',
        unit: '×10⁻⁴ s⁻¹',
        min: 0.0,
        max: 2.0,
        step: 0.05,
        value: clamp(f4, 0.0, 2.0),
        displayValue: `${f4.toFixed(2)}×10⁻⁴`,
        regimeHint: `R_d1=${fmtLen(scales.internalRossbyRadiusM)} · Ro=${scales.rossbyNumber !== null ? scales.rossbyNumber.toFixed(2) : '—'}`,
        lexiconId: 'dim-rossby',
        apply: (s, nextF4) => ({
          ...s,
          physics: {
            ...s.physics,
            coriolis: {
              ...s.physics.coriolis,
              enabled: nextF4 > 0,
              f0: Number((nextF4 * 1e-4).toPrecision(4)),
            },
          },
        }),
      });
    }

    if (scenario.physics.wind.enabled) {
      const wSpd = Math.hypot(scenario.physics.wind.uWind, scenario.physics.wind.vWind);
      const isAlongY = Math.abs(scenario.physics.wind.vWind) >= Math.abs(scenario.physics.wind.uWind);
      const signedW = isAlongY ? scenario.physics.wind.vWind : scenario.physics.wind.uWind;
      sliders.push({
        id: 'crit-3d-wind',
        label: isAlongY ? 'Alongshore Wind (v)' : 'Zonal Wind (u)',
        symbol: 'U_w',
        unit: 'm/s',
        min: -20,
        max: 20,
        step: 0.5,
        value: clamp(signedW, -20, 20),
        displayValue: `${signedW.toFixed(1)} m/s`,
        regimeHint: `|W|=${wSpd.toFixed(1)} m/s · Ek=${scales.ekmanNumber ? scales.ekmanNumber.toExponential(1) : '—'}`,
        lexiconId: 'dim-ekman',
        apply: (s, nextW) => ({
          ...s,
          physics: {
            ...s.physics,
            wind: {
              ...s.physics.wind,
              enabled: true,
              uWind: isAlongY ? s.physics.wind.uWind : nextW,
              vWind: isAlongY ? nextW : s.physics.wind.vWind,
            },
          },
        }),
      });
    }

    if (preset3d === 'deep_convection') {
      const qNet = bc3d.surfaceHeatFluxWM2 ?? -600;
      sliders.push({
        id: 'crit-conv-q',
        label: 'Surface Cooling',
        symbol: 'Q₀',
        unit: 'W/m²',
        min: -1200,
        max: -50,
        step: 25,
        value: clamp(qNet, -1200, -50),
        displayValue: `${Math.round(qNet)} W/m²`,
        regimeHint: `Non-hydrostatic plumes · δ=${scales.aspectRatio.toFixed(2)}`,
        apply: (s, nextQ) => ({
          ...s,
          stage2: s.stage2
            ? {
                ...s.stage2,
                baroclinic3D: s.stage2.baroclinic3D
                  ? { ...s.stage2.baroclinic3D, surfaceHeatFluxWM2: nextQ }
                  : undefined,
              }
            : undefined,
        }),
      });
    }

    const usesSalt = Math.abs(bc3d.saltStratDeltaPsu ?? 0) > 0.1 && Math.abs(bc3d.tempStratDeltaC ?? 0) < 0.1;
    if (usesSalt) {
      const dS = Math.abs(bc3d.saltStratDeltaPsu ?? 4.0);
      sliders.push({
        id: 'crit-3d-ds',
        label: 'Salinity Contrast',
        symbol: 'ΔS',
        unit: 'psu',
        min: 0.5,
        max: 25,
        step: 0.5,
        value: clamp(dS, 0.5, 25),
        displayValue: `${dS.toFixed(1)} psu`,
        regimeHint: `c₁=${scales.internalWaveSpeedMs ? scales.internalWaveSpeedMs.toFixed(2) : '—'} m/s`,
        lexiconId: 'dim-richardson',
        apply: (s, nextDS) => ({
          ...s,
          stage2: s.stage2
            ? {
                ...s.stage2,
                baroclinic3D: s.stage2.baroclinic3D
                  ? { ...s.stage2.baroclinic3D, saltStratDeltaPsu: nextDS }
                  : undefined,
              }
            : undefined,
        }),
      });
    } else {
      const dT = Math.abs(bc3d.tempStratDeltaC ?? 6.0);
      sliders.push({
        id: 'crit-3d-dt',
        label: 'Thermal Stratification',
        symbol: 'ΔT',
        unit: '°C',
        min: 0.5,
        max: 16,
        step: 0.5,
        value: clamp(dT, 0.5, 16),
        displayValue: `${dT.toFixed(1)} °C`,
        regimeHint: `N=${scales.buoyancyFreqS1 ? scales.buoyancyFreqS1.toExponential(2) : '—'} s⁻¹ · Ri=${scales.richardsonNumber !== null ? scales.richardsonNumber.toFixed(2) : '—'}`,
        lexiconId: 'dim-richardson',
        apply: (s, nextDT) => ({
          ...s,
          stage2: s.stage2
            ? {
                ...s.stage2,
                baroclinic3D: s.stage2.baroclinic3D
                  ? { ...s.stage2.baroclinic3D, tempStratDeltaC: nextDT }
                  : undefined,
              }
            : undefined,
        }),
      });
    }

    const nuH = scenario.stage2?.horizontalViscosityNu ?? 0.1;
    const nuMax = nuH > 2 ? Math.max(20, Math.round(nuH * 4)) : 2.0;
    const nuStep = nuMax <= 2 ? 0.02 : 0.25;
    sliders.push({
      id: 'crit-3d-nuh',
      label: 'Horizontal Viscosity',
      symbol: 'ν_H',
      unit: 'm²/s',
      min: 0,
      max: nuMax,
      step: nuStep,
      value: clamp(nuH, 0, nuMax),
      displayValue: `${nuH.toFixed(nuStep < 0.1 ? 2 : 1)} m²/s`,
      regimeHint: `Re = ${scales.reynoldsNumber !== null ? scales.reynoldsNumber.toFixed(0) : '∞ (inviscid)'}`,
      lexiconId: 'dim-reynolds',
      apply: (s, nextNu) => ({
        ...s,
        stage2: s.stage2 ? { ...s.stage2, horizontalViscosityNu: nextNu } : undefined,
      }),
    });

    return sliders.slice(0, 4);
  }

  // -------------------------------------------------------------------------
  // 7. 2.5D TWO-LAYER BAROCLINIC PRESETS
  // -------------------------------------------------------------------------
  if (scenario.twoLayer?.enabled) {
    const tl = scenario.twoLayer;
    const dRho = Math.max(0.1, tl.rho2 - tl.rho1);
    sliders.push({
      id: 'crit-2l-drho',
      label: 'Layer Density Jump',
      symbol: 'Δρ',
      unit: 'kg/m³',
      min: 0.2,
      max: 8.0,
      step: 0.1,
      value: clamp(dRho, 0.2, 8.0),
      displayValue: `${dRho.toFixed(1)} kg/m³`,
      regimeHint: `g'=${scales.reducedGravityMs2 ? scales.reducedGravityMs2.toFixed(3) : '—'} m/s² · c₁=${scales.internalWaveSpeedMs ? scales.internalWaveSpeedMs.toFixed(2) : '—'} m/s`,
      lexiconId: 'dim-burger',
      apply: (s, nextDRho) => ({
        ...s,
        twoLayer: s.twoLayer ? { ...s.twoLayer, rho2: Number((s.twoLayer.rho1 + nextDRho).toFixed(2)) } : undefined,
      }),
    });

    const f4 = (scenario.physics.coriolis.f0 || 1.0e-4) * 1e4;
    sliders.push({
      id: 'crit-2l-f0',
      label: 'Coriolis Parameter',
      symbol: 'f₀',
      unit: '×10⁻⁴ s⁻¹',
      min: 0.0,
      max: 2.0,
      step: 0.05,
      value: clamp(f4, 0, 2.0),
      displayValue: `${f4.toFixed(2)}×10⁻⁴`,
      regimeHint: `R_d1=${fmtLen(scales.internalRossbyRadiusM)} · Bu=${scales.burgerNumber !== null ? scales.burgerNumber.toFixed(2) : '—'}`,
      lexiconId: 'dim-burger',
      apply: (s, nextF4) => ({
        ...s,
        physics: {
          ...s.physics,
          coriolis: { ...s.physics.coriolis, enabled: nextF4 > 0, f0: Number((nextF4 * 1e-4).toPrecision(4)) },
        },
      }),
    });

    const h1Max = Math.max(10, Math.round(scales.depthMeanM * 0.75));
    sliders.push({
      id: 'crit-2l-h1',
      label: 'Upper Layer Depth',
      symbol: 'h₁',
      unit: 'm',
      min: Math.max(2, Math.round(scales.depthMeanM * 0.1)),
      max: h1Max,
      step: Math.max(1, Math.round(scales.depthMeanM * 0.02)),
      value: clamp(tl.upperLayerRestDepth, 2, h1Max),
      displayValue: `${tl.upperLayerRestDepth.toFixed(0)} m`,
      regimeHint: `h₁/H = ${(tl.upperLayerRestDepth / scales.depthMeanM).toFixed(2)}`,
      apply: (s, nextH1) => ({
        ...s,
        twoLayer: s.twoLayer ? { ...s.twoLayer, upperLayerRestDepth: nextH1 } : undefined,
      }),
    });

    return sliders;
  }

  // -------------------------------------------------------------------------
  // 8. GENERAL 2D BAROTROPIC (Coriolis, Beta-Plane, Wind, Waves, Custom Models)
  // -------------------------------------------------------------------------
  if (scenario.physics.coriolis.enabled) {
    const isEquatorial =
      scenario.physics.coriolis.mode === 'beta_plane' && Math.abs(scenario.physics.coriolis.f0) < 1e-12;
    if (!isEquatorial) {
      const f4 = (scenario.physics.coriolis.f0 || 1e-4) * 1e4;
      sliders.push({
        id: 'crit-2d-f0',
        label: 'Coriolis Parameter',
        symbol: 'f₀',
        unit: '×10⁻⁴ s⁻¹',
        min: 0.0,
        max: 2.0,
        step: 0.05,
        value: clamp(f4, 0, 2.0),
        displayValue: `${f4.toFixed(2)}×10⁻⁴`,
        regimeHint: `R_d=${fmtLen(scales.rossbyRadiusM)} · Ro=${scales.rossbyNumber !== null ? scales.rossbyNumber.toFixed(2) : '—'}`,
        lexiconId: 'dim-rossby',
        apply: (s, nextF4) => ({
          ...s,
          physics: {
            ...s.physics,
            coriolis: { ...s.physics.coriolis, enabled: nextF4 > 0, f0: Number((nextF4 * 1e-4).toPrecision(4)) },
          },
        }),
      });
    }
    if (scenario.physics.coriolis.mode === 'beta_plane') {
      const beta11 = (scenario.physics.coriolis.beta || 2e-11) * 1e11;
      sliders.push({
        id: 'crit-2d-beta',
        label: 'Planetary β',
        symbol: 'β',
        unit: '×10⁻¹¹ m⁻¹s⁻¹',
        min: 0.2,
        max: 6.0,
        step: 0.1,
        value: clamp(beta11, 0.2, 6.0),
        displayValue: `${beta11.toFixed(1)}×10⁻¹¹`,
        regimeHint: isEquatorial
          ? `L_eq = ${fmtLen(scales.equatorialRadiusM)} (${(scales.cellsPerEquatorialRadius ?? 0).toFixed(1)} Δy)`
          : `L_β = ${fmtLen(scales.rhinesScaleM)}`,
        lexiconId: 'var-f-beta',
        apply: (s, nextB11) => ({
          ...s,
          physics: {
            ...s.physics,
            coriolis: { ...s.physics.coriolis, enabled: true, mode: 'beta_plane', beta: Number((nextB11 * 1e-11).toPrecision(4)) },
          },
        }),
      });
    }
  }

  if (scenario.physics.wind.enabled) {
    const uW = scenario.physics.wind.uWind ?? 10;
    sliders.push({
      id: 'crit-2d-wind',
      label: 'Zonal Wind Speed',
      symbol: 'U_w',
      unit: 'm/s',
      min: -25,
      max: 25,
      step: 0.5,
      value: clamp(uW, -25, 25),
      displayValue: `${uW.toFixed(1)} m/s`,
      regimeHint: `Fr = ${scales.froudeNumber.toFixed(4)}`,
      lexiconId: 'eq-wind-stress',
      apply: (s, nextW) => ({
        ...s,
        physics: { ...s.physics, wind: { ...s.physics.wind, enabled: true, uWind: nextW } },
      }),
    });
  }

  // Water Depth H₀ (scales gravity wave speed c = √(gH), Fr, Rd)
  const depthKey =
    p.depth0 !== undefined
      ? 'depth0'
      : p.depth !== undefined
        ? 'depth'
        : p.depthDeep !== undefined
          ? 'depthDeep'
          : 'depth0';
  const curH = scales.depthMeanM;
  const minH = Math.max(1, Number((curH * 0.25).toPrecision(2)));
  const maxH = Math.max(minH + 5, Number((curH * 3.0).toPrecision(2)));
  const stepH = Math.max(0.5, Number(((maxH - minH) / 50).toPrecision(1)));
  sliders.push({
    id: 'crit-2d-depth',
    label: 'Mean Depth',
    symbol: 'H₀',
    unit: 'm',
    min: minH,
    max: maxH,
    step: stepH,
    value: clamp(curH, minH, maxH),
    displayValue: `${curH.toFixed(curH < 20 ? 1 : 0)} m`,
    regimeHint: `c = ${scales.gravityWaveSpeedMs.toFixed(1)} m/s · Fr = ${scales.froudeNumber.toFixed(3)}`,
    lexiconId: 'dim-mach-froude',
    apply: (s, nextH) => ({
      ...s,
      bathymetry: {
        ...s.bathymetry,
        params: { ...s.bathymetry.params, [depthKey]: nextH },
      },
    }),
  });

  // Eddy viscosity (scales Re) when enabled or as universal fallback
  if (scenario.physics.viscosity.enabled || sliders.length < 3) {
    const nu = scenario.physics.viscosity.nu || 10;
    const nuMax = Math.max(50, Number((nu * 4).toPrecision(2)));
    const nuStep = Math.max(0.5, Number((nuMax / 50).toPrecision(1)));
    sliders.push({
      id: 'crit-2d-nu',
      label: 'Eddy Viscosity',
      symbol: 'ν',
      unit: 'm²/s',
      min: 0,
      max: nuMax,
      step: nuStep,
      value: clamp(nu, 0, nuMax),
      displayValue: nu < 10 ? `${nu.toFixed(1)} m²/s` : `${Math.round(nu)} m²/s`,
      regimeHint: `Re = ${scales.reynoldsNumber !== null ? fmtSci(scales.reynoldsNumber) : '∞ (inviscid)'}`,
      lexiconId: 'dim-reynolds',
      apply: (s, nextNu) => ({
        ...s,
        physics: {
          ...s.physics,
          viscosity: { ...s.physics.viscosity, enabled: nextNu > 0, nu: nextNu },
        },
      }),
    });
  }

  return sliders.slice(0, 4);
}
