/**
 * Spatial scale-bar computation and active wind-forcing direction/intensity resolver
 * shared across Live Lab (`Map2DViewport`, `VerticalSlice2DPanel`) and Model Builder.
 */

import type { ScenarioConfig } from '../../contracts';

export interface ScaleBarSpec {
  meters: number;
  pxWidth: number;
  label: string;
}

const NICE_SCALE_STEPS_M = [
  0.2, 0.5, 1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 2500, 5000, 10000,
  20000, 25000, 50000, 100000, 200000, 250000, 500000, 1000000, 2000000, 5000000,
];

export function formatDistanceLabel(meters: number): string {
  if (!Number.isFinite(meters) || meters <= 0) return '0 m';
  if (meters >= 1000) {
    const km = meters / 1000;
    return Number.isInteger(km) ? `${km} km` : `${km.toFixed(1)} km`;
  }
  return meters < 1 ? `${meters.toFixed(1)} m` : `${Math.round(meters)} m`;
}

/**
 * Pick a clean 1-2-5 physical scale bar spanning ~[52px, 160px] on a canvas plot.
 */
export function computeNiceScaleBar(
  domainMeters: number,
  plotPx: number,
  targetPx = 104,
): ScaleBarSpec | null {
  if (!Number.isFinite(domainMeters) || domainMeters <= 0 || plotPx < 60) return null;
  const metersPerPx = domainMeters / plotPx;
  const idealMeters = metersPerPx * targetPx;

  let bestMeters = NICE_SCALE_STEPS_M[0];
  let bestErr = Infinity;
  for (const cand of NICE_SCALE_STEPS_M) {
    const px = cand / metersPerPx;
    if (px < 44 || px > Math.min(plotPx * 0.42, 180)) continue;
    const err = Math.abs(Math.log(cand / idealMeters));
    if (err < bestErr) {
      bestErr = err;
      bestMeters = cand;
    }
  }
  const pxWidth = bestMeters / metersPerPx;
  if (pxWidth < 28 || pxWidth > plotPx * 0.5) {
    const fallbackMeters = idealMeters;
    return {
      meters: fallbackMeters,
      pxWidth: Math.min(plotPx * 0.35, targetPx),
      label: formatDistanceLabel(fallbackMeters),
    };
  }
  return {
    meters: bestMeters,
    pxWidth,
    label: formatDistanceLabel(bestMeters),
  };
}

export interface ActiveWindSummary {
  uWindMs: number;
  vWindMs: number;
  speedMs: number;
  /** Characteristic wind stress magnitude |tau| [Pa = N/m^2]. */
  tauPa: number;
  /** Math angle toward which wind blows: 0 = East (+x), PI/2 = North (+y). */
  dirRad: number;
  /** Short compass label toward which wind blows (e.g. "N", "E", "SW", "Gyre"). */
  compassLabel: string;
  /** Bearing in degrees clockwise from North (0°=N, 90°=E, 180°=S, 270°=W). */
  bearingDeg: number;
  patternKind: 'uniform' | 'single_gyre_cosine' | 'double_gyre_cosine' | 'series';
  patternLabel: string;
}

const COMPASS_8 = ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW'] as const;

function vectorToCompass(u: number, v: number): { dirRad: number; bearingDeg: number; compassLabel: string } {
  const dirRad = Math.atan2(v, u);
  // Bearing clockwise from North (+y = 0 deg, +x = 90 deg)
  const bearingDeg = ((90 - (dirRad * 180) / Math.PI) % 360 + 360) % 360;
  const idx = Math.round(bearingDeg / 45) % 8;
  return { dirRad, bearingDeg, compassLabel: COMPASS_8[idx] };
}

/**
 * Resolve active wind forcing direction, speed [m/s], and stress [Pa] for any ScenarioConfig.
 * Returns `null` when wind forcing is inactive or zero.
 */
export function resolveActiveWindForcing(
  scenario: ScenarioConfig,
  simTimeSec = 0,
): ActiveWindSummary | null {
  const wind = scenario.physics.wind;
  const rhoAir = wind.rhoAir > 0 ? wind.rhoAir : 1.225;
  const cd = 1.3e-3;

  // 1. Time-varying atmosphere series takes priority if populated
  const atm = scenario.atmosphereSeries;
  if (atm && atm.timesSec.length > 0 && atm.uWindMs.length > 0) {
    const n = Math.min(atm.timesSec.length, atm.uWindMs.length, atm.vWindMs.length);
    let u = atm.uWindMs[0] ?? 0;
    let v = atm.vWindMs[0] ?? 0;
    if (n > 1) {
      if (simTimeSec >= atm.timesSec[n - 1]) {
        u = atm.uWindMs[n - 1];
        v = atm.vWindMs[n - 1];
      } else if (simTimeSec > atm.timesSec[0]) {
        for (let i = 0; i < n - 1; i++) {
          if (simTimeSec >= atm.timesSec[i] && simTimeSec <= atm.timesSec[i + 1]) {
            const span = Math.max(1e-9, atm.timesSec[i + 1] - atm.timesSec[i]);
            const f = (simTimeSec - atm.timesSec[i]) / span;
            u = atm.uWindMs[i] + f * (atm.uWindMs[i + 1] - atm.uWindMs[i]);
            v = atm.vWindMs[i] + f * (atm.vWindMs[i + 1] - atm.vWindMs[i]);
            break;
          }
        }
      }
    }
    const speedMs = Math.hypot(u, v);
    if (speedMs > 1e-4) {
      const tauPa = rhoAir * cd * speedMs * speedMs;
      const { dirRad, bearingDeg, compassLabel } = vectorToCompass(u, v);
      return {
        uWindMs: u,
        vWindMs: v,
        speedMs,
        tauPa,
        dirRad,
        compassLabel,
        bearingDeg,
        patternKind: 'series',
        patternLabel: 'Time-Series Wind',
      };
    }
  }

  // 2. Spatially varying GFD wind-stress curl patterns (Stommel / Munk gyres)
  const wp = scenario.windPattern;
  if (wp && wp.kind !== 'uniform' && Math.abs(wp.tau0) > 1e-6) {
    const tauPa = Math.abs(wp.tau0);
    const equivSpeed = Math.sqrt(tauPa / (rhoAir * cd));
    const isDouble = wp.kind === 'double_gyre_sinusoidal';
    return {
      uWindMs: wp.tau0 >= 0 ? equivSpeed : -equivSpeed,
      vWindMs: 0,
      speedMs: equivSpeed,
      tauPa,
      dirRad: 0,
      compassLabel: 'E↔W',
      bearingDeg: 90,
      patternKind: isDouble ? 'double_gyre_cosine' : 'single_gyre_cosine',
      patternLabel: isDouble ? 'Double-Gyre Curl' : 'Single-Gyre Curl',
    };
  }

  // 3. Uniform wind forcing
  if (!wind.enabled) return null;
  const u = wind.uWind ?? 0;
  const v = wind.vWind ?? 0;
  const speedMs = Math.hypot(u, v);
  if (speedMs <= 1e-4) return null;

  const cdEff =
    wind.scheme === 'matlab_piecewise'
      ? (speedMs < 11 ? 1.2 : 0.49 + 0.065 * speedMs) * 1e-3
      : cd;
  const tauPa = rhoAir * cdEff * speedMs * speedMs;
  const { dirRad, bearingDeg, compassLabel } = vectorToCompass(u, v);

  return {
    uWindMs: u,
    vWindMs: v,
    speedMs,
    tauPa,
    dirRad,
    compassLabel,
    bearingDeg,
    patternKind: 'uniform',
    patternLabel: 'Uniform Wind',
  };
}

/**
 * Draw a crisp cartographic spatial scale bar onto a Canvas2D context.
 */
export function drawCanvasScaleBar(
  ctx: CanvasRenderingContext2D,
  xRight: number,
  yBottom: number,
  spec: ScaleBarSpec,
): void {
  const padX = 7;
  const boxW = Math.max(spec.pxWidth + padX * 2, 68);
  const boxH = 26;
  const x0 = xRight - boxW;
  const y0 = yBottom - boxH;

  ctx.save();
  ctx.fillStyle = 'rgba(2, 6, 23, 0.78)';
  ctx.strokeStyle = 'rgba(148, 163, 184, 0.35)';
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.roundRect(x0, y0, boxW, boxH, 4);
  ctx.fill();
  ctx.stroke();

  const barX0 = x0 + (boxW - spec.pxWidth) * 0.5;
  const barX1 = barX0 + spec.pxWidth;
  const barY = y0 + boxH - 6;

  // Alternating crisp white/cyan scale bar segments with end ticks
  const half = spec.pxWidth * 0.5;
  ctx.fillStyle = '#e2e8f0';
  ctx.fillRect(barX0, barY - 2, half, 3);
  ctx.fillStyle = '#38bdf8';
  ctx.fillRect(barX0 + half, barY - 2, half, 3);

  ctx.strokeStyle = '#f8fafc';
  ctx.lineWidth = 1.2;
  ctx.beginPath();
  ctx.moveTo(barX0, barY - 5);
  ctx.lineTo(barX0, barY + 2);
  ctx.moveTo(barX0 + half, barY - 3.5);
  ctx.lineTo(barX0 + half, barY + 1.5);
  ctx.moveTo(barX1, barY - 5);
  ctx.lineTo(barX1, barY + 2);
  ctx.stroke();

  ctx.fillStyle = '#f1f5f9';
  ctx.font = 'bold 9.5px ui-monospace, SFMono-Regular, monospace';
  ctx.textAlign = 'center';
  ctx.textBaseline = 'top';
  ctx.fillText(spec.label, x0 + boxW * 0.5, y0 + 3);
  ctx.restore();
}

/**
 * Draw a compact Wind Forcing Direction & Intensity compass widget onto a Canvas2D context.
 */
export function drawCanvasWindCompass(
  ctx: CanvasRenderingContext2D,
  xRight: number,
  yTop: number,
  wind: ActiveWindSummary,
  /** Optional 2DV slice unit vector (tx, ty) to show along-plane vs cross-plane projection. */
  sliceUnitVec?: [number, number],
): void {
  const boxW = 128;
  const boxH = 44;
  const x0 = xRight - boxW;
  const y0 = yTop;

  ctx.save();
  ctx.fillStyle = 'rgba(2, 6, 23, 0.84)';
  ctx.strokeStyle = 'rgba(56, 189, 248, 0.5)';
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.roundRect(x0, y0, boxW, boxH, 5);
  ctx.fill();
  ctx.stroke();

  // Left circular compass dial (radius 14px)
  const cx = x0 + 21;
  const cy = y0 + boxH * 0.5;
  const r = 14;

  ctx.strokeStyle = 'rgba(148, 163, 184, 0.45)';
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.arc(cx, cy, r, 0, Math.PI * 2);
  ctx.stroke();

  // Tiny N tick at top
  ctx.fillStyle = '#94a3b8';
  ctx.font = 'bold 7px ui-monospace, SFMono-Regular, monospace';
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.fillText('N', cx, cy - r + 4.5);

  if (wind.patternKind === 'single_gyre_cosine' || wind.patternKind === 'double_gyre_cosine') {
    // Opposing zonal wind-stress curl arrows (Westerlies top, Trades bottom)
    ctx.strokeStyle = '#38bdf8';
    ctx.fillStyle = '#38bdf8';
    ctx.lineWidth = 1.6;
    // Top rightward arrow
    ctx.beginPath();
    ctx.moveTo(cx - 8, cy - 3);
    ctx.lineTo(cx + 8, cy - 3);
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(cx + 8, cy - 3);
    ctx.lineTo(cx + 4, cy - 5.5);
    ctx.lineTo(cx + 4, cy - 0.5);
    ctx.closePath();
    ctx.fill();
    // Bottom leftward arrow
    ctx.strokeStyle = '#fbbf24';
    ctx.fillStyle = '#fbbf24';
    ctx.beginPath();
    ctx.moveTo(cx + 8, cy + 5);
    ctx.lineTo(cx - 8, cy + 5);
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(cx - 8, cy + 5);
    ctx.lineTo(cx - 4, cy + 2.5);
    ctx.lineTo(cx - 4, cy + 7.5);
    ctx.closePath();
    ctx.fill();
  } else if (sliceUnitVec) {
    // 2DV projection: right-hand rule (e_right = s, e_up = +z => e_out_of_page = s x z = (s_y, -s_x, 0))
    // - X-Z slice (s = [1, 0], West->East): southward wind (v < 0, from North) => uOut > 0 => DOT (out of page)
    // - Y-Z slice (s = [0, 1], South->North): eastward wind (u > 0, from West) => uOut > 0 => DOT (out of page)
    const uAlong = wind.uWindMs * sliceUnitVec[0] + wind.vWindMs * sliceUnitVec[1];
    const uOutOfPage = wind.uWindMs * sliceUnitVec[1] - wind.vWindMs * sliceUnitVec[0];
    if (Math.abs(uAlong) >= Math.abs(uOutOfPage) * 0.4) {
      const sign = uAlong >= 0 ? 1 : -1;
      ctx.strokeStyle = '#38bdf8';
      ctx.fillStyle = '#38bdf8';
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(cx - 8 * sign, cy + 1);
      ctx.lineTo(cx + 8 * sign, cy + 1);
      ctx.stroke();
      ctx.beginPath();
      ctx.moveTo(cx + 9 * sign, cy + 1);
      ctx.lineTo(cx + 4 * sign, cy - 2.5);
      ctx.lineTo(cx + 4 * sign, cy + 4.5);
      ctx.closePath();
      ctx.fill();
    } else {
      // Pure out-of-plane cross-wind (dot = out of page toward viewer, X = into page)
      ctx.strokeStyle = '#38bdf8';
      ctx.fillStyle = '#38bdf8';
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.arc(cx, cy + 1, 6, 0, Math.PI * 2);
      ctx.stroke();
      if (uOutOfPage > 0) {
        ctx.beginPath();
        ctx.arc(cx, cy + 1, 2.2, 0, Math.PI * 2);
        ctx.fill();
      } else {
        ctx.beginPath();
        ctx.moveTo(cx - 4, cy - 3);
        ctx.lineTo(cx + 4, cy + 5);
        ctx.moveTo(cx + 4, cy - 3);
        ctx.lineTo(cx - 4, cy + 5);
        ctx.stroke();
      }
    }
  } else {
    // Standard 2D compass arrow pointing in wind direction (canvas Y down = -v)
    const angCanvas = Math.atan2(-wind.vWindMs, wind.uWindMs);
    const len = r - 3;
    const xStart = cx - Math.cos(angCanvas) * (len * 0.65);
    const yStart = cy - Math.sin(angCanvas) * (len * 0.65);
    const xTip = cx + Math.cos(angCanvas) * len;
    const yTip = cy + Math.sin(angCanvas) * len;

    ctx.strokeStyle = '#38bdf8';
    ctx.fillStyle = '#38bdf8';
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(xStart, yStart);
    ctx.lineTo(xTip, yTip);
    ctx.stroke();

    const hl = 5.5;
    ctx.beginPath();
    ctx.moveTo(xTip, yTip);
    ctx.lineTo(xTip - hl * Math.cos(angCanvas - 0.55), yTip - hl * Math.sin(angCanvas - 0.55));
    ctx.lineTo(xTip - hl * Math.cos(angCanvas + 0.55), yTip - hl * Math.sin(angCanvas + 0.55));
    ctx.closePath();
    ctx.fill();
  }

  // Right text readout
  const tx = x0 + 41;
  ctx.textAlign = 'left';
  ctx.textBaseline = 'top';
  ctx.fillStyle = '#7dd3fc';
  ctx.font = 'bold 9.5px ui-monospace, SFMono-Regular, monospace';
  ctx.fillText(
    wind.patternKind === 'single_gyre_cosine' || wind.patternKind === 'double_gyre_cosine'
      ? `WIND ${wind.compassLabel}`
      : `WIND ${wind.speedMs.toFixed(1)} m/s`,
    tx,
    y0 + 5,
  );

  ctx.fillStyle = '#e2e8f0';
  ctx.font = '9px ui-monospace, SFMono-Regular, monospace';
  const line2 =
    wind.patternKind === 'single_gyre_cosine' || wind.patternKind === 'double_gyre_cosine'
      ? `${wind.patternLabel}`
      : `→ ${wind.compassLabel} (${Math.round(wind.bearingDeg)}°)`;
  ctx.fillText(line2, tx, y0 + 18);

  ctx.fillStyle = '#94a3b8';
  ctx.font = '8.5px ui-monospace, SFMono-Regular, monospace';
  ctx.fillText(`τ ≈ ${wind.tauPa < 0.01 ? wind.tauPa.toExponential(1) : wind.tauPa.toFixed(2)} Pa`, tx, y0 + 30);

  ctx.restore();
}
