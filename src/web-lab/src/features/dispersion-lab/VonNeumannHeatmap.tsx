import { useEffect, useMemo, useRef, useState } from 'react';
import {
  amplificationFactor,
  computeHeatmapGrid,
  discreteLaplacianK2,
  gravityWaveSpeed,
  omegaArakawaPhysical,
  omegaExact,
  type ArakawaGrid,
  type DispersionParams,
  type HeatmapFieldKind,
  type StabilitySummary,
} from './spectralMath';

export interface VonNeumannHeatmapProps {
  params: DispersionParams;
  grid: ArakawaGrid;
  summary: StabilitySummary;
}

const HEATMAP_RES = 72;
const CANVAS_PX = 360;

/**
 * Map amplification factor |G| ∈ [0, 1.5] to a high-contrast scientific RGB palette:
 *   0.0 -> deep indigo (#1e1b4b)
 *   0.5 -> teal (#0d9488)
 *   0.95 -> emerald-lime (#34d399)
 *   1.0 -> bright amber (#fbbf24)
 *   >1.0 -> vivid crimson/red (#ef4444 -> #991b1b)
 */
function amplificationColor(val: number): [number, number, number] {
  if (!Number.isFinite(val)) return [185, 28, 28];
  if (val <= 1.0) {
    const t = Math.max(0, Math.min(1, val));
    if (t < 0.5) {
      const u = t / 0.5;
      return [
        Math.round(24 + u * (13 - 24)),
        Math.round(27 + u * (148 - 27)),
        Math.round(75 + u * (136 - 75)),
      ];
    }
    if (t < 0.96) {
      const u = (t - 0.5) / 0.46;
      return [
        Math.round(13 + u * (52 - 13)),
        Math.round(148 + u * (211 - 148)),
        Math.round(136 + u * (153 - 136)),
      ];
    }
    const u = (t - 0.96) / 0.04;
    return [
      Math.round(52 + u * (251 - 52)),
      Math.round(211 + u * (191 - 211)),
      Math.round(153 + u * (36 - 153)),
    ];
  }
  // Unstable zone: |G| > 1.0 -> bright red to deep crimson
  const u = Math.max(0, Math.min(1, (val - 1.0) / 0.45));
  return [
    Math.round(239 + u * (153 - 239)),
    Math.round(68 + u * (20 - 68)),
    Math.round(68 + u * (45 - 68)),
  ];
}

/**
 * Map phase speed error |c_p/c_ex - 1| ∈ [0, 1] to a dark-blue -> cyan -> amber -> rose palette.
 */
function phaseErrorColor(val: number): [number, number, number] {
  const t = Math.max(0, Math.min(1, val));
  if (t < 0.35) {
    const u = t / 0.35;
    return [
      Math.round(15 + u * (14 - 15)),
      Math.round(23 + u * (165 - 23)),
      Math.round(42 + u * (233 - 42)),
    ];
  }
  if (t < 0.7) {
    const u = (t - 0.35) / 0.35;
    return [
      Math.round(14 + u * (245 - 14)),
      Math.round(165 + u * (158 - 165)),
      Math.round(233 + u * (11 - 233)),
    ];
  }
  const u = (t - 0.7) / 0.3;
  return [
    Math.round(245 + u * (225 - 245)),
    Math.round(158 + u * (29 - 158)),
    Math.round(11 + u * (72 - 11)),
  ];
}

/**
 * Marching-squares contour segments at `level` (e.g. |G| = 1.0) on a 2D row-major grid.
 */
function drawContourLevel(
  ctx: CanvasRenderingContext2D,
  values: Float64Array,
  res: number,
  width: number,
  height: number,
  level: number,
) {
  const cellW = width / (res - 1);
  const cellH = height / (res - 1);

  const interp = (v1: number, v2: number) => {
    const denom = v2 - v1;
    if (Math.abs(denom) < 1e-12) return 0.5;
    return Math.max(0, Math.min(1, (level - v1) / denom));
  };

  ctx.save();
  ctx.strokeStyle = '#ffffff';
  ctx.lineWidth = 2.2;
  ctx.shadowColor = 'rgba(0,0,0,0.75)';
  ctx.shadowBlur = 3;
  ctx.beginPath();

  for (let iy = 0; iy < res - 1; iy += 1) {
    for (let ix = 0; ix < res - 1; ix += 1) {
      const v00 = values[iy * res + ix];
      const v10 = values[iy * res + (ix + 1)];
      const v11 = values[(iy + 1) * res + (ix + 1)];
      const v01 = values[(iy + 1) * res + ix];

      const b0 = v00 >= level ? 1 : 0;
      const b1 = v10 >= level ? 2 : 0;
      const b2 = v11 >= level ? 4 : 0;
      const b3 = v01 >= level ? 8 : 0;
      const mask = b0 | b1 | b2 | b3;
      if (mask === 0 || mask === 15) continue;

      // Canvas y=0 is top (θ_y = π), y=height is bottom (θ_y = 0)
      const x0 = ix * cellW;
      const x1 = (ix + 1) * cellW;
      const yBottom = height - iy * cellH;
      const yTop = height - (iy + 1) * cellH;

      const pts: Array<[number, number]> = [];
      if ((v00 >= level) !== (v10 >= level)) {
        const t = interp(v00, v10);
        pts.push([x0 + t * cellW, yBottom]);
      }
      if ((v10 >= level) !== (v11 >= level)) {
        const t = interp(v10, v11);
        pts.push([x1, yBottom - t * cellH]);
      }
      if ((v01 >= level) !== (v11 >= level)) {
        const t = interp(v01, v11);
        pts.push([x0 + t * cellW, yTop]);
      }
      if ((v00 >= level) !== (v01 >= level)) {
        const t = interp(v00, v01);
        pts.push([x0, yBottom - t * cellH]);
      }

      if (pts.length >= 2) {
        ctx.moveTo(pts[0][0], pts[0][1]);
        ctx.lineTo(pts[1][0], pts[1][1]);
        if (pts.length === 4) {
          ctx.moveTo(pts[2][0], pts[2][1]);
          ctx.lineTo(pts[3][0], pts[3][1]);
        }
      }
    }
  }

  ctx.stroke();
  ctx.restore();
}

export function VonNeumannHeatmap({ params, grid, summary }: VonNeumannHeatmapProps) {
  const [field, setField] = useState<HeatmapFieldKind>('g_phys');
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [hoverInfo, setHoverInfo] = useState<{
    thetaXOverPi: number;
    thetaYOverPi: number;
    gPhys: number;
    gComp: number;
    phaseErr: number;
  } | null>(null);

  const heatmap = useMemo(
    () => computeHeatmapGrid(params, grid, field, HEATMAP_RES),
    [params, grid, field],
  );

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    // Render into offscreen ImageData at HEATMAP_RES x HEATMAP_RES, then draw scaled
    const offscreen = document.createElement('canvas');
    offscreen.width = HEATMAP_RES;
    offscreen.height = HEATMAP_RES;
    const offCtx = offscreen.getContext('2d');
    if (!offCtx) return;

    const img = offCtx.createImageData(HEATMAP_RES, HEATMAP_RES);
    const { values } = heatmap;
    for (let iy = 0; iy < HEATMAP_RES; iy += 1) {
      // Flip Y so θ_y = 0 is at the bottom and θ_y = π is at the top
      const imgY = HEATMAP_RES - 1 - iy;
      for (let ix = 0; ix < HEATMAP_RES; ix += 1) {
        const val = values[iy * HEATMAP_RES + ix];
        const [r, gCol, b] =
          field === 'phase_error' ? phaseErrorColor(val) : amplificationColor(val);
        const idx = (imgY * HEATMAP_RES + ix) * 4;
        img.data[idx] = r;
        img.data[idx + 1] = gCol;
        img.data[idx + 2] = b;
        img.data[idx + 3] = 255;
      }
    }
    offCtx.putImageData(img, 0, 0);

    ctx.clearRect(0, 0, CANVAS_PX, CANVAS_PX);
    ctx.imageSmoothingEnabled = true;
    ctx.drawImage(offscreen, 0, 0, CANVAS_PX, CANVAS_PX);

    // Subtle gridlines at π/2
    ctx.save();
    ctx.strokeStyle = 'rgba(148, 163, 184, 0.25)';
    ctx.lineWidth = 1;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(CANVAS_PX / 2, 0);
    ctx.lineTo(CANVAS_PX / 2, CANVAS_PX);
    ctx.moveTo(0, CANVAS_PX / 2);
    ctx.lineTo(CANVAS_PX, CANVAS_PX / 2);
    ctx.stroke();
    ctx.restore();

    // Crisp white |G| = 1.0 stability contour
    if (field !== 'phase_error') {
      drawContourLevel(ctx, values, HEATMAP_RES, CANVAS_PX, CANVAS_PX, 1.0);
    }
  }, [heatmap, field]);

  const handleMouseMove = (e: React.MouseEvent<HTMLCanvasElement>) => {
    const rect = e.currentTarget.getBoundingClientRect();
    const u = Math.max(0, Math.min(1, (e.clientX - rect.left) / rect.width));
    const v = Math.max(0, Math.min(1, 1 - (e.clientY - rect.top) / rect.height));
    const tx = u * Math.PI;
    const ty = v * Math.PI;
    const c = gravityWaveSpeed(params.g, params.H);
    const wNum = omegaArakawaPhysical(grid, tx, ty, params.f, c, params.dx);
    const wEx = omegaExact(tx / params.dx, ty / params.dx, params.f, params.g, params.H);
    const sigma = params.nu * discreteLaplacianK2(tx, ty, params.dx);
    const amp = amplificationFactor(params.scheme, wNum, sigma, params.dt, params.asselinNu);
    setHoverInfo({
      thetaXOverPi: u,
      thetaYOverPi: v,
      gPhys: amp.gPhysAbs,
      gComp: amp.gCompAbs,
      phaseErr: wEx > 1e-15 ? Math.abs(wNum / wEx - 1) : 0,
    });
  };

  return (
    <div className="flex flex-col rounded-xl border border-slate-800 bg-slate-900/80 p-4">
      <div className="mb-3 flex flex-wrap items-center justify-between gap-2">
        <div>
          <h3 className="text-xs font-semibold uppercase tracking-wider text-cyan-300">
            2D von Neumann Stability Plane ({grid}-Grid)
          </h3>
          <p className="text-[11px] text-slate-400">
            (θ_x, θ_y) ∈ [0, π]² · White contour = |G| = 1.0 stability boundary
          </p>
        </div>

        <div className="flex rounded-lg border border-slate-700/80 bg-slate-950/70 p-0.5 text-[11px]">
          {(
            [
              { id: 'g_phys', label: '|G_phys|' },
              { id: 'g_comp', label: '|G_comp|' },
              { id: 'phase_error', label: 'Phase Err' },
            ] as Array<{ id: HeatmapFieldKind; label: string }>
          ).map((opt) => (
            <button
              key={opt.id}
              type="button"
              onClick={() => setField(opt.id)}
              className={`rounded-md px-2 py-1 font-mono transition-colors ${
                field === opt.id
                  ? 'bg-cyan-500/20 font-semibold text-cyan-200'
                  : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              {opt.label}
            </button>
          ))}
        </div>
      </div>

      {/* Heatmap Canvas + Axis Frame */}
      <div className="flex items-center justify-center gap-3">
        {/* Y-axis labels */}
        <div className="flex h-[260px] flex-col justify-between text-right font-mono text-[10px] text-slate-400">
          <span>π</span>
          <span>π/2</span>
          <span>0</span>
        </div>

        <div className="flex flex-col items-center">
          <div className="relative overflow-hidden rounded-lg border border-slate-700/80 bg-slate-950 shadow-inner">
            <canvas
              ref={canvasRef}
              width={CANVAS_PX}
              height={CANVAS_PX}
              onMouseMove={handleMouseMove}
              onMouseLeave={() => setHoverInfo(null)}
              className="block h-[260px] w-[260px] cursor-crosshair sm:h-[276px] sm:w-[276px]"
            />
            {field === 'g_comp' && params.scheme !== 'leapfrog_asselin' && (
              <div className="pointer-events-none absolute inset-0 flex items-center justify-center bg-slate-950/65 p-4 text-center">
                <span className="rounded-md border border-slate-700 bg-slate-900/90 px-3 py-1.5 text-xs text-slate-300">
                  Single-step scheme ({params.scheme === 'rk2_heun' ? 'RK2' : 'Euler'}) has no
                  computational mode (|G_comp| = 0).
                </span>
              </div>
            )}
          </div>
          {/* X-axis labels */}
          <div className="mt-1 flex w-full justify-between font-mono text-[10px] text-slate-400">
            <span>0</span>
            <span>θ_x = π/2</span>
            <span>π</span>
          </div>
        </div>

        {/* Colorbar Legend */}
        <div className="flex h-[260px] flex-col items-center justify-between py-0.5 text-[10px] font-mono text-slate-400">
          <span>{field === 'phase_error' ? '1.0' : '1.4+'}</span>
          <div
            className="relative h-48 w-3 rounded-sm border border-slate-700"
            style={{
              background:
                field === 'phase_error'
                  ? 'linear-gradient(to top, #0f172a, #0ea5e9 35%, #f59e0b 70%, #e11d48)'
                  : 'linear-gradient(to top, #181b4b, #0d9488 35%, #34d399 65%, #fbbf24 71%, #ef4444 74%, #99142d)',
            }}
          >
            {field !== 'phase_error' && (
              <div
                className="absolute -left-1 -right-1 h-0.5 bg-white"
                style={{ bottom: '71%' }}
                title="|G| = 1.0 stability threshold"
              />
            )}
          </div>
          <span>0.0</span>
        </div>
      </div>

      {/* Footer Telemetry / Hover Readout */}
      <div className="mt-3 flex flex-wrap items-center justify-between gap-2 border-t border-slate-800/80 pt-2.5 font-mono text-[11px]">
        {hoverInfo ? (
          <div className="flex flex-wrap items-center gap-3 text-slate-300">
            <span>
              (θ_x, θ_y) = ({hoverInfo.thetaXOverPi.toFixed(2)}π,{' '}
              {hoverInfo.thetaYOverPi.toFixed(2)}π)
            </span>
            <span
              className={
                hoverInfo.gPhys > 1.0005 ? 'font-semibold text-rose-400' : 'text-emerald-300'
              }
            >
              |G_phys| = {hoverInfo.gPhys.toFixed(4)}
            </span>
            {params.scheme === 'leapfrog_asselin' && (
              <span
                className={
                  hoverInfo.gComp > 1.0005 ? 'font-semibold text-rose-400' : 'text-cyan-300'
                }
              >
                |G_comp| = {hoverInfo.gComp.toFixed(4)}
              </span>
            )}
          </div>
        ) : (
          <div className="flex flex-wrap items-center gap-3 text-slate-400">
            <span>
              max |G_phys| ={' '}
              <strong
                className={
                  summary.gPhysMax > 1.0005 ? 'text-rose-400' : 'text-emerald-300'
                }
              >
                {summary.gPhysMax.toFixed(4)}
              </strong>
            </span>
            {params.scheme === 'leapfrog_asselin' && (
              <span>
                max |G_comp| ={' '}
                <strong
                  className={
                    summary.gCompMax > 1.0005 ? 'text-rose-400' : 'text-cyan-300'
                  }
                >
                  {summary.gCompMax.toFixed(4)}
                </strong>
              </span>
            )}
            {field !== 'phase_error' && (
              <span>
                Unstable area:{' '}
                <strong
                  className={
                    heatmap.unstableFraction > 0 ? 'text-rose-400' : 'text-slate-300'
                  }
                >
                  {(heatmap.unstableFraction * 100).toFixed(1)}%
                </strong>
              </span>
            )}
          </div>
        )}
      </div>
    </div>
  );
}
