import { useEffect, useRef } from 'react';
import { Layers } from 'lucide-react';
import type { ScenarioConfig } from '../../contracts';
import {
  computeNiceScaleBar,
  drawCanvasScaleBar,
  formatDistanceLabel,
} from '../telemetry/mapScaleWindHelpers';

export interface VerticalGridPreviewProps {
  scenario: ScenarioConfig;
  depthField: Float32Array;
  etaField: Float32Array;
}

/**
 * Interactive Model Builder Vertical Grid (X–Z centerline cross-section) visualizer.
 * Renders the exact vertical mesh discretization over the actual seabed bathymetry:
 * - 3D Cartesian z-levels (fixed horizontal z-faces clipped flush against bathymetry)
 * - 3D Sigma terrain-following stretched layers
 * - 2.5D Two-Layer reduced-gravity pycnocline split (h₁, h₂)
 * - 2D Barotropic single depth-averaged water column
 */
export function VerticalGridPreview({
  scenario,
  depthField,
  etaField,
}: VerticalGridPreviewProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);

  const stage2 = scenario.stage2;
  const is3d = Boolean(stage2?.enabled);
  const isTwoLayer = !is3d && Boolean(scenario.twoLayer?.enabled);
  const vGrid = stage2?.verticalGrid;
  const vKind = is3d ? (vGrid?.kind ?? 'sigma') : isTwoLayer ? 'two_layer' : 'barotropic_1l';
  const nz = is3d ? Math.max(1, vGrid?.nz ?? 12) : isTwoLayer ? 2 : 1;

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = 680;
    const H = 128;
    canvas.width = Math.round(W * dpr);
    canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.fillStyle = '#020617';
    ctx.fillRect(0, 0, W, H);

    const padL = 44;
    const padR = 14;
    const padT = 12;
    const padB = 20;
    const plotW = W - padL - padR;
    const plotH = H - padT - padB;

    const { nx, ny, dx } = scenario.grid;
    const jMid = Math.floor(ny / 2);
    const lx = nx * dx;

    // Sample centerline West -> East bathymetry & initial free surface
    const zBed = new Float64Array(nx);
    const etaLine = new Float64Array(nx);
    const isLand = new Uint8Array(nx);
    let maxDepth = 1;
    let maxAbsEta = 0;
    for (let i = 0; i < nx; i++) {
      const idx = jMid * nx + i;
      const d = depthField[idx] ?? 0;
      const e = etaField[idx] ?? 0;
      const land = d <= -90 || (!scenario.wettingDrying.enabled && d <= 0);
      isLand[i] = land ? 1 : 0;
      zBed[i] = land ? 0 : -d;
      etaLine[i] = land ? 0 : e;
      if (!land && d > maxDepth) maxDepth = d;
      if (!land && Math.abs(e) > maxAbsEta) maxAbsEta = Math.abs(e);
    }

    const domDepth = is3d
      ? Math.max(maxDepth, vGrid?.domainDepthM ?? maxDepth)
      : maxDepth;
    const zMin = -Math.max(1, domDepth);
    const etaBoost = maxAbsEta > 1e-4 ? Math.min(domDepth * 0.14 / maxAbsEta, 80) : 1;
    const zTopPlot = Math.max(domDepth * 0.08, maxAbsEta * etaBoost * 1.15);
    const zSpan = Math.max(1e-3, zTopPlot - zMin);

    const sx = (i: number) => padL + (nx > 1 ? (i / (nx - 1)) * plotW : 0);
    const sy = (z: number) => padT + ((zTopPlot - z) / zSpan) * plotH;

    // 1. Water column fill
    ctx.beginPath();
    ctx.moveTo(sx(0), sy(etaLine[0] * etaBoost));
    for (let i = 1; i < nx; i++) {
      ctx.lineTo(sx(i), sy(etaLine[i] * etaBoost));
    }
    for (let i = nx - 1; i >= 0; i--) {
      ctx.lineTo(sx(i), sy(zBed[i]));
    }
    ctx.closePath();
    const waterGrad = ctx.createLinearGradient(0, sy(0), 0, sy(zMin));
    waterGrad.addColorStop(0, 'rgba(14, 116, 144, 0.55)');
    waterGrad.addColorStop(1, 'rgba(15, 23, 42, 0.85)');
    ctx.fillStyle = waterGrad;
    ctx.fill();

    // 2. Vertical column dividers (horizontal Δx grid lines projected into X–Z)
    const xStride = Math.max(1, Math.ceil(nx / 36));
    ctx.strokeStyle = 'rgba(148, 163, 184, 0.14)';
    ctx.lineWidth = 0.7;
    ctx.beginPath();
    for (let i = 0; i < nx; i += xStride) {
      if (isLand[i]) continue;
      const x = sx(i);
      ctx.moveTo(x, sy(etaLine[i] * etaBoost));
      ctx.lineTo(x, sy(zBed[i]));
    }
    ctx.stroke();

    // 3. Draw vertical coordinate layers (Cartesian z-levels, Sigma curves, or 2-Layer pycnocline)
    if (is3d && (vKind === 'cartesian' || vKind === 'sigma_top')) {
      const kStride = Math.max(1, Math.ceil(nz / 24));
      ctx.strokeStyle = 'rgba(56, 189, 248, 0.52)';
      ctx.lineWidth = 0.85;
      ctx.beginPath();
      for (let k = 1; k < nz; k += kStride) {
        const zLevel = zMin + (k / nz) * domDepth;
        const y = sy(zLevel);
        let penDown = false;
        for (let i = 0; i < nx; i++) {
          const wetAtZ = !isLand[i] && zLevel > zBed[i];
          if (wetAtZ) {
            if (!penDown) {
              ctx.moveTo(sx(i), y);
              penDown = true;
            } else {
              ctx.lineTo(sx(i), y);
            }
          } else {
            penDown = false;
          }
        }
      }
      ctx.stroke();
    } else if (is3d && vKind === 'sigma') {
      const kStride = Math.max(1, Math.ceil(nz / 22));
      ctx.strokeStyle = 'rgba(52, 211, 153, 0.52)';
      ctx.lineWidth = 0.85;
      ctx.beginPath();
      for (let k = 1; k < nz; k += kStride) {
        const frac = k / nz;
        let penDown = false;
        for (let i = 0; i < nx; i++) {
          if (!isLand[i]) {
            const zTop = etaLine[i] * etaBoost;
            const zSig = zBed[i] + frac * (zTop - zBed[i]);
            if (!penDown) {
              ctx.moveTo(sx(i), sy(zSig));
              penDown = true;
            } else {
              ctx.lineTo(sx(i), sy(zSig));
            }
          } else {
            penDown = false;
          }
        }
      }
      ctx.stroke();
    } else if (isTwoLayer && scenario.twoLayer) {
      const h1 = Math.max(1, scenario.twoLayer.upperLayerRestDepth);
      ctx.strokeStyle = '#fbbf24';
      ctx.lineWidth = 1.6;
      ctx.setLineDash([5, 3]);
      ctx.beginPath();
      let penDown = false;
      for (let i = 0; i < nx; i++) {
        if (!isLand[i]) {
          const zPyc = Math.max(zBed[i] + 0.5, -h1);
          if (!penDown) {
            ctx.moveTo(sx(i), sy(zPyc));
            penDown = true;
          } else {
            ctx.lineTo(sx(i), sy(zPyc));
          }
        } else {
          penDown = false;
        }
      }
      ctx.stroke();
      ctx.setLineDash([]);
    }

    // 4. Seabed polygon
    ctx.beginPath();
    ctx.moveTo(padL, padT + plotH);
    for (let i = 0; i < nx; i++) {
      ctx.lineTo(sx(i), sy(zBed[i]));
    }
    ctx.lineTo(padL + plotW, padT + plotH);
    ctx.closePath();
    ctx.fillStyle = '#473c2e';
    ctx.fill();
    ctx.strokeStyle = '#a88f70';
    ctx.lineWidth = 1.3;
    ctx.stroke();

    // 5. Free surface line η₀(x)
    ctx.strokeStyle = '#38bdf8';
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    for (let i = 0; i < nx; i++) {
      const x = sx(i);
      const y = sy(etaLine[i] * etaBoost);
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.stroke();

    // 6. Plot border, depth axis labels & compact scale bar
    ctx.strokeStyle = '#334155';
    ctx.lineWidth = 1;
    ctx.strokeRect(padL, padT, plotW, plotH);

    ctx.fillStyle = '#94a3b8';
    ctx.font = '9px ui-monospace, SFMono-Regular, monospace';
    ctx.textAlign = 'right';
    ctx.fillText('0m', padL - 5, sy(0) + 3);
    ctx.fillText(`${(zMin * 0.5).toFixed(zMin > -15 ? 1 : 0)}m`, padL - 5, sy(zMin * 0.5) + 3);
    ctx.fillText(`${zMin.toFixed(zMin > -15 ? 1 : 0)}m`, padL - 5, padT + plotH);

    ctx.textAlign = 'left';
    ctx.fillStyle = '#64748b';
    ctx.fillText('West (0)', padL, H - 5);
    ctx.textAlign = 'right';
    ctx.fillText(`East (${formatDistanceLabel(lx)})`, padL + plotW, H - 5);

    const scaleBar = computeNiceScaleBar(lx, plotW, 88);
    if (scaleBar) {
      drawCanvasScaleBar(ctx, padL + plotW - 5, padT + plotH - 5, scaleBar);
    }

    ctx.restore();
  }, [depthField, etaField, is3d, isTwoLayer, nz, scenario, vGrid?.domainDepthM, vKind]);

  const dzNom =
    is3d && nz > 0
      ? (vGrid?.domainDepthM ?? scenario.bathymetry.params.depth0 ?? 80) / nz
      : null;

  const gridBadge =
    vKind === 'cartesian' || vKind === 'sigma_top'
      ? `Cartesian z-Levels · ${nz}L (Δz ≈ ${dzNom?.toFixed(2)} m · hFacMin=0.25)`
      : vKind === 'sigma'
        ? `Sigma (σ) Terrain-Following · ${nz}L`
        : vKind === 'two_layer'
          ? `2-Layer Baroclinic · h₁=${scenario.twoLayer?.upperLayerRestDepth ?? 20}m / ρ₁,ρ₂`
          : '1-Layer Barotropic Depth-Averaged';

  return (
    <div
      data-testid="builder-vertical-grid-preview"
      className="border-t border-slate-800 bg-slate-950/80 px-3 py-2"
    >
      <div className="mb-1 flex flex-wrap items-center justify-between gap-1 text-[10.5px]">
        <span className="inline-flex items-center gap-1.5 font-semibold text-slate-200">
          <Layers className="h-3 w-3 text-cyan-400" />
          Vertical Grid Cross-Section (X–Z Mid)
        </span>
        <span
          className={`rounded border px-1.5 py-0.5 font-mono text-[9.5px] ${
            vKind === 'cartesian' || vKind === 'sigma_top'
              ? 'border-sky-500/40 bg-sky-950/50 text-sky-200'
              : vKind === 'sigma'
                ? 'border-emerald-500/40 bg-emerald-950/50 text-emerald-200'
                : vKind === 'two_layer'
                  ? 'border-amber-500/40 bg-amber-950/50 text-amber-200'
                  : 'border-slate-700 bg-slate-900 text-slate-300'
          }`}
        >
          {gridBadge}
        </span>
      </div>
      <canvas
        ref={canvasRef}
        className="h-[116px] w-full rounded border border-slate-800 bg-slate-950"
      />
    </div>
  );
}
