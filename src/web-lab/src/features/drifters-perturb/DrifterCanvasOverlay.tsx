/**
 * Transparent Canvas2D Overlay for Lagrangian RK4 Drifters & Interactive Perturbations (Stream B3).
 *
 * Aligns 1:1 with `Map2DViewport`'s coordinate space (j=0 South at bottom, j=ny-1 North at top)
 * and renders:
 * - Fading comet trails per drifter
 * - Okubo-Weiss color-coded markers (cyan = elliptic core Q < 0, amber = hyperbolic strain Q > 0)
 * - Active moving cyclone eye, dashed RMW ring, and velocity heading arrow
 * - Drag-to-launch cyclone vector preview & click feedback ripple
 * - Live dispersion readout badge (mean pair separation, % trapped in Q < 0)
 */

import { useCallback, useEffect, useMemo, useRef, useState, type PointerEvent } from 'react';
import type { DrifterSnapshot, LivePerturbation } from '../../contracts/worker';
import {
  computeDispersionStats,
  computeDragLaunchVelocity,
  formatDistanceM,
  updateTrailRingBuffers,
} from './dispersionStats';
import {
  buildDrifterPatternPoints,
  buildEtaPulsePerturbation,
  buildMovingCyclonePerturbation,
  buildTracerPlumePerturbation,
  type ActiveCycloneVisual,
  type DrifterTrailHistory,
  type GridGeometry,
  type InteractiveToolMode,
  type PerturbToolSettings,
} from './types';

export interface DrifterCanvasOverlayProps {
  grid: GridGeometry;
  drifters?: DrifterSnapshot | null;
  mode: InteractiveToolMode;
  settings: PerturbToolSettings;
  activeCyclone?: ActiveCycloneVisual | null;
  onInjectPerturbation?: (perturbation: LivePerturbation) => void;
  onSpawnDrifters?: (positions: Array<{ x: number; y: number }>) => void;
  onRequestTracerField?: () => void;
  showDispersionBadge?: boolean;
}

interface DragVectorState {
  startX: number;
  startY: number;
  endX: number;
  endY: number;
}

interface ClickRipple {
  x: number;
  y: number;
  color: string;
  createdAt: number;
}

function owMarkerColor(ow: number, alive: boolean): string {
  if (!alive) return 'rgba(148, 163, 184, 0.4)';
  if (ow < 0) return '#22d3ee'; // elliptic eddy core (cyan)
  if (ow > 0) return '#f59e0b'; // hyperbolic filament (amber)
  return '#e2e8f0'; // neutral
}

function owTrailRgb(ow: number, alive: boolean): [number, number, number] {
  if (!alive) return [148, 163, 184];
  if (ow < 0) return [34, 211, 238];
  if (ow > 0) return [245, 158, 11];
  return [226, 232, 240];
}

export function DrifterCanvasOverlay({
  grid,
  drifters = null,
  mode,
  settings,
  activeCyclone = null,
  onInjectPerturbation,
  onSpawnDrifters,
  onRequestTracerField,
  showDispersionBadge = true,
}: DrifterCanvasOverlayProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const trailsRef = useRef<DrifterTrailHistory>(new Map());
  const rippleRef = useRef<ClickRipple | null>(null);
  const [dragVec, setDragVec] = useState<DragVectorState | null>(null);
  const [canvasSize, setCanvasSize] = useState<{ w: number; h: number }>({ w: 0, h: 0 });

  const xOrigin = grid.xOrigin ?? 0;
  const yOrigin = grid.yOrigin ?? 0;
  const lx = Math.max(1, grid.nx * grid.dx);
  const ly = Math.max(1, grid.ny * grid.dy);

  // Update comet trail ring buffers whenever a new drifter snapshot arrives
  useEffect(() => {
    trailsRef.current = updateTrailRingBuffers(trailsRef.current, drifters, settings.trailLength);
  }, [drifters, settings.trailLength]);

  const stats = useMemo(() => computeDispersionStats(drifters), [drifters]);

  // Keep canvas resolution synced with parent layout box
  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const syncSize = () => {
      const rect = canvas.getBoundingClientRect();
      const w = Math.max(1, Math.round(rect.width));
      const h = Math.max(1, Math.round(rect.height));
      setCanvasSize((prev) => (prev.w === w && prev.h === h ? prev : { w, h }));
    };
    syncSize();
    if (typeof ResizeObserver !== 'undefined') {
      const ro = new ResizeObserver(syncSize);
      ro.observe(canvas);
      return () => ro.disconnect();
    }
    return undefined;
  }, []);

  const metersToCanvas = useCallback(
    (xM: number, yM: number, width: number, height: number): [number, number] => {
      const fx = (xM - xOrigin) / lx;
      const fy = 1 - (yM - yOrigin) / ly;
      return [fx * width, fy * height];
    },
    [lx, ly, xOrigin, yOrigin],
  );

  const pointerToMeters = useCallback(
    (e: PointerEvent<HTMLCanvasElement>): { x: number; y: number } | null => {
      const canvas = canvasRef.current;
      if (!canvas) return null;
      const rect = canvas.getBoundingClientRect();
      if (rect.width <= 0 || rect.height <= 0) return null;
      const fx = Math.max(0, Math.min(1, (e.clientX - rect.left) / rect.width));
      const fy = Math.max(0, Math.min(1, (e.clientY - rect.top) / rect.height));
      return {
        x: xOrigin + fx * lx,
        y: yOrigin + (1 - fy) * ly,
      };
    },
    [lx, ly, xOrigin, yOrigin],
  );

  // Render Canvas2D overlay
  const renderOverlay = useCallback(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const dpr = typeof window !== 'undefined' ? window.devicePixelRatio || 1 : 1;
    const w = canvasSize.w || Math.max(1, Math.round(canvas.clientWidth));
    const h = canvasSize.h || Math.max(1, Math.round(canvas.clientHeight));
    const targetW = Math.round(w * dpr);
    const targetH = Math.round(h * dpr);
    if (canvas.width !== targetW || canvas.height !== targetH) {
      canvas.width = targetW;
      canvas.height = targetH;
    }

    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.clearRect(0, 0, w, h);

    // 1. Drifter comet trails & Okubo-Weiss markers
    if (settings.showDrifters && drifters && drifters.count > 0) {
      const trails = trailsRef.current;
      const count = Math.min(
        drifters.count,
        Math.floor(drifters.positions.length / 2),
        drifters.alive.length,
      );

      for (let i = 0; i < count; i++) {
        const alive = drifters.alive[i] !== 0;
        const trail = trails.get(i);
        if (trail && trail.length > 1) {
          const n = trail.length;
          for (let s = 1; s < n; s++) {
            const p0 = trail[s - 1];
            const p1 = trail[s];
            const frac = s / (n - 1);
            const [x0, y0] = metersToCanvas(p0.x, p0.y, w, h);
            const [x1, y1] = metersToCanvas(p1.x, p1.y, w, h);
            const [r, g, b] = owTrailRgb(p1.ow, alive);
            const alpha = alive ? 0.08 + 0.72 * frac * frac : 0.05 + 0.2 * frac;
            ctx.strokeStyle = `rgba(${r}, ${g}, ${b}, ${alpha.toFixed(3)})`;
            ctx.lineWidth = alive ? 0.9 + 1.3 * frac : 0.8;
            ctx.lineCap = 'round';
            ctx.beginPath();
            ctx.moveTo(x0, y0);
            ctx.lineTo(x1, y1);
            ctx.stroke();
          }
        }
      }

      // Draw drifter head markers on top of trails
      for (let i = 0; i < count; i++) {
        const xM = drifters.positions[2 * i];
        const yM = drifters.positions[2 * i + 1];
        if (!Number.isFinite(xM) || !Number.isFinite(yM)) continue;
        const ow = drifters.okuboWeiss[i] ?? 0;
        const alive = drifters.alive[i] !== 0;
        const [px, py] = metersToCanvas(xM, yM, w, h);

        ctx.beginPath();
        ctx.arc(px, py, alive ? 3.0 : 2.0, 0, 2 * Math.PI);
        ctx.fillStyle = owMarkerColor(ow, alive);
        ctx.fill();
        if (alive) {
          ctx.lineWidth = 1;
          ctx.strokeStyle = 'rgba(15, 23, 42, 0.85)';
          ctx.stroke();
        }
      }
    }

    // 2. Active moving cyclone eye + RMW ring + track arrow
    if (activeCyclone?.active) {
      const [cx, cy] = metersToCanvas(activeCyclone.xMeters, activeCyclone.yMeters, w, h);
      const rx = (activeCyclone.radiusMaxWindM / lx) * w;
      const ry = (activeCyclone.radiusMaxWindM / ly) * h;

      // Dashed RMW ellipse
      ctx.save();
      ctx.setLineDash([6, 4]);
      ctx.strokeStyle = 'rgba(251, 191, 36, 0.9)';
      ctx.lineWidth = 1.75;
      ctx.beginPath();
      ctx.ellipse(cx, cy, Math.max(4, rx), Math.max(4, ry), 0, 0, 2 * Math.PI);
      ctx.stroke();
      ctx.restore();

      // Inner eye marker
      ctx.beginPath();
      ctx.arc(cx, cy, 4.5, 0, 2 * Math.PI);
      ctx.fillStyle = 'rgba(244, 63, 94, 0.9)';
      ctx.fill();
      ctx.lineWidth = 1.5;
      ctx.strokeStyle = '#fef3c7';
      ctx.stroke();

      // Velocity heading arrow
      const spd = Math.hypot(activeCyclone.vxMs, activeCyclone.vyMs);
      if (spd > 0.1) {
        const arrowLen = Math.min(48, Math.max(18, spd * 3));
        const ax = cx + (activeCyclone.vxMs / spd) * arrowLen;
        const ay = cy - (activeCyclone.vyMs / spd) * arrowLen;
        ctx.strokeStyle = '#fbbf24';
        ctx.lineWidth = 2;
        ctx.beginPath();
        ctx.moveTo(cx, cy);
        ctx.lineTo(ax, ay);
        ctx.stroke();
      }

      // Label badge
      ctx.font = '600 10px ui-monospace, SFMono-Regular, Menlo, monospace';
      const label = `TC ${activeCyclone.maxWindMs.toFixed(0)}m/s · -${activeCyclone.pressureDropHpa.toFixed(0)}hPa`;
      ctx.fillStyle = 'rgba(15, 23, 42, 0.8)';
      const tw = ctx.measureText(label).width;
      ctx.fillRect(cx - tw / 2 - 4, cy - Math.max(14, ry) - 18, tw + 8, 14);
      ctx.fillStyle = '#fde68a';
      ctx.fillText(label, cx - tw / 2, cy - Math.max(14, ry) - 8);
    }

    // 3. Drag-to-launch cyclone vector preview
    if (dragVec && mode === 'launch_cyclone') {
      const [sx, sy] = metersToCanvas(dragVec.startX, dragVec.startY, w, h);
      const [ex, ey] = metersToCanvas(dragVec.endX, dragVec.endY, w, h);
      const rx = (settings.cycloneRmwM / lx) * w;
      const ry = (settings.cycloneRmwM / ly) * h;

      ctx.save();
      ctx.setLineDash([4, 4]);
      ctx.strokeStyle = 'rgba(251, 191, 36, 0.75)';
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.ellipse(sx, sy, Math.max(4, rx), Math.max(4, ry), 0, 0, 2 * Math.PI);
      ctx.stroke();
      ctx.restore();

      // Track arrow
      ctx.strokeStyle = '#fbbf24';
      ctx.lineWidth = 2.2;
      ctx.beginPath();
      ctx.moveTo(sx, sy);
      ctx.lineTo(ex, ey);
      ctx.stroke();

      // Arrowhead
      const angle = Math.atan2(ey - sy, ex - sx);
      const headLen = 8;
      ctx.fillStyle = '#fbbf24';
      ctx.beginPath();
      ctx.moveTo(ex, ey);
      ctx.lineTo(ex - headLen * Math.cos(angle - Math.PI / 6), ey - headLen * Math.sin(angle - Math.PI / 6));
      ctx.lineTo(ex - headLen * Math.cos(angle + Math.PI / 6), ey - headLen * Math.sin(angle + Math.PI / 6));
      ctx.closePath();
      ctx.fill();

      const { speedMs } = computeDragLaunchVelocity(
        dragVec.startX,
        dragVec.startY,
        dragVec.endX,
        dragVec.endY,
        Math.min(lx, ly),
      );
      ctx.font = '600 11px ui-monospace, SFMono-Regular, Menlo, monospace';
      ctx.fillStyle = '#fef3c7';
      ctx.fillText(`Track ${speedMs.toFixed(1)} m/s`, ex + 8, ey - 6);
    }

    // 4. Transient click ripple indicator
    const ripple = rippleRef.current;
    if (ripple) {
      const ageMs = Date.now() - ripple.createdAt;
      if (ageMs < 450) {
        const frac = ageMs / 450;
        const [rx, ry] = metersToCanvas(ripple.x, ripple.y, w, h);
        ctx.beginPath();
        ctx.arc(rx, ry, 6 + frac * 26, 0, 2 * Math.PI);
        ctx.strokeStyle = ripple.color;
        ctx.globalAlpha = 1 - frac;
        ctx.lineWidth = 2;
        ctx.stroke();
      } else {
        rippleRef.current = null;
      }
    }

    ctx.restore();
  }, [
    activeCyclone,
    canvasSize.h,
    canvasSize.w,
    dragVec,
    drifters,
    lx,
    ly,
    metersToCanvas,
    mode,
    settings.cycloneRmwM,
    settings.showDrifters,
  ]);

  useEffect(() => {
    renderOverlay();
  }, [renderOverlay]);

  const triggerRipple = (x: number, y: number, color: string) => {
    rippleRef.current = { x, y, color, createdAt: Date.now() };
    renderOverlay();
    if (typeof window !== 'undefined') {
      window.setTimeout(() => renderOverlay(), 150);
      window.setTimeout(() => renderOverlay(), 480);
    }
  };

  const handlePointerDown = (e: PointerEvent<HTMLCanvasElement>) => {
    if (mode === 'inspect') return;
    const pos = pointerToMeters(e);
    if (!pos) return;

    if (mode === 'drop_wave') {
      onInjectPerturbation?.(buildEtaPulsePerturbation(pos.x, pos.y, settings));
      triggerRipple(pos.x, pos.y, '#38bdf8');
      return;
    }

    if (mode === 'drop_dye') {
      onRequestTracerField?.();
      onInjectPerturbation?.(buildTracerPlumePerturbation(pos.x, pos.y, settings));
      triggerRipple(pos.x, pos.y, '#34d399');
      return;
    }

    if (mode === 'release_drifters') {
      const pts = buildDrifterPatternPoints(settings.drifterReleaseMode, grid, pos);
      if (pts.length > 0) {
        onSpawnDrifters?.(pts);
      }
      triggerRipple(pos.x, pos.y, '#22d3ee');
      return;
    }

    if (mode === 'launch_cyclone') {
      e.currentTarget.setPointerCapture?.(e.pointerId);
      setDragVec({ startX: pos.x, startY: pos.y, endX: pos.x, endY: pos.y });
    }
  };

  const handlePointerMove = (e: PointerEvent<HTMLCanvasElement>) => {
    if (!dragVec || mode !== 'launch_cyclone') return;
    const pos = pointerToMeters(e);
    if (!pos) return;
    setDragVec((prev) => (prev ? { ...prev, endX: pos.x, endY: pos.y } : null));
  };

  const handlePointerUp = (e: PointerEvent<HTMLCanvasElement>) => {
    if (!dragVec || mode !== 'launch_cyclone') return;
    const pos = pointerToMeters(e) ?? { x: dragVec.endX, y: dragVec.endY };
    const { vxMs, vyMs } = computeDragLaunchVelocity(
      dragVec.startX,
      dragVec.startY,
      pos.x,
      pos.y,
      Math.min(lx, ly),
    );
    onInjectPerturbation?.(
      buildMovingCyclonePerturbation(dragVec.startX, dragVec.startY, vxMs, vyMs, settings),
    );
    setDragVec(null);
  };

  const interactive = mode !== 'inspect';
  const cursorClass =
    mode === 'launch_cyclone'
      ? 'cursor-crosshair'
      : mode === 'drop_wave' || mode === 'drop_dye' || mode === 'release_drifters'
        ? 'cursor-cell'
        : 'pointer-events-none';

  return (
    <div className="pointer-events-none absolute inset-0 z-20 overflow-hidden">
      <canvas
        ref={canvasRef}
        data-testid="drifter-canvas-overlay"
        onPointerDown={handlePointerDown}
        onPointerMove={handlePointerMove}
        onPointerUp={handlePointerUp}
        onPointerCancel={() => setDragVec(null)}
        className={`h-full w-full ${interactive ? 'pointer-events-auto' : 'pointer-events-none'} ${cursorClass}`}
      />

      {showDispersionBadge && settings.showDrifters && stats.totalCount > 0 && (
        <div
          data-testid="drifter-dispersion-badge"
          className="pointer-events-none absolute right-2 top-2 flex flex-col gap-0.5 rounded-md border border-slate-700/80 bg-slate-950/85 px-2.5 py-1.5 font-mono text-[10px] text-slate-200 shadow-md backdrop-blur-sm"
        >
          <div className="flex items-center justify-between gap-3">
            <span className="text-slate-400">DRIFTERS</span>
            <span className="text-slate-100">
              {stats.aliveCount}/{stats.totalCount}
            </span>
          </div>
          <div className="flex items-center justify-between gap-3">
            <span className="text-slate-400">PAIR SEP</span>
            <span className="text-sky-300">{formatDistanceM(stats.meanPairSeparationM)}</span>
          </div>
          <div className="flex items-center justify-between gap-3">
            <span className="text-slate-400">OW &lt; 0</span>
            <span className="text-cyan-300">{(stats.trappedFraction * 100).toFixed(0)}% trapped</span>
          </div>
        </div>
      )}
    </div>
  );
}
