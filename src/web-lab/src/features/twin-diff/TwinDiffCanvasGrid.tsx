/**
 * Three-Panel Synchronized 2D Viewport for Twin-Engine A/B Diff Mode:
 * - Panel A (φ_A)
 * - Panel B (φ_B)
 * - Panel Δ (φ_A − φ_B) with symmetric zero-centered diverging colormap (RdBu)
 *
 * Reuses `createMap2DRenderer` (WebGL2 with graceful Canvas2D fallback),
 * supports shared Scale-Lock between A & B, and synchronizes hover crosshairs
 * across all three panels with exact (ix, iy), A, B, and A − B readouts.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { Crosshair, Lock, Unlock } from 'lucide-react';
import type { FieldKey } from '../../contracts';
import {
  computeFieldRange,
  getColormapLUT,
  type ColormapName,
} from '../telemetry/colormaps';
import { FIELD_DESCRIPTORS, formatScientific } from '../telemetry/fieldMetadata';
import {
  createMap2DRenderer,
  type Map2DRenderBackend,
} from '../telemetry/webgl2MapRenderer';
import type { DualFrameSnapshot } from './dualWorkerController';

export interface TwinDiffCanvasGridProps {
  snapshot: DualFrameSnapshot | null;
  fieldKey: FieldKey;
  labelA: string;
  labelB: string;
  scaleLock: boolean;
  onToggleScaleLock?: () => void;
  colormapOverride?: ColormapName;
}

interface HoverCell {
  ix: number;
  iy: number;
}

interface ScalarCanvasPanelProps {
  title: string;
  subtitle: string;
  accentClass: string;
  badgeText: string;
  nx: number;
  ny: number;
  field: Float32Array | null;
  wetMask: Float32Array | null;
  staticMask: Uint8Array | null;
  colormap: ColormapName;
  min: number;
  max: number;
  units: string;
  isBathymetryField: boolean;
  maskDryCells: boolean;
  hoverCell: HoverCell | null;
  onHoverCell: (cell: HoverCell | null) => void;
  testId: string;
}

function ScalarCanvasPanel({
  title,
  subtitle,
  accentClass,
  badgeText,
  nx,
  ny,
  field,
  wetMask,
  staticMask,
  colormap,
  min,
  max,
  units,
  isBathymetryField,
  maskDryCells,
  hoverCell,
  onHoverCell,
  testId,
}: ScalarCanvasPanelProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const rendererRef = useRef<Map2DRenderBackend | null>(null);
  const [renderMode, setRenderMode] = useState<'webgl2' | 'canvas2d'>('webgl2');

  // Initialize WebGL2 / Canvas2D renderer once per canvas mount
  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const backend = createMap2DRenderer(canvas, true);
    rendererRef.current = backend;
    setRenderMode(backend.mode);
    return () => {
      backend.dispose();
      rendererRef.current = null;
    };
  }, []);

  // Re-render whenever field data, bounds, or colormap change
  useEffect(() => {
    const backend = rendererRef.current;
    const canvas = canvasRef.current;
    if (!backend || !canvas || !field || nx <= 0 || ny <= 0) return;

    const targetW = Math.max(256, Math.min(512, nx * 6));
    const targetH = Math.max(256, Math.min(512, ny * 6));
    if (canvas.width !== targetW || canvas.height !== targetH) {
      canvas.width = targetW;
      canvas.height = targetH;
    }

    backend.render({
      nx,
      ny,
      field,
      wetMask,
      staticMask,
      colormap,
      min,
      max,
      isBathymetryField,
      maskDryCells,
      showDryLandHatch: true,
    });
  }, [field, wetMask, staticMask, nx, ny, colormap, min, max, isBathymetryField, maskDryCells]);

  const handlePointerMove = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      if (nx <= 0 || ny <= 0) return;
      const rect = e.currentTarget.getBoundingClientRect();
      if (rect.width <= 0 || rect.height <= 0) return;
      const u = Math.max(0, Math.min(0.999999, (e.clientX - rect.left) / rect.width));
      const vTop = Math.max(0, Math.min(0.999999, (e.clientY - rect.top) / rect.height));
      const ix = Math.floor(u * nx);
      // Flip Y so j=0 (South) is at the bottom of the canvas
      const iy = Math.floor((1 - vTop) * ny);
      onHoverCell({ ix, iy });
    },
    [nx, ny, onHoverCell],
  );

  const handlePointerLeave = useCallback(() => {
    onHoverCell(null);
  }, [onHoverCell]);

  const lut = useMemo(() => getColormapLUT(colormap), [colormap]);
  const mid = 0.5 * (min + max);

  // Crosshair overlay coordinates in %
  const crosshairPos = useMemo(() => {
    if (!hoverCell || nx <= 0 || ny <= 0) return null;
    const leftPct = ((hoverCell.ix + 0.5) / nx) * 100;
    const topPct = (1 - (hoverCell.iy + 0.5) / ny) * 100;
    return { leftPct, topPct };
  }, [hoverCell, nx, ny]);

  const hoverValue = useMemo(() => {
    if (!hoverCell || !field || nx <= 0 || ny <= 0) return null;
    const idx = hoverCell.iy * nx + hoverCell.ix;
    if (idx < 0 || idx >= field.length) return null;
    return field[idx];
  }, [hoverCell, field, nx, ny]);

  return (
    <div
      data-testid={testId}
      className="flex flex-col rounded-xl border border-slate-800 bg-slate-900/75 overflow-hidden shadow-lg"
    >
      {/* Panel Header */}
      <div className="flex items-center justify-between gap-2 px-3 py-2 border-b border-slate-800/80 bg-slate-950/60">
        <div className="min-w-0">
          <div className="flex items-center gap-2">
            <span
              className={`inline-flex items-center px-1.5 py-0.5 rounded text-[10px] font-bold uppercase tracking-wider ${accentClass}`}
            >
              {badgeText}
            </span>
            <h3 className="text-xs font-semibold text-slate-100 truncate">{title}</h3>
          </div>
          <p className="text-[11px] text-slate-400 truncate mt-0.5">{subtitle}</p>
        </div>
        <div className="flex items-center gap-1.5 shrink-0">
          {hoverValue !== null && Number.isFinite(hoverValue) && (
            <span className="font-mono text-[11px] text-cyan-300 bg-slate-900 px-1.5 py-0.5 rounded border border-slate-700/80">
              {formatScientific(hoverValue, 3)} {units}
            </span>
          )}
          <span
            className="text-[9px] font-mono uppercase px-1.5 py-0.5 rounded bg-slate-800/80 text-slate-400"
            title={`Active 2D render backend: ${renderMode}`}
          >
            {renderMode === 'webgl2' ? 'GL2' : '2D'}
          </span>
        </div>
      </div>

      {/* Canvas Viewport with Synchronized Crosshair */}
      <div className="relative w-full aspect-square bg-slate-950 select-none overflow-hidden">
        <canvas
          ref={canvasRef}
          onMouseMove={handlePointerMove}
          onMouseLeave={handlePointerLeave}
          className="w-full h-full block cursor-crosshair"
        />

        {!field && (
          <div className="absolute inset-0 flex items-center justify-center text-xs text-slate-500">
            Initializing engine…
          </div>
        )}

        {crosshairPos && (
          <div className="pointer-events-none absolute inset-0">
            <div
              className="absolute top-0 bottom-0 w-px bg-amber-300/75 shadow-[0_0_4px_rgba(251,191,36,0.6)]"
              style={{ left: `${crosshairPos.leftPct}%` }}
            />
            <div
              className="absolute left-0 right-0 h-px bg-amber-300/75 shadow-[0_0_4px_rgba(251,191,36,0.6)]"
              style={{ top: `${crosshairPos.topPct}%` }}
            />
            <div
              className="absolute w-2.5 h-2.5 -ml-1.25 -mt-1.25 rounded-full border border-amber-300 bg-amber-400/20"
              style={{
                left: `${crosshairPos.leftPct}%`,
                top: `${crosshairPos.topPct}%`,
              }}
            />
          </div>
        )}
      </div>

      {/* Colorbar Legend */}
      <div className="px-3 py-2 border-t border-slate-800/80 bg-slate-950/50">
        <div
          className="h-2 w-full rounded-sm border border-slate-700/60"
          style={{ background: lut.cssGradient }}
        />
        <div className="flex items-center justify-between mt-1 font-mono text-[10px] text-slate-400">
          <span>{formatScientific(min, 2)}</span>
          <span className="text-slate-500">
            {formatScientific(mid, 2)} {units}
          </span>
          <span>{formatScientific(max, 2)}</span>
        </div>
      </div>
    </div>
  );
}

export function TwinDiffCanvasGrid({
  snapshot,
  fieldKey,
  labelA,
  labelB,
  scaleLock,
  onToggleScaleLock,
  colormapOverride,
}: TwinDiffCanvasGridProps) {
  const [hoverCell, setHoverCell] = useState<HoverCell | null>(null);

  const descriptor = FIELD_DESCRIPTORS[fieldKey] ?? FIELD_DESCRIPTORS.eta;
  const baseColormap: ColormapName = colormapOverride ?? descriptor.defaultColormap;
  const isDiverging = descriptor.diverging;
  const isBathymetryField = fieldKey === 'd';
  const maskDryCells = fieldKey !== 'd' && fieldKey !== 'wet_mask';

  const nx = snapshot?.nx ?? 0;
  const ny = snapshot?.ny ?? 0;
  const fieldA = snapshot?.frameA.fields[fieldKey] ?? snapshot?.frameA.fields.eta ?? null;
  const fieldB = snapshot?.frameB.fields[fieldKey] ?? snapshot?.frameB.fields.eta ?? null;
  const diffField = snapshot?.diffField ?? null;
  const wetMaskA = snapshot?.frameA.fields.wet_mask ?? null;
  const wetMaskB = snapshot?.frameB.fields.wet_mask ?? null;
  const staticMask = snapshot?.staticMask ?? null;

  // Compute color bounds for A, B (shared if scaleLock), and symmetric zero-centered Δ
  const { rangeA, rangeB, rangeDiff } = useMemo(() => {
    const rA = fieldA
      ? computeFieldRange(fieldA, {
          wetMask: wetMaskA,
          staticMask,
          ignoreDry: maskDryCells,
          symmetric: isDiverging,
        })
      : { min: -1, max: 1, validCount: 0 };

    const rB = fieldB
      ? computeFieldRange(fieldB, {
          wetMask: wetMaskB,
          staticMask,
          ignoreDry: maskDryCells,
          symmetric: isDiverging,
        })
      : { min: -1, max: 1, validCount: 0 };

    let finalA = { min: rA.min, max: rA.max };
    let finalB = { min: rB.min, max: rB.max };

    if (scaleLock) {
      if (isDiverging) {
        const absMax = Math.max(
          Math.abs(rA.min),
          Math.abs(rA.max),
          Math.abs(rB.min),
          Math.abs(rB.max),
          1e-12,
        );
        finalA = { min: -absMax, max: absMax };
        finalB = { min: -absMax, max: absMax };
      } else {
        const sharedMin = Math.min(rA.min, rB.min);
        const sharedMax = Math.max(rA.max, rB.max);
        const safeMax =
          Math.abs(sharedMax - sharedMin) < 1e-30 ? sharedMin + 1e-12 : sharedMax;
        finalA = { min: sharedMin, max: safeMax };
        finalB = { min: sharedMin, max: safeMax };
      }
    }

    const absDiffMax = Math.max(snapshot?.metrics.maxAbsDiff ?? 0, 1e-12);
    const finalDiff = { min: -absDiffMax, max: absDiffMax };

    return { rangeA: finalA, rangeB: finalB, rangeDiff: finalDiff };
  }, [
    fieldA,
    fieldB,
    wetMaskA,
    wetMaskB,
    staticMask,
    maskDryCells,
    isDiverging,
    scaleLock,
    snapshot?.metrics.maxAbsDiff,
  ]);

  // Synchronized hover cell readout across all three panels
  const hoverReadout = useMemo(() => {
    if (!hoverCell || !snapshot || nx <= 0 || ny <= 0) return null;
    const idx = hoverCell.iy * nx + hoverCell.ix;
    const valA = fieldA && idx < fieldA.length ? fieldA[idx] : NaN;
    const valB = fieldB && idx < fieldB.length ? fieldB[idx] : NaN;
    const valDiff = diffField && idx < diffField.length ? diffField[idx] : valA - valB;
    const isLand = Boolean(staticMask && staticMask[idx] === 0);
    const xKm = ((hoverCell.ix + 0.5) * snapshot.dx) / 1000;
    const yKm = ((hoverCell.iy + 0.5) * snapshot.dy) / 1000;
    return {
      ix: hoverCell.ix,
      iy: hoverCell.iy,
      xKm,
      yKm,
      valA,
      valB,
      valDiff,
      isLand,
    };
  }, [hoverCell, snapshot, nx, ny, fieldA, fieldB, diffField, staticMask]);

  return (
    <div className="flex flex-col gap-2.5">
      {/* Synchronized Crosshair Probe Readout & Scale-Lock Indicator */}
      <div className="flex flex-wrap items-center justify-between gap-2 px-3 py-1.5 rounded-lg border border-slate-800/90 bg-slate-900/60 text-xs">
        <div className="flex items-center gap-2 min-w-0 font-mono text-[11px]">
          <Crosshair className="w-3.5 h-3.5 text-amber-400 shrink-0" />
          {hoverReadout ? (
            <div className="flex flex-wrap items-center gap-x-3 gap-y-1 text-slate-300">
              <span className="text-slate-400">
                Cell <strong className="text-slate-100">({hoverReadout.ix}, {hoverReadout.iy})</strong>
                <span className="text-slate-500 ml-1">
                  [{hoverReadout.xKm.toFixed(1)}, {hoverReadout.yKm.toFixed(1)} km]
                </span>
              </span>
              {hoverReadout.isLand ? (
                <span className="text-amber-400">Static Land</span>
              ) : (
                <>
                  <span>
                    <span className="text-cyan-400">A:</span>{' '}
                    {formatScientific(hoverReadout.valA, 4)} {descriptor.units}
                  </span>
                  <span>
                    <span className="text-amber-400">B:</span>{' '}
                    {formatScientific(hoverReadout.valB, 4)} {descriptor.units}
                  </span>
                  <span>
                    <span className="text-violet-300">A − B:</span>{' '}
                    <strong className="text-violet-200">
                      {hoverReadout.valDiff >= 0 ? '+' : ''}
                      {formatScientific(hoverReadout.valDiff, 4)} {descriptor.units}
                    </strong>
                  </span>
                </>
              )}
            </div>
          ) : (
            <span className="text-slate-500">
              Hover any panel to inspect synchronized (ix, iy) values across A, B, and Δ = A − B
            </span>
          )}
        </div>

        {onToggleScaleLock && (
          <button
            type="button"
            onClick={onToggleScaleLock}
            className={`inline-flex items-center gap-1.5 px-2.5 py-1 rounded-md text-[11px] font-medium border transition-colors ${
              scaleLock
                ? 'bg-cyan-500/15 border-cyan-500/40 text-cyan-200 hover:bg-cyan-500/25'
                : 'bg-slate-800/70 border-slate-700 text-slate-300 hover:bg-slate-800'
            }`}
            title="Lock Model A and Model B to identical color bounds for visual comparison"
          >
            {scaleLock ? <Lock className="w-3 h-3" /> : <Unlock className="w-3 h-3" />}
            Scale-Lock {scaleLock ? 'ON' : 'OFF'}
          </button>
        )}
      </div>

      {/* 3-Panel Grid: Model A | Model B | Δ = A − B */}
      <div className="grid grid-cols-1 lg:grid-cols-3 gap-3">
        <ScalarCanvasPanel
          testId="twin-panel-a"
          title={labelA}
          subtitle={`${descriptor.label} — Model A`}
          badgeText="Model A"
          accentClass="bg-cyan-500/20 text-cyan-300 border border-cyan-500/30"
          nx={nx}
          ny={ny}
          field={fieldA}
          wetMask={wetMaskA}
          staticMask={staticMask}
          colormap={baseColormap}
          min={rangeA.min}
          max={rangeA.max}
          units={descriptor.units}
          isBathymetryField={isBathymetryField}
          maskDryCells={maskDryCells}
          hoverCell={hoverCell}
          onHoverCell={setHoverCell}
        />

        <ScalarCanvasPanel
          testId="twin-panel-b"
          title={labelB}
          subtitle={`${descriptor.label} — Model B`}
          badgeText="Model B"
          accentClass="bg-amber-500/20 text-amber-300 border border-amber-500/30"
          nx={nx}
          ny={ny}
          field={fieldB}
          wetMask={wetMaskB}
          staticMask={staticMask}
          colormap={baseColormap}
          min={rangeB.min}
          max={rangeB.max}
          units={descriptor.units}
          isBathymetryField={isBathymetryField}
          maskDryCells={maskDryCells}
          hoverCell={hoverCell}
          onHoverCell={setHoverCell}
        />

        <ScalarCanvasPanel
          testId="twin-panel-diff"
          title={`Δ = A − B (${descriptor.shortLabel})`}
          subtitle="Symmetric diverging difference (blue: B > A, red: A > B)"
          badgeText="Δ Diff"
          accentClass="bg-violet-500/20 text-violet-300 border border-violet-500/30"
          nx={nx}
          ny={ny}
          field={diffField}
          wetMask={wetMaskA ?? wetMaskB}
          staticMask={staticMask}
          colormap="RdBu"
          min={rangeDiff.min}
          max={rangeDiff.max}
          units={descriptor.units}
          isBathymetryField={false}
          maskDryCells={maskDryCells}
          hoverCell={hoverCell}
          onHoverCell={setHoverCell}
        />
      </div>
    </div>
  );
}
