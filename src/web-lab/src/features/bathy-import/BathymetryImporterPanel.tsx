import {
  AlertTriangle,
  ArrowUpDown,
  Check,
  Compass,
  FileUp,
  Layers,
  Loader2,
  MapPin,
  RotateCcw,
  Sliders,
  Waves,
} from 'lucide-react';
import { type DragEvent, useEffect, useMemo, useRef, useState } from 'react';
import type { ScenarioConfig } from '../../contracts';
import {
  applyBathymetryToScenario,
  conditionBathymetry,
  shouldInvertByDefault,
  type ConditionedBathymetry,
} from './bathymetryPipeline';
import {
  BUNDLED_BATHYMETRY_TILES,
  fetchBundledTile,
  type BundledBathymetryTile,
} from './bundledTiles';
import {
  heightmapRgbaToGrid,
  parseBathymetryFile,
  type DecodedHeightmapBuffer,
  type ParsedBathymetryGrid,
} from './parsers';
import { trackToolUsed } from '../../telemetry/analytics';

export interface BathymetryImporterPanelProps {
  scenario: ScenarioConfig;
  onApplyScenario: (next: ScenarioConfig) => void;
}

const ACCEPTED_EXTENSIONS = '.asc,.grd,.csv,.xyz,.txt,.png,.jpg,.jpeg,.webp,.tif,.tiff';

function sampleBathymetryRgb(depth: number, maxDepth: number, minLand: number): [number, number, number] {
  if (depth > 0) {
    // Nonlinear depth stretch so shallow shelves and deep canyons both stay crisp
    const denom = Math.max(1, maxDepth);
    const t = Math.pow(Math.min(1, Math.max(0, depth / denom)), 0.52);
    // Shallow turquoise (#38bdf8) -> mid cobalt (#0369a1) -> deep navy (#081c3a)
    if (t < 0.45) {
      const u = t / 0.45;
      return [
        Math.round(56 + (3 - 56) * u),
        Math.round(189 + (105 - 189) * u),
        Math.round(248 + (161 - 248) * u),
      ];
    }
    const u = (t - 0.45) / 0.55;
    return [
      Math.round(3 + (8 - 3) * u),
      Math.round(105 + (28 - 105) * u),
      Math.round(161 + (58 - 161) * u),
    ];
  }

  // Dry land / upland terrain: sandy coast (#b59c6b) -> muted olive/slate highlands (#4b5548)
  const landSpan = Math.max(5, Math.abs(minLand));
  const elevT = Math.min(1, Math.max(0, -depth / landSpan));
  return [
    Math.round(166 + (74 - 166) * elevT),
    Math.round(145 + (86 - 145) * elevT),
    Math.round(104 + (72 - 104) * elevT),
  ];
}

function renderPreviewCanvas(canvas: HTMLCanvasElement, conditioned: ConditionedBathymetry): void {
  const { nx, ny, depth, stats } = conditioned;
  const ctx = canvas.getContext('2d');
  if (!ctx || nx < 1 || ny < 1) return;

  const width = canvas.width;
  const height = canvas.height;
  const img = ctx.createImageData(width, height);
  const data = img.data;

  const maxD = Math.max(10, stats.maxDepthM);
  const minLand = Math.min(-5, stats.minDepthM);

  // Fill pixel buffer (screen y=0 top is North -> SHEL j = ny - 1)
  for (let py = 0; py < height; py++) {
    const j = Math.min(ny - 1, Math.max(0, ny - 1 - Math.floor((py / height) * ny)));
    const rowOff = j * nx;
    for (let px = 0; px < width; px++) {
      const i = Math.min(nx - 1, Math.max(0, Math.floor((px / width) * nx)));
      const d = depth[rowOff + i];
      const [r, g, b] = sampleBathymetryRgb(d, maxD, minLand);
      const p = (py * width + px) * 4;
      data[p] = r;
      data[p + 1] = g;
      data[p + 2] = b;
      data[p + 3] = 255;
    }
  }

  ctx.putImageData(img, 0, 0);

  // Crisp white d = 0 coastline contour along cell interfaces separating wet (d > 0) and dry (d <= 0)
  const cellW = width / nx;
  const cellH = height / ny;
  ctx.save();
  ctx.strokeStyle = 'rgba(255, 255, 255, 0.94)';
  ctx.lineWidth = Math.max(1.25, Math.min(2.2, Math.min(cellW, cellH) * 0.25));
  ctx.beginPath();

  for (let j = 0; j < ny; j++) {
    const screenYTop = (ny - 1 - j) * cellH;
    const screenYBottom = screenYTop + cellH;
    for (let i = 0; i < nx; i++) {
      const isWet = depth[j * nx + i] > 0;
      // East interface
      if (i + 1 < nx) {
        const eastWet = depth[j * nx + i + 1] > 0;
        if (isWet !== eastWet) {
          const x = (i + 1) * cellW;
          ctx.moveTo(x, screenYTop);
          ctx.lineTo(x, screenYBottom);
        }
      }
      // North interface (j + 1)
      if (j + 1 < ny) {
        const northWet = depth[(j + 1) * nx + i] > 0;
        if (isWet !== northWet) {
          const y = screenYTop;
          ctx.moveTo(i * cellW, y);
          ctx.lineTo((i + 1) * cellW, y);
        }
      }
    }
  }
  ctx.stroke();
  ctx.restore();
}

export function BathymetryImporterPanel({
  scenario,
  onApplyScenario,
}: BathymetryImporterPanelProps) {
  const [parsedGrid, setParsedGrid] = useState<ParsedBathymetryGrid | null>(null);
  const [heightmapBuffer, setHeightmapBuffer] = useState<DecodedHeightmapBuffer | null>(null);
  const [heightmapMinM, setHeightmapMinM] = useState(-10);
  const [heightmapMaxM, setHeightmapMaxM] = useState(200);
  const [invertLuminance, setInvertLuminance] = useState(false);

  const [activeTileId, setActiveTileId] = useState<string | null>(null);
  const [loadingTileId, setLoadingTileId] = useState<string | null>(null);
  const [isDragging, setIsDragging] = useState(false);
  const [errorMessage, setErrorMessage] = useState<string | null>(null);
  const [appliedFlash, setAppliedFlash] = useState(false);

  // Conditioning controls
  const [invertSign, setInvertSign] = useState(false);
  const [verticalOffsetM, setVerticalOffsetM] = useState(0);
  const [landThresholdM, setLandThresholdM] = useState(0);
  const [smoothingPasses, setSmoothingPasses] = useState(0);
  const [autoComputeSpacing, setAutoComputeSpacing] = useState(true);
  const [applySafeDtOnSubmit, setApplySafeDtOnSubmit] = useState(true);

  const fileInputRef = useRef<HTMLInputElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);

  // Re-map heightmap buffer reactively when user adjusts min/max depth or luminance inversion
  const effectiveGrid = useMemo<ParsedBathymetryGrid | null>(() => {
    if (heightmapBuffer) {
      return heightmapRgbaToGrid(
        heightmapBuffer.rgba,
        heightmapBuffer.width,
        heightmapBuffer.height,
        {
          minDepthM: heightmapMinM,
          maxDepthM: heightmapMaxM,
          invertLuminance,
          sourceName: heightmapBuffer.sourceName,
        }
      );
    }
    return parsedGrid;
  }, [heightmapBuffer, heightmapMinM, heightmapMaxM, invertLuminance, parsedGrid]);

  const conditioned = useMemo<ConditionedBathymetry | null>(() => {
    if (!effectiveGrid) return null;
    return conditionBathymetry(effectiveGrid, {
      targetNx: scenario.grid.nx,
      targetNy: scenario.grid.ny,
      invertSign,
      verticalOffsetM,
      landThresholdM,
      smoothingPasses,
      wettingDryingMode: scenario.wettingDrying.enabled,
      gravity: scenario.physics.gravity,
      integrator: scenario.time.integrator,
      fallbackDx: scenario.grid.dx,
      fallbackDy: scenario.grid.dy,
      autoComputeGridSpacing: autoComputeSpacing,
    });
  }, [
    effectiveGrid,
    scenario.grid.nx,
    scenario.grid.ny,
    scenario.grid.dx,
    scenario.grid.dy,
    scenario.wettingDrying.enabled,
    scenario.physics.gravity,
    scenario.time.integrator,
    invertSign,
    verticalOffsetM,
    landThresholdM,
    smoothingPasses,
    autoComputeSpacing,
  ]);

  useEffect(() => {
    if (!conditioned || !canvasRef.current) return;
    renderPreviewCanvas(canvasRef.current, conditioned);
  }, [conditioned]);

  const loadParsedGrid = (grid: ParsedBathymetryGrid, tileId: string | null) => {
    setParsedGrid(grid);
    setActiveTileId(tileId);
    setInvertSign(shouldInvertByDefault(grid));
    setVerticalOffsetM(0);
    setLandThresholdM(0);
    setSmoothingPasses(0);
    setErrorMessage(null);
    setAppliedFlash(false);
  };

  const handleLoadTile = async (tile: BundledBathymetryTile) => {
    setLoadingTileId(tile.id);
    setErrorMessage(null);
    setHeightmapBuffer(null);
    try {
      const grid = await fetchBundledTile(tile);
      loadParsedGrid(grid, tile.id);
    } catch (err) {
      setErrorMessage(err instanceof Error ? err.message : 'Failed to load bundled bathymetry tile.');
    } finally {
      setLoadingTileId(null);
    }
  };

  const handleFiles = async (files: FileList | null) => {
    if (!files || files.length === 0) return;
    const file = files[0];
    setErrorMessage(null);
    setAppliedFlash(false);
    try {
      const result = await parseBathymetryFile(file, {
        minDepthM: heightmapMinM,
        maxDepthM: heightmapMaxM,
        invertLuminance,
      });
      setHeightmapBuffer(result.heightmapBuffer ?? null);
      loadParsedGrid(result.grid, null);
    } catch (err) {
      setErrorMessage(err instanceof Error ? err.message : 'Unable to parse bathymetry file.');
    }
  };

  const handleDrop = (event: DragEvent<HTMLDivElement>) => {
    event.preventDefault();
    setIsDragging(false);
    void handleFiles(event.dataTransfer.files);
  };

  const handleApply = () => {
    if (!conditioned) return;
    const nextScenario = applyBathymetryToScenario(scenario, conditioned, {
      applyGridSpacing: autoComputeSpacing,
      applySafeDt: applySafeDtOnSubmit,
    });
    onApplyScenario(nextScenario);
    trackToolUsed('import', activeTileId ? 'bathymetry_bundled_tile' : 'bathymetry_file', {
      source_name: effectiveGrid?.sourceName ?? 'unknown',
      tile_id: activeTileId ?? undefined,
      grid_nx: nextScenario.grid.nx,
      grid_ny: nextScenario.grid.ny,
    });
    setAppliedFlash(true);
    window.setTimeout(() => setAppliedFlash(false), 2200);
  };

  const activeMeta = scenario.bathymetryMeta;

  return (
    <div
      className="space-y-4 rounded-lg border border-slate-800 bg-slate-950/70 p-3.5 text-slate-200"
      data-testid="bathy-importer-panel"
    >
      {/* Header */}
      <div className="flex flex-wrap items-start justify-between gap-2">
        <div>
          <h3 className="flex items-center gap-1.5 text-xs font-semibold uppercase tracking-wider text-slate-100">
            <Compass className="h-3.5 w-3.5 text-cyan-400" />
            Real-World Bathymetry &amp; Coastline Importer
          </h3>
          <p className="mt-0.5 text-[11px] text-slate-400">
            Import ESRI <code className="text-cyan-300">.asc/.grd</code>, CSV/XYZ, GeoTIFF{' '}
            <code className="text-cyan-300">.tif</code>, or grayscale heightmaps 100% locally in your browser.
          </p>
        </div>
        {activeMeta && scenario.bathymetry.preset === 'custom' && (
          <span className="inline-flex items-center gap-1 rounded-full border border-cyan-500/40 bg-cyan-950/50 px-2 py-0.5 text-[10px] font-medium text-cyan-200">
            <Check className="h-3 w-3 text-cyan-400" />
            Active: {activeMeta.sourceName}
          </span>
        )}
      </div>

      {/* Bundled Coastal Sample Tiles */}
      <div className="space-y-1.5">
        <div className="flex items-center justify-between text-[11px] font-medium text-slate-300">
          <span className="flex items-center gap-1.5">
            <MapPin className="h-3.5 w-3.5 text-cyan-400" />
            Bundled Coastal Shelf Tiles (1-Click)
          </span>
          <span className="text-[10px] text-slate-500">ESRI ASCII • Georeferenced</span>
        </div>
        <div className="grid grid-cols-1 gap-2 sm:grid-cols-3">
          {BUNDLED_BATHYMETRY_TILES.map((tile) => {
            const isSelected = activeTileId === tile.id;
            const isLoading = loadingTileId === tile.id;
            return (
              <button
                key={tile.id}
                type="button"
                disabled={isLoading}
                onClick={() => void handleLoadTile(tile)}
                className={`rounded-md border p-2.5 text-left transition ${
                  isSelected
                    ? 'border-cyan-400 bg-cyan-600/20 text-cyan-50 shadow-sm shadow-cyan-950/40'
                    : 'border-slate-800 bg-slate-900/75 text-slate-200 hover:border-slate-600 hover:bg-slate-800/80'
                }`}
              >
                <div className="flex items-center justify-between gap-1">
                  <span className="text-[11px] font-semibold leading-tight">{tile.name}</span>
                  {isLoading && <Loader2 className="h-3.5 w-3.5 animate-spin text-cyan-300" />}
                </div>
                <div className="mt-0.5 text-[10px] text-cyan-300/90">{tile.region}</div>
                <div className="mt-1 text-[10px] leading-snug text-slate-400">{tile.highlightFeature}</div>
                <div className="mt-1.5 flex items-center justify-between font-mono text-[10px] text-slate-400">
                  <span>d_max ~{tile.approxMaxDepthM} m</span>
                  <span className="text-cyan-400">{isSelected ? 'Loaded' : 'Load →'}</span>
                </div>
              </button>
            );
          })}
        </div>
      </div>

      {/* Drag-and-Drop File Zone */}
      <div
        onDragOver={(e) => {
          e.preventDefault();
          setIsDragging(true);
        }}
        onDragLeave={() => setIsDragging(false)}
        onDrop={handleDrop}
        onClick={() => fileInputRef.current?.click()}
        role="button"
        tabIndex={0}
        onKeyDown={(e) => {
          if (e.key === 'Enter' || e.key === ' ') {
            e.preventDefault();
            fileInputRef.current?.click();
          }
        }}
        className={`flex cursor-pointer flex-col items-center justify-center rounded-lg border border-dashed px-4 py-4 text-center transition ${
          isDragging
            ? 'border-cyan-400 bg-cyan-950/30 text-cyan-100'
            : 'border-slate-700 bg-slate-900/50 text-slate-300 hover:border-cyan-500/70 hover:bg-slate-900/80'
        }`}
      >
        <input
          ref={fileInputRef}
          type="file"
          accept={ACCEPTED_EXTENSIONS}
          onChange={(e) => {
            void handleFiles(e.target.files);
            e.target.value = '';
          }}
          className="hidden"
        />
        <FileUp className="mb-1.5 h-5 w-5 text-cyan-400" />
        <div className="text-xs font-medium text-slate-200">
          Drop bathymetry file here or <span className="text-cyan-300 underline">browse</span>
        </div>
        <div className="mt-1 flex flex-wrap justify-center gap-1.5 text-[10px] text-slate-400">
          <span className="rounded bg-slate-800/90 px-1.5 py-0.5 font-mono">.asc / .grd</span>
          <span className="rounded bg-slate-800/90 px-1.5 py-0.5 font-mono">.csv / .xyz</span>
          <span className="rounded bg-slate-800/90 px-1.5 py-0.5 font-mono">.tif / .tiff</span>
          <span className="rounded bg-slate-800/90 px-1.5 py-0.5 font-mono">.png / .jpg / .webp</span>
        </div>
      </div>

      {/* Error Banner */}
      {errorMessage && (
        <div className="flex items-start gap-2 rounded-md border border-rose-500/40 bg-rose-950/40 px-3 py-2 text-[11px] text-rose-200">
          <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-rose-400" />
          <span>{errorMessage}</span>
        </div>
      )}

      {/* Heightmap Depth Mapping Controls (shown only for image heightmaps) */}
      {heightmapBuffer && (
        <div className="grid grid-cols-1 gap-2 rounded-md border border-slate-800 bg-slate-900/60 p-2.5 sm:grid-cols-3">
          <label className="flex flex-col gap-1 text-[11px] text-slate-300">
            <span>Black Pixel Depth (m)</span>
            <input
              type="number"
              value={heightmapMinM}
              onChange={(e) => setHeightmapMinM(Number(e.target.value))}
              className="rounded border border-slate-700 bg-slate-950 px-2 py-1 font-mono text-xs text-slate-100"
            />
          </label>
          <label className="flex flex-col gap-1 text-[11px] text-slate-300">
            <span>White Pixel Depth (m)</span>
            <input
              type="number"
              value={heightmapMaxM}
              onChange={(e) => setHeightmapMaxM(Number(e.target.value))}
              className="rounded border border-slate-700 bg-slate-950 px-2 py-1 font-mono text-xs text-slate-100"
            />
          </label>
          <label className="flex items-center gap-2 self-end pb-1.5 text-[11px] text-slate-300">
            <input
              type="checkbox"
              checked={invertLuminance}
              onChange={(e) => setInvertLuminance(e.target.checked)}
              className="accent-cyan-400"
            />
            Invert grayscale (dark = deep)
          </label>
        </div>
      )}

      {/* Live Preview + Conditioning Pipeline */}
      {effectiveGrid && conditioned && (
        <div className="grid grid-cols-1 gap-3.5 lg:grid-cols-12">
          {/* Canvas Preview */}
          <div className="space-y-2 lg:col-span-6">
            <div className="flex items-center justify-between text-[11px]">
              <span className="truncate font-medium text-slate-200" title={effectiveGrid.sourceName}>
                {effectiveGrid.sourceName}
              </span>
              <span className="font-mono text-[10px] text-slate-400">
                {effectiveGrid.ncols}×{effectiveGrid.nrows} → {conditioned.nx}×{conditioned.ny}
              </span>
            </div>

            <div className="relative overflow-hidden rounded-md border border-slate-800 bg-slate-900">
              <canvas
                ref={canvasRef}
                width={320}
                height={220}
                className="block h-52 w-full object-fill"
              />
              <div className="pointer-events-none absolute top-1.5 left-1.5 rounded bg-slate-950/75 px-1.5 py-0.5 font-mono text-[9px] text-slate-300">
                N ↑ • White = d=0 coastline
              </div>
              {conditioned.stats.boundsDeg && (
                <div className="pointer-events-none absolute right-1.5 bottom-1.5 rounded bg-slate-950/75 px-1.5 py-0.5 font-mono text-[9px] text-cyan-200">
                  {conditioned.stats.boundsDeg.latMinDeg.toFixed(2)}°–
                  {conditioned.stats.boundsDeg.latMaxDeg.toFixed(2)}°N,{' '}
                  {conditioned.stats.boundsDeg.lonMinDeg.toFixed(2)}°–
                  {conditioned.stats.boundsDeg.lonMaxDeg.toFixed(2)}°E
                </div>
              )}
            </div>

            {/* Live Stats Readout */}
            <div className="grid grid-cols-2 gap-1.5 font-mono text-[10px]">
              <div className="rounded border border-slate-800 bg-slate-900/70 px-2 py-1.5">
                <div className="text-slate-400">Depth Range</div>
                <div className="mt-0.5 text-slate-100">
                  {conditioned.stats.minDepthM.toFixed(1)} .. {conditioned.stats.maxDepthM.toFixed(1)} m
                </div>
              </div>
              <div className="rounded border border-slate-800 bg-slate-900/70 px-2 py-1.5">
                <div className="text-slate-400">Wet Domain</div>
                <div className="mt-0.5 text-cyan-300">
                  {(conditioned.stats.wetFraction * 100).toFixed(1)}% ({conditioned.stats.wetCount} cells)
                </div>
              </div>
              <div className="rounded border border-slate-800 bg-slate-900/70 px-2 py-1.5">
                <div className="text-slate-400">Wave Speed c_max</div>
                <div className="mt-0.5 text-slate-100">{conditioned.stats.cMaxMs.toFixed(1)} m/s</div>
              </div>
              <div className="rounded border border-slate-800 bg-slate-900/70 px-2 py-1.5">
                <div className="text-slate-400">Suggested Safe Δt</div>
                <div className="mt-0.5 text-amber-300">
                  {conditioned.stats.suggestedSafeDt} s ({conditioned.stats.computedDx}×
                  {conditioned.stats.computedDy} m)
                </div>
              </div>
            </div>
          </div>

          {/* Conditioning Controls */}
          <div className="flex flex-col justify-between space-y-3 rounded-md border border-slate-800 bg-slate-900/50 p-3 lg:col-span-6">
            <div className="space-y-3">
              <div className="flex items-center justify-between">
                <span className="flex items-center gap-1.5 text-[11px] font-semibold uppercase tracking-wide text-slate-300">
                  <Sliders className="h-3.5 w-3.5 text-cyan-400" />
                  Conditioning
                </span>
                <span className="rounded bg-slate-800 px-1.5 py-0.5 font-mono text-[10px] text-slate-300">
                  {effectiveGrid.detectedConvention === 'elevation_positive_up'
                    ? 'Detected: Elevation (+up)'
                    : 'Detected: Depth (+down)'}
                </span>
              </div>

              {/* Sign Invert Toggle */}
              <button
                type="button"
                onClick={() => setInvertSign((v) => !v)}
                className={`flex w-full items-center justify-between rounded-md border px-2.5 py-1.5 text-[11px] font-medium transition ${
                  invertSign
                    ? 'border-amber-400/60 bg-amber-500/15 text-amber-200'
                    : 'border-slate-700 bg-slate-950/70 text-slate-300 hover:border-slate-500'
                }`}
              >
                <span className="flex items-center gap-1.5">
                  <ArrowUpDown className="h-3.5 w-3.5" />
                  Invert Elevation ↔ Depth (× −1)
                </span>
                <span className="font-mono text-[10px]">{invertSign ? 'ON' : 'OFF'}</span>
              </button>

              {/* Sea-Level / Datum Offset */}
              <div className="space-y-1">
                <div className="flex items-center justify-between text-[11px]">
                  <span className="text-slate-300">Sea-Level / Datum Offset (Δz)</span>
                  <div className="flex items-center gap-1.5">
                    <span className="font-mono text-cyan-300">
                      {verticalOffsetM >= 0 ? `+${verticalOffsetM.toFixed(1)}` : verticalOffsetM.toFixed(1)} m
                    </span>
                    {verticalOffsetM !== 0 && (
                      <button
                        type="button"
                        onClick={() => setVerticalOffsetM(0)}
                        title="Reset sea-level offset"
                        className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-slate-200"
                      >
                        <RotateCcw className="h-3 w-3" />
                      </button>
                    )}
                  </div>
                </div>
                <input
                  type="range"
                  min={-50}
                  max={50}
                  step={0.5}
                  value={verticalOffsetM}
                  onChange={(e) => setVerticalOffsetM(Number(e.target.value))}
                  className="h-1.5 w-full cursor-pointer accent-cyan-400"
                />
              </div>

              {/* Land Mask Threshold */}
              <div className="space-y-1">
                <div className="flex items-center justify-between text-[11px]">
                  <span className="text-slate-300">Land Mask Threshold (d_land)</span>
                  <span className="font-mono text-cyan-300">{landThresholdM.toFixed(1)} m</span>
                </div>
                <input
                  type="range"
                  min={0}
                  max={20}
                  step={0.5}
                  value={landThresholdM}
                  onChange={(e) => setLandThresholdM(Number(e.target.value))}
                  className="h-1.5 w-full cursor-pointer accent-cyan-400"
                />
              </div>

              {/* Gaussian Smoothing Passes */}
              <div className="space-y-1">
                <div className="flex items-center justify-between text-[11px]">
                  <span className="flex items-center gap-1 text-slate-300">
                    <Layers className="h-3 w-3 text-slate-400" />
                    Gaussian Smoothing (3×3)
                  </span>
                  <span className="font-mono text-slate-400">{smoothingPasses} passes</span>
                </div>
                <div className="grid grid-cols-4 gap-1">
                  {[0, 1, 2, 3].map((p) => (
                    <button
                      key={p}
                      type="button"
                      onClick={() => setSmoothingPasses(p)}
                      className={`rounded border py-1 font-mono text-[11px] transition ${
                        smoothingPasses === p
                          ? 'border-cyan-400 bg-cyan-600/25 text-cyan-100'
                          : 'border-slate-700 bg-slate-950/60 text-slate-400 hover:border-slate-500'
                      }`}
                    >
                      {p === 0 ? 'Off' : `${p}×`}
                    </button>
                  ))}
                </div>
              </div>

              {/* Grid Spacing & Safe dt Toggles */}
              <div className="space-y-1.5 pt-0.5 text-[11px] text-slate-300">
                <label className="flex items-center gap-2">
                  <input
                    type="checkbox"
                    checked={autoComputeSpacing}
                    onChange={(e) => setAutoComputeSpacing(e.target.checked)}
                    className="accent-cyan-400"
                  />
                  Auto-compute physical <code className="text-cyan-300">dx, dy</code> from georeference
                </label>
                <label className="flex items-center gap-2">
                  <input
                    type="checkbox"
                    checked={applySafeDtOnSubmit}
                    onChange={(e) => setApplySafeDtOnSubmit(e.target.checked)}
                    className="accent-cyan-400"
                  />
                  Apply CFL-safe timestep (<code className="text-amber-300">Δt = {conditioned.stats.suggestedSafeDt} s</code>)
                </label>
              </div>
            </div>

            {/* Apply CTA */}
            <button
              type="button"
              onClick={handleApply}
              disabled={conditioned.stats.wetCount === 0}
              className={`mt-2 flex w-full items-center justify-center gap-1.5 rounded-md px-3 py-2 text-xs font-semibold transition ${
                conditioned.stats.wetCount === 0
                  ? 'cursor-not-allowed bg-slate-800 text-slate-500'
                  : appliedFlash
                    ? 'bg-emerald-600 text-white'
                    : 'bg-cyan-600 text-slate-950 hover:bg-cyan-500'
              }`}
            >
              {appliedFlash ? (
                <>
                  <Check className="h-4 w-4" />
                  Applied to Scenario!
                </>
              ) : (
                <>
                  <Waves className="h-4 w-4" />
                  Apply to Scenario
                </>
              )}
            </button>
          </div>
        </div>
      )}
    </div>
  );
}
