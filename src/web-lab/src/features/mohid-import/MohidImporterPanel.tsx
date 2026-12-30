import { AlertTriangle, Check, Download, FileArchive, Layers, Loader2, Upload } from 'lucide-react';
import { type DragEvent, useRef, useState } from 'react';
import type { ScenarioConfig } from '../../contracts';
import { computeStabilityMetrics } from '../builder/physics';
import { downloadMohidProjectZip, type MohidExportSummary } from './mohidExporter';
import {
  importMohidVirtualFs,
  listMohidLevels,
  type MohidImportResult,
  type MohidLevelCandidate,
} from './mohidImporter';
import { readZipArchive, type ZipArchive } from './zipReader';
import { trackToolUsed } from '../../telemetry/analytics';

export interface MohidImporterPanelProps {
  scenario?: ScenarioConfig;
  onApplyScenario: (next: ScenarioConfig) => void;
}

export function MohidImporterPanel({ scenario, onApplyScenario }: MohidImporterPanelProps) {
  const [dragging, setDragging] = useState(false);
  const [loading, setLoading] = useState(false);
  const [errorMsg, setErrorMsg] = useState<string | null>(null);
  const [bundleName, setBundleName] = useState<string>('');
  const [archive, setArchive] = useState<ZipArchive | null>(null);
  const [levels, setLevels] = useState<MohidLevelCandidate[]>([]);
  const [selectedLevel, setSelectedLevel] = useState<string>('');
  const [integrator, setIntegrator] = useState<
    'semi_implicit_adi' | 'leapfrog_asselin' | 'rk2_heun'
  >('semi_implicit_adi');
  const [result, setResult] = useState<MohidImportResult | null>(null);
  const [appliedFlash, setAppliedFlash] = useState(false);
  const [lastExport, setLastExport] = useState<MohidExportSummary | null>(null);
  const fileInputRef = useRef<HTMLInputElement | null>(null);

  const runImport = (
    arch: ZipArchive,
    name: string,
    levelPath: string,
    integ: 'semi_implicit_adi' | 'leapfrog_asselin' | 'rk2_heun',
  ) => {
    const res = importMohidVirtualFs(arch, {
      bundleName: name,
      selectedLevel: levelPath || undefined,
      integrator: integ,
    });
    setResult(res);
    setErrorMsg(null);
  };

  const handleFile = async (file: File) => {
    setLoading(true);
    setErrorMsg(null);
    setAppliedFlash(false);
    try {
      const buf = await file.arrayBuffer();
      const arch = await readZipArchive(buf);
      const foundLevels = listMohidLevels(arch);
      if (foundLevels.length === 0) {
        throw new Error(
          'No Nomfich.dat or nomfich_*.dat file found in ZIP archive. Package the MOHID project root (Level_*/ + GeneralData/).',
        );
      }
      const firstLevel = foundLevels[0].nomfichPath;
      setArchive(arch);
      setBundleName(file.name);
      setLevels(foundLevels);
      setSelectedLevel(firstLevel);
      runImport(arch, file.name, firstLevel, integrator);
    } catch (err) {
      setResult(null);
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setLoading(false);
    }
  };

  const handleDrop = (e: DragEvent<HTMLDivElement>) => {
    e.preventDefault();
    setDragging(false);
    const file = e.dataTransfer.files?.[0];
    if (file) void handleFile(file);
  };

  const handleLevelChange = (nextLevel: string) => {
    setSelectedLevel(nextLevel);
    if (archive) {
      try {
        runImport(archive, bundleName, nextLevel, integrator);
      } catch (err) {
        setErrorMsg(err instanceof Error ? err.message : String(err));
      }
    }
  };

  const handleIntegratorChange = (
    nextInteg: 'semi_implicit_adi' | 'leapfrog_asselin' | 'rk2_heun',
  ) => {
    setIntegrator(nextInteg);
    if (archive) {
      try {
        runImport(archive, bundleName, selectedLevel, nextInteg);
      } catch (err) {
        setErrorMsg(err instanceof Error ? err.message : String(err));
      }
    }
  };

  const handleApply = () => {
    if (!result) return;
    onApplyScenario(result.scenario);
    trackToolUsed('import', 'mohid_zip', {
      use_case_id: result.scenario.id,
      level_count: levels.length,
    });
    setAppliedFlash(true);
    setTimeout(() => setAppliedFlash(false), 2500);
  };

  const stability = result
    ? computeStabilityMetrics(result.scenario, result.scenario.bathymetry.customDepth)
    : null;

  const handleExportMohid = () => {
    if (!scenario) return;
    try {
      const out = downloadMohidProjectZip(scenario);
      setLastExport(out.summary);
      setErrorMsg(null);
      trackToolUsed('export', 'mohid_zip', {
        use_case_id: scenario.id,
        source: 'builder_panel',
      });
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    }
  };

  return (
    <div className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/70 p-3">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div className="flex items-center gap-2">
          <FileArchive className="h-4 w-4 text-amber-400" />
          <div>
            <h4 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              MOHID Project Blackbox (Import &amp; Export .zip)
            </h4>
            <p className="text-[11px] text-slate-400">
              Import a zipped MOHID folder (<code className="text-amber-300">Nomfich*.dat</code> +{' '}
              <code className="text-amber-300">GeneralData/</code>) or export the current SHEL model
              as a runnable MOHID Water project <code className="text-emerald-300">.zip</code>.
            </p>
          </div>
        </div>

        <div className="flex flex-wrap items-center gap-1.5">
          {scenario && (
            <button
              type="button"
              onClick={handleExportMohid}
              data-testid="mohid-export-zip-btn"
              className="inline-flex items-center gap-1.5 rounded border border-emerald-500/40 bg-emerald-500/15 px-2.5 py-1 text-[11px] font-medium text-emerald-200 hover:bg-emerald-500/25"
              title="Download the active SHEL scenario as a canonical MOHID Water project ZIP"
            >
              <Download className="h-3.5 w-3.5" />
              Export MOHID .zip
            </button>
          )}
          <button
            type="button"
            onClick={() => fileInputRef.current?.click()}
            disabled={loading}
            className="inline-flex items-center gap-1.5 rounded border border-amber-500/40 bg-amber-500/15 px-2.5 py-1 text-[11px] font-medium text-amber-200 hover:bg-amber-500/25 disabled:opacity-50"
          >
            {loading ? <Loader2 className="h-3.5 w-3.5 animate-spin" /> : <Upload className="h-3.5 w-3.5" />}
            Import MOHID .zip
          </button>
        </div>
        <input
          ref={fileInputRef}
          type="file"
          accept=".zip,application/zip"
          className="hidden"
          onChange={(e) => {
            const f = e.target.files?.[0];
            if (f) void handleFile(f);
            e.target.value = '';
          }}
        />
      </div>

      {lastExport && (
        <div className="flex flex-wrap items-center justify-between gap-2 rounded border border-emerald-500/35 bg-emerald-950/35 px-2.5 py-1.5 text-[11px] text-emerald-200">
          <div className="flex items-center gap-1.5">
            <Check className="h-3.5 w-3.5 text-emerald-400" />
            <span>
              Exported <code className="font-mono text-emerald-100">{lastExport.filename}</code> (
              {lastExport.fileCount} files · {lastExport.gridDims})
            </span>
          </div>
          <span className="text-[10px] text-emerald-300/80">
            Nomfich.dat + Bathymetry.dat + Model/Geometry/Hydrodynamic
          </span>
        </div>
      )}

      {/* Dropzone */}
      <div
        onDragOver={(e) => {
          e.preventDefault();
          setDragging(true);
        }}
        onDragLeave={() => setDragging(false)}
        onDrop={handleDrop}
        onClick={() => fileInputRef.current?.click()}
        className={`cursor-pointer rounded-md border border-dashed px-3 py-4 text-center text-[11px] transition ${
          dragging
            ? 'border-amber-400 bg-amber-500/10 text-amber-200'
            : 'border-slate-700 bg-slate-900/60 text-slate-400 hover:border-slate-500'
        }`}
      >
        {bundleName ? (
          <span>
            Loaded bundle <strong className="text-slate-200">{bundleName}</strong> — click or drop
            another <code>.zip</code> to replace
          </span>
        ) : (
          <span>Drag & drop a MOHID project <code>.zip</code> here or click to browse</span>
        )}
      </div>

      {errorMsg && (
        <div className="flex items-start gap-2 rounded border border-rose-500/40 bg-rose-950/40 px-2.5 py-2 text-[11px] text-rose-300">
          <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0" />
          <span>{errorMsg}</span>
        </div>
      )}

      {result && (
        <div className="space-y-2.5 rounded-md border border-slate-800 bg-slate-900/70 p-2.5">
          {/* Controls row: Level selector + Integrator selector + Apply */}
          <div className="flex flex-wrap items-center justify-between gap-2">
            <div className="flex flex-wrap items-center gap-2">
              {levels.length > 0 && (
                <label className="flex items-center gap-1.5 text-[11px] text-slate-300">
                  <Layers className="h-3.5 w-3.5 text-cyan-400" />
                  <span>Level:</span>
                  <select
                    value={selectedLevel}
                    onChange={(e) => handleLevelChange(e.target.value)}
                    className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-[11px] text-slate-200"
                  >
                    {levels.map((l) => (
                      <option key={l.nomfichPath} value={l.nomfichPath}>
                        {l.levelName}
                      </option>
                    ))}
                  </select>
                </label>
              )}

              <label className="flex items-center gap-1.5 text-[11px] text-slate-300">
                <span>Integrator:</span>
                <select
                  value={integrator}
                  onChange={(e) =>
                    handleIntegratorChange(
                      e.target.value as 'semi_implicit_adi' | 'leapfrog_asselin' | 'rk2_heun',
                    )
                  }
                  className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-[11px] text-slate-200"
                >
                  <option value="semi_implicit_adi">Semi-Implicit ADI (High-CFL)</option>
                  <option value="leapfrog_asselin">Leapfrog-Asselin (Explicit)</option>
                  <option value="rk2_heun">RK2 Heun (Explicit)</option>
                </select>
              </label>
            </div>

            <button
              type="button"
              onClick={handleApply}
              className="inline-flex items-center gap-1.5 rounded bg-emerald-600 px-3 py-1 text-[11px] font-semibold text-white hover:bg-emerald-500"
            >
              {appliedFlash ? <Check className="h-3.5 w-3.5" /> : null}
              {appliedFlash ? 'Applied to Lab!' : 'Apply MOHID Scenario'}
            </button>
          </div>

          {/* Summary Badges */}
          <div className="flex flex-wrap items-center gap-2 text-[11px]">
            <span
              className={`rounded border px-1.5 py-0.5 font-mono text-[10px] ${
                result.report.stageMode === '2d_barotropic'
                  ? 'border-emerald-500/40 bg-emerald-500/15 text-emerald-300'
                  : 'border-amber-500/40 bg-amber-500/15 text-amber-300'
              }`}
            >
              {result.report.stageMode === '2d_barotropic'
                ? 'Stage 1: Native 2D Barotropic'
                : '3D Bundle -> Stage 1 2D Barotropic'}
            </span>
            <span className="font-mono text-slate-300">
              Grid {result.scenario.grid.nx}×{result.scenario.grid.ny} (dx={result.scenario.grid.dx}m,
              dy={result.scenario.grid.dy}m)
            </span>
            <span className="font-mono text-slate-300">
              dt={result.scenario.time.dt}s × {result.scenario.time.numSteps}
            </span>
            {stability && (
              <span
                className={`font-mono ${
                  stability.status === 'danger'
                    ? 'text-rose-300'
                    : stability.status === 'caution'
                      ? 'text-amber-300'
                      : 'text-cyan-300'
                }`}
              >
                CFL={stability.cfl.toFixed(2)} ({stability.status})
              </span>
            )}
          </div>

          {/* Structured Report Lists */}
          <div className="grid grid-cols-1 gap-2 text-[11px] md:grid-cols-2">
            <div className="rounded border border-slate-800/90 bg-slate-950/60 p-2">
              <div className="mb-1 font-semibold text-emerald-300">
                Mapped ({result.report.mapped.length})
              </div>
              <ul className="list-inside list-disc space-y-0.5 text-slate-300">
                {result.report.mapped.map((item, idx) => (
                  <li key={idx}>{item}</li>
                ))}
              </ul>
            </div>

            <div className="rounded border border-slate-800/90 bg-slate-950/60 p-2 space-y-1.5">
              {result.report.approximated.length > 0 && (
                <div>
                  <div className="font-semibold text-amber-300">
                    Approximated / Guarded ({result.report.approximated.length})
                  </div>
                  <ul className="list-inside list-disc space-y-0.5 text-slate-300">
                    {result.report.approximated.map((item, idx) => (
                      <li key={idx}>{item}</li>
                    ))}
                  </ul>
                </div>
              )}

              {result.report.deferredStage2.length > 0 && (
                <div>
                  <div className="font-semibold text-cyan-300">
                    Deferred Stage 2 / Future Waves ({result.report.deferredStage2.length})
                  </div>
                  <ul className="list-inside list-disc space-y-0.5 text-slate-400">
                    {result.report.deferredStage2.map((item, idx) => (
                      <li key={idx}>{item}</li>
                    ))}
                  </ul>
                </div>
              )}

              {result.report.warnings.length > 0 && (
                <div>
                  <div className="font-semibold text-rose-300">
                    Warnings ({result.report.warnings.length})
                  </div>
                  <ul className="list-inside list-disc space-y-0.5 text-rose-200/90">
                    {result.report.warnings.map((item, idx) => (
                      <li key={idx}>{item}</li>
                    ))}
                  </ul>
                </div>
              )}
            </div>
          </div>
        </div>
      )}
    </div>
  );
}
