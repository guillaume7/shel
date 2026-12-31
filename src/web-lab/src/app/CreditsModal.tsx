/**
 * SHEL WASM Credits, Build Version & Academic Citations Panel (`CreditsModal.tsx`).
 *
 * Displays build version & commit SHA, Product Owner attribution (Guillaume Riflet),
 * PhD thesis citation, original 2010 MATLAB SHEL citation, and one-click BibTeX copy.
 */

import { useState } from 'react';
import { Award, BookOpen, Check, Copy, Cpu, ExternalLink, Info, ShieldCheck, X } from 'lucide-react';
import { SHEL_BUILD_INFO } from './buildInfo';
import { getScientificDocsBaseUrl } from './scientificDocsUrl';
import { trackBibtexCitationCopied } from '../telemetry/analytics';

export interface CreditsModalProps {
  isOpen: boolean;
  onClose: () => void;
  engineBackend?: 'wasm' | 'mock';
  onChangeEngineBackend?: (backend: 'wasm' | 'mock') => void;
  analyticsConfigured?: boolean;
  analyticsOptOut?: boolean;
  onToggleAnalytics?: () => void;
}

export const SHEL_BIBTEX_CITATIONS = `@phdthesis{riflet2010downscaling,
  author  = {Riflet, Guillaume},
  title   = {Downscaling large-scale ocean-basin solutions in coastal tri-dimensional hydrodynamic models},
  school  = {Instituto Superior T{\\'e}cnico, Universidade T{\\'e}cnica de Lisboa},
  address = {Lisbon, Portugal},
  year    = {2010}
}

@techreport{riflet2010shel,
  author      = {Riflet, Guillaume},
  title       = {{SHEL}, a Shallow-Water Numerical Model: Scientific Documentation and {MATLAB} Reference Implementation},
  institution = {Instituto Superior T{\\'e}cnico, Universidade T{\\'e}cnica de Lisboa},
  year        = {2010},
  url         = {https://github.com/guillaume7/shel}
}`;

export function CreditsModal({
  isOpen,
  onClose,
  engineBackend = 'wasm',
  onChangeEngineBackend,
  analyticsConfigured = false,
  analyticsOptOut = false,
  onToggleAnalytics,
}: CreditsModalProps) {
  const [copied, setCopied] = useState(false);

  if (!isOpen) return null;

  const handleCopyBibtex = async () => {
    try {
      await navigator.clipboard.writeText(SHEL_BIBTEX_CITATIONS);
      setCopied(true);
      trackBibtexCitationCopied({
        version: SHEL_BUILD_INFO.version,
        gitSha: SHEL_BUILD_INFO.gitSha,
        copied: true,
      });
      window.setTimeout(() => setCopied(false), 2400);
    } catch {
      trackBibtexCitationCopied({
        version: SHEL_BUILD_INFO.version,
        gitSha: SHEL_BUILD_INFO.gitSha,
        copied: false,
      });
    }
  };

  return (
    <div
      role="dialog"
      aria-modal="true"
      aria-label="SHEL WASM Credits and Version Information"
      data-testid="credits-modal"
      className="fixed inset-0 z-50 flex items-center justify-center bg-slate-950/80 p-4 backdrop-blur-sm"
      onClick={(e) => {
        if (e.target === e.currentTarget) onClose();
      }}
    >
      <div className="flex max-h-[90vh] w-full max-w-2xl flex-col overflow-hidden rounded-xl border border-slate-700/80 bg-slate-900 text-slate-100 shadow-2xl">
        {/* Header */}
        <div className="flex items-center justify-between border-b border-slate-800 bg-slate-950/90 px-4 py-3">
          <div className="flex items-center gap-2.5">
            <div className="flex h-8 w-8 items-center justify-center rounded-lg bg-cyan-500/20 text-cyan-300 ring-1 ring-cyan-500/40">
              <Info className="h-4 w-4" />
            </div>
            <div>
              <h2 className="text-sm font-bold tracking-wide text-white">
                SHEL WASM — Credits &amp; Scientific Citations
              </h2>
              <div className="flex flex-wrap items-center gap-2 font-mono text-[10px] text-slate-400">
                <span className="rounded bg-cyan-500/15 px-1.5 py-0.5 font-semibold text-cyan-300">
                  v{SHEL_BUILD_INFO.version}
                </span>
                <span>build {SHEL_BUILD_INFO.gitSha}</span>
                <span>·</span>
                <span>{SHEL_BUILD_INFO.buildDate}</span>
              </div>
            </div>
          </div>
          <button
            type="button"
            onClick={onClose}
            aria-label="Close Credits dialog"
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-white"
          >
            <X className="h-4 w-4" />
          </button>
        </div>

        {/* Body */}
        <div className="space-y-4 overflow-y-auto p-4 text-xs leading-relaxed">
          {/* Product Owner & Architecture */}
          <section className="rounded-lg border border-cyan-500/30 bg-cyan-950/20 p-3.5">
            <div className="mb-1.5 flex items-center gap-1.5 text-[11px] font-semibold uppercase tracking-wider text-cyan-300">
              <Award className="h-3.5 w-3.5" />
              <span>Product Owner &amp; Creator</span>
            </div>
            <p className="text-slate-200">
              <strong className="text-white">Guillaume Riflet</strong> — Product Owner, Creator, and
              Principal Author of <strong>SHEL</strong> (<em>SHallow-water equations modEL</em>).
            </p>
            <p className="mt-1.5 text-[11px] text-slate-400">
              Three verified solver generations: original 2010 MATLAB reference model (IST Lisbon),
              machine-precision calibrated Python solver, and this browser-native Rust/WebAssembly
              Numerical Laboratory (C-grid CTCS, Shock-Capturing Finite-Volume Godunov HLL/Rusanov,
              ROMS/Uchiyama Wetting &amp; Drying, Lagrangian RK4 Drifters, and 2.5D Two-Layer
              Baroclinic Mode).
            </p>
            <div className="mt-2.5 flex flex-wrap gap-1.5 font-mono text-[10px]">
              <span className="rounded bg-slate-900 px-2 py-0.5 text-emerald-300 ring-1 ring-slate-700">
                Rust/WASM f64
              </span>
              <span className="rounded bg-slate-900 px-2 py-0.5 text-cyan-300 ring-1 ring-slate-700">
                WebGL2 + Three.js 3D
              </span>
              <span className="rounded bg-slate-900 px-2 py-0.5 text-indigo-300 ring-1 ring-slate-700">
                2.5D Baroclinic + FV HLL
              </span>
              <span className="rounded bg-slate-900 px-2 py-0.5 text-amber-300 ring-1 ring-slate-700">
                Octave/MATLAB Parity ≤ 8.7e-15
              </span>
            </div>
          </section>

          {/* Official Versioned Scientific Documentation */}
          <section className="space-y-2 rounded-lg border border-sky-500/30 bg-sky-950/20 p-3.5">
            <div className="flex items-center gap-1.5 text-[11px] font-semibold uppercase tracking-wider text-sky-300">
              <BookOpen className="h-3.5 w-3.5" />
              <span>Official Scientific Documentation</span>
            </div>
            <p className="text-[11px] text-slate-300">
              Complete didactic derivations, discrete C-grid &amp; cubed-sphere stencil atlas, and
              compiled Rust benchmark analyses across all six physical modes.
            </p>
            <div className="flex flex-wrap gap-2 pt-0.5">
              <a
                href={getScientificDocsBaseUrl('v6.8.0')}
                target="_blank"
                rel="noopener noreferrer"
                className="inline-flex items-center gap-1.5 rounded-md border border-sky-500/50 bg-sky-500/15 px-2.5 py-1 text-[11px] font-semibold text-sky-200 transition hover:bg-sky-500/25 hover:text-white"
              >
                <span>v6.8.0 (Latest)</span>
                <ExternalLink className="h-3 w-3" />
              </a>
              <a
                href={getScientificDocsBaseUrl('v6.3.0')}
                target="_blank"
                rel="noopener noreferrer"
                className="inline-flex items-center gap-1.5 rounded-md border border-slate-700 bg-slate-800 px-2.5 py-1 text-[11px] font-medium text-slate-200 transition hover:border-slate-500 hover:text-white"
              >
                <span>v6.3.0</span>
                <ExternalLink className="h-3 w-3" />
              </a>
              <a
                href={getScientificDocsBaseUrl('legacy')}
                target="_blank"
                rel="noopener noreferrer"
                className="inline-flex items-center gap-1.5 rounded-md border border-slate-700 bg-slate-800 px-2.5 py-1 text-[11px] font-medium text-slate-200 transition hover:border-slate-500 hover:text-white"
              >
                <span>Legacy Edition (2010–2026)</span>
                <ExternalLink className="h-3 w-3" />
              </a>
            </div>
          </section>

          {/* Academic Citations */}
          <section className="space-y-2.5 rounded-lg border border-slate-800 bg-slate-950/70 p-3.5">
            <div className="flex items-center justify-between gap-2">
              <div className="flex items-center gap-1.5 text-[11px] font-semibold uppercase tracking-wider text-slate-300">
                <BookOpen className="h-3.5 w-3.5 text-emerald-400" />
                <span>PhD Thesis &amp; Original MATLAB SHEL Citations</span>
              </div>
              <button
                type="button"
                data-testid="copy-bibtex-btn"
                onClick={handleCopyBibtex}
                className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-800 px-2 py-1 text-[10px] font-medium text-slate-200 transition hover:border-cyan-500/60 hover:text-white"
              >
                {copied ? (
                  <>
                    <Check className="h-3 w-3 text-emerald-400" />
                    <span className="text-emerald-300">BibTeX Copied!</span>
                  </>
                ) : (
                  <>
                    <Copy className="h-3 w-3 text-cyan-400" />
                    <span>Copy BibTeX</span>
                  </>
                )}
              </button>
            </div>

            <div className="space-y-2 text-[11px]">
              <div className="rounded-md border border-slate-800 bg-slate-900/80 p-2.5">
                <div className="mb-0.5 font-mono text-[10px] font-semibold uppercase text-emerald-300">
                  PhD Thesis (2010)
                </div>
                <p className="text-slate-200">
                  Riflet, G. (2010).{' '}
                  <em>
                    Downscaling large-scale ocean-basin solutions in coastal tri-dimensional
                    hydrodynamic models
                  </em>
                  . PhD Thesis, Instituto Superior Técnico, Universidade Técnica de Lisboa
                  (Universidade de Lisboa), Lisbon, Portugal.
                </p>
              </div>

              <div className="rounded-md border border-slate-800 bg-slate-900/80 p-2.5">
                <div className="mb-0.5 font-mono text-[10px] font-semibold uppercase text-cyan-300">
                  Original MATLAB SHEL &amp; Scientific Report (2010; 2026 Corrected Edition)
                </div>
                <p className="text-slate-200">
                  Riflet, G. (2010).{' '}
                  <em>
                    SHEL, a Shallow-Water Numerical Model: Scientific Documentation and MATLAB
                    Reference Implementation
                  </em>
                  . Instituto Superior Técnico, Universidade Técnica de Lisboa.
                </p>
              </div>
            </div>

            <pre className="max-h-36 overflow-auto rounded-md border border-slate-800 bg-slate-950 p-2.5 font-mono text-[10px] text-slate-300">
              {SHEL_BIBTEX_CITATIONS}
            </pre>
          </section>

          {/* Engine Runtime & Privacy Settings (moved out of main top bar for a cleaner workspace) */}
          {(onChangeEngineBackend || (analyticsConfigured && onToggleAnalytics)) && (
            <section className="flex flex-wrap items-center justify-between gap-3 rounded-lg border border-slate-800 bg-slate-950/70 px-3.5 py-2.5">
              {onChangeEngineBackend && (
                <div className="flex items-center gap-2">
                  <Cpu className="h-3.5 w-3.5 text-slate-400" />
                  <span className="text-[11px] font-medium text-slate-300">Simulation Engine</span>
                  <div
                    className="flex items-center overflow-hidden rounded-md border border-slate-700 bg-slate-950 text-[10px]"
                    role="group"
                    aria-label="Simulation engine backend"
                  >
                    <button
                      type="button"
                      data-testid="engine-toggle-wasm"
                      onClick={() => onChangeEngineBackend('wasm')}
                      className={`px-2 py-0.5 font-mono font-semibold transition ${
                        engineBackend === 'wasm'
                          ? 'bg-emerald-600 text-white'
                          : 'text-slate-400 hover:bg-slate-800 hover:text-slate-200'
                      }`}
                    >
                      WASM
                    </button>
                    <button
                      type="button"
                      data-testid="engine-toggle-mock"
                      onClick={() => onChangeEngineBackend('mock')}
                      className={`px-2 py-0.5 font-mono font-semibold transition ${
                        engineBackend === 'mock'
                          ? 'bg-indigo-600 text-white'
                          : 'text-slate-400 hover:bg-slate-800 hover:text-slate-200'
                      }`}
                    >
                      Mock
                    </button>
                  </div>
                </div>
              )}

              {analyticsConfigured && onToggleAnalytics && (
                <div className="flex items-center gap-2">
                  <ShieldCheck className="h-3.5 w-3.5 text-slate-400" />
                  <span className="text-[11px] text-slate-400">Anonymous usage telemetry</span>
                  <button
                    type="button"
                    data-testid="analytics-opt-out-btn"
                    onClick={onToggleAnalytics}
                    className={`rounded-md border px-2 py-0.5 font-mono text-[10px] font-medium transition ${
                      analyticsOptOut
                        ? 'border-slate-700 bg-slate-900 text-slate-400 hover:text-slate-200'
                        : 'border-cyan-500/40 bg-cyan-950/50 text-cyan-300 hover:border-cyan-400'
                    }`}
                  >
                    {analyticsOptOut ? 'Paused (Opted Out)' : 'Active (Zero PII)'}
                  </button>
                </div>
              )}
            </section>
          )}

          {/* Links Footer */}
          <div className="flex flex-wrap items-center justify-between gap-2 border-t border-slate-800 pt-2 text-[11px] text-slate-400">
            <div className="flex flex-wrap items-center gap-3">
              <a
                href="https://github.com/guillaume7/shel"
                target="_blank"
                rel="noreferrer"
                className="inline-flex items-center gap-1 text-cyan-300 hover:text-cyan-200 hover:underline"
              >
                <span>GitHub Repository</span>
                <ExternalLink className="h-3 w-3" />
              </a>
              <a
                href="https://github.com/guillaume7/shel/blob/master/docs/markdown/README.md"
                target="_blank"
                rel="noreferrer"
                className="inline-flex items-center gap-1 text-cyan-300 hover:text-cyan-200 hover:underline"
              >
                <span>Scientific Report</span>
                <ExternalLink className="h-3 w-3" />
              </a>
              <a
                href="https://github.com/guillaume7/shel/blob/master/COPYING"
                target="_blank"
                rel="noreferrer"
                className="inline-flex items-center gap-1 text-slate-300 hover:text-white hover:underline"
              >
                <span>License (COPYING)</span>
                <ExternalLink className="h-3 w-3" />
              </a>
            </div>
            <span className="font-mono text-[10px] text-slate-500">
              v{SHEL_BUILD_INFO.version} ({SHEL_BUILD_INFO.gitSha})
            </span>
          </div>
        </div>
      </div>
    </div>
  );
}
