import { useMemo } from 'react';
import katex from 'katex';

export interface KatexMathProps {
  latex: string;
  display?: boolean;
  className?: string;
}

/**
 * Synchronous KaTeX renderer for inline and display geophysical equations.
 * Uses strict: 'ignore' and safe error fallback so malformed strings never crash the UI.
 */
export function KatexMath({ latex, display = false, className = '' }: KatexMathProps) {
  const rendered = useMemo(() => {
    try {
      const html = katex.renderToString(latex, {
        displayMode: display,
        throwOnError: false,
        strict: 'ignore',
        trust: false,
        output: 'html',
      });
      return { ok: true as const, html };
    } catch {
      return { ok: false as const, html: latex };
    }
  }, [latex, display]);

  if (!rendered.ok) {
    return (
      <code className={`font-mono text-xs text-rose-300 ${className}`}>
        {rendered.html}
      </code>
    );
  }

  if (display) {
    return (
      <div
        className={`katex-display-wrapper overflow-x-auto py-1 text-slate-100 ${className}`}
        dangerouslySetInnerHTML={{ __html: rendered.html }}
      />
    );
  }

  return (
    <span
      className={`katex-inline-wrapper text-slate-100 ${className}`}
      dangerouslySetInnerHTML={{ __html: rendered.html }}
    />
  );
}
