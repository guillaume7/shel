/**
 * Visual Spotlight Engine overlay (`SpotlightOverlay`).
 *
 * Renders an animated dark-ocean focus ring and floating educational callout
 * targeting any mounted `[data-shel-handle="<id>"]` element, with Dismiss button,
 * Escape key dismissal, and optional auto-dismiss timer.
 */

import { useCallback, useEffect, useState } from 'react';
import { Sparkles, X } from 'lucide-react';
import type { ShelLabAiBridge, SpotlightDirective } from '../../contracts';
import { queryDomHandle } from './domHandles';

export interface SpotlightOverlayProps {
  /** Controlled spotlight directive (takes precedence when explicitly provided). */
  directive?: SpotlightDirective | null;
  /** Optional bridge to auto-subscribe to `SPOTLIGHT` events in uncontrolled mode. */
  bridge?: ShelLabAiBridge | null;
  /** Callback fired whenever the user dismisses the spotlight or duration expires. */
  onDismiss?: () => void;
}

interface TargetRect {
  top: number;
  left: number;
  width: number;
  height: number;
}

const RING_PAD = 6;
const CARD_WIDTH = 320;
const CARD_GAP = 14;
const VIEWPORT_MARGIN = 12;

function measureHandleRect(domHandle: string): TargetRect | null {
  const el = queryDomHandle(domHandle);
  if (!el) return null;
  const r = el.getBoundingClientRect();
  return {
    top: r.top,
    left: r.left,
    width: Math.max(24, r.width),
    height: Math.max(24, r.height),
  };
}

export function SpotlightOverlay({
  directive: controlledDirective,
  bridge,
  onDismiss,
}: SpotlightOverlayProps) {
  const isControlled = controlledDirective !== undefined;
  const [internalDirective, setInternalDirective] = useState<SpotlightDirective | null>(null);
  const activeDirective = isControlled ? controlledDirective : internalDirective;
  const [rect, setRect] = useState<TargetRect | null>(null);

  const dismiss = useCallback(() => {
    if (!isControlled) {
      setInternalDirective(null);
    }
    onDismiss?.();
  }, [isControlled, onDismiss]);

  // Subscribe to bridge SPOTLIGHT events when uncontrolled
  useEffect(() => {
    if (!bridge || isControlled) return;
    return bridge.subscribe((event) => {
      if (event.type === 'SPOTLIGHT') {
        setInternalDirective(event.directive);
      }
    });
  }, [bridge, isControlled]);

  // Track target element bounding rect across layout shifts, resize, and scroll
  useEffect(() => {
    if (!activeDirective) {
      setRect(null);
      return;
    }

    const el = queryDomHandle(activeDirective.domHandle);
    if (el && typeof el.scrollIntoView === 'function') {
      try {
        el.scrollIntoView({ behavior: 'smooth', block: 'nearest', inline: 'nearest' });
      } catch {
        // Ignore jsdom scrollIntoView limitations
      }
    }

    const update = () => {
      setRect(measureHandleRect(activeDirective.domHandle));
    };

    update();
    window.addEventListener('resize', update);
    window.addEventListener('scroll', update, true);

    let observer: ResizeObserver | null = null;
    if (el && typeof ResizeObserver !== 'undefined') {
      observer = new ResizeObserver(update);
      observer.observe(el);
    }

    return () => {
      window.removeEventListener('resize', update);
      window.removeEventListener('scroll', update, true);
      observer?.disconnect();
    };
  }, [activeDirective]);

  // Escape key dismissal
  useEffect(() => {
    if (!activeDirective) return;
    const onKeyDown = (event: KeyboardEvent) => {
      if (event.key === 'Escape') {
        event.preventDefault();
        dismiss();
      }
    };
    window.addEventListener('keydown', onKeyDown);
    return () => window.removeEventListener('keydown', onKeyDown);
  }, [activeDirective, dismiss]);

  // Optional auto-dismiss timeout
  useEffect(() => {
    if (!activeDirective?.durationMs || activeDirective.durationMs <= 0) return;
    const timer = window.setTimeout(dismiss, activeDirective.durationMs);
    return () => window.clearTimeout(timer);
  }, [activeDirective, dismiss]);

  if (!activeDirective) return null;

  const vw = typeof window !== 'undefined' ? window.innerWidth : 1280;
  const vh = typeof window !== 'undefined' ? window.innerHeight : 800;

  let cardTop = 72;
  let cardLeft = Math.max(VIEWPORT_MARGIN, vw - CARD_WIDTH - 24);
  if (rect) {
    const preferBelow = rect.top + rect.height + CARD_GAP + 150 < vh;
    cardTop = preferBelow
      ? Math.min(vh - 140, rect.top + rect.height + RING_PAD + CARD_GAP)
      : Math.max(VIEWPORT_MARGIN, rect.top - RING_PAD - CARD_GAP - 132);
    cardLeft = Math.max(
      VIEWPORT_MARGIN,
      Math.min(vw - CARD_WIDTH - VIEWPORT_MARGIN, rect.left + rect.width * 0.5 - CARD_WIDTH * 0.5),
    );
  }

  return (
    <div
      role="dialog"
      aria-label={`Spotlight: ${activeDirective.title}`}
      data-testid="shel-spotlight-overlay"
      data-spotlight-target={activeDirective.domHandle}
      className="fixed inset-0 z-50 pointer-events-none"
    >
      {rect && (
        <div
          data-testid="shel-spotlight-ring"
          style={{
            top: Math.max(0, rect.top - RING_PAD),
            left: Math.max(0, rect.left - RING_PAD),
            width: rect.width + RING_PAD * 2,
            height: rect.height + RING_PAD * 2,
          }}
          className="fixed rounded-xl border-2 border-cyan-400 bg-cyan-400/10 shadow-[0_0_28px_rgba(34,211,238,0.55)] animate-pulse transition-all duration-200"
        />
      )}

      <div
        data-testid="shel-spotlight-card"
        style={{
          top: cardTop,
          left: cardLeft,
          width: CARD_WIDTH,
        }}
        className="fixed pointer-events-auto rounded-xl border border-cyan-500/50 bg-slate-950/95 p-4 text-slate-100 shadow-2xl shadow-cyan-950/70 backdrop-blur-md"
      >
        <div className="flex items-start justify-between gap-3">
          <div className="min-w-0">
            <div className="mb-1 inline-flex items-center gap-1.5 rounded-full border border-cyan-500/30 bg-cyan-950/70 px-2 py-0.5 text-[11px] font-mono text-cyan-300">
              <Sparkles className="h-3 w-3 shrink-0" />
              <span className="truncate">{activeDirective.domHandle}</span>
            </div>
            <h3 className="text-sm font-semibold text-cyan-100">{activeDirective.title}</h3>
          </div>
          <button
            type="button"
            onClick={dismiss}
            aria-label="Dismiss spotlight"
            data-testid="shel-spotlight-close-icon"
            className="rounded-lg p-1 text-slate-400 transition hover:bg-slate-800 hover:text-cyan-200"
          >
            <X className="h-4 w-4" />
          </button>
        </div>

        <p className="mt-2 text-xs leading-relaxed text-slate-300">{activeDirective.message}</p>

        <div className="mt-3 flex items-center justify-between border-t border-slate-800/90 pt-2.5">
          <span className="text-[11px] text-slate-500">Press Esc to close</span>
          <button
            type="button"
            onClick={dismiss}
            data-testid="shel-spotlight-dismiss"
            className="rounded-lg border border-cyan-500/40 bg-cyan-950/60 px-2.5 py-1 text-xs font-medium text-cyan-200 transition hover:bg-cyan-900/70 hover:text-white"
          >
            Dismiss
          </button>
        </div>
      </div>
    </div>
  );
}
