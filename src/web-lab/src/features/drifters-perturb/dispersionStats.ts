/**
 * Pure Lagrangian dispersion statistics, Okubo-Weiss trapping metrics,
 * comet-trail ring buffers, and drag-to-launch cyclone velocity math.
 */

import type { DrifterSnapshot } from '../../contracts/worker';
import type { DispersionStats, DrifterTrailHistory, DrifterTrailPoint } from './types';

/**
 * Update per-drifter comet trail ring buffers from the latest `DrifterSnapshot`.
 *
 * Returns a fresh `Map` capped at `maxTrailLength` points per drifter, deduplicating
 * stagnant frames (e.g. while paused) and pruning stale indices if drifters were cleared.
 */
export function updateTrailRingBuffers(
  prev: DrifterTrailHistory,
  snapshot: DrifterSnapshot | null | undefined,
  maxTrailLength: number,
): DrifterTrailHistory {
  const cap = Math.max(1, Math.floor(maxTrailLength));
  if (!snapshot || snapshot.count <= 0) {
    return new Map();
  }

  const next: DrifterTrailHistory = new Map();
  const count = Math.min(
    snapshot.count,
    Math.floor(snapshot.positions.length / 2),
    snapshot.alive.length,
  );

  for (let i = 0; i < count; i++) {
    const x = snapshot.positions[2 * i];
    const y = snapshot.positions[2 * i + 1];
    const ow = snapshot.okuboWeiss[i] ?? 0;
    const alive = snapshot.alive[i] !== 0;

    const existing = prev.get(i);
    if (!Number.isFinite(x) || !Number.isFinite(y)) {
      if (existing && existing.length > 0) {
        next.set(i, existing.slice(-cap));
      }
      continue;
    }

    const pt: DrifterTrailPoint = { x, y, ow: Number.isFinite(ow) ? ow : 0 };
    if (!existing || existing.length === 0) {
      next.set(i, [pt]);
      continue;
    }

    const last = existing[existing.length - 1];
    const moved = Math.abs(last.x - x) > 1e-9 || Math.abs(last.y - y) > 1e-9;
    if (!alive && !moved) {
      next.set(i, existing.length > cap ? existing.slice(-cap) : existing);
      continue;
    }
    if (!moved) {
      // Update latest OW without duplicating identical coordinates
      const updated = existing.length > cap ? existing.slice(-cap) : existing.slice();
      updated[updated.length - 1] = pt;
      next.set(i, updated);
      continue;
    }

    const combined =
      existing.length >= cap ? [...existing.slice(existing.length - cap + 1), pt] : [...existing, pt];
    next.set(i, combined);
  }

  return next;
}

/**
 * Compute live Lagrangian pair-separation and Okubo-Weiss trapping statistics
 * across all alive drifters in the snapshot.
 *
 * - `meanPairSeparationM`: arithmetic mean pairwise Euclidean distance among alive drifters [m]
 * - `rmsPairSeparationM`: root-mean-square pairwise separation [m]
 * - `trappedFraction`: fraction (`0..1`) of alive drifters in elliptic eddy cores (`okuboWeiss < -owThreshold`)
 * - `hyperbolicFraction`: fraction (`0..1`) of alive drifters in hyperbolic strain filaments (`okuboWeiss > owThreshold`)
 */
export function computeDispersionStats(
  snapshot: DrifterSnapshot | null | undefined,
  owThreshold = 0,
): DispersionStats {
  if (!snapshot || snapshot.count <= 0) {
    return {
      totalCount: 0,
      aliveCount: 0,
      meanPairSeparationM: 0,
      rmsPairSeparationM: 0,
      trappedCount: 0,
      trappedFraction: 0,
      hyperbolicFraction: 0,
    };
  }

  const count = Math.min(
    snapshot.count,
    Math.floor(snapshot.positions.length / 2),
    snapshot.alive.length,
  );
  const thr = Math.abs(owThreshold);

  const aliveXs: number[] = [];
  const aliveYs: number[] = [];
  let trappedCount = 0;
  let hyperbolicCount = 0;

  for (let i = 0; i < count; i++) {
    if (snapshot.alive[i] === 0) continue;
    const x = snapshot.positions[2 * i];
    const y = snapshot.positions[2 * i + 1];
    if (!Number.isFinite(x) || !Number.isFinite(y)) continue;

    aliveXs.push(x);
    aliveYs.push(y);

    const ow = snapshot.okuboWeiss[i] ?? 0;
    if (Number.isFinite(ow)) {
      if (ow < -thr) {
        trappedCount += 1;
      } else if (ow > thr) {
        hyperbolicCount += 1;
      }
    }
  }

  const aliveCount = aliveXs.length;
  let sumDist = 0;
  let sumDistSq = 0;
  let pairCount = 0;

  for (let i = 0; i < aliveCount; i++) {
    const xi = aliveXs[i];
    const yi = aliveYs[i];
    for (let j = i + 1; j < aliveCount; j++) {
      const dx = aliveXs[j] - xi;
      const dy = aliveYs[j] - yi;
      const d2 = dx * dx + dy * dy;
      sumDistSq += d2;
      sumDist += Math.sqrt(d2);
      pairCount += 1;
    }
  }

  return {
    totalCount: count,
    aliveCount,
    meanPairSeparationM: pairCount > 0 ? sumDist / pairCount : 0,
    rmsPairSeparationM: pairCount > 0 ? Math.sqrt(sumDistSq / pairCount) : 0,
    trappedCount,
    trappedFraction: aliveCount > 0 ? trappedCount / aliveCount : 0,
    hyperbolicFraction: aliveCount > 0 ? hyperbolicCount / aliveCount : 0,
  };
}

/**
 * Convert a map drag gesture `(start -> end)` in meters into a cyclone translation
 * velocity `(vxMs, vyMs)` in m/s. A click without significant drag defaults to a
 * gentle eastward drift `(5, 0) m/s`; longer drags scale linearly up to `maxSpeedMs`.
 */
export function computeDragLaunchVelocity(
  startX: number,
  startY: number,
  endX: number,
  endY: number,
  domainSpanM: number,
  maxSpeedMs = 20,
): { vxMs: number; vyMs: number; speedMs: number } {
  const dx = endX - startX;
  const dy = endY - startY;
  const dragDist = Math.hypot(dx, dy);
  const safeSpan = Math.max(1, domainSpanM);

  // Quick click -> default 5 m/s eastward track
  if (!Number.isFinite(dragDist) || dragDist < 0.015 * safeSpan) {
    const fallback = Math.min(5, maxSpeedMs);
    return { vxMs: fallback, vyMs: 0, speedMs: fallback };
  }

  // Dragging 25% of domain maps to 10 m/s, capped at maxSpeedMs
  const speed = Math.min(maxSpeedMs, (dragDist / (0.25 * safeSpan)) * 10);
  const scale = speed / dragDist;
  return {
    vxMs: dx * scale,
    vyMs: dy * scale,
    speedMs: speed,
  };
}

/**
 * Format distance in meters cleanly (`m` below 1 km, `km` above).
 */
export function formatDistanceM(meters: number): string {
  if (!Number.isFinite(meters) || meters <= 0) return '0 m';
  if (meters >= 1000) {
    return `${(meters / 1000).toFixed(2)} km`;
  }
  return `${meters.toFixed(0)} m`;
}
