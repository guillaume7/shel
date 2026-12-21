/**
 * One-Click WebM Video Recorder & Publication-Ready High-DPI Figure Composer (SHEL v5.3).
 */

import { getColormapLUT, type ColormapName } from './colormaps';
import { formatScientific, formatSimTime } from './fieldMetadata';

export interface ActiveVideoRecorder {
  stop(): void;
}

/**
 * Record any live HTMLCanvasElement into a downloadable `.webm` animation via browser MediaRecorder.
 */
export function startCanvasWebmRecorder(
  canvas: HTMLCanvasElement,
  filenameBase: string,
  onStopped: () => void,
  fps = 30,
): ActiveVideoRecorder {
  if (typeof MediaRecorder === 'undefined' || typeof canvas.captureStream !== 'function') {
    throw new Error('MediaRecorder / canvas.captureStream is not supported in this browser.');
  }
  const stream = canvas.captureStream(fps);
  const mimeCandidates = ['video/webm;codecs=vp9', 'video/webm;codecs=vp8', 'video/webm'];
  const mimeType = mimeCandidates.find((m) => MediaRecorder.isTypeSupported(m)) ?? '';
  const recorder = mimeType ? new MediaRecorder(stream, { mimeType }) : new MediaRecorder(stream);
  const chunks: BlobPart[] = [];

  recorder.ondataavailable = (ev) => {
    if (ev.data && ev.data.size > 0) chunks.push(ev.data);
  };
  recorder.onstop = () => {
    const blob = new Blob(chunks, { type: mimeType || 'video/webm' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `${filenameBase}.webm`;
    a.click();
    window.setTimeout(() => URL.revokeObjectURL(url), 1500);
    for (const track of stream.getTracks()) track.stop();
    onStopped();
  };
  recorder.start(250);

  return {
    stop() {
      if (recorder.state !== 'inactive') {
        recorder.stop();
      }
    },
  };
}

export interface PublicationFigureOptions {
  sourceCanvas: HTMLCanvasElement;
  title: string;
  subtitle: string;
  fieldLabel: string;
  units: string;
  colormap: ColormapName;
  minVal: number;
  maxVal: number;
  simTimeSec: number;
  step: number;
  gridLabel: string;
  filenameBase: string;
}

/**
 * Compose a crisp 1600×1040 publication-grade PNG figure with scientific header,
 * calibrated colorbar, governing equation watermark, and SHEL citation footer.
 */
export function exportPublicationFigurePng(opts: PublicationFigureOptions): void {
  const W = 1600;
  const H = 1040;
  const out = document.createElement('canvas');
  out.width = W;
  out.height = H;
  const ctx = out.getContext('2d');
  if (!ctx) return;

  // Background plate
  ctx.fillStyle = '#020617';
  ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = '#1e293b';
  ctx.lineWidth = 2;
  ctx.strokeRect(20, 20, W - 40, H - 40);

  // Header
  ctx.fillStyle = '#f8fafc';
  ctx.font = 'bold 30px ui-sans-serif, system-ui, sans-serif';
  ctx.fillText(opts.title, 48, 72);

  ctx.fillStyle = '#94a3b8';
  ctx.font = '18px ui-monospace, SFMono-Regular, monospace';
  ctx.fillText(
    `${opts.subtitle}  ·  Grid ${opts.gridLabel}  ·  Step ${opts.step}  ·  t = ${formatSimTime(opts.simTimeSec)}`,
    48,
    104,
  );

  // Main figure viewport (aspect-preserved)
  const padX = 48;
  const topY = 128;
  const availW = W - padX * 2 - 140;
  const availH = H - topY - 110;
  const srcAspect = opts.sourceCanvas.width / Math.max(1, opts.sourceCanvas.height);
  let drawW = availW;
  let drawH = drawW / srcAspect;
  if (drawH > availH) {
    drawH = availH;
    drawW = drawH * srcAspect;
  }
  const drawX = padX + (availW - drawW) * 0.5;
  const drawY = topY + (availH - drawH) * 0.5;

  ctx.strokeStyle = '#334155';
  ctx.lineWidth = 2;
  ctx.strokeRect(drawX - 2, drawY - 2, drawW + 4, drawH + 4);
  ctx.drawImage(opts.sourceCanvas, drawX, drawY, drawW, drawH);

  // Vertical Scientific Colorbar on the right
  const cbX = W - 140;
  const cbY = drawY;
  const cbW = 28;
  const cbH = drawH;
  const lut = getColormapLUT(opts.colormap).rgba8;
  for (let py = 0; py < Math.floor(cbH); py += 1) {
    const t = 1 - py / Math.max(1, cbH - 1);
    const li = Math.min(255, Math.floor(t * 255)) * 4;
    ctx.fillStyle = `rgb(${lut[li]},${lut[li + 1]},${lut[li + 2]})`;
    ctx.fillRect(cbX, cbY + py, cbW, 1.5);
  }
  ctx.strokeStyle = '#64748b';
  ctx.lineWidth = 1.5;
  ctx.strokeRect(cbX, cbY, cbW, cbH);

  ctx.fillStyle = '#e2e8f0';
  ctx.font = 'bold 16px ui-monospace, SFMono-Regular, monospace';
  ctx.fillText(`${opts.fieldLabel}`, cbX - 10, cbY - 14);
  ctx.fillStyle = '#cbd5e1';
  ctx.font = '14px ui-monospace, SFMono-Regular, monospace';
  ctx.fillText(formatScientific(opts.maxVal), cbX + cbW + 10, cbY + 12);
  ctx.fillText(formatScientific(0.5 * (opts.minVal + opts.maxVal)), cbX + cbW + 10, cbY + cbH * 0.5 + 5);
  ctx.fillText(formatScientific(opts.minVal), cbX + cbW + 10, cbY + cbH);
  ctx.fillStyle = '#94a3b8';
  ctx.fillText(`[${opts.units}]`, cbX + cbW + 10, cbY + 34);

  // Footer with governing equation & SHEL citation
  ctx.fillStyle = '#64748b';
  ctx.font = '15px ui-monospace, SFMono-Regular, monospace';
  ctx.fillText(
    'SHEL v5.3 Geophysical Fluid Dynamics Numerical Laboratory  ·  ∂η/∂t + ∇·(Hu) = 0  ·  https://guillaume7.github.io/shel/',
    48,
    H - 44,
  );

  const a = document.createElement('a');
  a.href = out.toDataURL('image/png');
  a.download = `${opts.filenameBase}.png`;
  a.click();
}
