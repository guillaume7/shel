import type { ThumbnailVisualKind } from './atlasCatalog';

export interface PresetThumbnailProps {
  kind: ThumbnailVisualKind;
  dimension: '1D' | '2D' | '2.5D' | '3D' | 'Planetary';
  className?: string;
}

const DIM_ACCENT: Record<'1D' | '2D' | '2.5D' | '3D' | 'Planetary', { bg1: string; bg2: string; stroke: string }> = {
  '1D': { bg1: '#0c1c2e', bg2: '#07101c', stroke: '#38bdf8' },
  '2D': { bg1: '#0a1f2e', bg2: '#07111e', stroke: '#22d3ee' },
  '2.5D': { bg1: '#161430', bg2: '#0a0b1d', stroke: '#a78bfa' },
  '3D': { bg1: '#09222c', bg2: '#07121b', stroke: '#34d399' },
  Planetary: { bg1: '#0d1530', bg2: '#040714', stroke: '#f59e0b' },
};

/**
 * Deterministic, crisp scientific SVG preview thumbnail for every SHEL GFD preset.
 * Depicts the signature physical structure (bathymetry, wave fronts, eddies, plumes,
 * isopycnals, or solitary crest) with zero network/bitmap bloat.
 */
export function PresetThumbnail({ kind, dimension, className = '' }: PresetThumbnailProps) {
  const pal = DIM_ACCENT[dimension];
  const gradId = `bg-${kind}-${dimension}`;

  return (
    <svg
      viewBox="0 0 280 140"
      className={`block h-full w-full select-none ${className}`}
      role="img"
      aria-label={`${kind} scientific preview`}
    >
      <defs>
        <linearGradient id={gradId} x1="0" y1="0" x2="1" y2="1">
          <stop offset="0%" stopColor={pal.bg1} />
          <stop offset="100%" stopColor={pal.bg2} />
        </linearGradient>
        <radialGradient id={`glow-${kind}`} cx="50%" cy="50%" r="50%">
          <stop offset="0%" stopColor="#38bdf8" stopOpacity="0.45" />
          <stop offset="65%" stopColor="#0284c7" stopOpacity="0.14" />
          <stop offset="100%" stopColor="#0284c7" stopOpacity="0" />
        </radialGradient>
        <radialGradient id={`warm-${kind}`} cx="50%" cy="50%" r="50%">
          <stop offset="0%" stopColor="#fb923c" stopOpacity="0.7" />
          <stop offset="65%" stopColor="#f97316" stopOpacity="0.22" />
          <stop offset="100%" stopColor="#f97316" stopOpacity="0" />
        </radialGradient>
      </defs>

      {/* Deep ocean backdrop + faint scientific graticule */}
      <rect width="280" height="140" fill={`url(#${gradId})`} />
      <g stroke="#334155" strokeOpacity="0.24" strokeWidth="0.75">
        <line x1="0" y1="35" x2="280" y2="35" />
        <line x1="0" y1="70" x2="280" y2="70" />
        <line x1="0" y1="105" x2="280" y2="105" />
        <line x1="70" y1="0" x2="70" y2="140" />
        <line x1="140" y1="0" x2="140" y2="140" />
        <line x1="210" y1="0" x2="210" y2="140" />
      </g>

      {renderMotif(kind, pal.stroke)}
    </svg>
  );
}

function renderMotif(kind: ThumbnailVisualKind, accent: string) {
  switch (kind) {
    case 'seamount-jet':
      return (
        <g>
          {/* Seamount concentric isobaths */}
          <ellipse cx="140" cy="72" rx="44" ry="30" fill="#1e293b" stroke="#64748b" strokeWidth="1" strokeDasharray="3 2" />
          <ellipse cx="140" cy="72" rx="26" ry="18" fill="#334155" stroke="#94a3b8" strokeWidth="1" />
          <ellipse cx="140" cy="72" rx="11" ry="8" fill="#475569" />
          {/* Deflected geostrophic streamlines */}
          <path d="M 16 32 Q 95 30 140 20 Q 185 30 264 32" fill="none" stroke="#38bdf8" strokeWidth="1.8" />
          <path d="M 16 54 Q 95 50 140 36 Q 185 50 264 54" fill="none" stroke="#22d3ee" strokeWidth="2.2" />
          <path d="M 16 90 Q 95 94 140 106 Q 185 94 264 90" fill="none" stroke="#22d3ee" strokeWidth="2.2" />
          <path d="M 16 112 Q 95 114 140 122 Q 185 114 264 112" fill="none" stroke="#38bdf8" strokeWidth="1.6" />
          {/* Anticyclonic Taylor cap */}
          <path d="M 118 72 A 22 14 0 1 1 162 72" fill="none" stroke="#fbbf24" strokeWidth="1.8" />
          <polygon points="164,74 157,68 160,77" fill="#fbbf24" />
        </g>
      );

    case 'poincare-ring':
      return (
        <g>
          <circle cx="140" cy="70" r="54" fill={`url(#glow-${kind})`} />
          <circle cx="140" cy="70" r="52" fill="none" stroke="#38bdf8" strokeOpacity="0.45" strokeWidth="1.5" strokeDasharray="5 3" />
          <circle cx="140" cy="70" r="36" fill="none" stroke="#22d3ee" strokeWidth="2" />
          <circle cx="140" cy="70" r="20" fill="#0ea5e9" fillOpacity="0.28" stroke="#7dd3fc" strokeWidth="2.2" />
          <circle cx="140" cy="70" r="7" fill="#fb923c" />
          {/* Outward wave rays */}
          <path d="M 196 70 L 218 70 M 84 70 L 62 70 M 140 16 L 140 6 M 140 124 L 140 134" stroke="#7dd3fc" strokeWidth="1.5" />
        </g>
      );

    case 'wind-shelf':
      return (
        <g>
          {/* Sloping shelf bottom */}
          <polygon points="0,140 0,78 135,96 280,124 280,140" fill="#1e293b" stroke="#64748b" strokeWidth="1.2" />
          {/* Wind-tilted sea surface */}
          <path d="M 0 56 Q 140 50 280 34 L 280 124 L 135 96 L 0 78 Z" fill="#0ea5e9" fillOpacity="0.24" />
          <path d="M 0 56 Q 140 50 280 34" fill="none" stroke="#38bdf8" strokeWidth="2.5" />
          {/* Wind arrows */}
          <g stroke="#fbbf24" strokeWidth="1.8" fill="none">
            <path d="M 28 22 L 88 22 M 82 18 L 88 22 L 82 26" />
            <path d="M 114 22 L 174 22 M 168 18 L 174 22 L 168 26" />
            <path d="M 200 22 L 258 22 M 252 18 L 258 22 L 252 26" />
          </g>
        </g>
      );

    case 'tracer-advect':
      return (
        <g>
          {/* Advected & sheared tracer cloud */}
          <ellipse cx="95" cy="70" rx="22" ry="22" fill="none" stroke="#64748b" strokeWidth="1.2" strokeDasharray="3 3" />
          <path d="M 118 70 L 162 70" stroke="#94a3b8" strokeWidth="1.5" strokeDasharray="3 2" />
          <polygon points="166,70 158,66 158,74" fill="#94a3b8" />
          <ellipse cx="192" cy="70" rx="34" ry="20" transform="rotate(-12 192 70)" fill="#10b981" fillOpacity="0.32" stroke="#34d399" strokeWidth="2" />
          <ellipse cx="192" cy="70" rx="18" ry="11" transform="rotate(-12 192 70)" fill="#34d399" fillOpacity="0.6" />
        </g>
      );

    case 'sloping-beach':
      return (
        <g>
          {/* Rising sandy slope */}
          <polygon points="0,140 0,122 280,38 280,140" fill="#78350f" fillOpacity="0.55" stroke="#d97706" strokeWidth="1.5" />
          {/* Shoaling wave run-up */}
          <path d="M 0 68 Q 48 48 86 68 T 165 66 Q 192 58 214 58 L 214 58 L 0 122 Z" fill="#0284c7" fillOpacity="0.35" />
          <path d="M 0 68 Q 48 48 86 68 T 165 66 Q 192 58 216 57" fill="none" stroke="#38bdf8" strokeWidth="2.5" />
          <circle cx="216" cy="57" r="4" fill="#fbbf24" />
        </g>
      );

    case 'tidal-estuary':
      return (
        <g>
          {/* Marsh banks & sinuous tidal channel */}
          <path d="M 0 0 L 280 0 L 280 42 Q 195 48 135 30 Q 75 18 0 36 Z" fill="#3f6212" fillOpacity="0.45" stroke="#84cc16" strokeWidth="1.2" />
          <path d="M 0 140 L 280 140 L 280 98 Q 195 104 135 86 Q 75 74 0 92 Z" fill="#3f6212" fillOpacity="0.45" stroke="#84cc16" strokeWidth="1.2" />
          <path d="M 10 64 Q 75 46 135 58 Q 195 76 268 70" fill="none" stroke="#38bdf8" strokeWidth="2.4" />
          <path d="M 10 74 Q 75 56 135 68 Q 195 86 268 80" fill="none" stroke="#22d3ee" strokeOpacity="0.6" strokeWidth="1.5" strokeDasharray="5 3" />
        </g>
      );

    case 'dam-break':
      return (
        <g>
          {/* High left water column + shock bore front */}
          <path d="M 0 34 L 116 34 Q 146 38 164 76 L 214 78 L 222 104 L 280 104 L 280 140 L 0 140 Z" fill="#0ea5e9" fillOpacity="0.35" />
          <path d="M 0 34 L 116 34 Q 146 38 164 76 L 214 78 L 222 104 L 280 104" fill="none" stroke="#38bdf8" strokeWidth="2.6" />
          {/* Initial dam line */}
          <line x1="138" y1="22" x2="138" y2="128" stroke="#f59e0b" strokeWidth="1.3" strokeDasharray="4 3" />
          <polygon points="236,78 224,73 224,83" fill="#fbbf24" />
        </g>
      );

    case 'transcritical-bump':
      return (
        <g>
          {/* Parabolic bottom bump */}
          <path d="M 0 132 L 75 132 Q 140 72 205 132 L 280 132 L 280 140 L 0 140 Z" fill="#475569" stroke="#94a3b8" strokeWidth="1.4" />
          {/* Subcritical -> supercritical dip -> hydraulic jump */}
          <path d="M 0 44 L 96 44 Q 134 48 164 82 L 194 84 L 200 58 L 280 58" fill="none" stroke="#38bdf8" strokeWidth="2.6" />
          <path d="M 0 44 L 96 44 Q 134 48 164 82 L 194 84 L 200 58 L 280 58 L 280 132 L 205 132 Q 140 72 75 132 L 0 132 Z" fill="#0284c7" fillOpacity="0.28" />
          <circle cx="197" cy="71" r="5" fill="#f97316" fillOpacity="0.85" />
        </g>
      );

    case 'stommel-gyre':
      return (
        <g>
          {/* Western-intensified streamlines crowded at x=25 */}
          <rect x="18" y="14" width="244" height="112" rx="4" fill="none" stroke="#475569" strokeWidth="1.2" />
          <ellipse cx="95" cy="70" rx="68" ry="44" fill="none" stroke="#38bdf8" strokeWidth="1.6" />
          <ellipse cx="76" cy="70" rx="49" ry="34" fill="none" stroke="#22d3ee" strokeWidth="2" />
          <ellipse cx="60" cy="70" rx="32" ry="22" fill="#0ea5e9" fillOpacity="0.18" stroke="#67e8f9" strokeWidth="2.2" />
          {/* Narrow intense western jet bar */}
          <line x1="28" y1="106" x2="28" y2="34" stroke="#fb923c" strokeWidth="3.5" strokeLinecap="round" />
          <polygon points="28,26 23,36 33,36" fill="#fb923c" />
        </g>
      );

    case 'munk-double-gyre':
      return (
        <g>
          <rect x="18" y="12" width="244" height="116" rx="4" fill="none" stroke="#475569" strokeWidth="1.2" />
          {/* Northern cyclonic gyre */}
          <ellipse cx="88" cy="42" rx="56" ry="22" fill="#38bdf8" fillOpacity="0.16" stroke="#38bdf8" strokeWidth="1.8" />
          <ellipse cx="68" cy="42" rx="34" ry="13" fill="none" stroke="#7dd3fc" strokeWidth="1.6" />
          {/* Southern anticyclonic gyre */}
          <ellipse cx="88" cy="98" rx="56" ry="22" fill="#fb923c" fillOpacity="0.16" stroke="#fb923c" strokeWidth="1.8" />
          <ellipse cx="68" cy="98" rx="34" ry="13" fill="none" stroke="#fdba74" strokeWidth="1.6" />
          {/* Separating mid-basin meandering jet */}
          <path d="M 32 70 Q 95 70 135 62 T 215 74 T 252 68" fill="none" stroke="#fde047" strokeWidth="2.4" />
        </g>
      );

    case 'coastal-kelvin':
      return (
        <g>
          {/* Southern coast wall */}
          <rect x="0" y="114" width="280" height="26" fill="#334155" stroke="#94a3b8" strokeWidth="1.2" />
          {/* Exponentially trapped pulse moving East */}
          <path d="M 54 114 Q 112 22 170 114 Z" fill="#0ea5e9" fillOpacity="0.34" />
          <path d="M 54 114 Q 112 22 170 114" fill="none" stroke="#38bdf8" strokeWidth="2.4" />
          <path d="M 78 114 Q 112 50 146 114" fill="none" stroke="#67e8f9" strokeWidth="1.8" />
          <path d="M 162 66 L 230 66 M 222 61 L 230 66 L 222 71" fill="none" stroke="#fbbf24" strokeWidth="2.2" />
        </g>
      );

    case 'equatorial-kelvin':
      return (
        <g>
          {/* Equator line */}
          <line x1="0" y1="70" x2="280" y2="70" stroke="#94a3b8" strokeDasharray="5 4" strokeWidth="1" />
          {/* Gaussian-trapped eastward equatorial Kelvin packet */}
          <ellipse cx="164" cy="70" rx="52" ry="28" fill="#0ea5e9" fillOpacity="0.25" stroke="#38bdf8" strokeWidth="2" />
          <ellipse cx="170" cy="70" rx="30" ry="15" fill="#38bdf8" fillOpacity="0.38" stroke="#bae6fd" strokeWidth="1.8" />
          <path d="M 196 70 L 252 70 M 244 65 L 252 70 L 244 75" fill="none" stroke="#fbbf24" strokeWidth="2.2" />
        </g>
      );

    case 'von-karman':
      return (
        <g>
          {/* Circular island cylinder */}
          <circle cx="56" cy="70" r="15" fill="#475569" stroke="#cbd5e1" strokeWidth="1.8" />
          {/* Alternating shedding vortex street + crisp dye ribbon */}
          <path
            d="M 72 68 C 94 46, 114 48, 128 70 C 142 94, 166 94, 182 68 C 198 44, 224 44, 240 70 C 250 86, 264 88, 274 74"
            fill="none"
            stroke="#22d3ee"
            strokeWidth="2.4"
          />
          <circle cx="106" cy="52" r="11" fill="#fb923c" fillOpacity="0.28" stroke="#fb923c" strokeWidth="1.5" />
          <circle cx="154" cy="88" r="12" fill="#38bdf8" fillOpacity="0.28" stroke="#38bdf8" strokeWidth="1.5" />
          <circle cx="206" cy="50" r="13" fill="#fb923c" fillOpacity="0.28" stroke="#fb923c" strokeWidth="1.5" />
          <circle cx="252" cy="88" r="13" fill="#38bdf8" fillOpacity="0.25" stroke="#38bdf8" strokeWidth="1.4" />
        </g>
      );

    case 'two-layer-dome':
      return (
        <g>
          {/* Free surface η1 (small) + deep baroclinic pycnocline dome η2 */}
          <path d="M 0 32 Q 140 24 280 32" fill="none" stroke="#7dd3fc" strokeWidth="1.8" />
          <path d="M 0 84 Q 90 84 140 118 Q 190 84 280 84 L 280 140 L 0 140 Z" fill="#4c1d95" fillOpacity="0.45" />
          <path d="M 0 84 Q 90 84 140 118 Q 190 84 280 84" fill="none" stroke="#c084fc" strokeWidth="2.6" />
          <path d="M 0 32 Q 140 24 280 32 L 280 84 Q 190 84 140 118 Q 90 84 0 84 Z" fill="#0ea5e9" fillOpacity="0.2" />
        </g>
      );

    case 'two-layer-kelvin':
      return (
        <g>
          <rect x="0" y="116" width="280" height="24" fill="#334155" />
          <path d="M 30 116 Q 108 32 186 116 Z" fill="#7c3aed" fillOpacity="0.35" />
          <path d="M 30 116 Q 108 32 186 116" fill="none" stroke="#c084fc" strokeWidth="2.4" />
          <path d="M 164 62 L 236 62 M 228 57 L 236 62 L 228 67" fill="none" stroke="#e9d5ff" strokeWidth="2" />
        </g>
      );

    case 'two-layer-shear':
      return (
        <g>
          {/* Baroclinic Phillips meander */}
          <path d="M 0 70 Q 35 42 70 70 T 140 70 T 210 70 T 280 70" fill="none" stroke="#c084fc" strokeWidth="2.6" />
          <path d="M 0 70 Q 35 98 70 70 T 140 70 T 210 70 T 280 70" fill="none" stroke="#38bdf8" strokeWidth="2" strokeDasharray="5 3" />
          <circle cx="70" cy="70" r="14" fill="#a855f7" fillOpacity="0.22" stroke="#d8b4fe" strokeWidth="1.3" />
          <circle cx="140" cy="70" r="14" fill="#38bdf8" fillOpacity="0.22" stroke="#7dd3fc" strokeWidth="1.3" />
          <circle cx="210" cy="70" r="14" fill="#a855f7" fillOpacity="0.22" stroke="#d8b4fe" strokeWidth="1.3" />
        </g>
      );

    case 'papa-column':
      return (
        <g>
          {/* 1D Ocean column T(z) deepening mixed layer profile */}
          <line x1="48" y1="16" x2="48" y2="128" stroke="#64748b" strokeWidth="1.4" />
          <line x1="48" y1="128" x2="250" y2="128" stroke="#64748b" strokeWidth="1.4" />
          {/* Initial shallow MLD */}
          <path d="M 220 20 L 220 42 Q 190 54 115 62 L 96 124" fill="none" stroke="#94a3b8" strokeWidth="1.8" strokeDasharray="4 3" />
          {/* Storm-deepened MLD */}
          <path d="M 192 20 L 192 78 Q 165 88 112 96 L 96 124" fill="none" stroke="#38bdf8" strokeWidth="2.8" />
          <line x1="50" y1="78" x2="245" y2="78" stroke="#fbbf24" strokeWidth="1.2" strokeDasharray="3 3" />
        </g>
      );

    case 'baroclinic-cylinder':
      return (
        <g>
          {/* 3D Buoyant freshwater/warm cylinder splitting into Mode-2 dipoles */}
          <ellipse cx="140" cy="70" rx="54" ry="34" fill={`url(#warm-${kind})`} />
          <ellipse cx="112" cy="64" rx="26" ry="18" transform="rotate(-18 112 64)" fill="#fb923c" fillOpacity="0.32" stroke="#fb923c" strokeWidth="2" />
          <ellipse cx="168" cy="76" rx="26" ry="18" transform="rotate(-18 168 76)" fill="#fb923c" fillOpacity="0.32" stroke="#fb923c" strokeWidth="2" />
          <ellipse cx="140" cy="70" rx="46" ry="26" fill="none" stroke="#38bdf8" strokeWidth="1.5" strokeDasharray="4 3" />
        </g>
      );

    case 'pancake-vortex':
      return (
        <g>
          {/* Biconvex 3D subsurface pancake lens (side-view isopycnals) */}
          <path d="M 16 32 Q 140 28 264 32" fill="none" stroke="#38bdf8" strokeOpacity="0.5" strokeWidth="1.3" />
          <path d="M 16 54 Q 100 52 140 36 Q 180 52 264 54" fill="none" stroke="#38bdf8" strokeWidth="1.8" />
          <ellipse cx="140" cy="70" rx="68" ry="20" fill="#fb923c" fillOpacity="0.32" stroke="#fb923c" strokeWidth="2.2" />
          <path d="M 16 86 Q 100 88 140 104 Q 180 88 264 86" fill="none" stroke="#38bdf8" strokeWidth="1.8" />
          <path d="M 16 112 Q 140 116 264 112" fill="none" stroke="#38bdf8" strokeOpacity="0.5" strokeWidth="1.3" />
        </g>
      );

    case 'rossby-drift':
      return (
        <g>
          {/* Westward drifting eddy + trailing planetary Rossby wake */}
          <path d="M 136 70 Q 162 44 186 70 T 236 70 T 270 70" fill="none" stroke="#38bdf8" strokeWidth="2" strokeDasharray="4 2" />
          <circle cx="96" cy="70" r="28" fill={`url(#warm-${kind})`} stroke="#fb923c" strokeWidth="2.2" />
          <circle cx="96" cy="70" r="14" fill="none" stroke="#fed7aa" strokeWidth="1.4" />
          <path d="M 62 70 L 24 70 M 32 65 L 24 70 L 32 75" fill="none" stroke="#fbbf24" strokeWidth="2.2" />
        </g>
      );

    case 'matsuno-gill':
      return (
        <g>
          {/* Equator line */}
          <line x1="0" y1="70" x2="280" y2="70" stroke="#94a3b8" strokeDasharray="4 4" strokeWidth="1" />
          {/* Eastward Kelvin tongue */}
          <ellipse cx="204" cy="70" rx="46" ry="18" fill="#fb923c" fillOpacity="0.35" stroke="#fb923c" strokeWidth="2" />
          <path d="M 224 70 L 264 70 M 257 66 L 264 70 L 257 74" fill="none" stroke="#fde047" strokeWidth="2" />
          {/* Westward twin symmetric Rossby gyres */}
          <ellipse cx="84" cy="40" rx="34" ry="18" fill="#38bdf8" fillOpacity="0.28" stroke="#38bdf8" strokeWidth="2" />
          <ellipse cx="84" cy="100" rx="34" ry="18" fill="#38bdf8" fillOpacity="0.28" stroke="#38bdf8" strokeWidth="2" />
          <path d="M 52 70 L 20 70 M 27 66 L 20 70 L 27 74" fill="none" stroke="#7dd3fc" strokeWidth="1.8" />
        </g>
      );

    case 'amphidrome':
      return (
        <g>
          {/* Rotating gulf walls (N, S, E closed; W open) */}
          <path d="M 16 14 L 264 14 L 264 126 L 16 126" fill="none" stroke="#94a3b8" strokeWidth="2.4" />
          {/* Cotidal spokes radiating from central amphidromic node */}
          <g stroke="#38bdf8" strokeOpacity="0.7" strokeWidth="1.5">
            <line x1="152" y1="70" x2="152" y2="16" />
            <line x1="152" y1="70" x2="215" y2="20" />
            <line x1="152" y1="70" x2="262" y2="70" />
            <line x1="152" y1="70" x2="215" y2="120" />
            <line x1="152" y1="70" x2="152" y2="124" />
            <line x1="152" y1="70" x2="88" y2="120" />
            <line x1="152" y1="70" x2="40" y2="70" />
            <line x1="152" y1="70" x2="88" y2="20" />
          </g>
          {/* Co-range rings + rotary arrow */}
          <circle cx="152" cy="70" r="24" fill="none" stroke="#fbbf24" strokeWidth="1.6" strokeDasharray="4 3" />
          <circle cx="152" cy="70" r="44" fill="none" stroke="#22d3ee" strokeOpacity="0.55" strokeWidth="1.3" />
          <circle cx="152" cy="70" r="4.5" fill="#fbbf24" />
        </g>
      );

    case 'topo-rossby':
      return (
        <g>
          {/* Parallel continental-slope isobaths (shallow North -> deep South) */}
          <rect x="0" y="0" width="280" height="24" fill="#334155" fillOpacity="0.7" />
          <line x1="0" y1="44" x2="280" y2="44" stroke="#64748b" strokeDasharray="5 3" strokeWidth="1.1" />
          <line x1="0" y1="74" x2="280" y2="74" stroke="#64748b" strokeDasharray="5 3" strokeWidth="1.1" />
          <line x1="0" y1="104" x2="280" y2="104" stroke="#64748b" strokeDasharray="5 3" strokeWidth="1.1" />
          {/* Westward shelf wave train */}
          <path d="M 24 62 Q 62 34 100 62 T 176 62 T 252 62" fill="none" stroke="#22d3ee" strokeWidth="2.6" />
          <path d="M 86 98 L 32 98 M 40 93 L 32 98 L 40 103" fill="none" stroke="#fbbf24" strokeWidth="2.2" />
        </g>
      );

    case 'bickley-jet':
      return (
        <g>
          {/* Rolled-up Kelvin-Helmholtz cat's-eye vortices along shear jet */}
          <path d="M 0 58 C 32 58, 38 36, 68 58 C 98 80, 108 82, 138 58 C 168 34, 178 36, 208 58 C 238 80, 250 80, 280 58" fill="none" stroke="#34d399" strokeWidth="2.4" />
          <path d="M 0 82 C 32 82, 38 104, 68 82 C 98 60, 108 58, 138 82 C 168 106, 178 104, 208 82 C 238 60, 250 60, 280 82" fill="none" stroke="#22d3ee" strokeWidth="2.4" />
          <ellipse cx="68" cy="70" rx="18" ry="12" fill="#34d399" fillOpacity="0.3" stroke="#6ee7b7" strokeWidth="1.5" />
          <ellipse cx="138" cy="70" rx="18" ry="12" fill="#fb923c" fillOpacity="0.3" stroke="#fdba74" strokeWidth="1.5" />
          <ellipse cx="208" cy="70" rx="18" ry="12" fill="#34d399" fillOpacity="0.3" stroke="#6ee7b7" strokeWidth="1.5" />
        </g>
      );

    case 'vortex-merger':
      return (
        <g>
          {/* Twin co-rotating eddies braiding into yin-yang spiral */}
          <path d="M 52 52 C 88 22, 165 26, 172 68 C 178 96, 118 118, 92 94" fill="none" stroke="#22d3ee" strokeWidth="2.2" />
          <path d="M 228 88 C 192 118, 115 114, 108 72 C 102 44, 162 22, 188 46" fill="none" stroke="#fb923c" strokeWidth="2.2" />
          <circle cx="114" cy="66" r="19" fill="#22d3ee" fillOpacity="0.35" stroke="#67e8f9" strokeWidth="2" />
          <circle cx="166" cy="74" r="19" fill="#fb923c" fillOpacity="0.35" stroke="#fdba74" strokeWidth="2" />
        </g>
      );

    case 'kdv-soliton':
      return (
        <g>
          {/* Hydrostatic steepened shock comparison (dashed) */}
          <path d="M 12 106 L 138 106 Q 178 104 198 42 L 204 106 L 268 106" fill="none" stroke="#fb7185" strokeOpacity="0.6" strokeWidth="1.6" strokeDasharray="4 3" />
          {/* Smooth coherent KdV sech^2 soliton */}
          <path d="M 12 106 C 84 106, 106 32, 140 32 C 174 32, 196 106, 268 106 L 268 140 L 12 140 Z" fill="#0ea5e9" fillOpacity="0.3" />
          <path d="M 12 106 C 84 106, 106 32, 140 32 C 174 32, 196 106, 268 106" fill="none" stroke="#38bdf8" strokeWidth="2.8" />
          <path d="M 184 52 L 238 52 M 231 47 L 238 52 L 231 57" fill="none" stroke="#fbbf24" strokeWidth="2" />
        </g>
      );

    case 'coastal-upwelling':
      return (
        <g>
          {/* Continental shelf on right + shoaling cold isopycnals */}
          <polygon points="0,140 0,124 176,104 280,44 280,140" fill="#334155" stroke="#94a3b8" strokeWidth="1.4" />
          <path d="M 0 100 Q 140 94 242 46 L 280 44 L 176 104 L 0 124 Z" fill="#0284c7" fillOpacity="0.48" />
          <path d="M 0 74 Q 140 70 218 32" fill="none" stroke="#38bdf8" strokeWidth="2.2" />
          <path d="M 0 50 Q 130 48 188 26" fill="none" stroke="#fb923c" strokeWidth="2" />
          {/* Offshore surface Ekman transport arrow */}
          <path d="M 180 22 L 70 22 M 78 17 L 70 22 L 78 27" fill="none" stroke="#fbbf24" strokeWidth="2.2" />
        </g>
      );

    case 'lock-exchange':
      return (
        <g>
          {/* Two opposing gravity current heads: dense salty bottom right, fresh top left */}
          <path d="M 0 24 L 106 24 C 132 24, 134 62, 162 76 L 232 82 C 244 82, 248 118, 228 124 L 0 124 Z" fill="#0284c7" fillOpacity="0.52" stroke="#38bdf8" strokeWidth="2" />
          <path d="M 280 124 L 174 124 C 148 124, 146 84, 118 70 L 48 64 C 36 64, 32 30, 52 24 L 280 24 Z" fill="#fb923c" fillOpacity="0.34" stroke="#fdba74" strokeWidth="2" />
          <line x1="140" y1="16" x2="140" y2="130" stroke="#94a3b8" strokeDasharray="3 3" strokeWidth="1" />
        </g>
      );

    case 'lock-exchange-kh':
      return (
        <g>
          {/* High-res non-hydrostatic lock-exchange with curling Kelvin-Helmholtz billows! */}
          <rect x="0" y="18" width="280" height="106" fill="#0f172a" />
          {/* Dense cold/salty lower current advancing right with raised nose */}
          <path
            d="M 0 18 L 42 18 C 52 46, 62 56, 86 58 C 102 44, 116 48, 118 66 C 122 50, 140 50, 144 68 C 150 52, 168 54, 174 72 C 184 64, 206 72, 232 82 C 246 88, 250 116, 232 124 L 0 124 Z"
            fill="#0284c7"
            fillOpacity="0.58"
            stroke="#38bdf8"
            strokeWidth="2"
          />
          {/* Buoyant warm upper current advancing left */}
          <path
            d="M 280 124 L 232 124 C 250 116, 246 88, 232 82 C 206 72, 184 64, 174 72 C 168 54, 150 52, 144 68 C 140 50, 122 50, 118 66 C 116 48, 102 44, 86 58 C 62 56, 52 46, 42 18 L 280 18 Z"
            fill="#fb923c"
            fillOpacity="0.32"
          />
          {/* Rolling K-H billow vortex spirals along the shear interface */}
          <circle cx="102" cy="59" r="9" fill="none" stroke="#fde047" strokeWidth="1.6" strokeDasharray="16 5" />
          <circle cx="136" cy="64" r="10" fill="none" stroke="#fde047" strokeWidth="1.8" strokeDasharray="18 5" />
          <circle cx="168" cy="70" r="9" fill="none" stroke="#fde047" strokeWidth="1.6" strokeDasharray="16 5" />
          <circle cx="198" cy="79" r="7.5" fill="none" stroke="#7dd3fc" strokeWidth="1.5" strokeDasharray="14 4" />
        </g>
      );

    case 'ekman-pumping':
      return (
        <g>
          {/* Doming pycnocline + central upward suction arrow w_E */}
          <path d="M 12 96 Q 92 96 140 48 Q 188 96 268 96 L 268 140 L 12 140 Z" fill="#0284c7" fillOpacity="0.4" />
          <path d="M 12 96 Q 92 96 140 48 Q 188 96 268 96" fill="none" stroke="#38bdf8" strokeWidth="2.6" />
          <path d="M 12 72 Q 96 72 140 34 Q 184 72 268 72" fill="none" stroke="#34d399" strokeWidth="1.8" strokeDasharray="4 3" />
          <path d="M 140 120 L 140 66 M 134 74 L 140 66 L 146 74" fill="none" stroke="#fbbf24" strokeWidth="2.4" />
          <path d="M 118 22 L 66 22 M 162 22 L 214 22" fill="none" stroke="#fb923c" strokeWidth="2" />
        </g>
      );

    case 'dome-overflow':
      return (
        <g>
          {/* Steep slope + bottom-hugging cascading dense gravity plume */}
          <polygon points="0,140 0,36 74,36 220,124 280,124 280,140" fill="#334155" stroke="#94a3b8" strokeWidth="1.4" />
          <path d="M 0 18 L 76 18 L 222 106 L 268 112 L 268 124 L 220 124 L 74 36 L 0 36 Z" fill="#0ea5e9" fillOpacity="0.6" stroke="#38bdf8" strokeWidth="2" />
          <path d="M 96 34 L 194 92 M 184 92 L 194 92 L 190 82" fill="none" stroke="#fbbf24" strokeWidth="2" />
        </g>
      );

    case 'river-plume':
      return (
        <g>
          {/* Western coastline + river mouth + anticyclonic bulge + right-turning coastal current */}
          <rect x="0" y="0" width="38" height="140" fill="#475569" stroke="#94a3b8" strokeWidth="1.4" />
          <rect x="0" y="54" width="42" height="16" fill="#0ea5e9" />
          <path d="M 38 52 C 118 20, 152 68, 112 92 C 86 106, 78 120, 76 140 L 38 140 Z" fill="#34d399" fillOpacity="0.38" stroke="#34d399" strokeWidth="2.2" />
          <path d="M 74 62 A 22 18 0 1 1 92 86" fill="none" stroke="#fde047" strokeWidth="1.8" />
          <path d="M 58 98 L 58 130 M 53 122 L 58 130 L 63 122" fill="none" stroke="#fde047" strokeWidth="1.8" />
        </g>
      );

    case 'salt-wedge':
      return (
        <g>
          {/* Classic estuarine wedge: salty bottom intruding left, fresh surface flowing right */}
          <path d="M 0 26 L 280 26 L 280 126 L 0 126 Z" fill="#0f172a" />
          <path d="M 74 126 Q 168 106 280 44 L 280 126 Z" fill="#0284c7" fillOpacity="0.58" stroke="#38bdf8" strokeWidth="2.2" />
          <path d="M 0 26 L 280 26 L 280 44 Q 168 106 74 126 L 0 126 Z" fill="#34d399" fillOpacity="0.22" />
          <path d="M 34 46 L 122 46 M 114 41 L 122 46 L 114 51" fill="none" stroke="#6ee7b7" strokeWidth="2" />
          <path d="M 248 108 L 166 108 M 174 103 L 166 108 L 174 113" fill="none" stroke="#7dd3fc" strokeWidth="2" />
        </g>
      );

    case 'internal-tide-ridge':
      return (
        <g>
          {/* Tall Gaussian submarine ridge */}
          <path d="M 0 132 L 70 132 Q 140 46 210 132 L 280 132 L 280 140 L 0 140 Z" fill="#475569" stroke="#94a3b8" strokeWidth="1.5" />
          {/* Internal wave characteristic beams radiating from ridge flanks */}
          <g stroke="#fbbf24" strokeOpacity="0.72" strokeWidth="1.8" strokeDasharray="5 3">
            <line x1="126" y1="86" x2="28" y2="24" />
            <line x1="154" y1="86" x2="252" y2="24" />
            <line x1="28" y1="24" x2="90" y2="112" />
            <line x1="252" y1="24" x2="190" y2="112" />
          </g>
          {/* Oscillating internal isopycnals */}
          <path d="M 8 54 Q 68 38 140 58 T 272 54" fill="none" stroke="#38bdf8" strokeWidth="2.2" />
          <path d="M 8 82 Q 68 68 140 86 T 272 82" fill="none" stroke="#22d3ee" strokeWidth="1.8" />
        </g>
      );

    case 'deep-convection':
      return (
        <g>
          {/* Surface cooling chimney + sinking convective mushroom plumes */}
          <rect x="64" y="10" width="152" height="10" rx="3" fill="#38bdf8" fillOpacity="0.45" stroke="#7dd3fc" strokeWidth="1.2" />
          <path d="M 96 22 L 96 74 C 82 74, 78 92, 96 96 C 114 92, 110 74, 96 74" fill="#0ea5e9" fillOpacity="0.48" stroke="#38bdf8" strokeWidth="2" />
          <path d="M 140 22 L 140 94 C 122 94, 118 116, 140 120 C 162 116, 158 94, 140 94" fill="#0284c7" fillOpacity="0.58" stroke="#7dd3fc" strokeWidth="2.2" />
          <path d="M 184 22 L 184 78 C 170 78, 166 96, 184 100 C 202 96, 198 78, 184 78" fill="#0ea5e9" fillOpacity="0.48" stroke="#38bdf8" strokeWidth="2" />
          {/* Upward heat-loss arrows */}
          <g stroke="#fbbf24" strokeWidth="1.6" fill="none">
            <path d="M 106 14 L 106 3 M 102 7 L 106 3 L 110 7" />
            <path d="M 140 14 L 140 3 M 136 7 L 140 3 L 144 7" />
            <path d="M 174 14 L 174 3 M 170 7 L 174 3 L 178 7" />
          </g>
        </g>
      );

    case 'internal-soliton':
      return (
        <g>
          {/* Continental shelf slope on east */}
          <polygon points="0,140 0,126 168,126 254,76 280,76 280,140" fill="#334155" stroke="#94a3b8" strokeWidth="1.4" />
          {/* Rank-ordered train of Mode-1 depression solitons shoaling into an upslope bolus */}
          <path d="M 4 42 Q 36 42 52 54 Q 68 42 86 42 Q 108 42 126 74 Q 144 42 162 42 Q 186 42 204 94 Q 218 48 242 50" fill="none" stroke="#38bdf8" strokeWidth="2.5" />
          <path d="M 4 54 Q 36 54 52 64 Q 68 54 86 54 Q 108 54 126 84 Q 144 54 162 54 Q 186 54 204 102 Q 218 58 242 60" fill="none" stroke="#34d399" strokeOpacity="0.7" strokeWidth="1.6" />
          {/* Trapped-core breaking bolus on shelf */}
          <ellipse cx="238" cy="70" rx="14" ry="8" transform="rotate(-24 238 70)" fill="#fb923c" fillOpacity="0.52" stroke="#fdba74" strokeWidth="1.6" />
        </g>
      );

    case 'sill-lee-waves':
      return (
        <g>
          {/* Gaussian submarine sill */}
          <path d="M 0 132 L 42 132 Q 102 58 162 132 L 280 132 L 280 140 L 0 140 Z" fill="#475569" stroke="#94a3b8" strokeWidth="1.5" />
          {/* Plunging downslope jet + hydraulic jump + lee wave train */}
          <path d="M 4 54 L 68 54 Q 104 42 136 86 Q 158 108 176 70 Q 198 44 222 76 Q 246 96 274 62" fill="none" stroke="#38bdf8" strokeWidth="2.4" />
          <path d="M 4 82 L 62 82 Q 102 64 142 108 Q 162 122 184 86 Q 206 62 230 92 Q 252 108 274 80" fill="none" stroke="#22d3ee" strokeWidth="1.9" />
          {/* Lee rotor swirl */}
          <circle cx="164" cy="100" r="11" fill="#fb923c" fillOpacity="0.34" stroke="#fbbf24" strokeWidth="1.6" strokeDasharray="4 2" />
        </g>
      );

    case 'holmboe-shear':
      return (
        <g>
          {/* Upper/lower counter-propagating cusped Holmboe waves along a razor-sharp pycnocline */}
          <rect x="0" y="18" width="280" height="52" fill="#f97316" fillOpacity="0.14" />
          <rect x="0" y="70" width="280" height="52" fill="#0284c7" fillOpacity="0.24" />
          <path d="M 0 70 Q 34 70 48 44 Q 56 64 88 70 Q 124 70 140 96 Q 150 76 182 70 Q 216 70 232 42 Q 242 64 280 70" fill="none" stroke="#e2e8f0" strokeWidth="2.2" />
          {/* Opposing shear arrows */}
          <path d="M 28 32 L 94 32 M 86 27 L 94 32 L 86 37" fill="none" stroke="#fb923c" strokeWidth="2" />
          <path d="M 252 108 L 186 108 M 194 103 L 186 108 L 194 113" fill="none" stroke="#38bdf8" strokeWidth="2" />
        </g>
      );

    case 'symmetric-instability':
      return (
        <g>
          {/* Slanted isopycnals + parallel slantwise convective rolls (fq < 0) */}
          <g stroke="#38bdf8" strokeOpacity="0.5" strokeWidth="1.4">
            <line x1="20" y1="126" x2="108" y2="16" />
            <line x1="72" y1="126" x2="160" y2="16" />
            <line x1="124" y1="126" x2="212" y2="16" />
            <line x1="176" y1="126" x2="264" y2="16" />
          </g>
          {/* Slanted overturning cells aligned along isopycnals */}
          <ellipse cx="90" cy="70" rx="16" ry="44" transform="rotate(38 90 70)" fill="#fb923c" fillOpacity="0.28" stroke="#fb923c" strokeWidth="1.8" />
          <ellipse cx="142" cy="70" rx="16" ry="44" transform="rotate(38 142 70)" fill="#38bdf8" fillOpacity="0.28" stroke="#22d3ee" strokeWidth="1.8" />
          <ellipse cx="194" cy="70" rx="16" ry="44" transform="rotate(38 194 70)" fill="#fb923c" fillOpacity="0.28" stroke="#fb923c" strokeWidth="1.8" />
        </g>
      );

    case 'taylor-column':
      return (
        <g>
          {/* 3D Seamount + rigid vertical Taylor-Proudman column & shed wake eddy */}
          <ellipse cx="118" cy="112" rx="42" ry="15" fill="#475569" stroke="#94a3b8" strokeWidth="1.4" />
          <rect x="92" y="26" width="52" height="84" fill="#38bdf8" fillOpacity="0.18" stroke="#38bdf8" strokeDasharray="4 3" strokeWidth="1.4" />
          <ellipse cx="118" cy="26" rx="26" ry="10" fill="#fbbf24" fillOpacity="0.3" stroke="#fbbf24" strokeWidth="2" />
          {/* Deflected rotating flow + downstream cyclonic wake eddy */}
          <path d="M 10 56 Q 68 52 118 22 Q 168 48 268 56" fill="none" stroke="#22d3ee" strokeWidth="2" />
          <path d="M 10 86 Q 68 92 118 118 Q 168 92 268 86" fill="none" stroke="#22d3ee" strokeWidth="1.8" />
          <circle cx="216" cy="72" r="20" fill="#38bdf8" fillOpacity="0.22" stroke="#7dd3fc" strokeWidth="1.8" />
        </g>
      );

    case 'eady-channel':
      return (
        <g>
          {/* Periodic 3D channel with warm-south / cold-north front rolling into cyclones & anticyclones */}
          <rect x="0" y="10" width="280" height="58" fill="#0284c7" fillOpacity="0.2" />
          <rect x="0" y="72" width="280" height="58" fill="#f97316" fillOpacity="0.2" />
          <path d="M 0 70 C 32 28, 66 28, 92 70 C 118 112, 152 112, 180 70 C 208 28, 244 28, 280 70" fill="none" stroke="#fde047" strokeWidth="2.6" />
          <circle cx="52" cy="52" r="16" fill="#fb923c" fillOpacity="0.42" stroke="#fdba74" strokeWidth="1.6" />
          <circle cx="136" cy="88" r="16" fill="#38bdf8" fillOpacity="0.42" stroke="#7dd3fc" strokeWidth="1.6" />
          <circle cx="226" cy="52" r="16" fill="#fb923c" fillOpacity="0.42" stroke="#fdba74" strokeWidth="1.6" />
        </g>
      );

    case 'rhines-jets':
      return (
        <g>
          {/* Alternating East-West Rhines zonal bands (Jupiter / Southern Ocean striations) */}
          <rect x="0" y="14" width="280" height="24" fill="#fb923c" fillOpacity="0.24" />
          <rect x="0" y="42" width="280" height="24" fill="#38bdf8" fillOpacity="0.24" />
          <rect x="0" y="70" width="280" height="24" fill="#fb923c" fillOpacity="0.24" />
          <rect x="0" y="98" width="280" height="24" fill="#38bdf8" fillOpacity="0.24" />
          <path d="M 10 26 Q 75 18 140 28 T 270 24" fill="none" stroke="#fdba74" strokeWidth="2.2" />
          <path d="M 270 54 Q 205 62 140 52 T 10 56" fill="none" stroke="#7dd3fc" strokeWidth="2.2" />
          <path d="M 10 82 Q 75 74 140 84 T 270 80" fill="none" stroke="#fdba74" strokeWidth="2.2" />
          <path d="M 270 110 Q 205 118 140 108 T 10 112" fill="none" stroke="#7dd3fc" strokeWidth="2.2" />
        </g>
      );

    case 'planetary-globe':
      return (
        <g>
          <circle cx="140" cy="70" r="52" fill="#0c2544" stroke="#38bdf8" strokeWidth="1.8" />
          <ellipse cx="140" cy="70" rx="52" ry="18" fill="none" stroke="#38bdf8" strokeOpacity="0.45" strokeWidth="1" />
          <ellipse cx="140" cy="70" rx="22" ry="52" fill="none" stroke="#64748b" strokeOpacity="0.45" strokeWidth="1" />
          <path d="M 94 56 Q 118 34 140 56 T 186 56" fill="none" stroke="#fbbf24" strokeWidth="2.4" />
          <path d="M 92 84 Q 116 106 140 84 T 188 84" fill="none" stroke="#22d3ee" strokeWidth="2.2" />
          <circle cx="118" cy="46" r="8" fill="#fb923c" fillOpacity="0.45" stroke="#fdba74" strokeWidth="1.2" />
          <circle cx="164" cy="92" r="8" fill="#38bdf8" fillOpacity="0.45" stroke="#7dd3fc" strokeWidth="1.2" />
        </g>
      );

    case 'planetary-tides':
      return (
        <g>
          <circle cx="140" cy="70" r="52" fill="#08243b" stroke="#22d3ee" strokeWidth="1.8" />
          {/* Stylized Earth continents */}
          <path d="M 108 42 Q 118 36 125 50 Q 120 62 112 66 Q 104 56 108 42 Z" fill="#2d4a3a" stroke="#4ade80" strokeOpacity="0.4" strokeWidth="0.9" />
          <path d="M 118 72 Q 128 74 130 92 Q 122 104 116 90 Z" fill="#2d4a3a" stroke="#4ade80" strokeOpacity="0.4" strokeWidth="0.9" />
          <path d="M 150 40 Q 172 38 178 58 Q 168 68 152 60 Z" fill="#2d4a3a" stroke="#4ade80" strokeOpacity="0.4" strokeWidth="0.9" />
          <path d="M 154 66 Q 168 68 166 94 Q 154 96 150 78 Z" fill="#2d4a3a" stroke="#4ade80" strokeOpacity="0.4" strokeWidth="0.9" />
          {/* Amphidromic cotidal node in mid-Atlantic */}
          <circle cx="139" cy="64" r="3" fill="#fbbf24" />
          <circle cx="139" cy="64" r="11" fill="none" stroke="#38bdf8" strokeWidth="1.4" strokeDasharray="3 2" />
          <circle cx="139" cy="64" r="19" fill="none" stroke="#fb923c" strokeWidth="1.4" strokeDasharray="4 3" />
        </g>
      );

    case 'planetary-jupiter':
      return (
        <g>
          <circle cx="140" cy="70" r="52" fill="#451a03" stroke="#f59e0b" strokeWidth="1.8" />
          <rect x="92" y="36" width="96" height="10" rx="5" fill="#fb923c" fillOpacity="0.65" />
          <rect x="89" y="52" width="102" height="11" rx="5" fill="#fef3c7" fillOpacity="0.55" />
          <rect x="88" y="68" width="104" height="12" rx="5" fill="#ea580c" fillOpacity="0.72" />
          <rect x="91" y="86" width="98" height="10" rx="5" fill="#fde68a" fillOpacity="0.52" />
          <rect x="98" y="101" width="84" height="8" rx="4" fill="#c2410c" fillOpacity="0.65" />
          {/* Great Red Spot */}
          <ellipse cx="154" cy="84" rx="12" ry="7" fill="#dc2626" stroke="#fca5a5" strokeWidth="1.4" />
        </g>
      );

    case 'planetary-exoplanet':
      return (
        <g>
          <circle cx="140" cy="70" r="52" fill="#0f172a" stroke="#f97316" strokeWidth="1.8" />
          {/* Permanent dayside glow shifted eastward */}
          <circle cx="158" cy="70" r="32" fill={`url(#warm-${kind})`} />
          <path d="M 140 18 A 52 52 0 0 1 140 122 Z" fill="#f97316" fillOpacity="0.18" />
          {/* Equatorial superrotating jet chevron */}
          <path d="M 94 70 L 186 70" stroke="#fde047" strokeWidth="2.4" />
          <polygon points="188,70 179,65 179,75" fill="#fde047" />
          <path d="M 118 46 Q 150 56 178 46" fill="none" stroke="#fb923c" strokeWidth="1.6" />
          <path d="M 118 94 Q 150 84 178 94" fill="none" stroke="#fb923c" strokeWidth="1.6" />
        </g>
      );

    default:
      return <circle cx="140" cy="70" r="32" fill="none" stroke={accent} strokeWidth="2" />;
  }
}
