import {
  BOUNDARY_BIT,
  type AdvectionScheme,
  type BoundarySegment,
  type EvaluatedStencil,
  type OpenBcScheme,
  type StencilArrow,
  type StencilContributor,
  type StencilNodeRef,
  type StencilProperty,
  type StencilQuery,
  type StencilSubTerm,
  type TopologyClass,
  type WallSlipMode,
} from '../../contracts';

export const ALL_PROPERTIES: readonly StencilProperty[] = [
  'waterlevel_continuity',
  'momentum_u',
  'momentum_v',
  'tracer',
] as const;

export const ALL_TOPOLOGIES: readonly TopologyClass[] = [
  'inner',
  'closed',
  'open',
  'dry_wet',
] as const;

export const ALL_WALL_SLIPS: readonly WallSlipMode[] = ['noslip', 'freeslip'] as const;

export const ALL_OPEN_BC_SCHEMES: readonly OpenBcScheme[] = [
  'radiative',
  'flather',
  'neumann',
  'radiatetan',
  'sponge',
] as const;

export const ALL_NONEMPTY_MASKS: readonly number[] = [
  1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
] as const;

export type BoundaryEdge = 'north' | 'east' | 'south' | 'west';

export interface DecodedBoundaryMask {
  mask: number;
  north: boolean;
  east: boolean;
  south: boolean;
  west: boolean;
  sides: BoundaryEdge[];
  count: number;
  shortLabel: string;
  shapeClass: string;
}

export function decodeBoundaryMask(rawMask: number): DecodedBoundaryMask {
  const mask = rawMask & 15;
  const north = (mask & BOUNDARY_BIT.NORTH) !== 0;
  const east = (mask & BOUNDARY_BIT.EAST) !== 0;
  const south = (mask & BOUNDARY_BIT.SOUTH) !== 0;
  const west = (mask & BOUNDARY_BIT.WEST) !== 0;
  const sides: BoundaryEdge[] = [];
  if (north) sides.push('north');
  if (east) sides.push('east');
  if (south) sides.push('south');
  if (west) sides.push('west');

  const count = sides.length;
  let shapeClass = 'Interior (Unbounded)';
  if (count === 1) {
    shapeClass = 'Single Edge';
  } else if (count === 2) {
    shapeClass = (north && south) || (east && west) ? 'Channel (Opposite Sides)' : 'Corner (Adjacent Sides)';
  } else if (count === 3) {
    shapeClass = '3-Sided Bay';
  } else if (count === 4) {
    shapeClass = 'All 4 Sides';
  }

  const letters: string[] = [];
  if (north) letters.push('N');
  if (east) letters.push('E');
  if (south) letters.push('S');
  if (west) letters.push('W');

  return {
    mask,
    north,
    east,
    south,
    west,
    sides,
    count,
    shortLabel: letters.length > 0 ? letters.join('+') : 'None',
    shapeClass,
  };
}

export function getValidSubTerms(property: StencilProperty): StencilSubTerm[] {
  switch (property) {
    case 'waterlevel_continuity':
      return ['full'];
    case 'momentum_u':
    case 'momentum_v':
      return ['full', 'pressure_gradient', 'advection', 'viscosity', 'coriolis', 'forcings'];
    case 'tracer':
      return ['full', 'upwind_advection', 'diffusion', 'adaptive_dt'];
  }
}

function normalizeQuery(query: StencilQuery): StencilQuery {
  const validSubs = getValidSubTerms(query.property);
  const subTerm = validSubs.includes(query.subTerm) ? query.subTerm : 'full';
  const boundaryMask = query.topology === 'inner' ? 0 : query.boundaryMask & 15;
  return {
    ...query,
    subTerm,
    boundaryMask,
  };
}

function buildBoundarySegments(
  decoded: DecodedBoundaryMask,
  topology: TopologyClass,
  wallSlip: WallSlipMode,
  openBcScheme: OpenBcScheme,
): BoundarySegment[] {
  if (topology === 'inner' || decoded.count === 0) return [];

  const kindMap: Record<Exclude<TopologyClass, 'inner'>, BoundarySegment['kind']> = {
    closed: wallSlip === 'noslip' ? 'closed_noslip' : 'closed_freeslip',
    open: 'open',
    dry_wet: 'dry',
  };
  const kind = kindMap[topology];

  const openLabelMap: Record<OpenBcScheme, string> = {
    radiative: 'Open GWE Radiative',
    flather: 'Open Flather',
    neumann: 'Open Neumann',
    radiatetan: 'Open Radiative Tan',
    sponge: 'Open Sponge Layer',
  };

  const labelText =
    topology === 'closed'
      ? wallSlip === 'noslip'
        ? 'Closed No-Slip Wall'
        : 'Closed Free-Slip Wall'
      : topology === 'open'
        ? openLabelMap[openBcScheme]
        : 'Dry Neighbor (H ≤ H_dry)';

  return decoded.sides.map((edge) => ({
    edge,
    kind,
    label: `${edge.toUpperCase()}: ${labelText}`,
  }));
}

function dedupeStrings(items: string[]): string[] {
  return Array.from(new Set(items));
}

function toLatexIndex(label: string): string {
  return label.slice(1, -1).replace(/½/g, String.raw`\frac{1}{2}`);
}

// ============================================================================
// 1. WATER-LEVEL CONTINUITY STENCIL BUILDER
// ============================================================================
function buildContinuityStencil(query: StencilQuery, decoded: DecodedBoundaryMask): EvaluatedStencil {
  const { topology, wallSlip, openBcScheme } = query;
  const boundarySegments = buildBoundarySegments(decoded, topology, wallSlip, openBcScheme);

  const targetNode: StencilNodeRef = {
    id: 'target-eta-center',
    grid: 'T',
    dx: 0,
    dy: 0,
    symbol: 'η',
    indexLabel: '(i, j)',
    timeLevel: 'n+1',
  };

  const contributors: StencilContributor[] = [];
  const arrows: StencilArrow[] = [];
  const lexiconIds = ['eq-continuity', 'var-eta', 'var-h', 'algo-cgrid', 'algo-leapfrog-asselin'];

  // OPEN BOUNDARY CONTINUITY
  if (topology === 'open' && decoded.count > 0) {
    lexiconIds.push('recipe-rhseta-zero', 'obc-radiative', 'recipe-obc-order');
    if (openBcScheme === 'flather') lexiconIds.push('obc-flather', 'recipe-flather-sign');
    if (openBcScheme === 'neumann') lexiconIds.push('obc-neumann');
    if (openBcScheme === 'radiatetan') lexiconIds.push('obc-radiatetan', 'recipe-matlab-override');
    if (openBcScheme === 'sponge') lexiconIds.push('obc-sponge', 'obc-tidal-forcing');

    const hasNS = decoded.north || decoded.south;
    const hasEW = decoded.east || decoded.west;
    const isCornerOrMultiAxis = hasNS && hasEW;

    contributors.push(
      {
        id: 'eta-old-self',
        grid: 'T',
        dx: 0,
        dy: 0,
        symbol: 'η',
        indexLabel: '(i, j)',
        timeLevel: 'n-1',
        role: 'Previous Leapfrog Level',
        sign: 1,
        weightFormula: String.raw`1 - \frac{2\Delta t}{\Delta n}\sqrt{g H^{n-1}_{i,j}}`,
        active: true,
        maskFactor: 'RHSeta = 0 on open T-strip',
        explanation:
          'During ComputeContinuity, RHSeta = 0 on open T-strips so pre-OB eta_new == eta_old. ComputeOB_U then radiates eta from level n-1.',
      },
      {
        id: 'h-old-self',
        grid: 'T',
        dx: 0,
        dy: 0,
        symbol: 'H',
        indexLabel: '(i, j)',
        timeLevel: 'n-1',
        role: 'Unfiltered Phase-Speed Depth',
        sign: 1,
        weightFormula: String.raw`c = \sqrt{g H^{n-1}_{i,j}}`,
        active: true,
        maskFactor: 'H_old unfiltered!',
        explanation:
          'Local shallow-water celerity c = sqrt(g*H_old) uses unfiltered H_old (ComputeLeapfrog.m:89). Immediately after eta_new updates, H_new = eta_new + d is refreshed.',
      },
    );

    // Interior reference T-cells opposite each open side & outward radiation arrows
    const openSideSpecs: Array<{
      active: boolean;
      edge: BoundaryEdge;
      intDx: number;
      intDy: number;
      intLabel: string;
      faceGrid: 'U' | 'V';
      faceDx: number;
      faceDy: number;
      faceLabel: string;
      faceMask: string;
      passTag: string;
      flatherSign: '+' | '-';
      dn: string;
    }> = [
      {
        active: decoded.east,
        edge: 'east',
        intDx: -1,
        intDy: 0,
        intLabel: '(i-1, j)',
        faceGrid: 'U',
        faceDx: 0.5,
        faceDy: 0,
        faceLabel: '(i+½, j)',
        faceMask: 'm_{u;M+1,j}',
        passTag: 'Pass 2 (W/E)',
        flatherSign: '+',
        dn: String.raw`\Delta x`,
      },
      {
        active: decoded.west,
        edge: 'west',
        intDx: 1,
        intDy: 0,
        intLabel: '(i+1, j)',
        faceGrid: 'U',
        faceDx: -0.5,
        faceDy: 0,
        faceLabel: '(i-½, j)',
        faceMask: 'm_{u;1,j}',
        passTag: 'Pass 2 (W/E)',
        flatherSign: '-',
        dn: String.raw`\Delta x`,
      },
      {
        active: decoded.north,
        edge: 'north',
        intDx: 0,
        intDy: -1,
        intLabel: '(i, j-1)',
        faceGrid: 'V',
        faceDx: 0,
        faceDy: 0.5,
        faceLabel: '(i, j+½)',
        faceMask: 'm_{v;i,N+1}',
        passTag: 'Pass 1 (S/N)',
        flatherSign: '+',
        dn: String.raw`\Delta y`,
      },
      {
        active: decoded.south,
        edge: 'south',
        intDx: 0,
        intDy: 1,
        intLabel: '(i, j+1)',
        faceGrid: 'V',
        faceDx: 0,
        faceDy: -0.5,
        faceLabel: '(i, j-½)',
        faceMask: 'm_{v;i,1}',
        passTag: 'Pass 1 (S/N)',
        flatherSign: '-',
        dn: String.raw`\Delta y`,
      },
    ];

    const addedInterior = new Set<string>();
    for (const s of openSideSpecs) {
      if (!s.active) continue;
      const intKey = `${s.intDx},${s.intDy}`;
      const isOverwrittenInPass1 = isCornerOrMultiAxis && (s.edge === 'north' || s.edge === 'south');
      if (!addedInterior.has(intKey)) {
        addedInterior.add(intKey);
        contributors.push({
          id: `eta-int-${s.edge}`,
          grid: 'T',
          dx: s.intDx,
          dy: s.intDy,
          symbol: 'η',
          indexLabel: s.intLabel,
          timeLevel: 'n-1',
          role: `Interior Radiation Neighbor (${s.passTag})`,
          sign: 1,
          weightFormula: String.raw`+\frac{2\Delta t}{${s.dn}}\sqrt{g H^{n-1}_{i,j}}`,
          active: !isOverwrittenInPass1,
          maskFactor: isOverwrittenInPass1
            ? 'Overwritten by Pass 2 (W/E)'
            : `${s.passTag} active`,
          explanation: isOverwrittenInPass1
            ? `Evaluated in Pass 1 (S/N), then overwritten at this multi-side corner by Pass 2 (W/E) using un-mutated eta_old & H_old.`
            : `Interior neighbor supplying outward-normal gradient (η_bnd - η_int)/${s.dn === '\\Delta x' ? 'dx' : 'dy'} in ${s.passTag}.`,
        });
      }

      // Face mask / coupled boundary velocity face
      contributors.push({
        id: `face-ob-${s.edge}`,
        grid: s.faceGrid,
        dx: s.faceDx,
        dy: s.faceDy,
        symbol: s.faceGrid === 'U' ? 'u' : 'v',
        indexLabel: s.faceLabel,
        timeLevel: 'n+1',
        role:
          openBcScheme === 'flather'
            ? `Flather Normal Face (${s.flatherSign}√(g/H)·η)`
            : openBcScheme === 'neumann'
              ? 'Neumann Normal Face'
              : openBcScheme === 'sponge'
                ? 'Sponge Boundary Face'
                : 'Normal Radiation Face Mask',
        sign: s.flatherSign === '+' ? 1 : -1,
        weightFormula:
          openBcScheme === 'flather'
            ? String.raw`${s.flatherSign}\,${s.faceMask}\sqrt{\frac{g}{H^{n+1}}}\,\eta^{n+1}`
            : String.raw`${s.faceMask}`,
        active: true,
        maskFactor: `${s.faceMask} = 1`,
        explanation:
          openBcScheme === 'flather'
            ? `Reads freshly updated eta_new and H_new immediately after radiatelevel to set outward Flather normal velocity (${s.flatherSign} sign).`
            : `Staggered face mask gating ${s.edge.toUpperCase()} open-boundary water-level radiation (ComputeOB_U.m:28).`,
      });

      arrows.push({
        id: `arrow-rad-${s.edge}`,
        fromDx: 0,
        fromDy: 0,
        toDx: s.faceDx * 1.9,
        toDy: s.faceDy * 1.9,
        label:
          openBcScheme === 'sponge'
            ? `Sponge λ (${s.edge[0].toUpperCase()})`
            : isOverwrittenInPass1
              ? `P1→P2 (${s.edge[0].toUpperCase()})`
              : `GWE c (${s.edge[0].toUpperCase()})`,
        active: true,
        kind: 'radiation',
      });
    }

    // Specialized LaTeX for open continuity
    const primaryPassSide = decoded.east
      ? { label: 'East', dn: String.raw`\Delta x`, mask: String.raw`m_{u;M+1,j}`, intIdx: 'i-1,j' }
      : decoded.west
        ? { label: 'West', dn: String.raw`\Delta x`, mask: String.raw`m_{u;1,j}`, intIdx: 'i+1,j' }
        : decoded.north
          ? { label: 'North', dn: String.raw`\Delta y`, mask: String.raw`m_{v;i,N+1}`, intIdx: 'i,j-1' }
          : { label: 'South', dn: String.raw`\Delta y`, mask: String.raw`m_{v;i,1}`, intIdx: 'i,j+1' };

    const gweLine = String.raw`\mathrm{RHS}_{\eta;i,j}^{\text{pre-OB}} = 0,\qquad \eta^{n+1}_{i,j} = ${primaryPassSide.mask}\!\left[\eta^{n-1}_{i,j} - \frac{2\Delta t}{${primaryPassSide.dn}}\sqrt{g H^{n-1}_{i,j}}\left(\eta^{n-1}_{i,j} - \eta^{n-1}_{${primaryPassSide.intIdx}}\right)\right],\quad H^{n+1}_{i,j}=\eta^{n+1}_{i,j}+d_{i,j}`;

    const latexFormula =
      openBcScheme === 'sponge'
        ? String.raw`\mathrm{RHS}_{\eta;i,j}^{\text{open}} = 0,\quad \eta^{n+1}_{i,j} \leftarrow \left(1 - \lambda(k)\right)\eta^{\text{GWE}}_{i,j} + \lambda(k)\,\eta_{\mathrm{ext}}(t^{n+1}),\quad \lambda(k)=\gamma\!\left(1-\frac{k}{W}\right)^2`
        : isCornerOrMultiAxis
          ? String.raw`\begin{aligned} \mathrm{RHS}_{\eta;i,j}^{\text{pre-OB}} &= 0 \quad\text{(open corner: ${decoded.shortLabel})} \\ \text{Pass 1 (S/N):}\;\eta^{(1)}_{i,j} &= m_v\!\left[\eta^{n-1}_{i,j} - \frac{2\Delta t}{\Delta y}\sqrt{g H^{n-1}_{i,j}}(\eta^{n-1}_{i,j}-\eta^{n-1}_{\text{int},y})\right] \\ \text{Pass 2 (W/E overwrites corner):}\;\eta^{n+1}_{i,j} &= ${primaryPassSide.mask}\!\left[\eta^{n-1}_{i,j} - \frac{2\Delta t}{\Delta x}\sqrt{g H^{n-1}_{i,j}}(\eta^{n-1}_{i,j}-\eta^{n-1}_{${primaryPassSide.intIdx}})\right],\; H^{n+1}_{i,j}=\eta^{n+1}_{i,j}+d_{i,j} \end{aligned}`
          : gweLine;

    const pseudocode = [
      `// Step 1 (ComputeContinuity.m:18): Open T-strip [${decoded.shortLabel}] has RHSeta == 0`,
      `RHSeta[j, i] = 0.0;  // pre-OB H_new[j,i] == H_old[j,i] for ring-1 momentum`,
      `// Step 2 (ComputeOB_U.m:27-35): ${isCornerOrMultiAxis ? 'Pass 1 (S/N), then Pass 2 (W/E) overwrites corner from eta_old' : `${primaryPassSide.label} GWE radiatelevel`}`,
      `c_old = sqrt(g * H_old[j, i]);`,
      `eta_new[j, i] = mask_face * (eta_old[j, i] - (2*dt/dn) * c_old * (eta_old[j, i] - eta_old_int));`,
      `H_new[j, i]   = eta_new[j, i] + d[j, i];  // UNMASKED immediate refresh before velocity OBC!`,
      openBcScheme === 'sponge'
        ? `eta_new[j, i] = (1 - lambda(k)) * eta_new[j, i] + lambda(k) * eta_ext(t_new);`
        : `// Followed immediately by ${openBcScheme} momentum OBC reading refreshed eta_new, H_new`,
    ].join('\n');

    return {
      query,
      title: `Water-Level Continuity — Open ${decoded.shortLabel} (${openBcScheme.toUpperCase()})`,
      topologySummary: `Open boundary [${decoded.shortLabel}] (${decoded.shapeClass}) · RHSeta = 0 on open T-strip · ${isCornerOrMultiAxis ? 'Two-Pass (S/N → W/E corner overwrite)' : hasEW ? 'Pass 2 (W/E)' : 'Pass 1 (S/N)'}`,
      targetNode,
      contributors,
      arrows,
      boundarySegments,
      latexFormula,
      pseudocode,
      secretRecipeNote: isCornerOrMultiAxis
        ? `SHEL Secret Recipes #1 & #2: RHSeta == 0 on open T-strips [${decoded.shortLabel}] so ring-1 velocities divide by pre-OB H_old; then Pass 1 (S/N) runs and Pass 2 (W/E) overwrites multi-side corner T-cells from un-mutated (eta_old, H_old), immediately refreshing H_new = eta_new + d.`
        : `SHEL Secret Recipe #1: ComputeContinuity sets RHSeta == 0 on open T-strip [${decoded.shortLabel}] so ring-1 velocities see pre-OB H_new == H_old; ComputeOB_U then radiates eta_new from level n-1 and immediately refreshes H_new = eta_new + d.`,
      lexiconIds: dedupeStrings(lexiconIds),
    };
  }

  // INNER, CLOSED (1..15), OR DRY-WET (1..15) CONTINUITY
  if (topology === 'closed') lexiconIds.push('bc-closed-noslip-freeslip');
  if (topology === 'dry_wet') lexiconIds.push('algo-wetting-drying', 'var-d');

  contributors.push(
    {
      id: 'eta-old-center',
      grid: 'T',
      dx: 0,
      dy: 0,
      symbol: 'η',
      indexLabel: '(i, j)',
      timeLevel: 'n-1',
      role: 'Previous Water Level',
      sign: 1,
      weightFormula: '1',
      active: true,
      maskFactor: 'm_{i,j} = 1',
      explanation: 'Asselin-filtered elevation at leapfrog level n-1.',
    },
    {
      id: 'h-center',
      grid: 'T',
      dx: 0,
      dy: 0,
      symbol: 'H',
      indexLabel: '(i, j)',
      timeLevel: 'n',
      role: 'Center Depth (Face Avg)',
      sign: 1,
      weightFormula: String.raw`\frac{1}{2}H^n_{i,j}`,
      active: true,
      explanation: 'Averaged with each wet neighbor T-cell to form interface depths H_u and H_v.',
    },
  );

  const faceDefs: Array<{
    edge: BoundaryEdge;
    blocked: boolean;
    faceGrid: 'U' | 'V';
    faceDx: number;
    faceDy: number;
    nbrDx: number;
    nbrDy: number;
    sym: string;
    faceIdx: string;
    nbrIdx: string;
    sign: -1 | 1;
    termLatex: string;
    fromDx: number;
    fromDy: number;
    toDx: number;
    toDy: number;
    arrowLabel: string;
  }> = [
    {
      edge: 'east',
      blocked: topology !== 'inner' && decoded.east,
      faceGrid: 'U',
      faceDx: 0.5,
      faceDy: 0,
      nbrDx: 1,
      nbrDy: 0,
      sym: 'u',
      faceIdx: '(i+½, j)',
      nbrIdx: '(i+1, j)',
      sign: -1,
      termLatex: String.raw`-\frac{m_{i+1,j}\bar{H}_{i+\frac{1}{2},j}u^n_{i+\frac{1}{2},j}}{\Delta x}`,
      fromDx: 0.15,
      fromDy: 0,
      toDx: 0.85,
      toDy: 0,
      arrowLabel: 'F_E = H_E u_E',
    },
    {
      edge: 'west',
      blocked: topology !== 'inner' && decoded.west,
      faceGrid: 'U',
      faceDx: -0.5,
      faceDy: 0,
      nbrDx: -1,
      nbrDy: 0,
      sym: 'u',
      faceIdx: '(i-½, j)',
      nbrIdx: '(i-1, j)',
      sign: 1,
      termLatex: String.raw`+\frac{m_{i-1,j}\bar{H}_{i-\frac{1}{2},j}u^n_{i-\frac{1}{2},j}}{\Delta x}`,
      fromDx: -0.85,
      fromDy: 0,
      toDx: -0.15,
      toDy: 0,
      arrowLabel: 'F_W = H_W u_W',
    },
    {
      edge: 'north',
      blocked: topology !== 'inner' && decoded.north,
      faceGrid: 'V',
      faceDx: 0,
      faceDy: 0.5,
      nbrDx: 0,
      nbrDy: 1,
      sym: 'v',
      faceIdx: '(i, j+½)',
      nbrIdx: '(i, j+1)',
      sign: -1,
      termLatex: String.raw`-\frac{m_{i,j+1}\bar{H}_{i,j+\frac{1}{2}}v^n_{i,j+\frac{1}{2}}}{\Delta y}`,
      fromDx: 0,
      fromDy: 0.15,
      toDx: 0,
      toDy: 0.85,
      arrowLabel: 'F_N = H_N v_N',
    },
    {
      edge: 'south',
      blocked: topology !== 'inner' && decoded.south,
      faceGrid: 'V',
      faceDx: 0,
      faceDy: -0.5,
      nbrDx: 0,
      nbrDy: -1,
      sym: 'v',
      faceIdx: '(i, j-½)',
      nbrIdx: '(i, j-1)',
      sign: 1,
      termLatex: String.raw`+\frac{m_{i,j-1}\bar{H}_{i,j-\frac{1}{2}}v^n_{i,j-\frac{1}{2}}}{\Delta y}`,
      fromDx: 0,
      fromDy: -0.85,
      toDx: 0,
      toDy: -0.15,
      arrowLabel: 'F_S = H_S v_S',
    },
  ];

  const activeTerms: string[] = [];
  const dryGatedTerms: string[] = [];

  for (const f of faceDefs) {
    const isDry = topology === 'dry_wet' && f.blocked;
    const isClosed = topology === 'closed' && f.blocked;

    contributors.push({
      id: `face-${f.edge}`,
      grid: f.faceGrid,
      dx: f.faceDx,
      dy: f.faceDy,
      symbol: f.sym,
      indexLabel: f.faceIdx,
      timeLevel: 'n',
      role: isClosed
        ? `Closed ${f.edge.toUpperCase()} Wall Face (u_n = 0)`
        : isDry
          ? `Dry-Wet Gated ${f.edge.toUpperCase()} Face`
          : `${f.edge.toUpperCase()} Volume Flux Face`,
      sign: isClosed ? 0 : f.sign,
      weightFormula: isClosed
        ? '0'
        : isDry
          ? String.raw`\text{wet}_{${f.edge[0]}}\cdot \bar{H}_{${f.edge[0]}}`
          : String.raw`${f.sign > 0 ? '+' : '-'}\frac{\bar{H}}{\Delta ${f.faceGrid === 'U' ? 'x' : 'y'}}`,
      active: !isClosed,
      maskFactor: isClosed
        ? `mask_${f.faceGrid.toLowerCase()} = 0 (${wallSlip})`
        : isDry
          ? 'wet_face = 1 iff η_wet > -d_dry + H_dry'
          : `mask_${f.faceGrid.toLowerCase()} = 1`,
      explanation: isClosed
        ? `Impermeable ${f.edge.toUpperCase()} coastal wall zeroes normal transport (${f.sym} = 0), preserving exact domain volume.`
        : isDry
          ? `Dry neighbor cell (H ≤ H_dry): blocks outflow from dry cell; allows flooding flux only when η_wet > -d_dry + H_dry.`
          : `Active C-grid face contributing conservative volume flux H*${f.sym} into cell (i,j).`,
    });

    contributors.push({
      id: `nbr-h-${f.edge}`,
      grid: 'T',
      dx: f.nbrDx,
      dy: f.nbrDy,
      symbol: 'H',
      indexLabel: f.nbrIdx,
      timeLevel: 'n',
      role: isClosed
        ? `Land Cell (${f.edge.toUpperCase()})`
        : isDry
          ? `Dry Cell H ≤ H_dry (${f.edge.toUpperCase()})`
          : `Wet Neighbor Depth (${f.edge.toUpperCase()})`,
      sign: isClosed ? 0 : 1,
      weightFormula: isClosed ? 'm_T = 0' : String.raw`\frac{1}{2}H^n_{${toLatexIndex(f.nbrIdx)}}`,
      active: !isClosed && !isDry,
      maskFactor: isClosed ? 'd = -99 (land)' : isDry ? 'H ≤ H_dry' : 'm_T = 1',
      explanation: isClosed
        ? `Static land cell (d = -99, mask_t = 0) on the ${f.edge} boundary.`
        : isDry
          ? `Dry terrain cell (H ≤ H_dry); can wet if adjacent water level exceeds its bed elevation -d + H_dry.`
          : `Wet neighbor T-cell averaged with H(i,j) to compute face thickness.`,
    });

    arrows.push({
      id: `arrow-flux-${f.edge}`,
      fromDx: f.fromDx,
      fromDy: f.fromDy,
      toDx: f.toDx,
      toDy: f.toDy,
      label: isClosed ? '0 (wall)' : isDry ? `Flood gate (${f.edge[0].toUpperCase()})` : f.arrowLabel,
      active: !isClosed,
      kind: 'flux',
    });

    if (!isClosed) {
      if (isDry) {
        dryGatedTerms.push(
          String.raw`${f.sign > 0 ? '+' : '-'}\mathrm{wet}_{${f.edge[0]}}\frac{\bar{H}_{${f.edge[0]}}${f.sym}^n_{${f.edge[0]}}}{\Delta ${f.faceGrid === 'U' ? 'x' : 'y'}}`,
        );
      } else {
        activeTerms.push(f.termLatex);
      }
    }
  }

  const allTerms = [...activeTerms, ...dryGatedTerms];
  const rhsExpr = allTerms.length > 0 ? allTerms.join(' ') : '0 \\quad\\text{(all 4 walls closed)}';
  const latexFormula =
    topology === 'dry_wet'
      ? String.raw`\eta^{n+1}_{i,j} = \eta^{n-1}_{i,j} + 2\Delta t\!\left(${rhsExpr}\right),\qquad H^{n+1}_{i,j} = \max\!\left(d_{i,j} + \eta^{n+1}_{i,j},\; H_{\min}\right)`
      : String.raw`\eta^{n+1}_{i,j} = \eta^{n-1}_{i,j} + 2\Delta t\!\left(${rhsExpr}\right),\qquad H^{n+1}_{i,j} = \eta^{n+1}_{i,j} + d_{i,j}`;

  const pseudocode = [
    `// Continuity at T-cell (i, j) — ${topology === 'inner' ? 'Interior' : `${topology} [${decoded.shortLabel}]`}`,
    `F_e = ${decoded.east && topology === 'closed' ? '0.0  // closed East wall' : decoded.east && topology === 'dry_wet' ? 'wet_u_e * 0.5*(H[j,i]+H[j,i+1])*u[j,i+1]' : 'mask_t[j,i+1] * 0.5*(H[j,i]+H[j,i+1])*u[j,i+1]'};`,
    `F_w = ${decoded.west && topology === 'closed' ? '0.0  // closed West wall' : decoded.west && topology === 'dry_wet' ? 'wet_u_w * 0.5*(H[j,i-1]+H[j,i])*u[j,i]' : 'mask_t[j,i-1] * 0.5*(H[j,i-1]+H[j,i])*u[j,i]'};`,
    `F_n = ${decoded.north && topology === 'closed' ? '0.0  // closed North wall' : decoded.north && topology === 'dry_wet' ? 'wet_v_n * 0.5*(H[j,i]+H[j+1,i])*v[j+1,i]' : 'mask_t[j+1,i] * 0.5*(H[j,i]+H[j+1,i])*v[j+1,i]'};`,
    `F_s = ${decoded.south && topology === 'closed' ? '0.0  // closed South wall' : decoded.south && topology === 'dry_wet' ? 'wet_v_s * 0.5*(H[j-1,i]+H[j,i])*v[j,i]' : 'mask_t[j-1,i] * 0.5*(H[j-1,i]+H[j,i])*v[j,i]'};`,
    `RHSeta[j, i] = -mask_t[j, i] * ((F_e - F_w)/dx + (F_n - F_s)/dy);`,
    `eta_new[j, i] = eta_old[j, i] + 2*dt * RHSeta[j, i];`,
    topology === 'dry_wet'
      ? `H_new[j, i] = max(eta_new[j, i] + d[j, i], H_min);`
      : `H_new[j, i] = eta_new[j, i] + d[j, i];`,
  ].join('\n');

  return {
    query,
    title:
      topology === 'inner'
        ? 'Water-Level Continuity — Interior T-Cell'
        : topology === 'closed'
          ? `Water-Level Continuity — Closed ${decoded.shortLabel} (${wallSlip === 'noslip' ? 'No-Slip' : 'Free-Slip'})`
          : `Water-Level Continuity — Dry/Wet Transition [${decoded.shortLabel}]`,
    topologySummary:
      topology === 'inner'
        ? 'Unbounded interior T-cell (4 active normal volume-flux faces)'
        : topology === 'closed'
          ? `Closed ${decoded.shortLabel} (${decoded.shapeClass}) · ${4 - decoded.count} active flux face(s), ${decoded.count} zeroed wall face(s)`
          : `Dry/Wet shoreline [${decoded.shortLabel}] (${decoded.shapeClass}) · Thin-film flood gating on ${decoded.count} dry neighbor(s)`,
    targetNode,
    contributors,
    arrows,
    boundarySegments,
    latexFormula,
    pseudocode,
    secretRecipeNote:
      topology === 'closed'
        ? `Closed walls zero normal face transport identically in both No-Slip and Free-Slip, conserving global water volume to machine precision. (${wallSlip === 'noslip' ? 'No-Slip additionally zeroes wall-adjacent tangential faces on neighboring momentum stencils.' : 'Free-Slip keeps tangential velocity active parallel to the wall.'})`
        : topology === 'dry_wet'
          ? 'Warner/ROMS thin-film gating: flux across a dry-wet face is blocked when draining the dry cell (preventing H < 0) and enabled only when η_wet > -d_dry + H_dry.'
          : 'Leapfrog uses Asselin-filtered eta_old, while H_old is kept UNFILTERED for the subsequent momentum step (Secret Recipe #4).',
    lexiconIds: dedupeStrings(lexiconIds),
  };
}

// ============================================================================
// 2 & 3. MOMENTUM (u AND v) STENCIL BUILDER
// ============================================================================
function buildMomentumStencil(
  query: StencilQuery,
  decoded: DecodedBoundaryMask,
  axis: 'u' | 'v',
): EvaluatedStencil {
  const isU = axis === 'u';
  const { topology, subTerm, wallSlip, openBcScheme } = query;
  const boundarySegments = buildBoundarySegments(decoded, topology, wallSlip, openBcScheme);

  const sym = isU ? 'u' : 'v';
  const crossSym = isU ? 'v' : 'u';
  const gridKind: 'U' | 'V' = isU ? 'U' : 'V';
  const crossGridKind: 'U' | 'V' = isU ? 'V' : 'U';
  const maskSym = isU ? 'm_u' : 'm_v';
  const dParallel = isU ? String.raw`\Delta x` : String.raw`\Delta y`;
  const dPerp = isU ? String.raw`\Delta y` : String.raw`\Delta x`;
  const corSign = isU ? '+' : '-';

  // Normal vs tangential bits relative to momentum axis
  const posNormal = isU ? decoded.east : decoded.north; // +x (East) for u, +y (North) for v
  const negNormal = isU ? decoded.west : decoded.south; // -x (West) for u, -y (South) for v
  const posTan = isU ? decoded.north : decoded.east; // +y (North) for u, +x (East) for v
  const negTan = isU ? decoded.south : decoded.west; // -y (South) for u, -x (West) for v

  // Coordinate helper: maps (along, across) relative to target face into (dx, dy)
  const useNegFaceTarget = topology === 'open' && negNormal && !posNormal;
  const targetOffsetAlong = useNegFaceTarget ? -0.5 : 0.5;
  const toXY = (along: number, across: number): [number, number] =>
    isU ? [along, across] : [across, along];

  const [tx, ty] = toXY(targetOffsetAlong, 0);
  const targetIdxLabel = isU
    ? useNegFaceTarget
      ? '(i-½, j)'
      : '(i+½, j)'
    : useNegFaceTarget
      ? '(i, j-½)'
      : '(i, j+½)';

  const targetNode: StencilNodeRef = {
    id: `target-${sym}`,
    grid: gridKind,
    dx: tx,
    dy: ty,
    symbol: sym,
    indexLabel: targetIdxLabel,
    timeLevel: 'n+1',
  };

  const contributors: StencilContributor[] = [];
  const arrows: StencilArrow[] = [];
  const lexiconIds = [
    isU ? 'eq-momentum-u' : 'eq-momentum-v',
    isU ? 'var-u' : 'var-v',
    'algo-cgrid',
    'algo-leapfrog-asselin',
  ];

  // --------------------------------------------------------------------------
  // OPEN BOUNDARY MOMENTUM (ALL 15 MASKS × 5 SCHEMES)
  // --------------------------------------------------------------------------
  if (topology === 'open' && decoded.count > 0) {
    lexiconIds.push('recipe-obc-order', 'obc-radiative');
    const hasNormalOpen = posNormal || negNormal;
    const hasTanOpen = posTan || negTan;
    const isMultiAxis = hasNormalOpen && hasTanOpen;
    const posSideName = isU ? 'East' : 'North';
    const negSideName = isU ? 'West' : 'South';
    const tanPosName = isU ? 'North' : 'East';
    const tanNegName = isU ? 'South' : 'West';

    // Case A: At least one NORMAL open side (E/W for u, N/S for v)
    if (hasNormalOpen) {
      if (openBcScheme === 'flather') {
        lexiconIds.push('obc-flather', 'recipe-flather-sign', 'obc-tidal-forcing');
        const activeSideSign: 1 | -1 = useNegFaceTarget ? -1 : 1;
        const signStr = activeSideSign > 0 ? '+' : '-';
        const sideLabel = useNegFaceTarget ? negSideName : posSideName;
        const [outX, outY] = toXY(useNegFaceTarget ? -1.15 : 1.15, 0);

        contributors.push(
          {
            id: `flather-eta-new`,
            grid: 'T',
            dx: 0,
            dy: 0,
            symbol: 'η',
            indexLabel: '(i, j)',
            timeLevel: 'n+1',
            role: `Refreshed Boundary η_new (${sideLabel})`,
            sign: activeSideSign,
            weightFormula: String.raw`${signStr}\sqrt{\frac{g}{H^{n+1}_{i,j}}}`,
            active: true,
            maskFactor: `${maskSym} = 1`,
            explanation: `Flather consumes freshly radiated η^{n+1} from radiatelevel (step A of ComputeOB_U). Outward normal sign is ${signStr}1 on ${sideLabel}.`,
          },
          {
            id: `flather-h-new`,
            grid: 'T',
            dx: 0,
            dy: 0,
            symbol: 'H',
            indexLabel: '(i, j)',
            timeLevel: 'n+1',
            role: 'Refreshed Depth H_new = η_new + d',
            sign: 1,
            weightFormula: String.raw`\left(H^{n+1}_{i,j}\right)^{-1/2}`,
            active: true,
            explanation:
              'Mandatory Secret Recipe #2: H_new must be refreshed immediately after radiatelevel before Flather evaluates sqrt(g / H_new).',
          },
        );

        arrows.push({
          id: `arrow-flather-primary`,
          fromDx: 0,
          fromDy: 0,
          toDx: outX,
          toDy: outY,
          label: `Flather ${signStr}√(g/H)·η`,
          active: true,
          kind: 'radiation',
        });

        // If BOTH opposite normal sides are open (e.g. East+West channel for u)
        if (posNormal && negNormal) {
          const [oppX, oppY] = toXY(-0.5, 0);
          const [oppOutX, oppOutY] = toXY(-1.15, 0);
          contributors.push({
            id: `flather-opp-face`,
            grid: gridKind,
            dx: oppX,
            dy: oppY,
            symbol: sym,
            indexLabel: isU ? '(i-½, j)' : '(i, j-½)',
            timeLevel: 'n+1',
            role: `Opposite ${negSideName} Flather Face (- sign)`,
            sign: -1,
            weightFormula: String.raw`-\sqrt{\frac{g}{H^{n+1}_{i,j}}}\,\eta^{n+1}_{i,j}`,
            active: true,
            maskFactor: `${maskSym} = 1`,
            explanation: `Opposite ${negSideName} open face carries the opposite outward-normal sign (-1).`,
          });
          arrows.push({
            id: `arrow-flather-opp`,
            fromDx: 0,
            fromDy: 0,
            toDx: oppOutX,
            toDy: oppOutY,
            label: `Flather -√(g/H)·η (${negSideName[0]})`,
            active: true,
            kind: 'radiation',
          });
        }

        const latexFormula =
          posNormal && negNormal
            ? isU
              ? String.raw`u^{n+1}_{\text{East}} = +\,m_{u;M+1,j}\sqrt{\frac{g}{H^{n+1}_{M,j}}}\,\eta^{n+1}_{M,j}, \qquad u^{n+1}_{\text{West}} = -\,m_{u;1,j}\sqrt{\frac{g}{H^{n+1}_{1,j}}}\,\eta^{n+1}_{1,j}`
              : String.raw`v^{n+1}_{\text{North}} = +\,m_{v;i,N+1}\sqrt{\frac{g}{H^{n+1}_{i,N}}}\,\eta^{n+1}_{i,N}, \qquad v^{n+1}_{\text{South}} = -\,m_{v;i,1}\sqrt{\frac{g}{H^{n+1}_{i,1}}}\,\eta^{n+1}_{i,1}`
            : String.raw`${sym}^{n+1}_{\text{${sideLabel}}} = ${signStr}\,${maskSym}\sqrt{\frac{g}{H^{n+1}_{i,j}}}\left(\eta^{n+1}_{i,j} - \eta_{\mathrm{ext}}(t^{n+1})\right)`;

        const pseudocode = [
          `// ${isU ? 'Pass 2 (West/East)' : 'Pass 1 (South/North)'} — ComputeOB_U.m:36-39 (Flather)`,
          `// Prerequisite: radiatelevel ALREADY updated eta_new & H_new = eta_new + d!`,
          posNormal
            ? `${sym}_new[${posSideName}] = +1.0 * mask_${sym}[${posSideName}] * sqrt(g / H_new[bnd]) * (eta_new[bnd] - eta_ext);`
            : '',
          negNormal
            ? `${sym}_new[${negSideName}] = -1.0 * mask_${sym}[${negSideName}] * sqrt(g / H_new[bnd]) * (eta_new[bnd] - eta_ext);`
            : '',
          isMultiAxis
            ? `// Note: Corner T-cell eta_new was finalized by Pass 2 (W/E) before ${isU ? 'this Pass 2' : 'Pass 2'} Flather.`
            : '',
        ]
          .filter(Boolean)
          .join('\n');

        return {
          query,
          title: `${isU ? 'Zonal (u)' : 'Meridional (v)'} Momentum — Open ${decoded.shortLabel} (Flather)`,
          topologySummary: `Flather characteristic normal velocity on ${decoded.shortLabel} (${decoded.shapeClass}) · Outward sign: ${posNormal && negNormal ? `${posSideName} (+), ${negSideName} (-)` : `${sideLabel} (${signStr})`}`,
          targetNode,
          contributors,
          arrows,
          boundarySegments,
          latexFormula,
          pseudocode,
          secretRecipeNote: `SHEL Secret Recipe #3: Canonical Flather signs are strictly East (+), West (-), North (+), South (-). (The 2010 thesis text erroneously printed '-' on East!) Must run AFTER radiatelevel refreshes H_new = eta_new + d.`,
          lexiconIds: dedupeStrings(lexiconIds),
        };
      }

      if (openBcScheme === 'neumann') {
        lexiconIds.push('obc-neumann');
        const intAlong = useNegFaceTarget ? 0.5 : -0.5;
        const [ix, iy] = toXY(intAlong, 0);
        const sideLabel = useNegFaceTarget ? negSideName : posSideName;
        const intIdx = isU
          ? useNegFaceTarget
            ? '(i+½, j)'
            : '(i-½, j)'
          : useNegFaceTarget
            ? '(i, j+½)'
            : '(i, j-½)';

        contributors.push({
          id: `neumann-int-vel`,
          grid: gridKind,
          dx: ix,
          dy: iy,
          symbol: sym,
          indexLabel: intIdx,
          timeLevel: 'n+1',
          role: 'Freshly Updated Interior Normal Velocity',
          sign: 1,
          weightFormula: maskSym,
          active: true,
          maskFactor: `${maskSym} = 1`,
          explanation: `Zero-gradient copy from freshly stepped interior velocity ${sym}^{n+1}${intIdx} outward to ${sideLabel} open face.`,
        });

        arrows.push({
          id: `arrow-neumann-copy`,
          fromDx: ix,
          fromDy: iy,
          toDx: tx,
          toDy: ty,
          label: `Neumann ∂${sym}/∂n = 0`,
          active: true,
          kind: 'radiation',
        });

        const latexFormula =
          posNormal && negNormal
            ? String.raw`${sym}^{n+1}_{\text{${posSideName}}} = ${maskSym}\,{${sym}}^{n+1}_{\text{int},+}, \qquad ${sym}^{n+1}_{\text{${negSideName}}} = ${maskSym}\,{${sym}}^{n+1}_{\text{int},-}`
            : String.raw`${sym}^{n+1}_{\text{${sideLabel}}} = ${maskSym}\,${sym}^{n+1}_{${toLatexIndex(intIdx)}} \qquad \left(\left.\frac{\partial ${sym}}{\partial n}\right|_{\text{${sideLabel}}} = 0\right)`;

        const pseudocode = [
          `// ComputeOB_U.m:40-43 — Zero-gradient Neumann normal velocity (mutually exclusive with Flather)`,
          posNormal ? `${sym}_new[${posSideName}] = mask_${sym}[${posSideName}] * ${sym}_new[interior_${posSideName}];` : '',
          negNormal ? `${sym}_new[${negSideName}] = mask_${sym}[${negSideName}] * ${sym}_new[interior_${negSideName}];` : '',
        ]
          .filter(Boolean)
          .join('\n');

        return {
          query,
          title: `${isU ? 'Zonal (u)' : 'Meridional (v)'} Momentum — Open ${decoded.shortLabel} (Neumann)`,
          topologySummary: `Zero-gradient Neumann outflow on ${decoded.shortLabel} (${decoded.shapeClass}) · Copies freshly computed interior ${sym}^{n+1}`,
          targetNode,
          contributors,
          arrows,
          boundarySegments,
          latexFormula,
          pseudocode,
          secretRecipeNote:
            'In ComputeOB_U.m:40-43, Neumann is mutually exclusive (elseif) with Flather and copies freshly computed interior velocity outward.',
          lexiconIds: dedupeStrings(lexiconIds),
        };
      }

      if (openBcScheme === 'sponge') {
        lexiconIds.push('obc-sponge');
        contributors.push({
          id: `sponge-vel-self`,
          grid: gridKind,
          dx: tx,
          dy: ty,
          symbol: sym,
          indexLabel: targetIdxLabel,
          timeLevel: 'n+1',
          role: 'Pre-Sponge Velocity',
          sign: 1,
          weightFormula: String.raw`1 - \lambda(k)`,
          active: true,
          maskFactor: 'Sponge zone k < W',
          explanation: 'Damped quadratically toward reference velocity (0 or u_ext) across sponge width W cells.',
        });
        const [outX, outY] = toXY(useNegFaceTarget ? -1.15 : 1.15, 0);
        arrows.push({
          id: `arrow-sponge-vel`,
          fromDx: tx,
          fromDy: ty,
          toDx: outX,
          toDy: outY,
          label: `Sponge λ(k)`,
          active: true,
          kind: 'radiation',
        });

        return {
          query,
          title: `${isU ? 'Zonal (u)' : 'Meridional (v)'} Momentum — Open ${decoded.shortLabel} (Sponge)`,
          topologySummary: `Multi-cell quadratic sponge relaxation layer on ${decoded.shortLabel} (${decoded.shapeClass})`,
          targetNode,
          contributors,
          arrows,
          boundarySegments,
          latexFormula: String.raw`${sym}^{n+1}_{${toLatexIndex(targetIdxLabel)}} \leftarrow \left(1 - \lambda(k)\right){${sym}}^{\ast}_{${toLatexIndex(targetIdxLabel)}} + \lambda(k)\,{${sym}}_{\text{ref}}, \qquad \lambda(k) = \gamma\!\left(1 - \frac{k}{W}\right)^2`,
          pseudocode: [
            `// Multi-cell sponge relaxation on open ${decoded.shortLabel} zone (width W, strength gamma)`,
            `lambda = gamma * pow(1.0 - k / W, 2);`,
            `${sym}_new[face] = (1.0 - lambda) * ${sym}_new[face] + lambda * ${sym}_ref;`,
          ].join('\n'),
          secretRecipeNote:
            'Sponge damping smoothly absorbs oblique waves that pure 1D Sommerfeld/Flather radiation partially reflects.',
          lexiconIds: dedupeStrings(lexiconIds),
        };
      }

      // Open radiative OR radiatetan when normal side is open:
      lexiconIds.push('recipe-matlab-override');
      if (openBcScheme === 'radiatetan') lexiconIds.push('obc-radiatetan');
      const sideLabel = useNegFaceTarget ? negSideName : posSideName;
      const [intTdx, intTdy] = toXY(0, 0);
      const [outX, outY] = toXY(useNegFaceTarget ? -1.15 : 1.15, 0);

      contributors.push(
        {
          id: `ob-frozen-vel`,
          grid: gridKind,
          dx: tx,
          dy: ty,
          symbol: sym,
          indexLabel: targetIdxLabel,
          timeLevel: 'n-1',
          role:
            openBcScheme === 'radiatetan' && hasTanOpen
              ? `Normal Face (${sideLabel}) + Tangential Pass (${posTan ? tanPosName : tanNegName})`
              : `Normal Boundary Face (${sideLabel})`,
          sign: 1,
          weightFormula: '1',
          active: true,
          maskFactor: 'Canonical radiatelevel-only: u_bnd frozen',
          explanation:
            openBcScheme === 'radiative'
              ? `Under pure GWE radiatelevel (canonical MATLAB override: flather=0, neumann=0), normal face ${sym} on ${sideLabel} stays frozen at its initial value while interior η radiates outward.`
              : `On ${sideLabel} (normal edge), radiatetan acts on the orthogonal tangential component (${crossSym}), leaving normal ${sym} handled by Flather/Neumann/frozen.`,
        },
        {
          id: `ob-adjacent-eta`,
          grid: 'T',
          dx: intTdx,
          dy: intTdy,
          symbol: 'η',
          indexLabel: '(i, j)',
          timeLevel: 'n+1',
          role: 'Radiated Boundary Elevation',
          sign: 1,
          weightFormula: String.raw`\eta^{n+1}_{\text{GWE}}`,
          active: true,
          explanation: 'Updated by radiatelevel before velocity OBCs; drives next step\'s ring-1 pressure gradient.',
        },
      );

      arrows.push({
        id: `arrow-ob-rad-norm`,
        fromDx: 0,
        fromDy: 0,
        toDx: outX,
        toDy: outY,
        label: openBcScheme === 'radiative' ? 'η radiates (u_bnd frozen)' : `Tan rad on ${crossSym}`,
        active: true,
        kind: 'radiation',
      });

      return {
        query,
        title: `${isU ? 'Zonal (u)' : 'Meridional (v)'} Momentum — Open ${decoded.shortLabel} (${openBcScheme === 'radiative' ? 'Radiative GWE' : 'Radiative Tangential'})`,
        topologySummary: `Open ${decoded.shortLabel} (${decoded.shapeClass}) · ${openBcScheme === 'radiative' ? `Canonical MATLAB radiatelevel-only leaves normal ${sym}_bnd frozen` : `radiatetan applies to tangential component (${crossSym}) along ${sideLabel}`}`,
        targetNode,
        contributors,
        arrows,
        boundarySegments,
        latexFormula:
          openBcScheme === 'radiative'
            ? String.raw`${sym}^{n+1}_{\text{${sideLabel}}} = ${sym}^{0}_{\text{${sideLabel}}} \quad\text{(canonical } \texttt{flather=0, neumann=0}\text{; } \eta^{n+1}_{i,j} \text{ updated by GWE)}`
            : String.raw`\text{Normal } ${sym}_{\text{${sideLabel}}}\text{: unchanged by }\texttt{radiatetan};\quad \text{Tangential } ${crossSym}_{\text{${sideLabel}}}^{n+1} = m_${crossSym}\frac{${crossSym}^{n-1}(2\bar{H}^{n-1}) - \frac{2\Delta t}{${dParallel}}\sqrt{g\bar{H}^{n-1}}(${crossSym}^{n-1}_{\text{bnd}}-${crossSym}^{n-1}_{\text{int}})}{2\bar{H}^{n+1}}`,
        pseudocode: [
          `// ComputeOB_U.m:19-22 — Canonical MATLAB sets radiatelevel=1, flather=0, neumann=0, radiatetan=0`,
          openBcScheme === 'radiative'
            ? `${sym}_new[${sideLabel}] = ${sym}_init[${sideLabel}];  // frozen normal boundary face`
            : `// radiatetan updates tangential ${crossSym} along ${sideLabel}, not normal ${sym}!`,
        ].join('\n'),
        secretRecipeNote:
          'SHEL Secret Recipe #5: In canonical 2010 MATLAB ComputeOB_U.m:19-22, flather/neumann/radiatetan are hardcoded to 0 so ONLY radiatelevel executes and boundary velocities stay frozen at u0/v0!',
        lexiconIds: dedupeStrings(lexiconIds),
      };
    }

    // Case B: ONLY tangential sides are open (e.g., N and/or S open for momentum_u; E and/or W open for momentum_v)
    lexiconIds.push('obc-radiatetan', 'recipe-matlab-override');
    const tanEdge = posTan ? tanPosName : tanNegName;
    const tanIntAcross = posTan ? -1 : 1;
    const [intX, intY] = toXY(0.5, tanIntAcross);
    const [outX, outY] = toXY(0.5, posTan ? 0.95 : -0.95);
    const [h0x, h0y] = toXY(0, 0);
    const [h1x, h1y] = toXY(1, 0);

    contributors.push(
      {
        id: `tan-vel-old`,
        grid: gridKind,
        dx: tx,
        dy: ty,
        symbol: sym,
        indexLabel: targetIdxLabel,
        timeLevel: 'n-1',
        role: `Tangential Boundary Velocity (${tanEdge} strip)`,
        sign: 1,
        weightFormula: String.raw`2\bar{H}^{n-1}\left(1-\frac{2\Delta t}{${dPerp}}\sqrt{g\bar H^{n-1}}\right)`,
        active: true,
        maskFactor: `${maskSym} = 1`,
        explanation: `${sym} lies tangentially along the ${tanEdge} open boundary strip (${isU ? 'Pass 1 S/N' : 'Pass 2 W/E'}).`,
      },
      {
        id: `tan-vel-int`,
        grid: gridKind,
        dx: intX,
        dy: intY,
        symbol: sym,
        indexLabel: isU ? (posTan ? '(i+½, j-1)' : '(i+½, j+1)') : posTan ? '(i-1, j+½)' : '(i+1, j+½)',
        timeLevel: 'n-1',
        role: 'Interior Tangential Neighbor',
        sign: openBcScheme === 'radiatetan' ? 1 : 0,
        weightFormula:
          openBcScheme === 'radiatetan'
            ? String.raw`+2\bar{H}^{n-1}\frac{2\Delta t}{${dPerp}}\sqrt{g\bar{H}^{n-1}}`
            : '0',
        active: openBcScheme === 'radiatetan',
        maskFactor:
          openBcScheme === 'radiatetan' ? 'radiatetan active' : 'Frozen unless radiatetan enabled',
        explanation:
          openBcScheme === 'radiatetan'
            ? 'Supplies cross-boundary gradient (u_bnd - u_int) for tangential GWE radiation.'
            : 'Not used unless tangential radiation (radiatetan) is enabled on this open side.',
      },
      {
        id: `tan-h-left`,
        grid: 'T',
        dx: h0x,
        dy: h0y,
        symbol: 'H',
        indexLabel: '(i, j)',
        timeLevel: 'n+1',
        role: 'Refreshed Strip Depth H_new',
        sign: 1,
        weightFormula: String.raw`H^{n+1}`,
        active: true,
        explanation: 'Freshly updated H_new from radiatelevel enters the denominator of radiatetan.',
      },
      {
        id: `tan-h-right`,
        grid: 'T',
        dx: h1x,
        dy: h1y,
        symbol: 'H',
        indexLabel: isU ? '(i+1, j)' : '(i, j+1)',
        timeLevel: 'n+1',
        role: 'Adjacent Strip Depth H_new',
        sign: 1,
        weightFormula: String.raw`H^{n+1}`,
        active: true,
        explanation: 'Paired with H(i,j) to form 2*H_bar^{n+1} in the radiatetan denominator.',
      },
    );

    arrows.push({
      id: `arrow-tan-rad`,
      fromDx: intX,
      fromDy: intY,
      toDx: outX,
      toDy: outY,
      label:
        openBcScheme === 'radiatetan'
          ? `radiatetan (${tanEdge[0]})`
          : openBcScheme === 'sponge'
            ? `Sponge (${tanEdge[0]})`
            : `Tangential (${tanEdge[0]})`,
      active: true,
      kind: 'radiation',
    });

    const latexFormula =
      openBcScheme === 'sponge'
        ? String.raw`${sym}^{n+1}_{\text{${tanEdge}}} \leftarrow \left(1 - \lambda(k)\right){${sym}}^{\ast}_{\text{${tanEdge}}} + \lambda(k)\,{${sym}}_{\text{ref}}`
        : openBcScheme === 'radiatetan'
          ? String.raw`${sym}^{n+1}_{\text{${tanEdge}}} = ${maskSym}\,\frac{${sym}^{n-1}_{\text{${tanEdge}}}\left(H^{n-1}_L + H^{n-1}_R\right) - \left(H^{n-1}_L + H^{n-1}_R\right)\frac{2\Delta t}{${dPerp}}\sqrt{g\frac{H^{n-1}_L + H^{n-1}_R}{2}}\left(${sym}^{n-1}_{\text{${tanEdge}}} - ${sym}^{n-1}_{\text{int}}\right)}{H^{n+1}_L + H^{n+1}_R}`
          : String.raw`${sym}^{n+1}_{\text{${tanEdge}}} = ${sym}^{0}_{\text{${tanEdge}}} \quad\text{(tangential along ${decoded.shortLabel}; enable }\texttt{radiatetan}\text{ to radiate)}`;

    const pseudocode = [
      `// ${isU ? 'Pass 1 (South/North)' : 'Pass 2 (West/East)'} — ${sym} is TANGENTIAL to open ${decoded.shortLabel} strip`,
      openBcScheme === 'radiatetan'
        ? `${sym}_new[tan] = mask_${sym} * (${sym}_old*(H_old_L+H_old_R) - (H_old_L+H_old_R)*(2*dt/${isU ? 'dy' : 'dx'})*sqrt(g*0.5*(H_old_L+H_old_R))*(${sym}_old - ${sym}_old_int)) / (H_new_L+H_new_R);`
        : openBcScheme === 'sponge'
          ? `${sym}_new[tan] = (1 - lambda(k)) * ${sym}_new[tan];`
          : `// ${openBcScheme} acts on normal component (${crossSym}); tangential ${sym} stays unchanged unless radiatetan=1`,
    ].join('\n');

    return {
      query,
      title: `${isU ? 'Zonal (u)' : 'Meridional (v)'} Momentum — Tangential Open ${decoded.shortLabel} (${openBcScheme})`,
      topologySummary: `${sym} is tangential to open ${decoded.shortLabel} (${decoded.shapeClass}) · ${isU ? 'Pass 1 (S/N)' : 'Pass 2 (W/E)'}`,
      targetNode,
      contributors,
      arrows,
      boundarySegments,
      latexFormula,
      pseudocode,
      secretRecipeNote:
        openBcScheme === 'radiatetan'
          ? 'Both numerator terms use the old face depth. At constant depth the tangential disturbance radiates at sqrt(gH).'
          : `Along open ${decoded.shortLabel}, ${crossSym} is the normal velocity updated by ${openBcScheme} while ${sym} lies tangentially on the boundary strip.`,
      lexiconIds: dedupeStrings(lexiconIds),
    };
  }

  // --------------------------------------------------------------------------
  // INNER, CLOSED (1..15 × noslip/freeslip), AND DRY-WET (1..15) MOMENTUM
  // --------------------------------------------------------------------------
  const normalBlockedPos = topology === 'closed' && posNormal;
  const normalBlockedNeg = topology === 'closed' && negNormal;
  const tanClosedPos = topology === 'closed' && posTan;
  const tanClosedNeg = topology === 'closed' && negTan;
  const isDryPos = topology === 'dry_wet' && posNormal;
  const isDryNeg = topology === 'dry_wet' && negNormal;

  if (topology === 'closed') lexiconIds.push('bc-closed-noslip-freeslip');
  if (topology === 'dry_wet') lexiconIds.push('algo-wetting-drying', 'var-d');

  // Target face itself on normal wall (closed East for u, closed North for v)
  const targetFaceZeroed = normalBlockedPos;

  // Previous time level u_old at target face
  contributors.push({
    id: `${sym}-old-target`,
    grid: gridKind,
    dx: tx,
    dy: ty,
    symbol: sym,
    indexLabel: targetIdxLabel,
    timeLevel: 'n-1',
    role: targetFaceZeroed ? 'Zeroed Normal Wall Face (mask = 0)' : 'Leapfrog Previous Velocity',
    sign: targetFaceZeroed ? 0 : 1,
    weightFormula: targetFaceZeroed ? '0' : String.raw`\frac{H^{n-1}_L + H^{n-1}_R}{H^{n+1}_L + H^{n+1}_R}`,
    active: !targetFaceZeroed,
    maskFactor: targetFaceZeroed
      ? `${maskSym} = 0 (closed normal wall)`
      : isDryPos
        ? `wet_${sym} (dry-wet flood gate)`
        : `${maskSym} = 1`,
    explanation: targetFaceZeroed
      ? `Target face lies directly on the closed ${isU ? 'East' : 'North'} wall: ${maskSym} = 0 enforces zero normal flux identically.`
      : isDryPos
        ? `Target face borders a dry neighbor cell: wet_${sym} blocks draining from dry cell and allows flooding iff η_wet > -d_dry + H_dry.`
        : 'Asselin-filtered velocity at level n-1 weighted by unfiltered (H_old_L + H_old_R).',
  });

  const includePG = subTerm === 'full' || subTerm === 'pressure_gradient';
  const includeAdv = subTerm === 'full' || subTerm === 'advection';
  const includeVisc = subTerm === 'full' || subTerm === 'viscosity';
  const includeCor = subTerm === 'full' || subTerm === 'coriolis';
  const includeForc = subTerm === 'full' || subTerm === 'forcings';

  const formulaParts: string[] = [];

  // --- Pressure Gradient ---
  if (includePG) {
    const [hlx, hly] = toXY(0, 0);
    const [hrx, hry] = toXY(1, 0);
    contributors.push(
      {
        id: `pg-eta-left`,
        grid: 'T',
        dx: hlx,
        dy: hly,
        symbol: 'η',
        indexLabel: '(i, j)',
        timeLevel: 'n',
        role: 'Pressure Gradient (Left/South T-cell)',
        sign: targetFaceZeroed ? 0 : 1,
        weightFormula: targetFaceZeroed ? '0' : String.raw`+g\frac{\bar{H}^n}{${dParallel}}`,
        active: !targetFaceZeroed,
        explanation: 'Center T-cell elevation driving hydrostatic pressure gradient across the target face.',
      },
      {
        id: `pg-eta-right`,
        grid: 'T',
        dx: hrx,
        dy: hry,
        symbol: 'η',
        indexLabel: isU ? '(i+1, j)' : '(i, j+1)',
        timeLevel: 'n',
        role: targetFaceZeroed
          ? 'Land T-Cell (Blocked PG)'
          : isDryPos
            ? 'Dry Neighbor T-Cell (Gated PG)'
            : 'Pressure Gradient (Right/North T-cell)',
        sign: targetFaceZeroed ? 0 : -1,
        weightFormula: targetFaceZeroed ? '0' : String.raw`-g\frac{\bar{H}^n}{${dParallel}}`,
        active: !targetFaceZeroed,
        maskFactor: targetFaceZeroed
          ? 'land (d = -99)'
          : isDryPos
            ? 'H ≤ H_dry (flood-gated)'
            : 'm_T = 1',
        explanation: targetFaceZeroed
          ? 'Adjacent cell is land; pressure gradient across wall is masked out.'
          : isDryPos
            ? 'Dry cell: pressure gradient drives flooding only if η(i,j) exceeds dry bed elevation -d_dry + H_dry.'
            : 'Adjacent T-cell elevation paired with η(i,j) to form -g*H_bar*∂η/∂n.',
      },
    );

    arrows.push({
      id: `arrow-pg`,
      fromDx: hrx,
      fromDy: hry,
      toDx: hlx,
      toDy: hly,
      label: targetFaceZeroed ? 'PG = 0 (wall)' : isDryPos ? 'Gated PG' : `-gH ∂η/∂${isU ? 'x' : 'y'}`,
      active: !targetFaceZeroed,
      kind: 'gradient',
    });

    if (!targetFaceZeroed) {
      formulaParts.push(
        String.raw`-g\bar{H}^n\frac{\eta^n_{${isU ? 'i+1,j' : 'i,j+1'}} - \eta^n_{i,j}}{${dParallel}}`,
      );
    }
  }

  // --- Advection & Viscosity neighbors (along-stream & cross-stream tangential masks!) ---
  if (includeAdv || includeVisc) {
    if (includeAdv) lexiconIds.push('algo-flux-advection');
    if (includeVisc) lexiconIds.push('algo-viscosity-hold', 'var-nu', 'recipe-hold-unfiltered');

    // Along-stream neighbors: (-0.5, 0) [West/South] and (+1.5, 0) [East/North]
    const [negAx, negAy] = toXY(-0.5, 0);
    const [posAx, posAy] = toXY(1.5, 0);
    const negAlongActive = !targetFaceZeroed && !normalBlockedNeg;
    const posAlongActive = !targetFaceZeroed;

    contributors.push(
      {
        id: `along-neg-vel`,
        grid: gridKind,
        dx: negAx,
        dy: negAy,
        symbol: sym,
        indexLabel: isU ? '(i-½, j)' : '(i, j-½)',
        timeLevel: includeVisc && !includeAdv ? 'n-1' : 'n',
        role: normalBlockedNeg
          ? `Closed ${isU ? 'West' : 'South'} Wall Neighbor (mask = 0)`
          : isDryNeg
            ? `Dry-Wet ${isU ? 'West' : 'South'} Neighbor`
            : `Along-Stream ${isU ? 'West' : 'South'} Velocity`,
        sign: negAlongActive ? 1 : 0,
        weightFormula: negAlongActive
          ? includeVisc && !includeAdv
            ? String.raw`\frac{\nu H^{n-1}_{i,j}}{${dParallel}^2}`
            : String.raw`\text{Adv/Visc}_-`
          : '0',
        active: negAlongActive,
        maskFactor: normalBlockedNeg
          ? `${maskSym} = 0 (closed wall)`
          : `${maskSym} = 1`,
        explanation: normalBlockedNeg
          ? `Closed ${isU ? 'West' : 'South'} wall zeroes ${maskSym} at this neighbor face, eliminating its along-stream advection and viscous terms.`
          : 'Upstream/downstream velocity neighbor along the primary flow axis.',
      },
      {
        id: `along-pos-vel`,
        grid: gridKind,
        dx: posAx,
        dy: posAy,
        symbol: sym,
        indexLabel: isU ? '(i+3/2, j)' : '(i, j+3/2)',
        timeLevel: includeVisc && !includeAdv ? 'n-1' : 'n',
        role: `Along-Stream ${isU ? 'East' : 'North'} Velocity`,
        sign: posAlongActive ? 1 : 0,
        weightFormula: posAlongActive
          ? includeVisc && !includeAdv
            ? String.raw`\frac{\nu H^{n-1}_{${isU ? 'i+1,j' : 'i,j+1'}}}{${dParallel}^2}`
            : String.raw`\text{Adv/Visc}_+`
          : '0',
        active: posAlongActive,
        maskFactor: posAlongActive ? `${maskSym} = 1` : `${maskSym} = 0`,
        explanation: 'Downstream velocity neighbor along the primary flow axis.',
      },
    );

    // Cross-stream (tangential) neighbors: (+0.5, +1) and (+0.5, -1)
    // THIS IS WHERE NO-SLIP vs FREE-SLIP DIFFERS EXPLICITLY!
    const [tanPosX, tanPosY] = toXY(0.5, 1);
    const [tanNegX, tanNegY] = toXY(0.5, -1);

    const tanPosMaskActive = !targetFaceZeroed && !(tanClosedPos && wallSlip === 'noslip');
    const tanNegMaskActive = !targetFaceZeroed && !(tanClosedNeg && wallSlip === 'noslip');

    const tanPosLabel = isU ? '(i+½, j+1)' : '(i+1, j+½)';
    const tanNegLabel = isU ? '(i+½, j-1)' : '(i-1, j+½)';
    const tanPosDir = isU ? 'North' : 'East';
    const tanNegDir = isU ? 'South' : 'West';

    contributors.push(
      {
        id: `tan-pos-vel`,
        grid: gridKind,
        dx: tanPosX,
        dy: tanPosY,
        symbol: sym,
        indexLabel: tanPosLabel,
        timeLevel: includeVisc && !includeAdv ? 'n-1' : 'n',
        role: tanClosedPos
          ? wallSlip === 'noslip'
            ? `No-Slip ${tanPosDir} Tangential Neighbor (mask = 0)`
            : `Free-Slip ${tanPosDir} Tangential Neighbor (mask = 1)`
          : `Cross-Stream ${tanPosDir} Velocity`,
        sign: tanPosMaskActive ? 1 : 0,
        weightFormula:
          tanClosedPos && wallSlip === 'noslip'
            ? '0'
            : tanClosedPos && wallSlip === 'freeslip'
              ? String.raw`\partial ${sym}/\partial n = 0`
              : includeVisc && !includeAdv
                ? String.raw`\frac{\nu H^{n-1}_{\text{unavg}}}{${dPerp}^2}`
                : String.raw`\text{Cross-Flux}_+`,
        active: tanPosMaskActive,
        maskFactor: tanClosedPos
          ? wallSlip === 'noslip'
            ? `${maskSym} = 0 (no-slip tangential zeroed)`
            : `${maskSym} = 1 (free-slip preserved)`
          : `${maskSym} = 1`,
        explanation: tanClosedPos
          ? wallSlip === 'noslip'
            ? `No-slip ${tanPosDir} wall zeroes tangential neighbor mask (${maskSym} = 0), eliminating cross-stream neighbor flux and enforcing zero tangential slip.`
            : `Free-slip ${tanPosDir} wall preserves tangential face mask (${maskSym} = 1) with symmetric zero-shear mirror ∂${sym}/∂n = 0.`
          : `Cross-stream neighbor contributing to tangential momentum advection and un-averaged H_old viscosity.`,
      },
      {
        id: `tan-neg-vel`,
        grid: gridKind,
        dx: tanNegX,
        dy: tanNegY,
        symbol: sym,
        indexLabel: tanNegLabel,
        timeLevel: includeVisc && !includeAdv ? 'n-1' : 'n',
        role: tanClosedNeg
          ? wallSlip === 'noslip'
            ? `No-Slip ${tanNegDir} Tangential Neighbor (mask = 0)`
            : `Free-Slip ${tanNegDir} Tangential Neighbor (mask = 1)`
          : `Cross-Stream ${tanNegDir} Velocity`,
        sign: tanNegMaskActive ? 1 : 0,
        weightFormula:
          tanClosedNeg && wallSlip === 'noslip'
            ? '0'
            : tanClosedNeg && wallSlip === 'freeslip'
              ? String.raw`\partial ${sym}/\partial n = 0`
              : includeVisc && !includeAdv
                ? String.raw`\frac{\nu H^{n-1}_{\text{unavg}}}{${dPerp}^2}`
                : String.raw`\text{Cross-Flux}_-`,
        active: tanNegMaskActive,
        maskFactor: tanClosedNeg
          ? wallSlip === 'noslip'
            ? `${maskSym} = 0 (no-slip tangential zeroed)`
            : `${maskSym} = 1 (free-slip preserved)`
          : `${maskSym} = 1`,
        explanation: tanClosedNeg
          ? wallSlip === 'noslip'
            ? `No-slip ${tanNegDir} wall zeroes tangential neighbor mask (${maskSym} = 0), eliminating cross-stream neighbor flux and enforcing zero tangential slip.`
            : `Free-slip ${tanNegDir} wall preserves tangential face mask (${maskSym} = 1) with symmetric zero-shear mirror ∂${sym}/∂n = 0.`
          : `Cross-stream neighbor contributing to tangential momentum advection and un-averaged H_old viscosity.`,
      },
    );

    arrows.push(
      {
        id: `arrow-along-neg`,
        fromDx: negAx,
        fromDy: negAy,
        toDx: tx,
        toDy: ty,
        label: negAlongActive ? (includeVisc && !includeAdv ? 'Visc_∥' : 'Flux_∥') : '0 (wall)',
        active: negAlongActive,
        kind: includeVisc && !includeAdv ? 'diffusion' : 'flux',
      },
      {
        id: `arrow-tan-pos`,
        fromDx: tanPosX,
        fromDy: tanPosY,
        toDx: tx,
        toDy: ty,
        label:
          tanClosedPos && wallSlip === 'noslip'
            ? '0 (no-slip)'
            : tanClosedPos && wallSlip === 'freeslip'
              ? 'Free-slip'
              : includeVisc && !includeAdv
                ? 'Visc_⊥ (H_old)'
                : 'Flux_⊥',
        active: tanPosMaskActive,
        kind: includeVisc && !includeAdv ? 'diffusion' : 'flux',
      },
      {
        id: `arrow-tan-neg`,
        fromDx: tanNegX,
        fromDy: tanNegY,
        toDx: tx,
        toDy: ty,
        label:
          tanClosedNeg && wallSlip === 'noslip'
            ? '0 (no-slip)'
            : tanClosedNeg && wallSlip === 'freeslip'
              ? 'Free-slip'
              : includeVisc && !includeAdv
                ? 'Visc_⊥ (H_old)'
                : 'Flux_⊥',
        active: tanNegMaskActive,
        kind: includeVisc && !includeAdv ? 'diffusion' : 'flux',
      },
    );

    if (!targetFaceZeroed) {
      if (includeAdv) {
        const negFactor = normalBlockedNeg ? '0' : String.raw`${maskSym}^-`;
        const tanP = tanClosedPos && wallSlip === 'noslip' ? '0' : String.raw`${maskSym}^{\perp+}`;
        const tanN = tanClosedNeg && wallSlip === 'noslip' ? '0' : String.raw`${maskSym}^{\perp-}`;
        formulaParts.push(
          String.raw`-\frac{1}{4${dParallel}}\!\left(${maskSym}^+\bar{F}_+ - ${negFactor}\bar{F}_-\right) - \frac{1}{16${dPerp}}\!\left(${tanP}\bar{G}_+ - ${tanN}\bar{G}_-\right)`,
        );
      }
      if (includeVisc) {
        const tanViscP =
          tanClosedPos && wallSlip === 'noslip'
            ? '0'
            : tanClosedPos && wallSlip === 'freeslip'
              ? String.raw`0_{\text{free-slip}}`
              : String.raw`H^{n-1}_{\text{unavg}}\Delta_+ ${sym}^{n-1}`;
        const tanViscN =
          tanClosedNeg && wallSlip === 'noslip'
            ? '0'
            : tanClosedNeg && wallSlip === 'freeslip'
              ? String.raw`0_{\text{free-slip}}`
              : String.raw`H^{n-1}_{\text{unavg}}\Delta_- ${sym}^{n-1}`;
        formulaParts.push(
          String.raw`+\frac{\nu}{${dParallel}^2}\Delta_{\parallel}\!\left(H^{n-1}\Delta_{\parallel}${sym}^{n-1}\right) + \frac{\nu}{${dPerp}^2}\!\left(${tanViscP} - ${tanViscN}\right)`,
        );
      }
    }
  }

  // --- Coriolis (4-point unmasked average) ---
  if (includeCor) {
    lexiconIds.push('algo-coriolis-4pt', 'var-f-beta', 'eq-geostrophic');
    const corOffsets: Array<{ along: number; across: number; id: string; idx: string; wallBlocked: boolean }> = [
      {
        along: 0,
        across: 0.5,
        id: 'cor-1',
        idx: isU ? '(i, j+½)' : '(i+½, j)',
        wallBlocked: tanClosedPos,
      },
      {
        along: 0,
        across: -0.5,
        id: 'cor-2',
        idx: isU ? '(i, j-½)' : '(i-½, j)',
        wallBlocked: tanClosedNeg,
      },
      {
        along: 1,
        across: 0.5,
        id: 'cor-3',
        idx: isU ? '(i+1, j+½)' : '(i+½, j+1)',
        wallBlocked: tanClosedPos || normalBlockedPos,
      },
      {
        along: 1,
        across: -0.5,
        id: 'cor-4',
        idx: isU ? '(i+1, j-½)' : '(i-½, j+1)',
        wallBlocked: tanClosedNeg || normalBlockedPos,
      },
    ];

    for (const c of corOffsets) {
      const [cx, cy] = toXY(c.along, c.across);
      const active = !targetFaceZeroed && !c.wallBlocked;
      contributors.push({
        id: c.id,
        grid: crossGridKind,
        dx: cx,
        dy: cy,
        symbol: crossSym,
        indexLabel: c.idx,
        timeLevel: 'n',
        role: active ? '4-Point Coriolis Contributor' : 'Zeroed Cross-Face (Coriolis)',
        sign: active ? (isU ? 1 : -1) : 0,
        weightFormula: active ? String.raw`${corSign}\frac{1}{4}f\bar{H}^n` : '0',
        active,
        maskFactor: active ? 'Unmasked 1/4 denominator' : 'Face = 0 on wall',
        explanation:
          'MATLAB fouraverage_u uses an UNMASKED arithmetic mean (always divides by 4; wall faces simply hold 0).',
      });
      if (subTerm === 'coriolis' || c.id === 'cor-1' || c.id === 'cor-2') {
        arrows.push({
          id: `arrow-${c.id}`,
          fromDx: cx,
          fromDy: cy,
          toDx: tx,
          toDy: ty,
          label: `${corSign}¼ fH${crossSym}`,
          active,
          kind: 'coriolis',
        });
      }
    }

    if (!targetFaceZeroed) {
      formulaParts.push(String.raw`${corSign} f\bar{H}^n\,\overline{${crossSym}}^{4\mathrm{pt}}`);
    }
  }

  // --- Forcings (Wind + Bottom Stress + Non-Reversal Limiter) ---
  if (includeForc) {
    lexiconIds.push('var-wind-stress', 'var-bottom-stress', 'algo-bottom-limiter');
    const [wx, wy] = toXY(0.5, 0.5);
    contributors.push({
      id: `forcing-stress`,
      grid: gridKind,
      dx: tx,
      dy: ty,
      symbol: 'τ',
      indexLabel: targetIdxLabel,
      timeLevel: 'n-1',
      role: 'Wind Stress (+) & Log-Law Bottom Drag (-)',
      sign: targetFaceZeroed ? 0 : 1,
      weightFormula: targetFaceZeroed
        ? '0'
        : String.raw`\frac{\tau_{w,${isU ? 'x' : 'y'}} - \tau_{b,${isU ? 'x' : 'y'}}}{\rho_0}`,
      active: !targetFaceZeroed,
      maskFactor: targetFaceZeroed ? `${maskSym} = 0` : 'Non-reversal limiter active',
      explanation:
        'Piecewise wind stress C_a(W) and n-1 log-law bottom stress C_D(H_old) guarded by SHEL non-reversal limiter.',
    });
    if (subTerm === 'forcings') {
      arrows.push({
        id: 'arrow-forcing',
        fromDx: wx,
        fromDy: wy,
        toDx: tx,
        toDy: ty,
        label: 'τ_w - τ_b',
        active: !targetFaceZeroed,
        kind: 'flux',
      });
    }
    if (!targetFaceZeroed) {
      formulaParts.push(String.raw`+ \frac{\tau_{w,${isU ? 'x' : 'y'}} - \tau_{b,${isU ? 'x' : 'y'}}(H^{n-1}, ${sym}^{n-1})}{\rho_0}`);
    }
  }

  // Build final LaTeX formula
  let latexFormula: string;
  if (targetFaceZeroed) {
    latexFormula = String.raw`${sym}^{n+1}_{${toLatexIndex(targetIdxLabel)}} = 0 \qquad \left(${maskSym} = 0\text{ on closed ${isU ? 'East' : 'North'} wall; } ${wallSlip === 'noslip' ? 'no-slip' : 'free-slip'}\right)`;
  } else if (subTerm === 'full') {
    const rhsBody = formulaParts.join(' ');
    const gatePrefix = topology === 'dry_wet' ? String.raw`\mathrm{wet}_{${sym}}\,` : '';
    latexFormula = String.raw`${sym}^{n+1}_{${toLatexIndex(targetIdxLabel)}} = ${gatePrefix}${maskSym}\,\frac{${sym}^{n-1}(H^{n-1}_L+H^{n-1}_R) + 4\Delta t\,\mathrm{RHS}_{${sym}}}{H^{n+1}_L + H^{n+1}_R}, \quad \mathrm{RHS}_{${sym}} = ${rhsBody}`;
  } else {
    latexFormula = String.raw`\mathrm{RHS}_{${sym}}^{(\text{${subTerm.replace('_', '\\;')}})} = ${maskSym}\!\left(${formulaParts.join(' ') || '0'}\right)`;
  }

  const pseudocode = [
    `// ${isU ? 'ComputeSpaceU_CS' : 'ComputeSpaceU_CS (transposed for v)'} — ${topology} [${decoded.shortLabel}] (${subTerm})`,
    targetFaceZeroed
      ? `mask_${sym}[target] = 0.0;  // closed normal wall => ${sym}_new = 0`
      : `// Active ${sym}-face at ${targetIdxLabel}; tangential walls (${wallSlip}): pos=${tanClosedPos ? (wallSlip === 'noslip' ? '0' : '1 (free-slip)') : '1'}, neg=${tanClosedNeg ? (wallSlip === 'noslip' ? '0' : '1 (free-slip)') : '1'}`,
    includePG ? `PG_${sym} = -g * 0.5*(H_L + H_R) * (eta_R - eta_L) / ${isU ? 'dx' : 'dy'};` : '',
    includeAdv ? `Adv_${sym} = flux_advection_${sym}(u, v, H, mask_${sym});` : '',
    includeVisc ? `Visc_${sym} = conservative_laplacian_${sym}(${sym}_old, H_old_unaveraged, nu, mask_${sym});` : '',
    includeCor ? `Cor_${sym} = ${corSign}f_${sym} * 0.5*(H_L + H_R) * fouraverage(${crossSym});  // unmasked / 4` : '',
    includeForc ? `RHS_${sym} = nonreversing_bottom_limiter(RHS_${sym}, bottomstress_loglaw(${sym}_old, H_old)) + mask_${sym} * tau_wind;` : '',
    targetFaceZeroed
      ? `${sym}_new[target] = 0.0;`
      : `${sym}_new[target] = ${topology === 'dry_wet' ? `wet_${sym} * ` : ''}mask_${sym} * (${sym}_old*(H_old_L+H_old_R) + 4*dt*RHS_${sym}) / (H_new_L+H_new_R);`,
  ]
    .filter(Boolean)
    .join('\n');

  const slipDesc =
    topology === 'closed'
      ? wallSlip === 'noslip'
        ? 'No-Slip (tangential neighbor masks zeroed)'
        : 'Free-Slip (tangential neighbor masks kept, ∂u_t/∂n = 0)'
      : topology === 'dry_wet'
        ? 'Dry/Wet face gating + thin-film drag ramp'
        : 'Unbounded interior C-grid face';

  return {
    query,
    title: `${isU ? 'Zonal (u)' : 'Meridional (v)'} Momentum — ${topology === 'inner' ? 'Interior' : `${topology === 'closed' ? 'Closed' : 'Dry/Wet'} ${decoded.shortLabel}`} (${subTerm.replace('_', ' ')})`,
    topologySummary: `${decoded.shapeClass} · ${slipDesc}`,
    targetNode,
    contributors,
    arrows,
    boundarySegments,
    latexFormula,
    pseudocode,
    secretRecipeNote:
      topology === 'closed'
        ? wallSlip === 'noslip'
          ? `Closed No-Slip: normal wall faces have ${maskSym}=0 AND tangential neighbor masks adjacent to ${isU ? 'N/S' : 'E/W'} walls are zeroed (${maskSym}=0), eliminating tangential flux and generating coastal shear vorticity.`
          : `Closed Free-Slip: normal wall faces have ${maskSym}=0, while tangential masks parallel to ${isU ? 'N/S' : 'E/W'} walls stay active (${maskSym}=1) with zero normal velocity gradient.`
        : includeVisc
          ? 'SHEL Viscosity Detail: ComputeSpaceU_CS evaluates ν∇·(H_old∇u_old) at level n-1 using UN-AVERAGED H_old in cross-stream fluxes (and H_old is cycled unfiltered!).'
          : 'Factor-of-4 cancellation: Leapfrog passes dt_arg = 2*dt into ComputeTimeU_FT, giving 4*dt*RHS to cancel (H_L + H_R) = 2*H_bar.',
    lexiconIds: dedupeStrings(lexiconIds),
  };
}

// ============================================================================
// 4. PASSIVE TRACER STENCIL BUILDER
// ============================================================================
function buildTracerStencil(query: StencilQuery, decoded: DecodedBoundaryMask): EvaluatedStencil {
  const { topology, subTerm, wallSlip, openBcScheme } = query;
  const boundarySegments = buildBoundarySegments(decoded, topology, wallSlip, openBcScheme);

  const targetNode: StencilNodeRef = {
    id: 'target-tracer-center',
    grid: 'T',
    dx: 0,
    dy: 0,
    symbol: 'C',
    indexLabel: '(i, j)',
    timeLevel: 'n+1',
  };

  const contributors: StencilContributor[] = [];
  const arrows: StencilArrow[] = [];
  const lexiconIds = ['eq-tracer', 'var-tracer', 'var-k-diff', 'algo-tracer-upwind', 'algo-cgrid'];
  if (topology === 'closed') lexiconIds.push('bc-closed-noslip-freeslip');
  if (topology === 'dry_wet') lexiconIds.push('algo-wetting-drying');
  if (topology === 'open' && openBcScheme === 'sponge') lexiconIds.push('obc-sponge');

  const includeAdv = subTerm === 'full' || subTerm === 'upwind_advection' || subTerm === 'adaptive_dt';
  const includeDiff = subTerm === 'full' || subTerm === 'diffusion' || subTerm === 'adaptive_dt';

  contributors.push({
    id: 'tracer-self-n',
    grid: 'T',
    dx: 0,
    dy: 0,
    symbol: 'C',
    indexLabel: '(i, j)',
    timeLevel: 'n',
    role: 'Current Tracer Concentration',
    sign: 1,
    weightFormula: String.raw`\frac{H^n_{i,j}}{H^{n+1}_{i,j}}`,
    active: true,
    maskFactor: 'm_{i,j} = 1',
    explanation:
      'Forward-in-time conservative tracer update multiplies C^n by H^n before adding dttr*RHS_C and dividing by H^{n+1}.',
  });

  const dirs: Array<{
    edge: BoundaryEdge;
    inMask: boolean;
    faceGrid: 'U' | 'V';
    faceDx: number;
    faceDy: number;
    nbrDx: number;
    nbrDy: number;
    velSym: string;
    faceIdx: string;
    nbrIdx: string;
  }> = [
    {
      edge: 'east',
      inMask: topology !== 'inner' && decoded.east,
      faceGrid: 'U',
      faceDx: 0.5,
      faceDy: 0,
      nbrDx: 1,
      nbrDy: 0,
      velSym: 'u_a',
      faceIdx: '(i+½, j)',
      nbrIdx: '(i+1, j)',
    },
    {
      edge: 'west',
      inMask: topology !== 'inner' && decoded.west,
      faceGrid: 'U',
      faceDx: -0.5,
      faceDy: 0,
      nbrDx: -1,
      nbrDy: 0,
      velSym: 'u_a',
      faceIdx: '(i-½, j)',
      nbrIdx: '(i-1, j)',
    },
    {
      edge: 'north',
      inMask: topology !== 'inner' && decoded.north,
      faceGrid: 'V',
      faceDx: 0,
      faceDy: 0.5,
      nbrDx: 0,
      nbrDy: 1,
      velSym: 'v_a',
      faceIdx: '(i, j+½)',
      nbrIdx: '(i, j+1)',
    },
    {
      edge: 'south',
      inMask: topology !== 'inner' && decoded.south,
      faceGrid: 'V',
      faceDx: 0,
      faceDy: -0.5,
      nbrDx: 0,
      nbrDy: -1,
      velSym: 'v_a',
      faceIdx: '(i, j-½)',
      nbrIdx: '(i, j-1)',
    },
  ];

  const activeFaceLabels: string[] = [];

  for (const d of dirs) {
    const isClosed = topology === 'closed' && d.inMask;
    const isOpen = topology === 'open' && d.inMask;
    const isDry = topology === 'dry_wet' && d.inMask;

    contributors.push({
      id: `tr-vel-${d.edge}`,
      grid: d.faceGrid,
      dx: d.faceDx,
      dy: d.faceDy,
      symbol: d.velSym,
      indexLabel: d.faceIdx,
      timeLevel: 'avg',
      role: isClosed
        ? `Closed ${d.edge.toUpperCase()} Wall (Zero Tracer Flux)`
        : isOpen
          ? `Open ${d.edge.toUpperCase()} Face (${openBcScheme === 'neumann' ? 'nullgrad' : 'Dirichlet C_ext=0 inflow'})`
          : isDry
            ? `Dry-Wet Gated ${d.edge.toUpperCase()} Face`
            : `Running-Avg Velocity ${d.velSym} (${d.edge.toUpperCase()})`,
      sign: isClosed ? 0 : d.edge === 'east' || d.edge === 'north' ? -1 : 1,
      weightFormula: isClosed
        ? '0'
        : includeAdv
          ? String.raw`\frac{|${d.velSym}|\pm ${d.velSym}}{2}`
          : String.raw`\frac{K\bar{H}}{\Delta^2}`,
      active: !isClosed,
      maskFactor: isClosed
        ? `mask_${d.faceGrid.toLowerCase()} = 0`
        : isDry
          ? 'wet_face gated'
          : isOpen
            ? 'H_m = H_bnd (zero depth grad)'
            : `mask_${d.faceGrid.toLowerCase()} = 1`,
      explanation: isClosed
        ? `Impermeable ${d.edge.toUpperCase()} wall sets face mask = 0, blocking both advective and diffusive tracer flux.`
        : isOpen
          ? openBcScheme === 'neumann'
            ? 'Zero-gradient open tracer face (nullgrad=true): TrDif = 0 and inflow copies interior C.'
            : 'Canonical SHEL ComputeSpaceT_UP_U (nullgrad=false): Dirichlet C_ext = 0 on inflow, advective interior C on outflow, H_m = H_bnd.'
          : isDry
            ? 'Tracer flux only crosses onto dry neighbor when water floods across the gated face.'
            : 'Time-averaged velocity accumulator (u_a, v_a) over the adaptive tracer interval dttr.',
    });

    contributors.push({
      id: `tr-nbr-${d.edge}`,
      grid: 'T',
      dx: d.nbrDx,
      dy: d.nbrDy,
      symbol: isOpen && openBcScheme !== 'neumann' ? '0' : 'C',
      indexLabel: isOpen ? 'ext' : d.nbrIdx,
      timeLevel: 'n',
      role: isClosed
        ? `Land Neighbor (${d.edge.toUpperCase()})`
        : isOpen
          ? openBcScheme === 'neumann'
            ? `Zero-Grad Open Ghost (${d.edge.toUpperCase()})`
            : `Dirichlet External C_ext = 0 (${d.edge.toUpperCase()})`
          : isDry
            ? `Dry Cell (${d.edge.toUpperCase()})`
            : `Neighbor Tracer (${d.edge.toUpperCase()})`,
      sign: isClosed ? 0 : 1,
      weightFormula: isClosed
        ? '0'
        : isOpen && openBcScheme !== 'neumann'
          ? 'C_{\\mathrm{ext}}=0'
          : includeAdv && includeDiff
            ? String.raw`u^{\pm} + \frac{K}{\Delta}`
            : includeDiff
              ? String.raw`\frac{K}{\Delta}`
              : String.raw`u^{\pm}`,
      active: !isClosed && !(isOpen && openBcScheme !== 'neumann'),
      explanation: isClosed
        ? 'Land cell has no tracer exchange.'
        : isOpen
          ? 'External boundary state (0 for default Dirichlet inflow, or C_bnd for Neumann zero-gradient).'
          : 'Neighbor T-cell participating in upwind advection and centered diffusion.',
    });

    const isOutward = d.edge === 'east' || d.edge === 'north';
    arrows.push({
      id: `arrow-tr-${d.edge}`,
      fromDx: isOutward ? 0.15 * d.nbrDx : 0.85 * d.nbrDx,
      fromDy: isOutward ? 0.15 * d.nbrDy : 0.85 * d.nbrDy,
      toDx: isOutward ? 0.85 * d.nbrDx : 0.15 * d.nbrDx,
      toDy: isOutward ? 0.85 * d.nbrDy : 0.15 * d.nbrDy,
      label: isClosed
        ? '0 (wall)'
        : isOpen
          ? openBcScheme === 'sponge'
            ? 'Sponge C'
            : openBcScheme === 'neumann'
              ? '∂C/∂n = 0'
              : 'Upwind (C_ext=0)'
          : isDry
            ? 'Flood gate'
            : includeDiff && !includeAdv
              ? 'K H ∇C'
              : 'Upwind + Diff',
      active: !isClosed,
      kind: isOpen ? 'radiation' : includeDiff && !includeAdv ? 'diffusion' : 'flux',
    });

    if (!isClosed) activeFaceLabels.push(d.edge[0].toUpperCase());
  }

  let latexFormula: string;
  if (subTerm === 'adaptive_dt') {
    latexFormula = String.raw`\Delta t_{\mathrm{tr}} = \min\!\left(\max\!\left(\left\lfloor\left|\frac{H^n C^n}{\min(\mathrm{RHS}_C)\,\Delta t}\right|\right\rfloor, 1\right), 1000\right)\Delta t,\qquad C^{n+1}_{i,j} = m_{i,j}\,\frac{H^n_{i,j}C^n_{i,j} + \Delta t_{\mathrm{tr}}\,\mathrm{RHS}_{C;i,j}}{H^{n+1}_{i,j}}`;
  } else if (subTerm === 'upwind_advection') {
    latexFormula = String.raw`F^{\mathrm{adv}}_{i+\frac{1}{2},j} = \frac{\bar{H}_{i+\frac{1}{2},j}}{\Delta x}\left(\frac{|u_a|+u_a}{2}\,C_{i,j} - \frac{|u_a|-u_a}{2}\,C_{i+1,j}\right) \quad\left(\text{active faces: ${activeFaceLabels.join(',') || 'none'}}\right)`;
  } else if (subTerm === 'diffusion') {
    latexFormula = String.raw`F^{\mathrm{diff}}_{i+\frac{1}{2},j} = \frac{K}{\Delta x^2}\,\bar{H}_{i+\frac{1}{2},j}\left(C_{i,j} - C_{i+1,j}\right) \quad\left(\text{active faces: ${activeFaceLabels.join(',') || 'none'}}\right)`;
  } else if (topology === 'closed' && decoded.count === 4) {
    latexFormula = String.raw`\mathrm{RHS}_{C;i,j} = 0 \quad\text{(all 4 walls closed)},\qquad C^{n+1}_{i,j} = \frac{H^n_{i,j}}{H^{n+1}_{i,j}}\,C^n_{i,j}`;
  } else if (topology === 'open' && openBcScheme === 'sponge') {
    latexFormula = String.raw`C^{n+1}_{i,j} \leftarrow \left(1 - \lambda(k)\right)\frac{H^n_{i,j}C^n_{i,j} + \Delta t_{\mathrm{tr}}\mathrm{RHS}_{C;i,j}}{H^{n+1}_{i,j}} + \lambda(k)\,C_{\mathrm{ref}}`;
  } else {
    latexFormula = String.raw`F_{f} = \frac{\bar{H}_{f}}{\Delta n}\!\left(u_a^+ C_L - u_a^- C_R + \frac{K}{\Delta n}(C_L - C_R)\right),\qquad C^{n+1}_{i,j} = m_{i,j}\,\frac{H^n_{i,j}C^n_{i,j} + \Delta t_{\mathrm{tr}}\!\sum_{f\in\{${activeFaceLabels.join(',') || '\\emptyset'}\}}\!\pm m_f F_f}{H^{n+1}_{i,j}}`;
  }

  const pseudocode = [
    `// ComputeSpaceT_UP_U & ComputeTracer_FT — ${topology} [${decoded.shortLabel}] (${subTerm})`,
    `// Active faces: ${activeFaceLabels.join(', ') || 'NONE (enclosed)'}`,
    `tr_up = 0.5 * (abs(u_a) + u_a) * C;`,
    `tr_um = 0.5 * (abs(u_a) - u_a) * C;`,
    topology === 'open'
      ? openBcScheme === 'neumann'
        ? `// Open [${decoded.shortLabel}] nullgrad=true: tr_dif[bnd] = 0, inflow uses C[bnd], H_m[bnd] = H[bnd]`
        : `// Open [${decoded.shortLabel}] nullgrad=false (MATLAB default): C_ext = 0 on inflow, tr_dif[bnd] = ±C[bnd], H_m[bnd] = H[bnd]`
      : `tr_dif = C_L - C_R;  H_m = 0.5 * (H_L + H_R);`,
    `flux = H_m * (tr_up - tr_um + (K / dx) * tr_dif) / dx;`,
    `dttr = clamp(floor(abs(-H * C / min(RHS_C)) / dt), 1, 1000) * dt;`,
    `C_new = mask_t * (H * C + dttr * RHS_C) / H_new;`,
  ].join('\n');

  return {
    query,
    title: `Passive Tracer (C) — ${topology === 'inner' ? 'Interior' : `${topology} ${decoded.shortLabel}`} (${subTerm.replace('_', ' ')})`,
    topologySummary: `${decoded.shapeClass} · ${activeFaceLabels.length} active flux face(s) · Positivity-preserving upwind + adaptive dttr`,
    targetNode,
    contributors,
    arrows,
    boundarySegments,
    latexFormula,
    pseudocode,
    secretRecipeNote:
      topology === 'open'
        ? 'SHEL ComputeSpaceT_UP_U.m hardcodes nullgrad = false (Dirichlet C_ext = 0 on inflow, advective outflow) and zero depth gradient H_m = H_bnd at open faces.'
        : 'Adaptive dttr automatically steps the tracer at N*dt (1 <= N <= 1000) using running-averaged velocities (u_a, v_a) so C never goes negative.',
    lexiconIds: dedupeStrings(lexiconIds),
  };
}

// ============================================================================
// 5. HIGH-ORDER 1D & FULL 2D ADVECTION STENCIL BUILDER (U1–U5 / U1-2D–U5-2D)
// ============================================================================
const ADV_SCHEME_META: Record<
  Exclude<AdvectionScheme, 'centered_flux_matlab'>,
  {
    name: string;
    shortBadge: string;
    is2d: boolean;
    radius: number;
    quadrature: string;
    weightsLatex: string;
    formulaLatex: (sym: string) => string;
    pseudocode: (sym: string) => string;
    secretNote: string;
  }
> = {
  upwind_first: {
    name: '1st-Order Upwind (1D)',
    shortBadge: 'U1-1D · 3×3',
    is2d: false,
    radius: 1,
    quadrature: '1-pt midpoint',
    weightsLatex: String.raw`w^{(1)} = (1)`,
    formulaLatex: (sym) =>
      String.raw`F_{i+\frac{1}{2},j} = u^+_{i+\frac{1}{2},j}\,${sym}_{i,j} + u^-_{i+\frac{1}{2},j}\,${sym}_{i+1,j}, \qquad \mathrm{Adv}(${sym})_{i,j} = -\frac{F_{i+\frac{1}{2},j} - F_{i-\frac{1}{2},j}}{\Delta x} - \frac{G_{i,j+\frac{1}{2}} - G_{i,j-\frac{1}{2}}}{\Delta y}`,
    pseudocode: (sym) =>
      `// advection.rs — 1st-Order Donor-Cell Upwind (1D cross)\nF_e = max(u_e, 0)*${sym}[j,i] + min(u_e, 0)*${sym}[j,i+1];\nG_n = max(v_n, 0)*${sym}[j,i] + min(v_n, 0)*${sym}[j+1,i];`,
    secretNote:
      'Monotone and TVD with zero dispersion overshoot, but introduces strong numerical diffusivity D_num = 0.5*|u|*dx*(1 - CFL).',
  },
  muscl: {
    name: '2nd-Order MUSCL-TVD (1D)',
    shortBadge: 'MUSCL-1D · 5×5',
    is2d: false,
    radius: 2,
    quadrature: '1-pt midpoint',
    weightsLatex: String.raw`\phi^L_{i+\frac{1}{2}} = \phi_i + \tfrac{1}{2}\psi(r_i)(\phi_{i+1}-\phi_i)`,
    formulaLatex: (sym) =>
      String.raw`${sym}^L_{i+\frac{1}{2},j} = ${sym}_{i,j} + \frac{1}{2}\operatorname{minmod}\!\left(${sym}_{i,j}-${sym}_{i-1,j},\;${sym}_{i+1,j}-${sym}_{i,j}\right), \qquad F_{i+\frac{1}{2},j} = u^+_{i+\frac{1}{2},j}${sym}^L_{i+\frac{1}{2},j} + u^-_{i+\frac{1}{2},j}${sym}^R_{i+\frac{1}{2},j}`,
    pseudocode: (sym) =>
      `// advection.rs — 1D MUSCL-TVD (minmod slope limiter, 4-point normal support)\nsx = minmod(${sym}[j,i] - ${sym}[j,i-1], ${sym}[j,i+1] - ${sym}[j,i]);\nphi_L = ${sym}[j,i] + 0.5 * sx;`,
    secretNote:
      '1D dimension-by-dimension MUSCL-TVD uses a 4-point normal stencil per axis (5×5 adaptive cross) and drops to 1st-order upwind next to dry/land cells.',
  },
  beckers_u3: {
    name: '3rd-Order Beckers U3 (1D)',
    shortBadge: 'U3-1D · 5×5',
    is2d: false,
    radius: 2,
    quadrature: '1-pt midpoint',
    weightsLatex: String.raw`\mathbf{w}^{(3)} = \tfrac{1}{6}(-1,\;5,\;2)`,
    formulaLatex: (sym) =>
      String.raw`${sym}^{\mathrm{U3}}_{i+\frac{1}{2},j} = \frac{-1\,${sym}_{i-1,j} + 5\,${sym}_{i,j} + 2\,${sym}_{i+1,j}}{6} \;\; (u > 0), \qquad \mathrm{Adv}(${sym}) = -\nabla_x F^{\mathrm{U3}} - \nabla_y G^{\mathrm{U3}}`,
    pseudocode: (sym) =>
      `// advection.rs — 1D Beckers Vandermonde U3 (3-pt upwind per face, 5×5 cross)\nphi_e = (-${sym}[j,i-1] + 5*${sym}[j,i] + 2*${sym}[j,i+1]) / 6.0; // u_e >= 0`,
    secretNote:
      'Dimension-by-dimension 3rd-order Vandermonde upwind (5-point cross along x and y). Automatically falls back to MUSCL/U1 when a stencil cell hits land or dry shore.',
  },
  beckers_u5: {
    name: '5th-Order Beckers U5 (1D)',
    shortBadge: 'U5-1D · 7×7',
    is2d: false,
    radius: 3,
    quadrature: '1-pt midpoint',
    weightsLatex: String.raw`\mathbf{w}^{(5)} = \tfrac{1}{60}(2,\;-13,\;47,\;27,\;-3)`,
    formulaLatex: (sym) =>
      String.raw`${sym}^{\mathrm{U5}}_{i+\frac{1}{2},j} = \frac{2\,${sym}_{i-2,j} - 13\,${sym}_{i-1,j} + 47\,${sym}_{i,j} + 27\,${sym}_{i+1,j} - 3\,${sym}_{i+2,j}}{60} \;\; (u > 0)`,
    pseudocode: (sym) =>
      `// advection.rs — 1D Beckers Vandermonde U5 (5-pt upwind per face, 7×7 cross)\nphi_e = (2*${sym}[j,i-2] - 13*${sym}[j,i-1] + 47*${sym}[j,i] + 27*${sym}[j,i+1] - 3*${sym}[j,i+2]) / 60.0;`,
    secretNote:
      'Dimension-by-dimension 5th-order Vandermonde upwind (11-point cross in 7×7 adaptive grid). Compare directly against full 25-point U5-2D!',
  },
  u1_2d: {
    name: 'U1-2D Corner-Transport Upwind (CTU)',
    shortBadge: 'U1-2D · 3×3',
    is2d: true,
    radius: 1,
    quadrature: 'Colella CTU corner flux',
    weightsLatex: String.raw`\mathbf{w}_{\mathrm{CTU}} = (1 - \tfrac{1}{2}|C_y|,\;\tfrac{1}{2}|C_y|)`,
    formulaLatex: (sym) =>
      String.raw`F^{\mathrm{CTU}}_{i+\frac{1}{2},j} = u_{i+\frac{1}{2},j}\!\left[${sym}_{i,j} - \frac{\Delta t}{2\Delta y}\!\left(v^+\,(${sym}_{i,j}-${sym}_{i,j-1}) + v^-\,(${sym}_{i,j+1}-${sym}_{i,j})\right)\right]`,
    pseudocode: (sym) =>
      `// advection_2d.rs::advect_u1_2d — Colella Corner-Transport Upwind (full 3×3 box)\n// Includes diagonal corner donors (i±1, j±1) for oblique Courant transport\nphi_e = ${sym}[j,i] - 0.5*(dt/dy)*(max(v,0)*(${sym}[j,i]-${sym}[j-1,i]) + min(v,0)*(${sym}[j+1,i]-${sym}[j,i]));`,
    secretNote:
      'Full 2D Colella Corner-Transport Upwind (CTU) couples diagonal neighbors (i±1, j±1), eliminating 1D splitting instability for diagonal flows up to CFL = 1.',
  },
  muscl_2d: {
    name: 'MUSCL-2D Bilinear + 2-pt Gauss–Legendre',
    shortBadge: 'MUSCL-2D · 5×5',
    is2d: true,
    radius: 2,
    quadrature: '2-pt GL (ξ = ±1/√12)',
    weightsLatex: String.raw`F = \tfrac{1}{2}\sum_{q=\pm 1} u(\xi_q)\,\big(\phi_i + \tfrac{1}{2}s_x + \xi_q s_y\big)`,
    formulaLatex: (sym) =>
      String.raw`F^{\mathrm{M2D}}_{i+\frac{1}{2},j} = \frac{1}{2}\sum_{q\in\{-1,+1\}} u_{i+\frac{1}{2},j+\xi_q}\!\left(${sym}_{i,j} + \frac{1}{2}s_x + \xi_q s_y\right), \qquad \xi_q = \pm\frac{1}{2\sqrt{3}}`,
    pseudocode: (sym) =>
      `// advection_2d.rs::advect_muscl_2d — 2D Bilinear MUSCL + 2-pt Gauss-Legendre\n// Reconstructs both normal slope s_x and transverse slope s_y at GL2 face points\nfor xi in [-0.288675, +0.288675] { F_e += 0.5 * u(xi) * (${sym}[j,i] + 0.5*sx + xi*sy); }`,
    secretNote:
      'Full 2D bilinear MUSCL integrates fluxes at 2 Gauss–Legendre transverse points per face, preserving oblique fronts with dramatically lower cross-grid diffusion than 1D MUSCL.',
  },
  u3_2d: {
    name: 'U3-2D Full 3×3 Tensor-Product + 2-pt GL',
    shortBadge: 'U3-2D · 5×5 (9-pt face)',
    is2d: true,
    radius: 2,
    quadrature: '2-pt GL (ξ = ±1/√12)',
    weightsLatex: String.raw`\mathbf{w}^{(3)}_x \otimes \mathbf{w}^{(3)}_y(\xi_q)`,
    formulaLatex: (sym) =>
      String.raw`F^{\mathrm{U3\text{-}2D}}_{i+\frac{1}{2},j} = \sum_{q=1}^{2}\frac{1}{2}\,u_{i+\frac{1}{2},j+\xi_q}\sum_{r=-1}^{1}\sum_{s=-1}^{1} w^{(3)}_{x,r}\,w^{(3)}_{y,s}(\xi_q)\,${sym}_{i+r,j+s}, \qquad \mathbf{w}^{(3)}_x = \tfrac{1}{6}(-1,5,2)`,
    pseudocode: (sym) =>
      `// advection_2d.rs::advect_u3_2d — Full 2D 3×3 Tensor-Product + 2-pt Gauss-Legendre\n// 9-point face stencil (r,s in -1..+1) -> 5×5 adaptive cell neighborhood\nfor (q, xi) in GL2 { phi_q = sum_{r,s=-1..1} wx3[r] * wy3(xi)[s] * ${sym}[j+s, i+r]; F_e += 0.5*u_q*phi_q; }`,
    secretNote:
      'Full 2D 3rd-order tensor-product finite-volume advection (9 active nodes per face, 5×5 adaptive grid). Automatically downgrades to MUSCL-2D/U1-2D adjacent to land or dry cells.',
  },
  u5_2d: {
    name: 'U5-2D Full 5×5 Tensor-Product + 3-pt GL',
    shortBadge: 'U5-2D · 7×7 (25-pt face)',
    is2d: true,
    radius: 3,
    quadrature: '3-pt GL (w = 5/18, 8/18, 5/18)',
    weightsLatex: String.raw`\mathbf{w}^{(5)}_x \otimes \mathbf{w}^{(5)}_y(\xi_q)`,
    formulaLatex: (sym) =>
      String.raw`F^{\mathrm{U5\text{-}2D}}_{i+\frac{1}{2},j} = \sum_{q=1}^{3} w^{\mathrm{GL3}}_q\,u_{i+\frac{1}{2},j+\xi_q}\sum_{r=-2}^{2}\sum_{s=-2}^{2} w^{(5)}_{x,r}\,w^{(5)}_{y,s}(\xi_q)\,${sym}_{i+r,j+s}, \qquad \mathbf{w}^{(5)}_x = \tfrac{1}{60}(2,-13,47,27,-3),\; w^{\mathrm{GL3}} = \big(\tfrac{5}{18},\tfrac{8}{18},\tfrac{5}{18}\big)`,
    pseudocode: (sym) =>
      `// advection_2d.rs::advect_u5_2d — Full 2D 5×5 Tensor-Product + 3-pt Gauss-Legendre\n// 25-point face stencil (r,s in -2..+2) -> 7×7 adaptive cell neighborhood\n// Dry/land cascade: U5-2D (5×5) -> U3-2D (3×3) -> MUSCL-2D -> U1-2D (CTU)\nfor (w_q, xi_q) in [(5/18,-sqrt(3/5)/2), (8/18,0), (5/18,+sqrt(3/5)/2)] {\n  phi_q = sum_{r,s=-2..2} wx5[r] * wy5(xi_q)[s] * ${sym}[j+s, i+r];\n  F_e += w_q * u(xi_q) * phi_q;\n}`,
    secretNote:
      'True multidimensional 5th-order finite-volume advection: 25-point (5×5) tensor-product polynomial integrated with 3-point Gauss–Legendre face quadrature (exact to degree 5). On coastal/dry-wet masks, cells outside the wet ocean are masked (×) and SHEL cascades smoothly U5-2D → U3-2D → MUSCL-2D → U1-2D.',
  },
};

function buildHighOrderAdvectionStencil(
  query: StencilQuery,
  decoded: DecodedBoundaryMask,
  scheme: Exclude<AdvectionScheme, 'centered_flux_matlab'>,
): EvaluatedStencil {
  const meta = ADV_SCHEME_META[scheme];
  const isTracer = query.property === 'tracer';
  const isV = query.property === 'momentum_v';
  const sym = isTracer ? 'C' : isV ? 'v' : 'u';
  const gridKind: 'T' | 'U' | 'V' = isTracer ? 'T' : isV ? 'V' : 'U';
  const boundarySegments = buildBoundarySegments(
    decoded,
    query.topology,
    query.wallSlip,
    query.openBcScheme,
  );

  const targetNode: StencilNodeRef = {
    id: `target-ho-${sym}`,
    grid: gridKind,
    dx: 0,
    dy: 0,
    symbol: sym,
    indexLabel: '(i, j)',
    timeLevel: 'n+1',
  };

  const isCellMasked = (ci: number, cj: number): boolean => {
    if (query.topology === 'inner') return false;
    if (ci >= 1 && decoded.east) return true;
    if (ci <= -1 && decoded.west) return true;
    if (cj >= 1 && decoded.north) return true;
    if (cj <= -1 && decoded.south) return true;
    return false;
  };

  const fmtOffset = (axis: 'i' | 'j', off: number) =>
    off === 0 ? axis : off > 0 ? `${axis}+${off}` : `${axis}${off}`;

  const contributors: StencilContributor[] = [];
  const halfSpan = meta.is2d
    ? scheme === 'u5_2d'
      ? 2
      : scheme === 'u1_2d'
        ? 1
        : 1
    : meta.radius;

  // For full 2D schemes, populate the full 2D tensor-product block (e.g. 5x5 = 25 pts for U5-2D, 3x3 = 9 pts for U3-2D/U1-2D, plus ±2 axes for MUSCL-2D)
  const coords: Array<[number, number, string]> = [];
  if (meta.is2d) {
    if (scheme === 'u5_2d') {
      for (let dj = -2; dj <= 2; dj++) {
        for (let di = -2; di <= 2; di++) {
          const role =
            di === 0 && dj === 0
              ? 'Center Donor Cell'
              : di === 0 || dj === 0
                ? 'Axial 5th-Order Node'
                : '2D Tensor-Product Cross Node';
          coords.push([di, dj, role]);
        }
      }
      // Show outer ±3 halo reach for the +1/2 / -1/2 face pair
      coords.push([3, 0, 'East Face +1/2 Upwind Reach']);
      coords.push([-3, 0, 'West Face -1/2 Upwind Reach']);
      coords.push([0, 3, 'North Face +1/2 Upwind Reach']);
      coords.push([0, -3, 'South Face -1/2 Upwind Reach']);
    } else if (scheme === 'u3_2d' || scheme === 'muscl_2d') {
      for (let dj = -1; dj <= 1; dj++) {
        for (let di = -1; di <= 1; di++) {
          const role =
            di === 0 && dj === 0
              ? 'Center Donor Cell'
              : di === 0 || dj === 0
                ? 'Axial 3rd-Order / Slope Node'
                : '2D Cross-Derivative Node';
          coords.push([di, dj, role]);
        }
      }
      coords.push([2, 0, 'East Face Support']);
      coords.push([-2, 0, 'West Face Support']);
      coords.push([0, 2, 'North Face Support']);
      coords.push([0, -2, 'South Face Support']);
    } else {
      // u1_2d (CTU 3x3 full corner-transport box)
      for (let dj = -1; dj <= 1; dj++) {
        for (let di = -1; di <= 1; di++) {
          const role =
            di === 0 && dj === 0
              ? 'Center Donor Cell'
              : di === 0 || dj === 0
                ? 'Normal Upwind Donor'
                : 'CTU Diagonal Corner Donor';
          coords.push([di, dj, role]);
        }
      }
    }
  } else {
    // 1D dimension-by-dimension cross along x and y axes
    coords.push([0, 0, 'Center Cell']);
    for (let k = 1; k <= halfSpan; k++) {
      coords.push([k, 0, `1D X-Axis (+${k})`]);
      coords.push([-k, 0, `1D X-Axis (-${k})`]);
      coords.push([0, k, `1D Y-Axis (+${k})`]);
      coords.push([0, -k, `1D Y-Axis (-${k})`]);
    }
  }

  for (const [di, dj, role] of coords) {
    const masked = isCellMasked(di, dj);
    contributors.push({
      id: `ho-${scheme}-${di}-${dj}`,
      grid: gridKind,
      dx: di,
      dy: dj,
      symbol: sym,
      indexLabel: `(${fmtOffset('i', di)}, ${fmtOffset('j', dj)})`,
      timeLevel: 'n',
      role,
      sign: di === 0 && dj === 0 ? 1 : di + dj >= 0 ? 1 : -1,
      weightFormula: meta.weightsLatex,
      active: !masked,
      maskFactor: masked
        ? query.topology === 'closed'
          ? 'Land masked -> order fallback'
          : query.topology === 'dry_wet'
            ? 'Dry cell -> order fallback'
            : 'Open boundary -> 1-sided fallback'
        : undefined,
      explanation: `${meta.name} (${meta.quadrature}) node at (${fmtOffset('i', di)}, ${fmtOffset('j', dj)}).${masked ? ' Masked by boundary topology; SHEL automatically cascades to lower-order wet stencil.' : ''}`,
    });
  }

  const arrows: StencilArrow[] = [
    {
      id: `arrow-ho-e`,
      fromDx: 0.5,
      fromDy: 0,
      toDx: 0,
      toDy: 0,
      label: `F_e (${meta.is2d ? '2D GL' : '1D'})`,
      active: !isCellMasked(1, 0),
      kind: 'flux',
    },
    {
      id: `arrow-ho-w`,
      fromDx: -0.5,
      fromDy: 0,
      toDx: 0,
      toDy: 0,
      label: `F_w (${meta.is2d ? '2D GL' : '1D'})`,
      active: !isCellMasked(-1, 0),
      kind: 'flux',
    },
    {
      id: `arrow-ho-n`,
      fromDx: 0,
      fromDy: 0.5,
      toDx: 0,
      toDy: 0,
      label: `G_n (${meta.is2d ? '2D GL' : '1D'})`,
      active: !isCellMasked(0, 1),
      kind: 'flux',
    },
    {
      id: `arrow-ho-s`,
      fromDx: 0,
      fromDy: -0.5,
      toDx: 0,
      toDy: 0,
      label: `G_s (${meta.is2d ? '2D GL' : '1D'})`,
      active: !isCellMasked(0, -1),
      kind: 'flux',
    },
  ];

  const activeCount = contributors.filter((c) => c.active).length;

  return {
    query,
    title: `${meta.name} — ${sym.toUpperCase()} (${query.topology === 'inner' ? 'Interior' : `${query.topology} ${decoded.shortLabel}`})`,
    topologySummary: `${meta.shortBadge} · ${meta.quadrature} · ${activeCount}/${contributors.length} active stencil nodes`,
    targetNode,
    contributors,
    arrows,
    boundarySegments,
    latexFormula: meta.formulaLatex(sym),
    pseudocode: meta.pseudocode(sym),
    secretRecipeNote: meta.secretNote,
    lexiconIds: dedupeStrings([
      'algo-flux-advection',
      'algo-cgrid',
      meta.is2d ? 'algo-multidim-fv-2d-3d' : 'algo-beckers-vandermonde',
    ]),
  };
}

// ============================================================================
// 6. KRONECKER CORIOLIS STENCIL BUILDER (Cor2 2×2, Cor4 4×4, Cor6 6×6)
// ============================================================================
const CORIOLIS_ORDER_META: Record<
  2 | 4 | 6,
  {
    name: string;
    badge: string;
    offsets: readonly number[];
    weights1d: readonly number[];
    denom1d: number;
    weightsLatex: string;
    formulaLatex: (isU: boolean) => string;
    pseudocode: (isU: boolean) => string;
    secretNote: string;
    lexiconId: string;
  }
> = {
  2: {
    name: '2nd-Order Arakawa C-Grid Coriolis (Cor2 · 2×2)',
    badge: 'Cor2 · 4-pt · 3×3',
    offsets: [-0.5, 0.5],
    weights1d: [1, 1],
    denom1d: 2,
    weightsLatex: String.raw`w^{(2)} = \tfrac{1}{2}[\,1,\;1\,]`,
    formulaLatex: (isU) =>
      isU
        ? String.raw`(\mathcal{C}_2 v)_{i+\frac{1}{2},j} = +\frac{f_0}{4}\bigl(v_{i,j+\frac{1}{2}} + v_{i+1,j+\frac{1}{2}} + v_{i,j-\frac{1}{2}} + v_{i+1,j-\frac{1}{2}}\bigr), \qquad \langle \mathbf{u},\,\mathcal{C}_2\mathbf{u}\rangle = 0`
        : String.raw`(\mathcal{C}_2 u)_{i,j+\frac{1}{2}} = -\frac{f_0}{4}\bigl(u_{i+\frac{1}{2},j} + u_{i-\frac{1}{2},j} + u_{i+\frac{1}{2},j+1} + u_{i-\frac{1}{2},j+1}\bigr), \qquad \langle \mathbf{u},\,\mathcal{C}_2\mathbf{u}\rangle = 0`,
    pseudocode: (isU) =>
      isU
        ? `// Cor2 (2×2 = 4-pt, O(dx^2), energy-conserving on uniform f)\n// Staggered V-faces surrounding U(i+1/2, j):\nv_bar = 0.25 * (v[j+1/2,i] + v[j+1/2,i+1] + v[j-1/2,i] + v[j-1/2,i+1]);\nRHS_u += +f0 * H_u * v_bar;`
        : `// Cor2 (2×2 = 4-pt, O(dx^2), energy-conserving on uniform f)\n// Staggered U-faces surrounding V(i, j+1/2):\nu_bar = 0.25 * (u[j,i+1/2] + u[j,i-1/2] + u[j+1,i+1/2] + u[j+1,i-1/2]);\nRHS_v += -f0 * H_v * u_bar;`,
    secretNote:
      'Classic 4-point C-grid bilinear interpolation. Conserves kinetic energy exactly (skew-symmetric), but its O(dx^2) cross-grid phase error induces m=4 azimuthal anisotropy on coarse vortex grids (see Track 4 JCP).',
    lexiconId: 'algo-cgrid',
  },
  4: {
    name: '4th-Order Skew-Symmetric Kronecker Coriolis (Cor4 · 4×4)',
    badge: 'Cor4 · 16-pt · 5×5',
    offsets: [-1.5, -0.5, 0.5, 1.5],
    weights1d: [-1, 9, 9, -1],
    denom1d: 16,
    weightsLatex: String.raw`w^{(4)} = \tfrac{1}{16}[\,-1,\;9,\;9,\;-1\,]`,
    formulaLatex: (isU) =>
      isU
        ? String.raw`(\mathcal{C}_4 v)_{i+\frac{1}{2},j} = +f_0\sum_{p,q\in\{\pm\frac{1}{2},\pm\frac{3}{2}\}} w^{(4)}_p w^{(4)}_q\,v_{i+\frac{1}{2}+p,\,j+q}, \qquad w^{(4)} = \tfrac{1}{16}[-1,\,9,\,9,\,-1], \quad \langle \mathbf{u},\,\mathcal{C}_4\mathbf{u}\rangle = 0`
        : String.raw`(\mathcal{C}_4 u)_{i,j+\frac{1}{2}} = -f_0\sum_{p,q\in\{\pm\frac{1}{2},\pm\frac{3}{2}\}} w^{(4)}_p w^{(4)}_q\,u_{i+p,\,j+\frac{1}{2}+q}, \qquad w^{(4)} = \tfrac{1}{16}[-1,\,9,\,9,\,-1], \quad \langle \mathbf{u},\,\mathcal{C}_4\mathbf{u}\rangle = 0`,
    pseudocode: (isU) =>
      isU
        ? `// Track 4 JCP: Cor4 (I_x^(4) ⊗ I_y^(4), 16-pt, O(dx^4), exact skew-symmetry)\n// w4 = [-1, 9, 9, -1] / 16 -> 2D weights in {1, -9, 81} / 256\n// Cuts m=4 grid locking by 5.15x on Tartinville (1998); falls back to Cor2 near land/dry\nv_bar = sum_{p,q in {-1.5,-0.5,+0.5,+1.5}} w4[p]*w4[q] * v[j+q, i+0.5+p];\nRHS_u += +f0 * H_u * v_bar;`
        : `// Track 4 JCP: Cor4 (I_x^(4) ⊗ I_y^(4), 16-pt, O(dx^4), exact skew-symmetry)\n// w4 = [-1, 9, 9, -1] / 16 -> 2D weights in {1, -9, 81} / 256\nu_bar = sum_{p,q in {-1.5,-0.5,+0.5,+1.5}} w4[p]*w4[q] * u[j+0.5+q, i+p];\nRHS_v += -f0 * H_v * u_bar;`,
    secretNote:
      'SHEL Track 4 (JCP): 16-point Kronecker tensor product C_4 = I_x^(4) ⊗ I_y^(4) preserves exact discrete energy conservation (<u, C_4 u> = 0 to 1e-16) while cutting square-grid m=4 anisotropy by 5.15×. Automatically falls back to Cor2 when any outer ring touches land or dry cells.',
    lexiconId: 'algo-kronecker-coriolis4',
  },
  6: {
    name: '6th-Order Skew-Symmetric Kronecker Coriolis (Cor6 · 6×6)',
    badge: 'Cor6 · 36-pt · 7×7',
    offsets: [-2.5, -1.5, -0.5, 0.5, 1.5, 2.5],
    weights1d: [3, -25, 150, 150, -25, 3],
    denom1d: 256,
    weightsLatex: String.raw`w^{(6)} = \tfrac{1}{256}[\,3,\;-25,\;150,\;150,\;-25,\;3\,]`,
    formulaLatex: (isU) =>
      isU
        ? String.raw`(\mathcal{C}_6 v)_{i+\frac{1}{2},j} = +f_0\sum_{p,q\in\{\pm\frac{1}{2},\pm\frac{3}{2},\pm\frac{5}{2}\}} w^{(6)}_p w^{(6)}_q\,v_{i+\frac{1}{2}+p,\,j+q}, \qquad w^{(6)} = \tfrac{1}{256}[3,-25,150,150,-25,3]`
        : String.raw`(\mathcal{C}_6 u)_{i,j+\frac{1}{2}} = -f_0\sum_{p,q\in\{\pm\frac{1}{2},\pm\frac{3}{2},\pm\frac{5}{2}\}} w^{(6)}_p w^{(6)}_q\,u_{i+p,\,j+\frac{1}{2}+q}, \qquad w^{(6)} = \tfrac{1}{256}[3,-25,150,150,-25,3]`,
    pseudocode: (isU) =>
      isU
        ? `// high_order_2d.rs: Cor6 (I_x^(6) ⊗ I_y^(6), 36-pt, O(dx^6), exact skew-symmetry)\n// w6 = [3, -25, 150, 150, -25, 3] / 256 -> cascades Cor6 -> Cor4 -> Cor2 near land/dry\nv_bar = sum_{p,q in {-2.5..+2.5}} w6[p]*w6[q] * v[j+q, i+0.5+p];\nRHS_u += +f0 * H_u * v_bar;`
        : `// high_order_2d.rs: Cor6 (I_x^(6) ⊗ I_y^(6), 36-pt, O(dx^6), exact skew-symmetry)\nu_bar = sum_{p,q in {-2.5..+2.5}} w6[p]*w6[q] * u[j+0.5+q, i+p];\nRHS_v += -f0 * H_v * u_bar;`,
    secretNote:
      'SHEL HO-2D 36-point Kronecker Coriolis C_6 = I_x^(6) ⊗ I_y^(6): exact skew-symmetry (<u, C_6 u> = 0) with 6th-order geostrophic balance accuracy (3.96×10^6× tighter residual than O(2)). Cascades Cor6 → Cor4 → Cor2 adjacent to coastlines.',
    lexiconId: 'algo-kronecker-coriolis6',
  },
};

function buildKroneckerCoriolisStencil(
  query: StencilQuery,
  decoded: DecodedBoundaryMask,
  order: 2 | 4 | 6,
): EvaluatedStencil {
  const meta = CORIOLIS_ORDER_META[order];
  const isU = query.property === 'momentum_u';
  const targetSym = isU ? 'u' : 'v';
  const crossSym = isU ? 'v' : 'u';
  const targetGrid: 'U' | 'V' = isU ? 'U' : 'V';
  const crossGrid: 'U' | 'V' = isU ? 'V' : 'U';
  const boundarySegments = buildBoundarySegments(
    decoded,
    query.topology,
    query.wallSlip,
    query.openBcScheme,
  );

  const targetNode: StencilNodeRef = {
    id: `target-cor${order}-${targetSym}`,
    grid: targetGrid,
    dx: 0,
    dy: 0,
    symbol: targetSym,
    indexLabel: isU ? '(i+½, j)' : '(i, j+½)',
    timeLevel: 'n+1',
  };

  const isMasked = (dx: number, dy: number): boolean => {
    if (query.topology === 'inner') return false;
    if (dx > 0.5 && decoded.east) return true;
    if (dx < -0.5 && decoded.west) return true;
    if (dy > 0.5 && decoded.north) return true;
    if (dy < -0.5 && decoded.south) return true;
    return false;
  };

  const fmtHalf = (axis: 'i' | 'j', off: number) => {
    const sign = off >= 0 ? '+' : '-';
    const abs = Math.abs(off);
    const num = Math.round(abs * 2);
    return `${axis}${sign}${num}/2`;
  };

  const denom2d = meta.denom1d * meta.denom1d;
  const contributors: StencilContributor[] = [];

  for (let qi = 0; qi < meta.offsets.length; qi++) {
    for (let pi = 0; pi < meta.offsets.length; pi++) {
      const dx = meta.offsets[pi];
      const dy = meta.offsets[qi];
      const wNum = meta.weights1d[pi] * meta.weights1d[qi];
      const masked = isMasked(dx, dy);
      const isInnerCore = Math.abs(dx) === 0.5 && Math.abs(dy) === 0.5;
      const role = isInnerCore
        ? `Inner 2×2 Core (w = ${wNum}/${denom2d})`
        : `Outer Ring Kronecker Node (w = ${wNum}/${denom2d})`;

      contributors.push({
        id: `cor${order}-${pi}-${qi}`,
        grid: crossGrid,
        dx,
        dy,
        symbol: crossSym,
        indexLabel: `(${fmtHalf('i', dx)}, ${fmtHalf('j', dy)})`,
        timeLevel: 'n',
        role,
        sign: wNum > 0 ? (isU ? 1 : -1) : isU ? -1 : 1,
        weightFormula: String.raw`${isU ? '+' : '-'}f_0\cdot\frac{${wNum}}{${denom2d}}`,
        active: !masked,
        maskFactor: masked
          ? `Masked (${query.topology}) -> fallback to Cor${order === 6 ? '4/2' : '2'}`
          : undefined,
        explanation: `${meta.name}: staggered ${crossGrid}-face node at (${dx > 0 ? '+' : ''}${dx}, ${dy > 0 ? '+' : ''}${dy}) with 2D Kronecker weight ${wNum}/${denom2d}.${masked ? ' Masked by boundary; SHEL falls back to lower-order skew-symmetric Coriolis.' : ''}`,
      });
    }
  }

  const arrows: StencilArrow[] = [
    { id: `cor${order}-ne`, fromDx: 0.5, fromDy: 0.5, toDx: 0, toDy: 0, label: `${isU ? '+' : '-'}f·${crossSym} (NE)`, active: !isMasked(0.5, 0.5), kind: 'coriolis' },
    { id: `cor${order}-nw`, fromDx: -0.5, fromDy: 0.5, toDx: 0, toDy: 0, label: `${isU ? '+' : '-'}f·${crossSym} (NW)`, active: !isMasked(-0.5, 0.5), kind: 'coriolis' },
    { id: `cor${order}-se`, fromDx: 0.5, fromDy: -0.5, toDx: 0, toDy: 0, label: `${isU ? '+' : '-'}f·${crossSym} (SE)`, active: !isMasked(0.5, -0.5), kind: 'coriolis' },
    { id: `cor${order}-sw`, fromDx: -0.5, fromDy: -0.5, toDx: 0, toDy: 0, label: `${isU ? '+' : '-'}f·${crossSym} (SW)`, active: !isMasked(-0.5, -0.5), kind: 'coriolis' },
  ];

  const activeCount = contributors.filter((c) => c.active).length;

  return {
    query,
    title: `${meta.name} — ${targetSym.toUpperCase()} (${query.topology === 'inner' ? 'Interior' : `${query.topology} ${decoded.shortLabel}`})`,
    topologySummary: `${meta.badge} · Exact skew-symmetric ⟨u, C_${order} u⟩ = 0 · ${activeCount}/${contributors.length} active ${crossGrid}-nodes`,
    targetNode,
    contributors,
    arrows,
    boundarySegments,
    latexFormula: meta.formulaLatex(isU),
    pseudocode: meta.pseudocode(isU),
    secretRecipeNote: meta.secretNote,
    lexiconIds: dedupeStrings(['algo-cgrid', meta.lexiconId]),
  };
}

/**
 * Deterministic 2D Arakawa C-Grid stencil specification generator.
 * Covers ALL 4 properties × (1 inner + 15 closed × 2 slip + 15 open × 5 OBC + 15 dry-wet) = 484+ combinations,
 * plus adaptive 1D & full 2D high-order advection stencils (U1–U5 and U1-2D–U5-2D)
 * and skew-symmetric Kronecker Coriolis stencils (Cor2 2×2, Cor4 4×4, Cor6 6×6).
 */
export function buildStencilSpec(rawQuery: StencilQuery): EvaluatedStencil {
  const query = normalizeQuery(rawQuery);
  const decoded = decodeBoundaryMask(query.boundaryMask);

  if (
    (query.property === 'momentum_u' || query.property === 'momentum_v') &&
    query.subTerm === 'coriolis' &&
    query.coriolisOrder
  ) {
    return buildKroneckerCoriolisStencil(query, decoded, query.coriolisOrder);
  }

  const scheme = query.advectionScheme;
  if (
    scheme &&
    scheme !== 'centered_flux_matlab' &&
    query.property !== 'waterlevel_continuity' &&
    (query.subTerm === 'advection' || query.subTerm === 'upwind_advection' || query.subTerm === 'full')
  ) {
    return buildHighOrderAdvectionStencil(query, decoded, scheme);
  }

  switch (query.property) {
    case 'waterlevel_continuity':
      return buildContinuityStencil(query, decoded);
    case 'momentum_u':
      return buildMomentumStencil(query, decoded, 'u');
    case 'momentum_v':
      return buildMomentumStencil(query, decoded, 'v');
    case 'tracer':
      return buildTracerStencil(query, decoded);
  }
}
