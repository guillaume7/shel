/**
 * Frozen LexiconEntry v1 contract for the embedded GFD & Numerical Methods Lexicon.
 */

import type { OpenBcScheme, StencilProperty, TopologyClass, WallSlipMode } from './stencils';

export type LexiconCategory =
  | 'equation'
  | 'variable'
  | 'algorithm'
  | 'boundary_condition'
  | 'diagnostic'
  | 'secret_recipe';

export interface LexiconStencilLink {
  property: StencilProperty;
  topology: TopologyClass;
  boundaryMask: number;
  wallSlip?: WallSlipMode;
  openBcScheme?: OpenBcScheme;
}

export interface LexiconEntry {
  id: string;
  title: string;
  category: LexiconCategory;
  symbolLatex?: string;
  units?: string;
  staggerLocation?: 'T' | 'U' | 'V' | 'W' | 'scalar';
  summary: string;
  equationsLatex: string[];
  numericalNotes: string[];
  codeRefs: string[];
  relatedIds: string[];
  stencilPreset?: LexiconStencilLink;
}
