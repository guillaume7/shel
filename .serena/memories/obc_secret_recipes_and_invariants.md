# SHEL Open Boundary Conditions & Numerical Parity Invariants

- **Key symbols**:
  - `src/python/shel/model/solvers/waterlevel/continuity.py:continuity_rhs`
  - `src/python/shel/model/solvers/common/ministep.py:explicit_step`
  - `src/python/shel/model/solvers/momentum/diffusion.py:viscous_tendency`
  - `src/python/shel/model/solvers/time/leapfrog.py:leapfrog_step_with_config`
  - `src/python/shel/model/solvers/common/stepper.py:apply_eta_bc_per_side`, `apply_momentum_bc_per_side`
  - `src/python/shel/model/grid/masks.py:build_staggered_masks`, `apply_noslip_flux_masks`
  - `src/python/shel/model/diagnostics/pv.py:potential_vorticity` (`L91`)
- **Non-Negotiable Invariants**:
  1. **BC Execution Order**: ALWAYS run `apply_eta_bc_per_side` FIRST → refresh `H_np1 = eta_np1 + d` (unmasked!) → run `apply_momentum_bc_per_side` SECOND with fresh `eta_np1, H_np1, mask_u, mask_v`.
  2. **Open-Side Continuity Zeroing**: `continuity_rhs` MUST leave `RHSeta == 0` on open-boundary T-strips (`ComputeContinuity.m:18`) so pre-OB `H_new` does not contaminate ring-1 velocity updates.
  3. **Flather Outward-Normal Signs**: East & North use `+sqrt(g/H)*eta`, West & South use `-sqrt(g/H)*eta` (note: 2010 thesis `swe-report.tex:279` has a sign erratum for East; `ComputeOB_U.m` is authoritative).
  4. **Diffusion Cross-Stream `H_old` & Masks**: `ComputeSpaceU_CS.m:76-84` uses un-averaged cross-stream `H_old` and explicit neighbor `mask_u`/`mask_v` factors.
  5. **Asselin Cycling**: `eta_old/u_old/v_old` receive the Asselin-filtered middle level `n`, while `H_old` receives **unfiltered** `H` at level `n`.
  6. **Tracer Running Average**: MATLAB `ComputeDiagnostics.m:86-87` updates running `(u_a, v_a)` passed into `ComputeTracer_FT` (skipping post-step zero-gradient tracer overwrite in MATLAB mode).
- **Documented Upstream 2010 MATLAB Bugs** (never silently altered in MATLAB):
  - `src/matlab/model_handles/bottomstress.m:7`: `/` instead of `./` crashes Octave on `bottom=1`.
  - `src/matlab/model_handles/computeShearRate_w.m:37`: `v(1:M-1, N)` typo instead of `N+1` biases open-boundary `integrated_okuboweiss` by `+0.4591` on `C-SU` (Python `fields.py:150` is physically correct).
  - `src/matlab/model_handles/computePotentialVorticity_w.m:35`: NE corner divides by `H(M, 1)` → transposed Python `H[0, nx - 1]` (`pv.py:91`).
- **Related memories**: `mem:architecture_and_authority`, `mem:wasm_lab_program_and_contracts`
