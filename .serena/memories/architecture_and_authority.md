# SHEL Architecture, Authority Hierarchy & Multi-Engine Map

- **Repository**: `/home/guillaume-riflet/git/shel` (Git authority: `develop`, active WASM Lab branch: `feat/wasm-numerical-lab`)
- **Three-Engine Stack**:
  1. **Canonical MATLAB Reference (2010 PhD)**: `src/matlab/model_handles/` (authoritative over `src/matlab/model/model_handles.m`; ignore legacy broken stubs in `src/matlab/model/{boundary_conditions,solvers}/`). Executed headlessly via GNU Octave (`src/matlab/calibration/run_octave_calibration_case.m`).
  2. **Calibrated Python Port (8/8 `OK` to `1e-14`–`1e-17`)**: `src/python/shel/` (`model_runner.py`, `grid/core.py`, `grid/masks.py`, `solvers/common/ministep.py`, `solvers/time/leapfrog.py`, `solvers/waterlevel/continuity.py`, `solvers/momentum/{pressure,diffusion,friction}.py`, `boundary_conditions/`, `solvers/tracer/core.py`, `diagnostics/{fields,pv,integrated}.py`). Test suite: `153 passed, 0 failed` (`PYTHONPATH=src/python pytest tests/python -q --ignore=tests/python/test_web_e2e.py --ignore=tests/python/test_gui.py --ignore=tests/python/test_gui_integration.py`).
  3. **Rust/WASM Numerical Laboratory**: `src/wasm-engine/` (`wasm32-unknown-unknown` + `wasm-bindgen`) + `src/web-lab/` (React 19 + TS + Vite 6 + Tailwind v4 + uPlot + WebGL2 + Three.js + KaTeX). Frozen golden fixtures: `tests/golden_wasm/{ic_b,ic_g,c_su,t_ft}.json`.
- **Coordinate & Indexing Invariant**:
  - MATLAB is 1-based `(M, N) = (nx, ny)` (`x` = row, `y` = col).
  - Python and Rust/WASM are 0-based row-major `(ny, nx)` (`y` = row `0..ny-1` South→North, `x` = col `0..nx-1` West→East) — always the **exact transpose** of MATLAB!
- **Related memories**: `mem:obc_secret_recipes_and_invariants`, `mem:wasm_lab_program_and_contracts`
