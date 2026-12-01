# GitHub Copilot Instructions for SHEL (SHallow-water numerical modEL)

## Project Overview

SHEL is a finite-volume, free-surface, variable-bottom shallow-water equations (SWE) model, originally implemented in MATLAB. It includes a GUI for:

- Loading, editing, and saving simulation parameters and forcings
- Running simulations
- Visualizing results
- Exporting images (`eps`, `png`) and movies (`avi`)

The model is intentionally compact and extensible so numerical kernels and physical parameterizations can be replaced or extended.

## Core Mathematical Model

SHEL solves 2D barotropic SWE with:

- Momentum equations (x and y components)
- Continuity equation
- Forcings (Coriolis, wind stress, bottom stress)

### Numerical Characteristics

- Arakawa C-grid staggering
- Leapfrog time stepping
- Centered finite differences in space (core scheme)
- Optional tracer advection-diffusion
- Variable bathymetry and wet/dry masking through land masks
- Boundary condition families including null-flux, no-slip, and radiative variants (Sommerfeld/Flather)

## Source-of-Truth Policy for Porting

When implementing or validating the Python port, use this priority order:

1. `src/matlab/model_handles/` (**primary MATLAB reference**; one function per file).
2. `src/matlab/model/model_handles.m` (monolithic legacy source equivalent to #1).
3. `src/matlab/model/run_modular.m` and `src/matlab/model/*` refactor folders (secondary references only; not fully validated).

Important clarification:

- The split files in `src/matlab/model_handles/` are intended as the canonical algorithm reference for Python parity work.
- The earlier MATLAB modular refactor (`src/matlab/model/...`) is useful for ideas and structure, but not for strict numerical parity unless independently validated.

## Code Organization

### MATLAB Entry Points

- `src/matlab/run.m` - Main model entry point
- `src/matlab/gui/GUI_ControlPanel2D.m` - Main GUI

### MATLAB Model Areas

- `src/matlab/model/model_handles.m` - Legacy monolithic model implementation
- `src/matlab/model_handles/` - Split function-level MATLAB reference implementation
- `src/matlab/model/run_modular.m` - Ongoing modular refactor (not fully tested)
- `src/matlab/model/initial_conditions/` - Refactor initial conditions
- `src/matlab/model/solvers/` - Refactor numerical solvers
- `src/matlab/model/boundary_conditions/` - Refactor boundary conditions
- `src/matlab/model/grid/` - Refactor grid helpers
- `src/matlab/model/state/` - Refactor state management
- `src/matlab/model/outputs/` - Refactor output/visualization logic

### Python Layout (Target Architecture)

- `src/python/shel/`
    - `model/`
        - `boundary_conditions/` (`base.py`, `registry.py`, `strategies.py`, plus domain subpackages)
        - `grid/` (masks, metrics, geometry helpers)
        - `initial_conditions/` (elevation, velocity, tracer, bathymetry + builders)
        - `solvers/`
            - `common/` (`stencils.py`, `ministep.py`, `stepper.py`)
            - `momentum/` (pressure, diffusion, friction, advection)
            - `waterlevel/` (continuity)
            - `time/` (`asselin.py`, `leapfrog.py`)
        - `diagnostics/` (field and integrated diagnostics)
        - `state/` (builders, validators, serialization)
        - `outputs/` (writers/exporters)
        - `forcings/` (surface and bottom)
    - `gui.py`, `run.py`
- `examples/python/` (example configurations)
- `tests/python/` (unit, integration, regression)

## Development Policies

### Time Integration Placement

- Keep all time integration algorithms under `shel/model/solvers/time/`.
- Reuse shared utilities (e.g., Asselin filter helpers) instead of duplicating time logic in other modules.

### Extensibility Patterns

- Prefer strategy/registry patterns for interchangeable solvers and boundary conditions.

### Logging

- Always use lazy logging formatting:
    - `logger.info("Message: %s", value)`
    - `logger.debug("a=%s b=%s", a, b)`
- Do not use f-strings or `%` interpolation directly inside `logger.*(...)` calls.

### Task Tracking Requirement

- After each task, update the prompt state table of tasks.

### AI agent artifacts or persistence layer

- Generate supporting artifacts using markdown, YAML or equivalent formats, and store them in the `docs/aibrain/` directory with clear naming conventions.

## Model Capabilities Summary

- Multiple numerical schemes around the Arakawa C-grid SWE core
- Boundary conditions: null-flux, no-slip, Sommerfeld/Flather-style radiative options
- Validation scenarios (e.g., Gaussian bump, conservation checks)
- Real-time GUI visualization for elevation, velocity, and diagnostics

## Key Concepts to Preserve During Port

- Shallow-water assumptions and barotropic dynamics
- C-grid staggering and discrete operator placement
- Leapfrog stability behavior and filtering
- Conservation properties (volume, momentum, energy/enstrophy diagnostics)
- Okubo-Weiss and related diagnostic consistency

## Solver and IO Notes

### Solver

- Maintain modular operator partition (pressure, advection, diffusion, friction, continuity, boundary conditions).
- Ensure regression coverage for numerical fidelity and MATLAB parity.
- Keep diagnostics tested for shape consistency and conservation trends.

### IO

- NetCDF snapshots: `model/outputs/writers/netcdf.py`
- Parquet time series: `model/outputs/writers/parquet.py`
- Deterministic JSON writer: `model/outputs/writers/json_writer.py`
- `OutputManager` orchestrates snapshot/time-series scheduling
- Preserve deterministic ordering and dtype normalization in YAML-driven workflows

## Scientific Context

SHEL is suitable for education and research in oceanography/fluid dynamics and follows standard references such as:

- Kantha and Clayson (2000)
- Arakawa (1966)
- Gill (1982)
