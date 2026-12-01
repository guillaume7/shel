"""
REST API endpoints for SHEL web UI.

Provides configuration, control, and status endpoints.
"""

import logging
from typing import Any, Dict, Optional

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field
from shel.web.solver_manager import SolverState

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api", tags=["api"])

# Global solver manager (will be set by server on startup)
_solver_manager = None

# ---------------------------------------------------------------------------
# MATLAB-parity scenario presets
# Each entry maps directly to solver config sections that get deep-merged.
# ---------------------------------------------------------------------------
MATLAB_SCENARIOS: Dict[str, Dict[str, Any]] = {
    "tc_bump": {
        "display": "Gaussian Bump",
        "description": "Gaussian surface bump, flat bathymetry, zero flow (MATLAB tc_bump)",
        "config": {
            "initial_conditions": {
                "type": "gaussian_bump",
                "amplitude": 1.0,
                "sigma_x": 15000.0,
                "sigma_y": 15000.0,
            },
            "bathymetry": {"type": "flat", "depth": 1000.0},
            "model": {"coriolis_parameter": 0.0, "h0": 1000.0},
        },
    },
    "tc_geostrophic": {
        "display": "Geostrophic Bump",
        "description": "Gaussian bump + geostrophic velocity field, Coriolis ON (MATLAB tc_geostrophic)",
        "config": {
            "initial_conditions": {
                "type": "gaussian_bump",
                "amplitude": 1.0,
                "sigma_x": 15000.0,
                "sigma_y": 15000.0,
                "velocity": {"type": "geostrophic"},
            },
            "bathymetry": {"type": "flat", "depth": 1000.0},
            "model": {"coriolis_parameter": 1.0e-4, "h0": 1000.0},
        },
    },
    "tc_isla": {
        "display": "Island",
        "description": "Circular land island, flat sea surface, zero flow (MATLAB tc_isla)",
        "config": {
            "initial_conditions": {"type": "flat"},
            "bathymetry": {
                "type": "island",
                "depth0": 1000.0,
                "radius_frac": 0.1,
                "mode": "matlab_land",
            },
            "model": {"coriolis_parameter": 0.0, "h0": 1000.0},
        },
    },
    "tc_taylor": {
        "display": "Taylor Column",
        "description": "Cylindrical seamount (30 % height) + 3 cm/s uniform U + geostrophic level (MATLAB tc_taylor)",
        "config": {
            "initial_conditions": {
                "type": "flat",
                "velocity": {
                    "type": "uniform",
                    "params": {"u": 0.03, "v": 0.0},
                    "make_geostrophic_level_from_u": True,
                },
            },
            "bathymetry": {
                "type": "seamount",
                "depth0": 1000.0,
                "height_frac": 0.3,
                "radius_frac": 0.15,
            },
            "model": {"coriolis_parameter": 1.0e-4, "h0": 1000.0},
        },
    },
    "step": {
        "display": "Step Shelf",
        "description": "Slanted step-shelf bathymetry (MATLAB makestep), flat surface, no flow",
        "config": {
            "initial_conditions": {"type": "flat"},
            "bathymetry": {
                "type": "step",
                "depth_shallow": 200.0,
                "depth_deep": 1000.0,
            },
            "model": {"coriolis_parameter": 0.0, "h0": 1000.0},
        },
    },
}


def set_solver_manager(manager):
    """Set the global solver manager instance."""
    global _solver_manager
    _solver_manager = manager


# --- Request/Response Models ---


class ConfigUpdate(BaseModel):
    """Configuration update request."""

    grid_nx: Optional[int] = Field(None, ge=10, le=1000, description="Grid points in x")
    grid_ny: Optional[int] = Field(None, ge=10, le=1000, description="Grid points in y")
    dx: Optional[float] = Field(None, gt=0, description="Grid spacing in x (meters)")
    dy: Optional[float] = Field(None, gt=0, description="Grid spacing in y (meters)")
    dt: Optional[float] = Field(None, gt=0, description="Time step (seconds)")
    duration: Optional[float] = Field(
        None, gt=0, description="Simulation duration (seconds)"
    )
    viscosity: Optional[float] = Field(
        None, ge=0, description="Horizontal viscosity (m²/s)"
    )
    coriolis_f: Optional[float] = Field(None, description="Coriolis parameter (rad/s)")
    ic_scenario: Optional[str] = Field(
        None, description="MATLAB-parity scenario preset name"
    )


class SolverStatus(BaseModel):
    """Solver status response."""

    running: bool
    step: int
    time: float
    progress_percent: float


# --- Endpoints ---


@router.get("/scenarios")
async def list_scenarios():
    """List all available MATLAB-parity scenario presets."""
    return {
        name: {"display": info["display"], "description": info["description"]}
        for name, info in MATLAB_SCENARIOS.items()
    }


@router.get("/config")
async def get_config():
    """Get current solver configuration."""
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")
    return _solver_manager.config


@router.post("/config")
async def update_config(config: ConfigUpdate):
    """Update solver configuration."""
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")

    updates: dict = {}

    # Apply scenario preset first (lower priority than explicit overrides)
    if config.ic_scenario is not None:
        if config.ic_scenario not in MATLAB_SCENARIOS:
            raise HTTPException(
                status_code=400,
                detail=f"Unknown scenario '{config.ic_scenario}'. "
                f"Available: {list(MATLAB_SCENARIOS.keys())}",
            )
        scenario_cfg = MATLAB_SCENARIOS[config.ic_scenario]["config"]
        # Deep-merge scenario config into updates
        def deep_update(d: dict, u: dict) -> dict:
            for k, v in u.items():
                if isinstance(v, dict):
                    d[k] = deep_update(d.get(k, {}), v)
                else:
                    d[k] = v
            return d

        deep_update(updates, scenario_cfg)
        logger.info("Applying scenario preset: %s", config.ic_scenario)

    # Explicit grid / model overrides (take precedence over scenario)
    if config.grid_nx is not None:
        updates.setdefault("grid", {})["nx"] = config.grid_nx
    if config.grid_ny is not None:
        updates.setdefault("grid", {})["ny"] = config.grid_ny
    if config.dx is not None:
        updates.setdefault("grid", {})["dx"] = config.dx
    if config.dy is not None:
        updates.setdefault("grid", {})["dy"] = config.dy
    if config.dt is not None:
        updates.setdefault("model", {})["timestep"] = config.dt
    if config.duration is not None and (config.dt or 0.5) > 0:
        dt = config.dt if config.dt is not None else 0.5
        updates.setdefault("model", {})["num_steps"] = int(config.duration / dt)
    if config.viscosity is not None:
        updates.setdefault("model", {})["viscosity"] = config.viscosity
    if config.coriolis_f is not None:
        updates.setdefault("model", {})["coriolis_parameter"] = config.coriolis_f

    _solver_manager.update_config(updates)
    logger.info("Configuration updated: %s", updates)
    return {"status": "ok", "config": _solver_manager.config}


@router.get("/status")
async def get_status() -> SolverStatus:
    """Get current solver status."""
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")
    return SolverStatus(**_solver_manager.get_status())


@router.post("/control/start")
async def start_simulation():
    """Start the simulation."""
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")

    try:
        await _solver_manager.start()
        logger.info("Simulation started")
        return {"status": "started"}
    except RuntimeError as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/control/pause")
async def pause_simulation():
    """Pause the simulation."""
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")

    try:
        await _solver_manager.pause()
        logger.info("Simulation paused")
        return {"status": "paused"}
    except RuntimeError as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/control/stop")
async def stop_simulation():
    """Stop/Pause the simulation."""
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")

    try:
        if _solver_manager.state == SolverState.RUNNING:
            await _solver_manager.pause()
        logger.info("Simulation stopped (paused/resumable)")
        return {"status": "stopped"}
    except Exception as e:
        logger.error("Error in stop: %s", e)
        # Even if it fails, we return 200 to keep the UI happy
        return {"status": "stopped", "error": str(e)}


@router.post("/control/step")
async def step_simulation(n: int = 1):
    """
    Advance the simulation by *n* steps (default 1).

    If the simulation has not been initialised yet, initialises it first.
    This powers the step-by-step trace execution mode.
    """
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")
    if n < 1 or n > 10000:
        raise HTTPException(status_code=400, detail="n must be between 1 and 10000")
    try:
        await _solver_manager.step(n)
        return {
            "status": "stepped",
            "step": _solver_manager.current_step,
            "time": (
                _solver_manager.runner.state.time
                if _solver_manager.runner
                else 0.0
            ),
            "total_steps": _solver_manager.total_steps,
        }
    except RuntimeError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        logger.error("Error in step: %s", e, exc_info=True)
        raise HTTPException(status_code=500, detail=str(e))


@router.post("/control/reset")
async def reset_simulation():
    """Reset simulation to initial state."""
    if not _solver_manager:
        raise HTTPException(status_code=503, detail="Solver manager not initialized")

    try:
        await _solver_manager.reset()
        logger.info("Simulation reset")
        return {"status": "reset"}
    except Exception as e:
        logger.error("Error in reset: %s", e, exc_info=True)
        raise HTTPException(status_code=500, detail=str(e))


@router.get("/debug/health")
async def health_check():
    """Health check endpoint."""
    if not _solver_manager:
        return {"status": "error", "message": "Solver manager not initialized"}
    return {
        "status": "ok",
        "state": _solver_manager.state.value,
        "has_runner": _solver_manager.runner is not None,
        "has_task": _solver_manager.task is not None,
    }
