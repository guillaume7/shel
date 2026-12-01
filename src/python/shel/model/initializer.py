"""
Model initializer for SHEL.

Encapsulates all initial-condition setup: bathymetry, water-level elevation,
velocities, and optional tracers.  The ``ModelInitializer`` is passed the
already-constructed ``ModelState`` and mutates it in place, keeping the
orchestration (`ModelRunner`) free of IC details.
"""

from __future__ import annotations

import logging
from typing import Any, Dict, List

import numpy as np
from shel.model.initial_conditions.bottom import BathymetryInitialCondition
from shel.model.initial_conditions.factory import (
    _make_geostrophic_level_from_u,
    _resolve_geostrophic_level_flag,
    create_bathymetry,
    create_elevation,
    create_tracer,
    create_velocity,
)
from shel.model.initial_conditions.waterlevel import WaterlevelInitialCondition
from shel.model.state import ModelState

logger = logging.getLogger(__name__)


def _resolve_tracer_specs(config: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Return a list of tracer spec dicts from the config."""
    if not isinstance(config, dict):
        return []
    top_level = config.get("tracers")
    if isinstance(top_level, list):
        return [entry for entry in top_level if isinstance(entry, dict)]
    ic = config.get("initial_conditions", {})
    if isinstance(ic, dict) and isinstance(ic.get("tracers"), list):
        return [entry for entry in ic["tracers"] if isinstance(entry, dict)]
    return []


class ModelInitializer:
    """Sets up the initial state of a SHEL simulation.

    Responsibilities:
    - Bathymetry field construction
    - Water-level elevation field construction
    - Velocity field construction (including geostrophic adjustment)
    - Optional tracer field construction

    Usage::

        initializer = ModelInitializer(config, state)
        initializer.initialize()
    """

    def __init__(self, config: Dict[str, Any], state: ModelState, gravity: float = 9.81):
        self.config = config
        self.state = state
        self.gravity = gravity

    def initialize(self) -> None:
        """Run all IC setup steps."""
        self._init_bathymetry()
        self._init_elevation()
        self._init_velocities()
        self._init_tracers()
        logger.info("Model initialized with initial conditions")

    # ------------------------------------------------------------------
    # Private helpers
    # ------------------------------------------------------------------

    def _init_bathymetry(self) -> None:
        bathy_cfg = self.config.get("bathymetry", {})
        bathymetry_type = bathy_cfg.get("type", "flat")
        try:
            bathymetry = BathymetryInitialCondition.create(
                bathymetry_type, self.state.grid.ny, self.state.grid.nx, self.config
            )
        except ValueError:
            bathy_params = {k: v for k, v in bathy_cfg.items() if k != "type"}
            bathy_ic = create_bathymetry(bathymetry_type, **bathy_params)
            bathymetry = bathy_ic.build(self.state.grid)
            logger.info("Bathymetry initialized via new registry: %s", bathymetry_type)
        self.state.set_bathymetry(bathymetry)

    def _init_elevation(self) -> None:
        ic_cfg = self.config.get("initial_conditions", {})
        elevation_type = ic_cfg.get("type", "flat")
        try:
            elevation = WaterlevelInitialCondition.create(
                elevation_type, self.state.grid.ny, self.state.grid.nx, self.config
            )
        except ValueError:
            elev_ic = create_elevation(elevation_type)
            elevation = elev_ic.build(self.state.grid)
            logger.info("Elevation initialized via new registry: %s", elevation_type)
        self.state.set_initial_elevation(elevation)

    def _init_velocities(self) -> None:
        ic_cfg = self.config.get("initial_conditions", {})
        velocity_cfg = ic_cfg.get("velocity")
        if not isinstance(velocity_cfg, dict):
            self.state.set_initial_velocities()
            return

        velocity_type = str(velocity_cfg.get("type", "uniform")).lower()
        velocity_params = velocity_cfg.get("params", {})
        if not isinstance(velocity_params, dict):
            velocity_params = {}

        if velocity_type == "geostrophic":
            sigma_x = float(ic_cfg.get("sigma_x", 1.0))
            sigma_y = float(ic_cfg.get("sigma_y", 1.0))
            velocity_ic = create_velocity(
                velocity_type,
                gravity=float(self.config.get("model", {}).get("gravity", self.gravity)),
                sigma_x=sigma_x,
                sigma_y=sigma_y,
            )
            u0, v0 = velocity_ic.build(
                self.state.grid,
                eta=self.state.eta,
                coriolis=self.state.coriolis,
            )
        else:
            velocity_ic = create_velocity(velocity_type, **velocity_params)
            u0, v0 = velocity_ic.build(self.state.grid)

        self.state.set_initial_velocities(u0, v0)

        if _resolve_geostrophic_level_flag(self.config, velocity_cfg):
            mask_t = getattr(self.state, "mask_t", None)
            mask_u = getattr(self.state, "mask_u", None)
            if mask_t is None:
                mask_t = (self.state.d > 0.0).astype(int)
            if mask_u is None:
                mask_u = np.ones(
                    (self.state.grid.ny, self.state.grid.nx + 1), dtype=int
                )
            eta_geo = _make_geostrophic_level_from_u(
                eta=self.state.eta,
                u=self.state.u,
                mask_t=mask_t.astype(int),
                mask_u=mask_u.astype(int),
                dy=float(self.state.grid.dy),
                coriolis=self.state.coriolis,
                gravity=float(
                    self.config.get("model", {}).get("gravity", self.gravity)
                ),
            )
            self.state.set_initial_elevation(eta_geo)

    def _init_tracers(self) -> None:
        tracer_specs = _resolve_tracer_specs(self.config)
        for idx, tracer_spec in enumerate(tracer_specs):
            tracer_name = str(tracer_spec.get("name", "uniform"))
            tracer_params = tracer_spec.get("params", {})
            tracer_key = str(tracer_spec.get("key", f"tracer_{idx}"))
            tracer_field = create_tracer(tracer_name, **tracer_params).build(
                self.state.grid
            )
            self.state.add_tracer(tracer_key, tracer_field)
