"""
Model runner for SHEL.

:class:`ModelRunner` is a thin orchestrator that wires together the
model components:

- :class:`~shel.model.state.ModelState` — state container
- :class:`~shel.model.initializer.ModelInitializer` — IC setup
- :mod:`~shel.model.solvers.time.leapfrog` — time integration
- :mod:`~shel.model.outputs.runner_output` — NetCDF / Parquet I/O
- :class:`~shel.model.comms.RunnerCommunicator` — ZeroMQ publishing

Each concern lives in its own module; this file contains only the main
loop and glue code.
"""

from __future__ import annotations

import logging
import os
import time
from typing import Any, Dict

import numpy as np
from shel.model.boundary_conditions import get_bc
from shel.model.comms import RunnerCommunicator
from shel.model.initializer import ModelInitializer
from shel.model.outputs.runner_output import write_output
from shel.model.solvers.common.stepper import (
    apply_tracer_bc_per_side,
    resolve_bc_sides_from_config,
)
from shel.model.solvers.time.leapfrog import leapfrog_step_with_config
from shel.model.solvers.tracer.core import compute_tracer_ft
from shel.model.state import ModelState

logger = logging.getLogger(__name__)


def _resolve_tracer_diffusivity(config: Dict[str, Any]) -> float:
    """Return the tracer diffusivity from config, defaulting to 0."""
    model_cfg = config.get("model", {}) if isinstance(config, dict) else {}
    tracer_cfg = config.get("tracer", {}) if isinstance(config, dict) else {}
    for candidate in (
        model_cfg.get("tracer_diffusivity"),
        model_cfg.get("tracer_diffusion"),
        tracer_cfg.get("diffusivity"),
        tracer_cfg.get("K"),
    ):
        if candidate is not None:
            return float(candidate)
    return 0.0


class ModelRunner:
    """Thin orchestrator for the SHEL simulation loop.

    Responsibilities:
    - Compose model components (state, initializer, comms, output).
    - Drive the leapfrog time loop.
    - Advance tracers on their own adaptive schedule.
    - Emit output and ZeroMQ messages at configured intervals.

    All IC logic lives in :class:`~shel.model.initializer.ModelInitializer`,
    all I/O in :mod:`~shel.model.outputs.runner_output`, and all ZeroMQ
    work in :class:`~shel.model.comms.RunnerCommunicator`.
    """

    def __init__(self, config: Dict[str, Any]) -> None:
        self.config = config

        # ---- State ----------------------------------------------------------
        self.state = ModelState(config)

        # ---- Solver parameters ----------------------------------------------
        self.dt = config["model"]["timestep"]
        self.g = config["model"].get("gravity", 9.81)
        self.nu_visc = config["model"].get("viscosity", 0.0)
        self.r = config["model"].get("bottom_drag_coef", 0.0)
        self.f_param = config["model"].get("coriolis_parameter", 0.0)
        self.tracer_diffusivity = _resolve_tracer_diffusivity(config)
        self._tracer_next_time = 2.0 * self.dt
        self._tracer_iterations = 0
        self._u_avg: np.ndarray | None = None
        self._v_avg: np.ndarray | None = None

        # ---- BC strategy instances (used by leapfrog internals) -------------
        self.bc_sides = resolve_bc_sides_from_config(config)
        self._bc_momentum_by_type: Dict[str, Any] = {}
        self._bc_eta_by_type: Dict[str, Any] = {}
        for bct in set(self.bc_sides.values()):
            m_cls, e_cls = get_bc(bct)
            if m_cls is not None:
                self._bc_momentum_by_type[bct] = m_cls()
            if e_cls is not None:
                self._bc_eta_by_type[bct] = e_cls()

        # ---- Component objects ----------------------------------------------
        self._initializer = ModelInitializer(config, self.state, gravity=self.g)
        self._comms = RunnerCommunicator(config)

        logger.info("Model runner initialized")

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def initialize(self) -> None:
        """Delegate all IC setup to :class:`~shel.model.initializer.ModelInitializer`."""
        self._initializer.initialize()
        self._u_avg = np.array(self.state.u, copy=True)
        self._v_avg = np.array(self.state.v, copy=True)

    def run(self) -> None:
        """Run the model for the configured number of time steps."""
        num_steps = self.config["model"]["num_steps"]
        output_interval = self.config["model"].get("output_interval", 10)
        output_dir = self.config.get("output", {}).get("directory", "./output")
        output_enabled = self.config.get("output", {}).get("enabled", True)

        os.makedirs(output_dir, exist_ok=True)

        start_time = time.time()
        last_output_time = start_time

        # Step-0 snapshot (MATLAB parity: snapshot_000000 is pre-step state)
        if output_enabled:
            write_output(self.state, 0, output_dir)

        logger.info("Starting model run: %s steps", num_steps)
        for step in range(1, num_steps + 1):
            self._advance_timestep()
            self.state.time += self.dt
            self.state.step = step
            self._advance_tracers()
            self._update_running_velocity_average(step)

            if step % output_interval == 0:
                if output_enabled:
                    write_output(self.state, step, output_dir)

                self._comms.publish_state_update(self.state, step, num_steps)

                current_time = time.time()
                steps_per_second = output_interval / (current_time - last_output_time)
                last_output_time = current_time
                elapsed = current_time - start_time
                remaining = elapsed * num_steps / (step + 1) - elapsed
                logger.info(
                    "Step %s/%s (%.1f%%) - %.1f steps/s - Elapsed: %.1fs - Remaining: %.1fs",
                    step,
                    num_steps,
                    step / num_steps * 100,
                    steps_per_second,
                    elapsed,
                    remaining,
                )

        # Final snapshot when the last step wasn't already an output step
        if output_enabled and (num_steps % output_interval != 0):
            write_output(self.state, num_steps, output_dir, is_final=True)

        self._comms.publish_final(self.state, num_steps)

        total_time = time.time() - start_time
        logger.info(
            "Model run completed: %s steps in %.1fs (%.1f steps/s)",
            num_steps,
            total_time,
            num_steps / total_time,
        )

    # ------------------------------------------------------------------
    # Internal time-integration helpers
    # ------------------------------------------------------------------

    def _advance_timestep(self) -> None:
        """Advance by one leapfrog step and cycle all time-level arrays.

        Matches MATLAB ``ComputeLeapfrog`` in ``model_handles.m``:

        1. Compute spatial RHS at level *n*.
        2. Leapfrog: advance from *n-1* with 2·dt.
        3. Apply Asselin filter to level *n* (middle).
        4. Cycle time levels:
           - old  ← filtered *n*  (eta, u, v)
           - curr ← new *n+1*    (eta, u, v)
           - H_old ← **unfiltered** H at level *n*  (MATLAB: ``H_old = H``)
           - H     ← H at new level *n+1*
        """
        asselin_nu = self.config.get("model", {}).get("asselin_coefficient", 0.1)

        # Preserve unfiltered H at level n before overwrite (MATLAB: H_old = H)
        H_n = self.state.H

        eta_np1, U_np1, V_np1, eta_n_f, U_n_f, V_n_f = leapfrog_step_with_config(
            eta_nm1=self.state.eta_old,
            eta_n=self.state.eta,
            U_nm1=self.state.u_old,
            U_n=self.state.u,
            V_nm1=self.state.v_old,
            V_n=self.state.v,
            H=self.state.H,
            dx=self.state.grid.dx,
            dy=self.state.grid.dy,
            dt=self.dt,
            g=self.g,
            nu_visc=self.nu_visc,
            r=self.r,
            f=self.state.coriolis if hasattr(self.state, "coriolis") else None,
            enable_coriolis=(self.f_param != 0.0),
            config=self.config,
            d=self.state.d,
            mask_u=self.state.mask_u,
            mask_v=self.state.mask_v,
            H_old=self.state.H_old,
            asselin_nu=asselin_nu,
        )

        # Cycle: Asselin-filtered middle level becomes the new "old"
        self.state.eta_old = eta_n_f
        self.state.u_old = U_n_f
        self.state.v_old = V_n_f

        # New current level
        self.state.eta = eta_np1
        self.state.u = U_np1
        self.state.v = V_np1

        # Water-column height cycling (MATLAB pattern)
        self.state.H_old = H_n
        self.state.H = eta_np1 + self.state.d

    def _update_running_velocity_average(self, step: int) -> None:
        """Maintain MATLAB ``ComputeDiagnostics.m:86-87`` running velocity average."""
        if self._u_avg is None or self._v_avg is None:
            self._u_avg = np.array(self.state.u, copy=True)
            self._v_avg = np.array(self.state.v, copy=True)
            return
        self._u_avg = ((step - 1) * self._u_avg + self.state.u) / float(step)
        self._v_avg = ((step - 1) * self._v_avg + self.state.v) / float(step)

    def _advance_tracers(self) -> None:
        """Advance all tracers one step using an adaptive sub-schedule."""
        if not self.state.tracers:
            return
        if self.state.time < self._tracer_next_time:
            return

        ny, nx = self.state.grid.ny, self.state.grid.nx
        mask_t = getattr(self.state, "mask_t", np.ones((ny, nx), dtype=float)).astype(float)
        mask_u = getattr(self.state, "mask_u", np.ones((ny, nx + 1), dtype=float)).astype(float)
        mask_v = getattr(self.state, "mask_v", np.ones((ny + 1, nx), dtype=float)).astype(float)
        bc_sides = resolve_bc_sides_from_config(self.config)
        model_cfg = self.config.get("model", {}) if isinstance(self.config, dict) else {}
        ob_numerics = str(
            model_cfg.get(
                "open_boundary_numerics",
                self.config.get("open_boundary_numerics", "legacy")
                if isinstance(self.config, dict)
                else "legacy",
            )
        ).lower()
        u_tr = (
            self._u_avg
            if (ob_numerics == "matlab" and self._u_avg is not None)
            else self.state.u
        )
        v_tr = (
            self._v_avg
            if (ob_numerics == "matlab" and self._v_avg is not None)
            else self.state.v
        )

        max_dttr = 0.0
        updated: Dict[str, Any] = {}
        for name, field in self.state.tracers.items():
            tracer_new, dttr = compute_tracer_ft(
                tracer=field,
                h=self.state.H,
                h_new=self.state.H,
                u=u_tr,
                v=v_tr,
                mask_t=mask_t,
                mask_u=mask_u,
                mask_v=mask_v,
                diffusivity=self.tracer_diffusivity,
                dx=self.state.grid.dx,
                dy=self.state.grid.dy,
                dt=self.dt,
            )
            if ob_numerics != "matlab":
                apply_tracer_bc_per_side(
                    tracer_new,
                    bc_sides=bc_sides,
                    C_old=field,
                    U=u_tr,
                    V=v_tr,
                    dt=self.dt,
                    dx=self.state.grid.dx,
                    dy=self.state.grid.dy,
                )
            updated[name] = tracer_new
            max_dttr = max(max_dttr, dttr)

        self.state.tracers.update(updated)
        self._tracer_iterations += 1
        self._tracer_next_time = self.state.time + (max_dttr if max_dttr > 0.0 else self.dt)


def run(config: Dict[str, Any]) -> None:
    """Entry point: create, initialize, and run the model.

    Args:
        config: Configuration dictionary.
    """
    runner = ModelRunner(config)
    runner.initialize()
    runner.run()
