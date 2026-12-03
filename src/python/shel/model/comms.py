"""
ZeroMQ communication layer for the SHEL model runner.

``RunnerCommunicator`` wraps a :class:`~shel.io.pubsub.SHELPublisher`
and exposes high-level methods for publishing live state updates and
progress events.  The object is *optional*: if ZeroMQ is disabled in
config, or if setup fails, ``active`` returns ``False`` and every publish
call is a no-op.
"""

from __future__ import annotations

import logging
from typing import Any, Dict, List, Union

import numpy as np

logger = logging.getLogger(__name__)

#: Maximum grid dimension used when downsampling fields for ZeroMQ messages.
_DOWNSAMPLE_MAX_DIM: int = 50


class RunnerCommunicator:
    """ZeroMQ publisher wrapper for the model runner.

    Usage::

        comms = RunnerCommunicator(config)
        if comms.active:
            comms.publish_state_update(state, step, num_steps)
            comms.publish_final(state, num_steps)
    """

    def __init__(self, config: Dict[str, Any]) -> None:
        self.config = config
        self._publisher = None
        if config.get("communication", {}).get("enable_zmq", True):
            self._setup()

    # ------------------------------------------------------------------
    # Public interface
    # ------------------------------------------------------------------

    @property
    def active(self) -> bool:
        """``True`` when the ZeroMQ publisher is operational."""
        return self._publisher is not None

    def publish_state_update(self, state: Any, step: int, num_steps: int) -> None:
        """Publish current fields, diagnostics, and progress to all subscribers.

        Args:
            state:      Live ``ModelState`` instance.
            step:       Current step number.
            num_steps:  Total number of steps (used for percentage).
        """
        if not self.active:
            return
        try:
            self._publisher.send_eta(state.time, state.eta)
            self._publisher.send_velocity(state.time, state.u, state.v)
            self._publisher.send_diag_global(
                state.time,
                float(state.compute_total_energy()),
                (
                    float(state.compute_enstrophy())
                    if hasattr(state, "compute_enstrophy")
                    else 0.0
                ),
                float(state.compute_volume()),
            )
            percent = (step / num_steps) * 100 if num_steps > 0 else 0.0
            self._publisher.send_progress(
                step, state.time, f"Step {step}/{num_steps}", percent
            )
        except Exception as exc:
            logger.warning("Failed to publish state update at step %s: %s", step, exc)

    def publish_final(self, state: Any, num_steps: int) -> None:
        """Publish a 100 % progress event at the end of the run.

        Args:
            state:      Live ``ModelState`` instance.
            num_steps:  Total number of steps completed.
        """
        if not self.active:
            return
        try:
            self._publisher.send_progress(
                num_steps,
                state.time,
                f"Completed: {num_steps} steps",
                100.0,
            )
        except Exception as exc:
            logger.warning("Failed to publish final update: %s", exc)

    def downsample_fields(
        self, state: Any
    ) -> Dict[str, Union[List[float], int]]:
        """Downsample model fields for compact ZeroMQ message payloads.

        Fields are downsampled to at most :data:`_DOWNSAMPLE_MAX_DIM`
        elements in each dimension to keep message sizes manageable.

        Args:
            state: Live ``ModelState`` instance.

        Returns:
            Dict with keys ``eta``, ``u``, ``v``, ``stride_x``, ``stride_y``.
        """
        ny, nx = state.grid.ny, state.grid.nx
        stride_y = max(1, ny // _DOWNSAMPLE_MAX_DIM)
        stride_x = max(1, nx // _DOWNSAMPLE_MAX_DIM)
        return {
            "eta": state.eta[::stride_y, ::stride_x].tolist(),
            "u": state.u[::stride_y, ::stride_x].tolist(),
            "v": state.v[::stride_y, ::stride_x].tolist(),
            "stride_x": stride_x,
            "stride_y": stride_y,
        }

    # ------------------------------------------------------------------
    # Private helpers
    # ------------------------------------------------------------------

    def _setup(self) -> None:
        from shel.io.pubsub import SHELPublisher

        port = self.config.get("communication", {}).get("zmq_pub_port", 5556)
        try:
            self._publisher = SHELPublisher(port=port)
            logger.info("ZeroMQ publisher started on port %s", port)
        except Exception as exc:
            logger.error("Failed to setup ZeroMQ publisher: %s", exc)
            self._publisher = None


__all__ = ["RunnerCommunicator"]
