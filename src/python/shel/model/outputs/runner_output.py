"""
Output writing logic for the SHEL model runner.

Provides :func:`write_output` which handles the per-step output pipeline:
NetCDF snapshot and Parquet time-series append.  Diagnostics are derived
directly from a live ``ModelState`` instance so the runner stays free of
I/O details.
"""

from __future__ import annotations

import logging
import os
from typing import Any, Dict

import numpy as np
from shel.io import netcdf_reader, parquet_reader
from shel.model.state import ModelState

logger = logging.getLogger(__name__)


def write_output(
    state: ModelState,
    step: int,
    output_dir: str,
    *,
    is_final: bool = False,
) -> None:
    """Write a NetCDF snapshot and append a Parquet time-series row.

    Args:
        state:      Live model state to snapshot.
        step:       Current model step number (used for file naming).
        output_dir: Directory where output files are written.
        is_final:   Informational flag; no behavioural difference currently.
    """
    os.makedirs(output_dir, exist_ok=True)

    # ---- NetCDF snapshot ------------------------------------------------
    nc_file = os.path.join(output_dir, f"state_{step:06d}.nc")
    state_dict = state.to_dict()
    netcdf_reader.write_model_state(state_dict, nc_file)
    logger.debug("NetCDF snapshot written: %s", nc_file)

    # ---- Parquet time-series row ----------------------------------------
    timeseries_file = os.path.join(output_dir, "timeseries.parquet")
    logger.debug("Computing diagnostics for step %s", step)
    try:
        timeseries_data = _build_timeseries_row(state, step)
        parquet_reader.append_timeseries(timeseries_data, timeseries_file)
    except Exception as exc:
        logger.error("Error in diagnostics output at step %s: %s", step, exc)
        raise

    logger.debug("Output written for step %s", step)


def _build_timeseries_row(state: ModelState, step: int) -> Dict[str, Any]:
    """Compute diagnostics and return a dict ready for Parquet ingestion."""
    ke = state.compute_kinetic_energy()
    pe = state.compute_potential_energy()
    te = state.compute_total_energy()
    vol = state.compute_volume()
    max_eta = float(np.max(state.eta))
    min_eta = float(np.min(state.eta))
    max_vel = float(max(np.max(np.abs(state.u)), np.max(np.abs(state.v))))
    return {
        "time": state.time,
        "step": step,
        "kinetic_energy": ke,
        "potential_energy": pe,
        "total_energy": te,
        "volume": vol,
        "max_elevation": max_eta,
        "min_elevation": min_eta,
        "max_velocity": max_vel,
    }


__all__ = ["write_output"]
