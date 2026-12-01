"""Regression tests for calibration parity fixes (CylinderTracer, diagnostics land masking, ModelRunner tracer)."""

from __future__ import annotations

import numpy as np
import xarray as xr

from shel.model.diagnostics import IntegratedDiagnostics
from shel.model.grid import Grid
from shel.model.initial_conditions.factory import build_initial_state
from shel.model.model_runner import ModelRunner


def test_cylinder_tracer_matches_matlab_radius_geometry():
    cfg = {"grid": {"nx": 11, "ny": 11, "dx": 1000.0, "dy": 1000.0}}
    grid = Grid(cfg)
    state = build_initial_state(
        {
            "bathymetry": {"name": "bump", "params": {"depth0": 100.0, "amp": 0.0}},
            "elevation": {"name": "flat"},
            "tracers": [
                {
                    "name": "cylinder",
                    "key": "tracer",
                    "params": {"radius": 2500.0, "x_offset": 0.0, "y_offset": 0.0, "c0": 1.0},
                }
            ],
        },
        grid,
    )
    tr = state["tracer"]
    assert tr.shape == (11, 11)
    assert tr[5, 5] == 1.0
    assert tr[0, 0] == 0.0
    assert set(np.unique(tr)).issubset({0.0, 1.0})


def test_integrated_diagnostics_masks_negative_land_depth():
    grid = Grid({"grid": {"nx": 6, "ny": 6, "dx": 1000.0, "dy": 1000.0}})
    # Outer ring is land (mask == 1, depth = -99.0), interior is water (mask == 0, depth = 100.0)
    grid.mask = np.ones((6, 6), dtype=int)
    grid.mask[1:-1, 1:-1] = 0

    H = np.full((6, 6), -99.0, dtype=float)
    H[1:-1, 1:-1] = 100.0
    eta = np.full((6, 6), 2.0, dtype=float)  # non-zero even on land to test masking
    u = np.zeros((6, 7), dtype=float)
    v = np.zeros((7, 6), dtype=float)
    u[1:-1, 2:-2] = 0.5

    ke = IntegratedDiagnostics.kinetic_energy(u, v, H, grid, rho=1000.0)
    pe = IntegratedDiagnostics.potential_energy(eta, grid, gravity=9.81, rho=1000.0)
    vol = IntegratedDiagnostics.volume(H, grid)

    assert ke > 0.0
    # Only the 16 wet cells (4x4) should contribute to PE and volume
    expected_pe = 0.5 * 1000.0 * 9.81 * (2.0**2) * (16 * 1000.0 * 1000.0)
    expected_vol = 100.0 * (16 * 1000.0 * 1000.0)
    assert np.isclose(pe, expected_pe, rtol=1e-12)
    assert np.isclose(vol, expected_vol, rtol=1e-12)

    m_sc = IntegratedDiagnostics.matlab_scalars(u, v, eta, H, grid, gravity=9.81, rho=1033.0)
    assert np.isclose(m_sc["volume"], 2.0 * (16 * 1000.0 * 1000.0), rtol=1e-12)
    assert np.isclose(
        m_sc["iPe"],
        0.5 * 1033.0 * 9.81 * (2.0**2) * (16 * 1000.0 * 1000.0),
        rtol=1e-12,
    )
    assert m_sc["iKe"] > 0.0


def test_model_runner_matlab_tracer_persists_to_netcdf(tmp_path):
    cfg = {
        "grid": {"nx": 15, "ny": 15, "dx": 20000.0, "dy": 20000.0},
        "model": {
            "timestep": 500.0,
            "num_steps": 10,
            "output_interval": 10,
            "gravity": 9.81,
            "coriolis_parameter": 1.0e-4,
            "viscosity": 100.0,
            "rho0": 1033.0,
            "asselin_coefficient": 0.1,
            "open_boundary_numerics": "matlab",
            "bottom_stress_scheme": "linear",
            "bottom_drag_coef": 0.0,
            "wind_stress_scheme": "matlab",
            "uwind": 5.0,
            "vwind": 5.0,
            "rho_air": 1.225,
            "tracer_diffusivity": 5000.0,
        },
        "boundary_conditions": {
            "west": "radiative",
            "east": "radiative",
            "south": "radiative",
            "north": "radiative",
        },
        "initial_conditions": {
            "bathymetry": {"name": "bump", "params": {"depth0": 10.0, "amp": 0.0}},
            "elevation": {
                "name": "gaussian",
                "params": {"amp": 0.01, "sigma": 40000.0},
            },
            "tracers": [
                {
                    "name": "cylinder",
                    "key": "tracer",
                    "params": {"radius": 60000.0, "x_offset": 0.0, "y_offset": 0.0, "c0": 1.0},
                }
            ],
        },
        "comms": {"enabled": False},
        "output": {
            "enabled": True,
            "directory": str(tmp_path),
            "format": "netcdf",
            "save_diagnostics": True,
        },
    }
    runner = ModelRunner(cfg)
    runner.initialize()
    runner.run()

    nc_path = tmp_path / "state_000010.nc"
    assert nc_path.exists()
    with xr.open_dataset(nc_path) as ds:
        assert "tracer" in ds.data_vars
        tr = ds["tracer"].values
        assert tr.shape == (15, 15)
        assert np.all(np.isfinite(tr))
        assert np.max(tr) > 0.0
    assert (tmp_path / "timeseries.parquet").exists()
