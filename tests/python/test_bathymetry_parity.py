from __future__ import annotations

import numpy as np
from shel.model.grid import Grid
from shel.model.initial_conditions.factory import create_bathymetry
from shel.model.state import ModelState


def make_grid(nx=30, ny=24):
    return Grid({"grid": {"nx": nx, "ny": ny, "dx": 1000.0, "dy": 1000.0}})


def test_step_bathymetry_matlab_slanted_not_vertical():
    g = make_grid(nx=40, ny=30)
    d = create_bathymetry("step").build(g)

    # In MATLAB-parity slanted mode, the number of shallow rows depends on x-column.
    shallow = d < np.max(d)
    shallow_count_left = int(shallow[:, 5].sum())
    shallow_count_right = int(shallow[:, 30].sum())

    assert shallow_count_left != shallow_count_right
    assert np.isfinite(d).all()


def test_island_bathymetry_default_has_negative_land():
    g = make_grid()
    d = create_bathymetry("island").build(g)
    assert (d < 0.0).any()


def test_island_bathymetry_shoal_mode_keeps_positive_depth():
    g = make_grid()
    d = create_bathymetry("island").build(g, mode="shoal")
    assert np.all(d > 0.0)


def test_model_state_preserves_land_mask_from_negative_depth():
    cfg = {
        "grid": {"nx": 20, "ny": 16, "dx": 1000.0, "dy": 1000.0},
        "model": {"timestep": 1.0},
    }
    state = ModelState(cfg)
    d = np.ones((16, 20)) * 100.0
    d[5:10, 7:12] = -1.0

    state.set_bathymetry(d)

    assert state.mask_t is not None
    assert np.all(state.mask_t[5:10, 7:12] == 0)
    assert np.all(state.mask_t[np.r_[0:5, 10:16], :] >= 0)
