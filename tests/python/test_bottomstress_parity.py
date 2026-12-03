import numpy as np
from shel.model.solvers.common.ministep import explicit_step
from shel.model.solvers.momentum.friction import (
    apply_nonreversing_bottomstress_limiter,
    bottomstress_loglaw,
)


def test_bottomstress_loglaw_matches_formula_with_cd_floor():
    u = np.array([[0.0, 2.0], [3.0, -4.0]])
    v = np.array([[1.0, 0.5], [0.0, 1.0]])
    H = np.array([[10.0, 20.0], [15.0, 8.0]])
    lb = 0.01
    karman = 0.4

    stress = bottomstress_loglaw(u, v, H, lb=lb, karman=karman)

    cd = karman / np.log((0.5 * H + lb) / lb)
    cd = np.maximum(cd * cd, 0.0025)
    expected = cd * np.sqrt(u * u + v * v) * u
    assert np.allclose(stress, expected)


def test_nonreversing_limiter_matches_matlab_rule():
    rhs = np.array([2.0, -3.0, 0.0, 1.0])
    stress = np.array([0.5, 10.0, 5.0, 2.0])
    mask = np.array([1.0, 1.0, 1.0, 1.0])

    out = apply_nonreversing_bottomstress_limiter(rhs, stress, mask)
    expected = np.array([1.5, -13.0, 0.0, 0.0])
    assert np.allclose(out, expected)


def test_explicit_step_loglaw_friction_reduces_velocity_tendency():
    ny, nx = 6, 8
    dx = dy = 1.0
    dt = 0.05

    H = np.ones((ny, nx)) * 10.0
    eta = np.tile(np.linspace(0.5, -0.5, nx), (ny, 1))

    U0 = np.ones((ny, nx + 1)) * 50.0
    V0 = np.zeros((ny + 1, nx))

    eta_lin, U_lin, _, _ = explicit_step(
        eta,
        H,
        U0,
        V0,
        dt=dt,
        dx=dx,
        dy=dy,
        g=9.81,
        r=0.0,
        nu=0.0,
        enable_advection=False,
        friction_mode="linear",
    )

    eta_log, U_log, _, _ = explicit_step(
        eta,
        H,
        U0,
        V0,
        dt=dt,
        dx=dx,
        dy=dy,
        g=9.81,
        r=0.0,
        nu=0.0,
        enable_advection=False,
        friction_mode="loglaw",
        lb=0.01,
        karman=0.4,
    )

    assert np.allclose(eta_log, eta_lin)
    interior = U_lin[:, 1:-1]
    interior_log = U_log[:, 1:-1]
    assert np.all(interior_log <= interior + 1e-12)
    assert np.all(interior_log >= 0.0)
