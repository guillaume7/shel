import numpy as np
from shel.model.forcings.bottom import linear_drag, quadratic_drag
from shel.model.forcings.surface import (
    surface_pressure,
    wind_stress,
    wind_stress_matlab,
)


def test_wind_stress_scalar():
    tau = wind_stress(10.0, 2.0)
    assert np.isclose(tau, 1.225 * 1.3e-3 * 8.0 * 8.0)


def test_wind_stress_vector():
    U_air = np.array([10.0, 0.0])
    U_surface = np.array([2.0, 0.0])
    tau = wind_stress(U_air, U_surface)
    assert np.allclose(tau, [1.225 * 1.3e-3 * 8.0 * 8.0, 0.0])


def test_surface_pressure():
    assert np.isclose(surface_pressure(101325.0), 0.0)
    assert np.isclose(surface_pressure(101425.0), 100.0)


def test_wind_stress_matlab_low_speed_branch():
    u = 4.0
    v = 0.0
    tau = wind_stress_matlab(u, v, rho0=1000.0, rho_air=1.225)
    cd = 1e-3 * (-0.26097 * 4.0 + 2.4316)
    expected = cd * (1.225 / 1000.0) * 4.0 * 4.0
    assert np.isclose(tau, expected)


def test_wind_stress_matlab_high_speed_branch():
    u = 8.0
    v = 6.0
    vmod = np.sqrt(u * u + v * v)
    tau = wind_stress_matlab(u, v, rho0=1000.0, rho_air=1.225)
    cd = 1e-3 * (0.064986 * vmod + 0.44053)
    expected = cd * (1.225 / 1000.0) * vmod * u
    assert np.isclose(tau, expected)


def test_linear_drag():
    U = np.array([1.0, -2.0])
    r = 0.01
    drag = linear_drag(U, r)
    assert np.allclose(drag, [-0.01, 0.02])


def test_quadratic_drag():
    U = np.array([2.0, -3.0])
    Cd = 0.0025
    H = 10.0
    drag = quadratic_drag(U, Cd, H)
    expected = -Cd * np.abs(U) * U / H
    assert np.allclose(drag, expected)
