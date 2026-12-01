import numpy as np
from shel.model.solvers.common.ministep import explicit_step


def test_matlab_windstress_adds_positive_u_momentum_from_rest():
    ny, nx = 6, 8
    H = np.ones((ny, nx)) * 10.0
    eta = np.zeros((ny, nx))
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))

    _, U_none, _, _ = explicit_step(
        eta,
        H,
        U,
        V,
        dt=0.1,
        dx=1.0,
        dy=1.0,
        g=9.81,
        r=0.0,
        nu=0.0,
        enable_advection=False,
        wind_stress_scheme="none",
        uwind=10.0,
        vwind=0.0,
    )

    _, U_wind, _, _ = explicit_step(
        eta,
        H,
        U,
        V,
        dt=0.1,
        dx=1.0,
        dy=1.0,
        g=9.81,
        r=0.0,
        nu=0.0,
        enable_advection=False,
        wind_stress_scheme="matlab",
        uwind=10.0,
        vwind=0.0,
        rho0=1000.0,
        rho_air=1.225,
    )

    assert np.allclose(U_none, 0.0)
    # MATLAB ComputeTimeU_FT updates interior faces [1:-1, 1:-1] only
    assert np.all(U_wind[1:-1, 1:-1] > 0.0)
    assert np.allclose(U_wind[0, :], 0.0)
    assert np.allclose(U_wind[-1, :], 0.0)


def test_matlab_windstress_adds_positive_v_momentum_from_rest():
    ny, nx = 6, 8
    H = np.ones((ny, nx)) * 10.0
    eta = np.zeros((ny, nx))
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))

    _, _, V_wind, _ = explicit_step(
        eta,
        H,
        U,
        V,
        dt=0.1,
        dx=1.0,
        dy=1.0,
        g=9.81,
        r=0.0,
        nu=0.0,
        enable_advection=False,
        wind_stress_scheme="matlab",
        uwind=0.0,
        vwind=7.0,
        rho0=1000.0,
        rho_air=1.225,
    )

    assert np.all(V_wind[1:-1, 1:-1] > 0.0)
    assert np.allclose(V_wind[:, 0], 0.0)
    assert np.allclose(V_wind[:, -1], 0.0)
