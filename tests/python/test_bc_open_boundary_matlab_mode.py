import numpy as np
from shel.model.boundary_conditions import get_bc
from shel.model.solvers.common.stepper import explicit_step_with_config


def test_radiative_eta_matlab_mode_west_sign_matches_computeob_u():
    ny, nx = 4, 8
    H = np.ones((ny, nx)) * 16.0
    g = 9.81
    dt = 0.1
    dx = 2.0
    dy = 2.0

    e_cls = get_bc("radiative")[1]
    assert e_cls is not None
    bc = e_cls()

    eta_old = np.tile(np.arange(nx), (ny, 1)).astype(float)
    eta_next = eta_old.copy()

    bc.apply_side_eta(
        eta_next,
        "west",
        eta_old=eta_old,
        H=H,
        g=g,
        dt=dt,
        dx=dx,
        dy=dy,
        ob_numerics="matlab",
    )

    c = np.sqrt(g * H[:, 0])
    r = c * dt / dx
    expected = eta_old[:, 0] - r * (eta_old[:, 0] - eta_old[:, 1])
    np.testing.assert_allclose(eta_next[:, 0], expected)


def test_flather_momentum_matlab_mode_uses_signed_sqrt_g_over_h_eta():
    ny, nx = 5, 7
    H = np.full((ny, nx), 10.0)
    g = 9.81
    U_old = np.zeros((ny, nx + 1))
    V_old = np.zeros((ny + 1, nx))
    U = U_old.copy()
    V = V_old.copy()
    eta_old = np.zeros((ny, nx))
    eta_old[:, -1] = 0.2

    m_cls, _ = get_bc("flather")
    assert m_cls is not None
    bc = m_cls()

    bc.apply_side(
        U,
        V,
        "east",
        U_old=U_old,
        V_old=V_old,
        H=H,
        g=g,
        dt=1.0,
        dx=1.0,
        dy=1.0,
        eta_old=eta_old,
        eta_ext=None,
        ob_numerics="matlab",
    )

    expected = np.sqrt(g / H[:, -1]) * eta_old[:, -1]
    np.testing.assert_allclose(U[:, -1], expected)


def test_stepper_with_matlab_ob_mode_updates_radiative_and_flather_sides():
    ny, nx = 6, 10
    eta = np.zeros((ny, nx))
    H = np.ones((ny, nx)) * 10.0
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))

    eta[:, 1] = 0.2

    cfg = {
        "model": {
            "open_boundary_numerics": "matlab",
        },
        "boundary_conditions": {
            "west": "radiative",
            "east": "flather",
            "south": "closed",
            "north": "closed",
        },
    }

    eta1, U1, V1, _ = explicit_step_with_config(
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
        f=None,
        enable_coriolis=False,
        config=cfg,
    )

    assert np.any(eta1[:, 0] != eta[:, 0])
    assert np.all(U1[:, -1] == 0.0)


def test_radiatetan_matlab_mode_west_updates_tangential_v():
    ny, nx = 6, 8
    g = 9.81
    dt = 0.1
    dx = dy = 1.0
    H_old = np.ones((ny, nx)) * 10.0
    H_new = H_old.copy()

    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))
    U_old = U.copy()
    V_old = V.copy()

    V_old[1:-1, 0] = 1.0
    V_old[1:-1, 1] = 0.2

    m_cls, _ = get_bc("radiative")
    assert m_cls is not None
    bc = m_cls()
    bc.apply_side(
        U,
        V,
        "west",
        U_old=U_old,
        V_old=V_old,
        H=H_old,
        H_old=H_old,
        H_new=H_new,
        g=g,
        dt=dt,
        dx=dx,
        dy=dy,
        ob_numerics="matlab",
        ob_radiative_tangential=True,
    )

    depth_old = H_old[1:, 0] + H_old[:-1, 0]
    c = np.sqrt(g * 0.5 * depth_old)
    expected = (V_old[1:-1, 0] * depth_old - (dt / dx) * c * (V_old[1:-1, 0] - V_old[1:-1, 1])) / depth_old
    np.testing.assert_allclose(V[1:-1, 0], expected)


def test_radiatetan_with_flather_normal_matlab_mode():
    ny, nx = 6, 8
    g = 9.81
    dt = 0.1
    dx = dy = 1.0
    H_old = np.ones((ny, nx)) * 10.0
    H_new = H_old.copy()

    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))
    U_old = U.copy()
    V_old = V.copy()
    eta_new = np.zeros((ny, nx))
    eta_new[:, -1] = 0.1

    V_old[1:-1, -1] = 0.8
    V_old[1:-1, -2] = 0.1

    m_cls, _ = get_bc("flather")
    assert m_cls is not None
    bc = m_cls()
    bc.apply_side(
        U,
        V,
        "east",
        U_old=U_old,
        V_old=V_old,
        H=H_old,
        H_old=H_old,
        H_new=H_new,
        g=g,
        dt=dt,
        dx=dx,
        dy=dy,
        eta_old=np.zeros((ny, nx)),
        eta_new=eta_new,
        ob_numerics="matlab",
        ob_radiative_tangential=True,
    )

    normal_expected = np.sqrt(g / H_new[:, -1]) * eta_new[:, -1]
    np.testing.assert_allclose(U[:, -1], normal_expected)

    depth_old = H_old[1:, -1] + H_old[:-1, -1]
    c = np.sqrt(g * 0.5 * depth_old)
    tang_expected = (V_old[1:-1, -1] * depth_old - (dt / dx) * c * (V_old[1:-1, -1] - V_old[1:-1, -2])) / depth_old
    np.testing.assert_allclose(V[1:-1, -1], tang_expected)


def test_gwe_flather_runs_eta_before_flather_and_refreshes_H():
    """Verify MATLAB ComputeOB_U sequential order: radiatelevel -> H_new -> Flather."""
    ny, nx = 6, 8
    g = 9.81
    dt = 0.1
    dx = dy = 1.0
    d = np.full((ny, nx), 10.0)
    eta = np.zeros((ny, nx))
    eta[:, -2] = 0.25  # interior neighbor pulse next to east boundary
    H = d + eta
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))

    cfg = {
        "model": {"open_boundary_numerics": "matlab"},
        "boundary_conditions": {
            "west": "closed",
            "east": "gwe_flather",
            "south": "closed",
            "north": "closed",
        },
    }

    eta1, U1, V1, H1 = explicit_step_with_config(
        eta,
        H,
        U,
        V,
        dt=dt,
        dx=dx,
        dy=dy,
        g=g,
        enable_advection=False,
        config=cfg,
        d=d,
    )

    # 1. East eta must be updated by GWE radiation from eta[:, -2]
    c_e = np.sqrt(g * H[:, -1])
    expected_eta_e = eta[:, -1] - (c_e * dt / dx) * (eta[:, -1] - eta[:, -2])
    np.testing.assert_allclose(eta1[:, -1], expected_eta_e)

    # 2. Returned H1 must reflect the radiated boundary eta1 (not stale pre-OB H)
    np.testing.assert_allclose(H1[:, -1], d[:, -1] + expected_eta_e)

    # 3. East Flather normal velocity must consume the FRESH eta1 and H1 (non-zero!)
    expected_u_e = np.sqrt(g / H1[:, -1]) * eta1[:, -1]
    assert np.all(expected_u_e > 0.0)
    np.testing.assert_allclose(U1[:, -1], expected_u_e)


def test_neumann_bc_copies_interior_velocity_with_mask():
    ny, nx = 5, 6
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))
    U[:, 1] = 0.4
    U[:, -2] = -0.3
    V[1, :] = 0.2
    V[-2, :] = -0.5

    mask_u = np.ones_like(U)
    mask_u[0, 0] = 0.0
    mask_v = np.ones_like(V)
    mask_v[-1, 0] = 0.0

    m_cls, _ = get_bc("neumann")
    assert m_cls is not None
    bc = m_cls()
    bc.apply_side(U, V, "west", mask_u=mask_u, mask_v=mask_v)
    bc.apply_side(U, V, "east", mask_u=mask_u, mask_v=mask_v)
    bc.apply_side(U, V, "south", mask_u=mask_u, mask_v=mask_v)
    bc.apply_side(U, V, "north", mask_u=mask_u, mask_v=mask_v)

    assert U[0, 0] == 0.0
    np.testing.assert_allclose(U[1:, 0], 0.4)
    np.testing.assert_allclose(U[:, -1], -0.3)
    np.testing.assert_allclose(V[0, :], 0.2)
    assert V[-1, 0] == 0.0
    np.testing.assert_allclose(V[-1, 1:], -0.5)


def test_continuity_interior_only_leaves_outer_ring_zero():
    from shel.model.solvers.waterlevel.continuity import continuity_rhs

    ny, nx = 6, 7
    H = np.full((ny, nx), 10.0)
    U = np.ones((ny, nx + 1)) * 0.5
    V = np.ones((ny + 1, nx)) * -0.25
    U[:, 0] = 0.0
    V[0, :] = 0.0

    rhs = continuity_rhs(H, U, V, dx=10.0, dy=10.0, interior_only=True)
    assert np.all(rhs[0, :] == 0.0)
    assert np.all(rhs[-1, :] == 0.0)
    assert np.all(rhs[:, 0] == 0.0)
    assert np.all(rhs[:, -1] == 0.0)


def test_resolve_bc_sides_supports_webui_nested_schema_and_radiation_alias():
    from shel.model.solvers.common.stepper import resolve_bc_sides_from_config

    nested_rad = {
        "boundary_conditions": {
            "waterlevel": {
                "north": "radiation",
                "south": "radiation",
                "east": "radiation",
                "west": "closed",
            },
            "momentum": {
                "north": "flather",
                "south": "radiation",
                "east": "neumann",
                "west": "closed",
            },
        }
    }
    sides = resolve_bc_sides_from_config(nested_rad)
    assert sides == {
        "north": "gwe_flather",
        "south": "radiative",
        "east": "gwe_neumann",
        "west": "closed",
    }


def test_sponge_layer_supports_north_south_and_momentum_without_eta_ext():
    from shel.model.solvers.common.stepper import apply_sponge_layer

    ny, nx = 8, 8
    eta = np.zeros((ny, nx))
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))
    V[0, :] = 1.0
    V[-1, :] = -1.0
    eta_ext_n = np.full((ny, nx), 0.5)
    eta_ext_s = np.full((ny, nx), -0.5)
    bc_sides = {"north": "radiative", "south": "radiative", "east": "closed", "west": "closed"}
    cfg = {"sponge": {"enabled": True, "width": 3, "alpha": 0.5, "taper": "linear", "apply_to": "both"}}

    # Momentum sponge must work even when eta_ext_map is None
    apply_sponge_layer(eta, U, V, bc_sides=bc_sides, eta_ext_map=None, config=cfg)
    assert np.all(V[1, :] > 0.0)
    assert np.all(V[-2, :] < 0.0)

    # South/North eta sponge must blend toward external eta
    apply_sponge_layer(
        eta, U, V, bc_sides=bc_sides, eta_ext_map={"north": eta_ext_n, "south": eta_ext_s}, config=cfg
    )
    assert np.all(eta[0, :] < 0.0)
    assert np.all(eta[-1, :] > 0.0)


def test_build_staggered_masks_zeros_top_v_face_on_north_land_row():
    from shel.model.grid.masks import build_staggered_masks

    mask_t = np.ones((4, 5), dtype=int)
    mask_t[-1, 2] = 0  # land on top row
    _, mv = build_staggered_masks(mask_t)
    assert mv[3, 2] == 0
    assert mv[4, 2] == 0  # northernmost V face must also be zeroed
