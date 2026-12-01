import numpy as np
from shel.model.diagnostics.pv import potential_vorticity
from shel.model.grid import Grid


def _expected_matlab_pv_from_constant_f(H: np.ndarray, f0: float) -> np.ndarray:
    ny, nx = H.shape
    q_w = np.full((ny + 1, nx + 1), f0, dtype=float)

    if ny > 1 and nx > 1:
        q_w[1:ny, 1:nx] = 4.0 * q_w[1:ny, 1:nx] / (
            H[1:ny, 1:nx] + H[0 : ny - 1, 1:nx] + H[0 : ny - 1, 0 : nx - 1] + H[1:ny, 0 : nx - 1]
        )

    q_w[0, 0] = q_w[0, 0] / H[0, 0]
    q_w[0, nx] = q_w[0, nx] / H[0, nx - 1]
    q_w[ny, 0] = q_w[ny, 0] / H[ny - 1, 0]
    # MATLAB H(M, 1) transposed to Python (y, x) is H[0, nx - 1].
    q_w[ny, nx] = q_w[ny, nx] / H[0, nx - 1]

    if ny > 1:
        q_w[1:ny, 0] = 2.0 * q_w[1:ny, 0] / (H[1:ny, 0] + H[0 : ny - 1, 0])
        q_w[1:ny, nx] = 2.0 * q_w[1:ny, nx] / (H[0 : ny - 1, nx - 1] + H[1:ny, nx - 1])
    if nx > 1:
        q_w[0, 1:nx] = 2.0 * q_w[0, 1:nx] / (H[0, 1:nx] + H[0, 0 : nx - 1])
        q_w[ny, 1:nx] = 2.0 * q_w[ny, 1:nx] / (H[ny - 1, 1:nx] + H[ny - 1, 0 : nx - 1])

    q_t = 0.25 * (
        q_w[0:ny, 0:nx] + q_w[1 : ny + 1, 0:nx] + q_w[1 : ny + 1, 1 : nx + 1] + q_w[0:ny, 1 : nx + 1]
    )
    return q_t


def test_pv_matches_matlab_boundary_denominator_rules_constant_coriolis():
    ny, nx = 5, 6
    grid = Grid({"grid": {"nx": nx, "ny": ny, "dx": 1.0, "dy": 1.0}})

    H = np.array(
        [
            [8.0, 9.0, 11.0, 12.0, 13.0, 14.0],
            [7.5, 8.5, 10.5, 11.5, 12.5, 13.5],
            [7.0, 8.0, 10.0, 11.0, 12.0, 13.0],
            [6.5, 7.5, 9.5, 10.5, 11.5, 12.5],
            [6.0, 7.0, 9.0, 10.0, 11.0, 12.0],
        ]
    )
    f0 = 1.0e-4
    f = np.full((ny, nx), f0)

    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))

    q = potential_vorticity(U, V, H, f, grid)
    expected = _expected_matlab_pv_from_constant_f(H, f0)

    np.testing.assert_allclose(q, expected, rtol=0.0, atol=1e-14)


def test_pv_retains_matlab_ne_corner_denominator_behavior():
    ny, nx = 4, 5
    grid = Grid({"grid": {"nx": nx, "ny": ny, "dx": 1.0, "dy": 1.0}})

    H = np.ones((ny, nx)) * 10.0
    H[0, -1] = 2.0
    H[-1, -1] = 50.0

    f = np.full((ny, nx), 2.0e-4)
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))

    q = potential_vorticity(U, V, H, f, grid)

    expected_bug = _expected_matlab_pv_from_constant_f(H, 2.0e-4)

    H_fixed = H.copy()
    # Hypothetical non-bug MATLAB alternative would use H[-1,-1] at NE corner.
    # Build comparison field by replacing this single denominator.
    q_w = np.full((ny + 1, nx + 1), 2.0e-4)
    q_w[-1, -1] = q_w[-1, -1] / H_fixed[-1, -1]
    q_fixed_ne = 0.25 * (
        q_w[0:ny, 0:nx] + q_w[1 : ny + 1, 0:nx] + q_w[1 : ny + 1, 1 : nx + 1] + q_w[0:ny, 1 : nx + 1]
    )

    err_bug = np.linalg.norm(q - expected_bug)
    err_fixed = np.linalg.norm(q - q_fixed_ne)
    assert err_bug < err_fixed
