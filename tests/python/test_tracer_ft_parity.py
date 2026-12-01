import numpy as np
from shel.model.solvers.tracer.core import (
    compute_face_flux_t_up,
    compute_space_t_up_u,
    compute_tracer_ft,
    tracer_tendency,
)


def test_compute_face_flux_t_up_shape_and_finite():
    ny, nx = 6, 8
    Hm = np.ones((ny, nx + 1))
    tr_up = np.zeros((ny, nx + 1))
    tr_um = np.zeros((ny, nx + 1))
    tr_dif = np.zeros((ny, nx + 1))
    out = compute_face_flux_t_up(Hm, tr_up, tr_um, tr_dif, dx=2.0, diffusivity=0.1)
    assert out.shape == (ny, nx + 1)
    assert np.isfinite(out).all()


def test_compute_space_t_up_u_zero_velocity_zero_gradient():
    ny, nx = 7, 9
    H = np.ones((ny, nx))
    U = np.zeros((ny, nx + 1))
    mask_u = np.ones((ny, nx + 1))
    tracer = np.ones((ny, nx))
    rhs = compute_space_t_up_u(H, U, mask_u, tracer, diffusivity=0.0, dx=1.0)
    assert rhs.shape == tracer.shape
    assert np.allclose(rhs, 0.0)


def test_tracer_tendency_zero_velocity_constant_field():
    ny, nx = 10, 12
    tracer = np.ones((ny, nx))
    H = np.ones((ny, nx))
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))
    mask_t = np.ones((ny, nx))
    mask_u = np.ones((ny, nx + 1))
    mask_v = np.ones((ny + 1, nx))

    rhs = tracer_tendency(
        tracer,
        H,
        U,
        V,
        mask_t,
        mask_u,
        mask_v,
        diffusivity=0.0,
        dx=1.0,
        dy=1.0,
    )
    assert np.allclose(rhs, 0.0)


def test_compute_tracer_ft_returns_positive_dttr_and_shape():
    ny, nx = 8, 11
    tracer = np.zeros((ny, nx))
    tracer[:, : nx // 2] = 1.0
    H = np.ones((ny, nx))
    U = np.zeros((ny, nx + 1))
    V = np.zeros((ny + 1, nx))
    mask_t = np.ones((ny, nx))
    mask_u = np.ones((ny, nx + 1))
    mask_v = np.ones((ny + 1, nx))

    tracer_new, dttr = compute_tracer_ft(
        tracer=tracer,
        h=H,
        h_new=H,
        u=U,
        v=V,
        mask_t=mask_t,
        mask_u=mask_u,
        mask_v=mask_v,
        diffusivity=0.05,
        dx=1.0,
        dy=1.0,
        dt=0.1,
    )

    assert tracer_new.shape == tracer.shape
    assert np.isfinite(tracer_new).all()
    assert dttr >= 0.1
