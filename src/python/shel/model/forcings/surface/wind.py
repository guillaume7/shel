import numpy as np


def wind_stress(U_air, U_surface, rho_air=1.225, Cd=1.3e-3):
    """
    Compute wind stress (vectorized) at the surface.
    tau = rho_air * Cd * |U_air - U_surface| * (U_air - U_surface)
    Args:
        U_air: array-like, wind velocity at 10m (m/s)
        U_surface: array-like, surface velocity (m/s)
        rho_air: air density (kg/m^3)
        Cd: drag coefficient (dimensionless)
    Returns:
        tau: wind stress (N/m^2), same shape as U_air
    """
    rel = np.asarray(U_air) - np.asarray(U_surface)
    mag = np.linalg.norm(rel, axis=0) if rel.ndim > 1 else np.abs(rel)
    tau = rho_air * Cd * mag * rel
    return tau


def wind_stress_matlab(u_component, v_component, rho0=1000.0, rho_air=1.225):
        """MATLAB `windstress.m` piecewise drag law for one momentum component.

        Cd(|U|) = 1e-3 * (-0.26097*|U| + 2.4316) for |U| < 6
                     = 1e-3 * ( 0.064986*|U| + 0.44053) otherwise

        Returns component forcing:
            tau_comp = Cd * (rho_air/rho0) * |U| * u_component
        """
        u = np.asarray(u_component)
        v = np.asarray(v_component)
        vmod = np.sqrt(u * u + v * v)
        cd = np.where(vmod < 6.0, -0.26097 * vmod + 2.4316, 0.064986 * vmod + 0.44053)
        cd = 1e-3 * cd
        return cd * (rho_air / rho0) * vmod * u
