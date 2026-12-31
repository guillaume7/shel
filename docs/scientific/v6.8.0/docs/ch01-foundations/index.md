# Chapter 1 — Foundations of Geophysical Fluid Dynamics

Every numerical solver in **SHEL `v6.3.0`**—from a 1D water column at Ocean Weather Station Papa to a 3D global baroclinic Ocean General Circulation Model on an equiangular cubed-sphere—is a systematic asymptotic reduction of a single parent system: the **3D Rotating Compressible Navier–Stokes Equations**.

This chapter establishes the exact mathematical lineage connecting SHEL's six canonical modeling modes, deriving each governing PDE set from first principles, quantifying the validity domain of every physical approximation, and establishing the integral conservation laws (mass, energy, potential vorticity, and Winters Available/Background Potential Energy) used to audit the numerical schemes throughout this manual.

## 1.1 The SHEL Six-Mode Hierarchy

<figure markdown="span">
  ![Hierarchy of SHEL six canonical GFD modes](../assets/diagrams/gfd-hierarchy.svg)
  <figcaption markdown="span"><strong>Fig. 1.1:</strong> Asymptotic hierarchy of SHEL's six canonical modeling modes descending from the 3D rotating compressible Navier–Stokes equations via the Boussinesq, hydrostatic, thin-shell, depth-integration, isopycnal-stacking, and horizontal-homogeneity reductions.</figcaption>
</figure>

| Mode | Identifier | Dimensionality | Prognostic State | Vertical Coordinate | Primary Physical Regime |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Mode 1** | `1d_column` | $(z, t)$ | $u, v, T, S, k, \varepsilon$ | $\sigma$ (stretched) | Mixed-layer turbulence, Ekman spiral, air–sea heat fluxes |
| **Mode 2** | `2d_barotropic` | $(x, y, t)$ | $\eta, u, v, C$ | Depth-integrated $H = d + \eta$ | Surface gravity waves, tides, wakes, coastal flooding, gyres |
| **Mode 3** | `2.5d_isopycnal` | $(x, y, k, t)$ | $h_k, u_k, v_k$ ($k=1\dots K$) | Material isopycnals $\rho_k$ | Baroclinic instability, internal Kelvin/Rossby waves |
| **Mode 4** | `3d_baroclinic` | $(x, y, z, t)$ | $\eta, u, v, (w, p_{\mathrm{nh}}), T, S$ | $\sigma$, lopped-$z$, or hybrid $\sigma$-top | Coastal upwelling, seamounts, lock-exchange K–H billows |
| **Mode 5** | `2d_planetary` | $(\xi, \eta_{\mathrm{cs}}, p, t)$ | $h, u^1, u^2$ ($p=1\dots 6$) | Depth-integrated on sphere | Rossby–Haurwitz waves, Galewsky jet, Jupiter bands, $M_2$ tides |
| **Mode 6** | `3d_planetary` | $(\xi, \eta_{\mathrm{cs}}, \sigma/z, p, t)$ | $(p_s/\eta), \mathbf{u}, (\theta/T, S, q)$ | $\sigma$-atmosphere or $z$-ocean | Atmospheric GCM (Held–Suarez, ITCZ) & Global Ocean OGCM |

## Chapter Roadmap

- **[1.2 Rotating Navier–Stokes & Primitive Equations](primitive-equations.md):** Coriolis/centrifugal transformation, thin-shell & traditional approximations, Boussinesq approximation, hydrostatic vs. non-hydrostatic scale analysis, and equations of state.
- **[1.3 Asymptotic Reductions (SWE, 2.5D & 1D)](reduced-models.md):** Exact Leibniz-rule depth integration to 2D SWE, Montgomery potential & reduced gravity for 2.5D multi-isopycnal layers, and Reynolds-averaged 1D vertical water column.
- **[1.4 Nondimensional Numbers, Conservation & Energetics](nondimensional-energetics.md):** $\Ro, \Fr, \Ek, \Bu, \Re, \Ri_g$; mechanical energy, Ertel & shallow-water potential vorticity, and Winters (1995) RPE/APE diapycnal mixing diagnostics.
