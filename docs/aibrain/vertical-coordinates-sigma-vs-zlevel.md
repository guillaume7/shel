---
title: Vertical Coordinate Systems in 3D Ocean Models (σ vs. z-Level vs. Hybrid)
tags: [vertical-coordinates, sigma, z-level, hybrid, hpge, baroclinic, 3d-ocean, mohid, roms, mitgcm]
status: active
---

# Vertical Coordinate Systems in 3D Ocean Models: $\sigma$ vs. $z$-Level vs. Hybrid

Choosing a vertical discretization is one of the foundational trade-offs in 3D baroclinic ocean modeling — historically dividing the community between the **terrain-following $\sigma$ school** (ROMS, POM, FVCOM) and the **geopotential $z$-level school** (MITgcm, NEMO, MOM), with modern coastal and global systems converging on **hybrid** ($s$/$\sigma$-top) and **ALE** (MOM6/HYCOM) coordinates.

---

## 1. Terrain-Following ($\sigma$) Coordinates

$$\sigma = \frac{z - \eta(x,y,t)}{H(x,y) + \eta(x,y,t)} \in [-1, 0]$$

Every wet column has the exact same number of layers $n_z$ from seabed ($\sigma = -1$) to free surface ($\sigma = 0$).

### Pros
- **Smooth bottom boundary layer (BBL):** Dense cascading overflows (e.g., DOME, Gibraltar Mediterranean Outflow), bottom Ekman layers, and sediment resuspension are smoothly resolved everywhere without staircase steps.
- **High shallow-water resolution:** Shallow estuaries and tidal flats retain full vertical resolution (e.g., 12 layers resolving a 15 m salt wedge).
- **Exact free-surface & seabed fit:** Both kinematic boundaries ($\dot{\sigma} = 0$ at $\sigma = -1, 0$) are exact coordinate surfaces.

### Cons
- **Hydrostatic Pressure-Gradient Error (HPGE):** Horizontal pressure gradients along sloping $\sigma$-surfaces split into two large, nearly cancelling terms:
  $$\nabla_z p = \nabla_\sigma p - \frac{\partial p}{\partial \sigma}\nabla_\sigma z$$
  Over steep topography ($r = \frac{|\Delta H|}{2\bar{H}}$, Haney 1991), truncation errors in this cancellation drive spurious currents even in a resting stratified ocean. Higher-order Density-Jacobian schemes such as **Shchepetkin & McWilliams (2003) 4th-order monotone Hermite cubic-spline PG** (implemented in SHEL via `cubicSplinePg: true`) reduce HPGE by 3–10×, but never to exact zero.
- **Thin-layer wind-stress & CFL amplification:** In a 6 m shallow estuary with 8–16 $\sigma$-layers, the surface layer shrinks to $\Delta z \approx 0.37\text{–}0.75\text{ m}$, amplifying surface wind acceleration $\tau_w / (\rho_0 \Delta z)$ and tightening vertical advection CFL when the same grid also spans a 300–1,500 m shelf break.
- **Depth-invariant 2D slices:** Because every wet cell has all $n_z$ layers, slicing a constant $\sigma$-level does not mask out shallow estuaries or shelves as seabed.

---

## 2. Geopotential ($z$-Level / `cartesian`) Coordinates

Horizontal coordinate surfaces sit at fixed elevations $z_k$ (uniform or stretched: thin near the surface, thicker at depth), and columns terminate at the local bathymetry $z = -H(x,y)$.

### Pros
- **Zero horizontal PG error (exact resting ocean):** Density gradients are evaluated along strictly horizontal $z$-surfaces, so a resting stratified ocean over a 1,500 m submarine canyon wall (**Nazaré Canyon**, **Camarinal Sill**) stays **machine-precision at rest**.
- **Uniform surface mixed-layer thickness:** Wind stress $\tau_w / (\rho_0 \Delta z_{\text{top}})$ and Jerlov shortwave solar penetration act on a consistent top-layer thickness across both shallow estuaries and deep ocean.
- **True 3D depth-dependent seabed masking:** Deeper layers terminate cleanly against the seabed (`NaN` rock mask in SHEL), so slicing from surface to abyss naturally reveals the bathymetric contours (e.g., Mar da Palha drying out below ~15 m, Camarinal Sill rising below ~280 m, Nazaré shelf disappearing below ~150 m).

### Cons
- **Bottom staircases & shaved ("partial") cells:** Naive $z$-levels approximate smooth slopes as staircases, inducing artificial mixing in bottom overflows. Modern $z$-level models (MITgcm, NEMO, and SHEL's `src/wasm-engine/src/csr3d.rs`) solve this with **lopped / partial bottom cells** (`hFacMin = 0.25`): the bottom cell tracks true bathymetry while avoiding arbitrarily thin slivers that would break explicit vertical CFL.
- **Coarse shallow-water resolution (unless stretched):** Uniform deep-ocean $z$-layers under-resolve shallow estuaries; **stretched $z$-levels** (e.g., `[120, 80, 55, 35, 22, 12, 8, 6] m` in Tagus Estuary) are needed to resolve both 6 m flats and 340 m shelf breaks.

---

## 3. Hybrid (`sigma_top`) & Isopycnal / ALE Coordinates

Real coastal margins combine shallow estuaries (where $\sigma$ excels) with steep continental slopes and submarine canyons (where $z$-level excels):
- **MOHID-style `sigma_top` hybrid** (supported in SHEL): $\sigma$-layers in the upper water column / shallow estuary tracking the free surface and river plume smoothly, overlying geopotential $z$-levels in the deep interior below a transition depth (20–50 m).
- **HYCOM / MOM6 ALE (Arbitrary Lagrangian–Eulerian):** $z$-levels in the turbulent surface mixed layer, **isopycnal** (constant-density) layers in the stratified interior (eliminating spurious diapycnal mixing), and $\sigma$-layers on shallow coastal shelves.

---

## 4. Quick Comparison & SHEL Rule of Thumb

| Criterion | Terrain-Following ($\sigma$) | Geopotential ($z$-level) | Hybrid (`sigma_top` / ALE) |
|---|---|---|---|
| **Steep-slope PG error** | Non-zero (mitigated by cubic-spline PG) | **Exact zero** | Zero in deep ocean |
| **Bottom boundary layer** | **Smooth everywhere** | Staircase (mitigated by `hFacMin = 0.25` partial cells) | Smooth on shelf, partial cells in deep |
| **Shallow estuary wind/CFL** | Thin $\Delta z$ amplifies $\tau/(\rho_0\Delta z)$ | **Uniform $\Delta z_{\text{top}}$** | Controlled by upper domain |
| **Depth-slice seabed masking** | None (all columns have $n_z$ layers) | **Exact 3D bathymetric slice** | Exact in deep $z$-domain |
| **Best SHEL use-cases** | Idealized salt wedges, river plumes, DOME overflow ($H_{\max}/H_{\min} < 10$) | **Tagus → Lisbon Shelf, Strait of Gibraltar, Nazaré Canyon**, Global OGCM ($H_{\max}/H_{\min} \ge 50$) | Coupled estuary–shelf–slope domains |

## Code References
- `src/wasm-engine/src/csr3d.rs` — CSR active-water 3D column packing (`Sigma`, `Cartesian`, `SigmaTop`, MITgcm `hFacMin = 0.25` lopped bottom cells)
- `src/wasm-engine/src/hydro3d/step.rs` — Shchepetkin & McWilliams (2003) 4th-order Hermite cubic-spline Density-Jacobian PG
- `src/web-lab/src/features/bathy-import/liveOceanCoupler.ts` — Stretched $z$-level 3D Baroclinic Tagus Estuary, Strait of Gibraltar, and Nazaré Canyon presets
