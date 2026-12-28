# Chapter 6 — Mode 4: 3D Baroclinic Ocean (`3d_baroclinic`)

**Mode Identifier:** `3d_baroclinic` · **Rust Core:** `src/wasm-engine/src/{csr3d.rs, rpe_ape.rs, hydro3d/}`

Mode 4 is SHEL's flagship 3D Boussinesq baroclinic ocean engine—powering peer-reviewed research **Tracks 1–4** with three selectable vertical coordinate systems ($\sigma$, lopped Cartesian $z$, and MOHID hybrid $\sigma$-top), Compressed Sparse Row (CSR) active-water column packing, Shchepetkin & McWilliams (2003) 4th-order cubic-spline Density-Jacobian pressure gradients, Track 3 pure-`f32` WebGPU precision cure, Track 4 4th-order skew-symmetric Kronecker Coriolis, and a full 2DV/3D non-hydrostatic Line-PCG Poisson projection solver.

---

## 6.1 Vertical Coordinates, CSR Packing & Shchepetkin–McWilliams PG

Choosing the vertical coordinate over steep continental margins (such as the Iberian shelf break) governs the classic trade-off between **bottom boundary-layer resolution** and **Horizontal Pressure Gradient Error (HPGE)**:

<figure markdown="span">
  ![SHEL 3D vertical coordinate families and Shchepetkin-McWilliams cubic-spline PG stencil](../assets/stencils/stencil-3d-vcoords-pg.svg)
  <figcaption markdown="span"><strong>Fig. 6.1:</strong> Mode 4 vertical geometry and pressure-gradient discretization. <strong>(a)</strong> Comparison of terrain-following $\sigma$, lopped Cartesian $z$ (with partial bottom cells), and MOHID hybrid $\sigma$-top coordinates over a steep continental slope, all stored contiguously via CSR active-water packing (<code>csr3d.rs</code>). <strong>(b)</strong> Shchepetkin &amp; McWilliams (2003) 4th-order cubic-spline Density-Jacobian PG stencil across sloped $\sigma$-cells.</figcaption>
</figure>

### Three Vertical Coordinate Systems

1. **Terrain-Following $\sigma$-Coordinates:** $\sigma = (z - \eta)/H \in [-1, 0]$ maps both the moving free surface and steep bathymetry smoothly onto coordinate lines, resolving bottom Ekman layers cleanly, at the cost of non-orthogonal horizontal gradients $\left.\partial_x p\right|_z = \left.\partial_x p\right|_\sigma - \rho g\,\partial_x z\big|_\sigma$.
2. **Lopped Cartesian $z$-Levels:** Horizontal coordinate surfaces ($z = \text{const}$) eliminate interior HPGE identically ($\Delta z_{LR} = 0$), while partial bottom cells avoid staircase depth quantization.
3. **MOHID Hybrid $\sigma$-Top + $z$-Deep:** Combines a free-surface-following $\sigma$ upper domain (tracking tidal elevation cleanly) with flat deep $z$-levels below the shelf break (eliminating abyssal HPGE).

### Shchepetkin & McWilliams (2003) 4th-Order Cubic-Spline Density-Jacobian PG

In terrain-following $\sigma$-coordinates, subtracting two large opposing terms $\partial_x p|_\sigma$ and $\rho g \partial_x z|_\sigma$ over steep topography causes spurious geostrophic currents (HPGE). SHEL implements the **Shchepetkin & McWilliams (2003)** 4th-order Density-Jacobian stencil (`integrate_baroclinic_pressure` in `hydro3d/step.rs`), adding a harmonic-limited cubic-spline vertical density slope correction $\partial \rho'/\partial z$:

\begin{equation}
\begin{aligned}
\left.\mathrm{PG}_x\right|_{i,k} = -\frac{1}{\rho_0 \Delta x}\Biggl[
  &(p_R - p_L)
  + \frac{g}{2}(\rho'_L + \rho'_R)\,\Delta z_{LR} \\
  &+ \frac{g\,\Delta z_{LR}^2}{12}\left(\left.\pd{\rho'}{z}\right|_L - \left.\pd{\rho'}{z}\right|_R\right)
\Biggr],
\end{aligned}
\label{eq:sm03-pg}
\end{equation}

where $\Delta z_{LR} = z_R - z_L$. When $\rho' = \rho'(z)$ is a purely vertical cubic polynomial in resting stratification, $\eqref{eq:sm03-pg}$ cancels to **exact analytical zero**, cutting steep-margin HPGE by $10\text{–}100\times$ relative to 2nd-order $\sigma$-PG (Track 1)!

### CSR Active-Water Column Packing (`csr3d.rs`)

Instead of allocating rectangular $N_x \times N_y \times N_z$ arrays wasted on land and sub-seabed cells, SHEL packs active wet cells into contiguous vertical columns indexed by `col_offset[it] + k` ($0 \le k < \texttt{col\_nz[it]}$), achieving cache-local $\mathcal{O}(N_z)$ Thomas TDMA sweeps and zero memory waste on complex realistic bathymetries.

---

## Next Sections

- **[6.2 Track 3 `f32` Cure, Track 4 `Coriolis4` & Non-Hydrostatic Line-PCG](tracks-nh.md)**
- **[6.3 Benchmarks: Non-Hydrostatic Lock-Exchange & Verzicco 3D Vortex](benchmarks.md)**
