# 8.3 Global 3D Benchmarks: Held–Suarez GCM & Earth OGCM

Mode 6 ships with five verified 3D global presets (`src/wasm-engine/src/planetary/baroclinic3d.rs`):

| Preset ID | Mode | Key Physics & Verification |
| :--- | :--- | :--- |
| `held_suarez_3d` | `atmosphere_sigma` | Spontaneous subtropical jets, Hadley/Ferrel cells, baroclinic storm tracks; mass drift $< 10^{-12}$ |
| `moist_itcz_3d` | `atmosphere_sigma` | Clausius–Clapeyron moisture condensation & tropical ITCZ precipitation belt |
| `snowball_earth_3d` | `atmosphere_sigma` | Ice–albedo runaway collapse ($S/S_0 = 0.80$) & Snowball hysteresis lock-in at $S/S_0 = 1.00$ |
| `tidally_locked_3d` | `atmosphere_sigma` | Showman & Polvani (2011) 3D equatorial superrotation & eastward hot-spot shift |
| `earth_3d_ocean` | `ocean_boussinesq` | ETOPO1 continents, wind-driven gyres, Drake Passage ACC, global MOC, semi-implicit PCG ($\mathrm{CFL} > 1.2$) |

All flagship figures below are rendered directly from genuine compiled **Rust `Planetary3DState`** outputs (`src/wasm-engine/examples/export_ch08_planetary3d.rs`).

<figure markdown="span">
  ![SHEL Rust Mode 6 3D Planetary GCM and Global OGCM 3D Spherical Globe Renders](../assets/figures/ch08-planetary3d-3d-globes.png)
  <figcaption markdown="span"><strong>Fig. 8.2 (3D Spherical Overview):</strong> Genuine compiled <strong>Rust <code>Planetary3DState</code></strong> global fields rendered on 3D spheres: <strong>(a)</strong> Held &amp; Suarez (1994) 3D atmospheric $\sigma$-coordinate GCM mid-tropospheric temperature $T$ ($\sigma = 0.56$, <code>C20×8</code>, Day 20), and <strong>(b)</strong> Earth 3D Global Baroclinic Ocean OGCM sea-surface temperature over impermeable ETOPO1 continents (<code>C24×6</code>, Day 40, semi-implicit Helmholtz PCG at $\Delta t = 1200\;\mathrm{s}$).</figcaption>
</figure>

---

## 8.3.1 Held & Suarez (1994) 3D Atmospheric $\sigma$-Coordinate GCM

Starting from a quiescent isothermal atmosphere with small perturbations on a **`C20 × 8` cubed-sphere** ($\Delta t = 240\;\mathrm{s}$, 20 simulated days = $7\,200$ SSP-RK3 steps), differential tropical-to-polar radiative forcing spins up symmetric **subtropical jet streams** ($\pm 30^\circ\text{–}45^\circ$), thermally direct **Hadley overturning cells** flanking the Equator, and mid-latitude baroclinic Rossby waves while conserving global atmospheric mass to machine precision:

<figure markdown="span">
  ![SHEL Rust Held-Suarez 3D atmospheric GCM zonal-mean jets and mid-tropospheric waves](../assets/figures/ch08-held-suarez-3d.png)
  <figcaption markdown="span"><strong>Fig. 8.2:</strong> Genuine compiled <strong>Rust <code>Planetary3DState</code></strong> output for the <strong>Held &amp; Suarez (1994) 3D Atmospheric $\sigma$-Coordinate GCM</strong> (<code>C20×8</code>, Day 20). <strong>(a)</strong> Zonal-mean eastward wind $\bar{u}(\phi,\sigma)$ (shaded) overlaid with meridional overturning streamfunction $\Psi(\phi,\sigma)$ contours, showing symmetric upper-tropospheric subtropical jets and Hadley cells. <strong>(b)</strong> Mid-tropospheric air temperature $T$ (K) and horizontal wind vectors capturing baroclinic planetary waves.</figcaption>
</figure>

---

## 8.3.2 Earth 3D Global Baroclinic Ocean OGCM (ETOPO1 + Semi-Implicit Helmholtz PCG)

Integrating the 3D global ocean on a **`C24 × 6` cubed-sphere** over real ETOPO1 continents and bathymetry for **40 full days** using the **semi-implicit barotropic Helmholtz PCG solver** at $\Delta t = 1200\;\mathrm{s}$ (2,880 steps, barotropic $\mathrm{CFL} > 1.0$, well beyond the explicit stability limit) spins up the global wind-driven subtropical gyres, eastward **Antarctic Circumpolar Current (ACC)** threading Drake Passage, and deep **Meridional Overturning Circulation (MOC)** with zero $2\Delta x$ checkerboard artifacts and exact coastline impermeability:

<figure markdown="span">
  ![SHEL Rust Earth 3D Global Baroclinic Ocean OGCM SST, currents, and zonal-mean MOC](../assets/figures/ch08-earth-ogcm-3d.png)
  <figcaption markdown="span"><strong>Fig. 8.3:</strong> Genuine compiled <strong>Rust <code>Planetary3DState</code></strong> output for the <strong>Earth 3D Global Baroclinic Ocean OGCM</strong> (<code>C24×6</code>, Day 40, semi-implicit Helmholtz PCG at $\Delta t = 1200\;\mathrm{s}$). <strong>(a)</strong> Global sea-surface temperature (SST, $^\circ\mathrm{C}$) and surface ocean current vectors across impermeable ETOPO1 continents. <strong>(b)</strong> Zonal-mean ocean temperature ($^\circ\mathrm{C}$) and Meridional Overturning Circulation streamfunction $\Psi_{\mathrm{MOC}}$ (Sv) versus latitude and depth.</figcaption>
</figure>
