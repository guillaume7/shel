# 7.4 Canonical Planetary Benchmarks

Mode 5 ships with seven literature-verified global presets (`src/wasm-engine/src/planetary/presets.rs`):

| Preset ID | Physical Regime | Key Verification Metric |
| :--- | :--- | :--- |
| `williamson_2` | Tilted ($\alpha = 45^\circ$) solid-body geostrophic balance | Relative $L_2(h) < 5\times 10^{-3}$ at Day 5, mass drift $< 5\times 10^{-13}$ |
| `williamson_5` | Zonal flow over an isolated conical mountain | Global lee Rossby wave train, mass drift $< 10^{-13}$ |
| `williamson_6` | Rossby–Haurwitz wavenumber $m = 4$ planetary wave | Stable eastward phase propagation across cube seams |
| `galewsky_jet` | Barotropically unstable mid-latitude jet ($80\;\mathrm{m\,s^{-1}}$) | Crisp PV filamentation & Day-6 vortex roll-up |
| `earth_m2_tides` | Real Earth continents + $M_2$ lunar equilibrium potential | Impermeable coastlines ($71.2\%$ ocean), global amphidromic waves |
| `jupiter_jets` | Fast-rotating gas giant ($R = 69\,911\;\mathrm{km}$) | Alternating Rhines-scale banded zonal jets |
| `tidally_locked` | Showman & Polvani (2011) hot-Jupiter 1-layer SWE | Day–night radiative forcing $\to$ equatorial superrotation |

All figures below are rendered directly from genuine compiled **Rust `PlanetaryState`** outputs (`src/wasm-engine/examples/export_ch07_planetary2d.rs` and `export_ch07_jupiter_exo.rs`).

<figure markdown="span">
  ![SHEL Rust Mode 5 2D Planetary 3D Spherical Globe Renders](../assets/figures/ch07-planetary2d-3d-globes.png)
  <figcaption markdown="span"><strong>Fig. 7.2 (3D Spherical Overview):</strong> Genuine compiled <strong>Rust <code>PlanetaryState</code></strong> fields projected directly onto 3D spheres: <strong>(a)</strong> Williamson #6 Rossby–Haurwitz $m=4$ wave (<code>C32</code>, Day 7), <strong>(b)</strong> Jupiter banded jets &amp; Great Red Spot anticyclone (<code>C36</code>, $t = 100\;\mathrm{h}$), and <strong>(c)</strong> Earth Global $M_2$ Lunar Tides across Atlantic/European coastlines (<code>C32</code>, Day 5).</figcaption>
</figure>

---

## 7.4.1 Williamson #6 (1992): Rossby–Haurwitz Wavenumber-4 Wave

The Rossby–Haurwitz wave of azimuthal wavenumber $R = 4$ is an exact analytical solution of the non-divergent barotropic vorticity equation on the sphere and a demanding test of **cubed-sphere seam isotropy** because its four high-latitude troughs and ridges continuously sweep across all four polar panel edges and corners. Starting from mean depth $H_0 = 8000\;\mathrm{m}$ on a **C32 cubed-sphere** ($6 \times 32 \times 32 = 6\,144$ cells, $\Delta t = 150\;\mathrm{s}$), SHEL integrates 7 full days ($4\,032$ SSP-RK3 steps) with relative mass drift **$2.31\times 10^{-13}$** and total energy drift **$1.50\times 10^{-4}$**:

<figure markdown="span">
  ![SHEL Rust Williamson #6 Rossby-Haurwitz m=4 wave global and North-Pole views](../assets/figures/ch07-williamson6-rh4.png)
  <figcaption markdown="span"><strong>Fig. 7.2:</strong> Genuine compiled <strong>Rust <code>PlanetaryState</code></strong> output for <strong>Williamson #6 (1992) Rossby–Haurwitz Wave ($m = 4$)</strong> on a <code>C32</code> cubed-sphere at Day 7. <strong>(a)</strong> Global equirectangular free-surface height $h$ (km) and surface wind vectors ($\lvert\mathbf{u}\rvert_{\max} = 97.1\;\mathrm{m\,s^{-1}}$). <strong>(b)</strong> North-Pole azimuthal view ($0^\circ\text{–}90^\circ\mathrm{N}$) demonstrating clean 4-fold planetary symmetry across the polar panel seams with zero polar singularity.</figcaption>
</figure>

---

## 7.4.2 Galewsky et al. (2004) Barotropic Jet & Earth Global $M_2$ Lunar Tides

Two complementary benchmarks stress-test both **nonlinear barotropic shear instability** and **real-continent astronomical tidal forcing**:

1. **Galewsky, Scott & Polvani (2004) Mid-Latitude Jet (`C36`, Day 6):** A narrow $80\;\mathrm{m\,s^{-1}}$ mid-latitude zonal jet between $\phi_0 = \pi/7$ and $\phi_1 = \pi/2 - \pi/7$ is initialized in exact nonlinear gradient-wind balance (integrated via 2000-point trapezoidal quadrature) with a localized $120\;\mathrm{m}$ Gaussian height perturbation at $45^\circ\mathrm{N}$. By Day 6, barotropic instability rolls the jet into crisp Kelvin–Helmholtz-like vorticity filaments while conserving global mass to **$2.39\times 10^{-13}$** and energy to **$2.42\times 10^{-4}$**.
2. **Earth Global $M_2$ Lunar Tides (`C32`, Day 5):** Using SHEL's embedded ETOPO Earth continent mask ($71.2\%$ ocean coverage), quadratic bottom drag ($C_d = 2.5\times 10^{-3}$), and the exact semi-diurnal $M_2$ tidal geopotential $\Phi_{M_2}(\lambda,\phi,t)$, ocean basins spin up global co-oscillating tidal waves ($\eta \in [-0.35,\, +0.48]\;\mathrm{m}$) and amphidromic zero-lines while maintaining zero normal flux across every coastline (**mass drift $1.64\times 10^{-13}$**).

<figure markdown="span">
  ![SHEL Rust Galewsky barotropic jet roll-up and Earth global M2 lunar tides](../assets/figures/ch07-galewsky-m2.png)
  <figcaption markdown="span"><strong>Fig. 7.3:</strong> Genuine compiled <strong>Rust <code>PlanetaryState</code></strong> global benchmarks. <strong>(a)</strong> <strong>Galewsky et al. (2004) Barotropic Jet Roll-Up</strong> (<code>C36</code>, Day 6, Northern Hemisphere $10^\circ\text{–}82^\circ\mathrm{N}$): relative vorticity $\zeta$ ($10^{-5}\;\mathrm{s^{-1}}$) showing crisp wave-breaking and PV filamentation along the jet core. <strong>(b)</strong> <strong>Earth Global $M_2$ Lunar Tides</strong> (<code>C32</code>, Day 5): instantaneous sea-surface elevation $\eta$ (m) with dashed $\eta = 0$ nodal lines and impermeable land-masked continents.</figcaption>
</figure>

---

## 7.4.3 Jupiter Banded Jets & Great Red Spot + Tidally Locked Exoplanet

Mode 5's arbitrary planetary parameters ($R, \Omega, g, H_0, \tau_{\mathrm{rad}}$) unlock comparative planetary GFD directly in the browser (`src/wasm-engine/examples/export_ch07_jupiter_exo.rs`):

1. **Jupiter Rhines-Scale Banded Jets & Great Red Spot (`jupiter_jets`, `C36`, $t = 100\;\mathrm{h}$):** Set to Jupiter's radius ($R = 69\,911\;\mathrm{km}$), fast rotation ($\Omega = 1.7585\times 10^{-4}\;\mathrm{rad\,s^{-1}}$), and gravity ($g = 24.79\;\mathrm{m\,s^{-2}}$), SHEL initializes Rayleigh–Kuo unstable alternating zonal jets ($\lvert u_{yy}\rvert > \beta$) alongside a geostrophically balanced **Great Red Spot anticyclone** at ($22^\circ\mathrm{S}, 30^\circ\mathrm{W}$) and companion White Ovals (Oval BA). Over $\sim 10$ Jovian days, the Great Red Spot persists as a coherent anticyclonic vortex embedded in the surrounding zonal shear bands while shedding turbulent filaments.
2. **Tidally Locked Hot-Jupiter Exoplanet (`tidally_locked`, `C32`, Day 5):** Following Showman & Polvani (2011), Newtonian relaxation toward a day–night radiative equilibrium height $h_{\mathrm{eq}}(\lambda,\phi)$ ($\Delta h_{\mathrm{dn}} = 2400\;\mathrm{m}$, $\tau_{\mathrm{rad}} = 0.5\;\mathrm{days}$) excites planetary-scale Matsuno–Gill Rossby and Kelvin waves whose momentum-flux convergence drives a strong **equatorial superrotating jet** and shifts the thermal hot spot eastward of the substellar point ($0^\circ, 0^\circ$).

<figure markdown="span">
  ![SHEL Rust Jupiter Great Red Spot banded jets and tidally locked exoplanet superrotation](../assets/figures/ch07-jupiter-grs-exo.png)
  <figcaption markdown="span"><strong>Fig. 7.4:</strong> Genuine compiled <strong>Rust <code>PlanetaryState</code></strong> gas-giant and exoplanet benchmarks. <strong>(a)</strong> <strong>Jupiter Banded Jets &amp; Great Red Spot</strong> (<code>C36</code>, $t = 100\;\mathrm{h}$): cloud-band passive tracer $q$ and wind vectors highlighting the persistent Great Red Spot anticyclone near $22^\circ\mathrm{S}, 30^\circ\mathrm{W}$, companion ovals, and alternating Rhines-scale jets. <strong>(b)</strong> <strong>Tidally Locked Exoplanet</strong> (<code>C32</code>, Day 5, Showman &amp; Polvani 2011): geopotential height $h$ (km) and wind vectors exhibiting equatorial superrotation and an eastward-shifted hot spot relative to the substellar star ($\star$).</figcaption>
</figure>
