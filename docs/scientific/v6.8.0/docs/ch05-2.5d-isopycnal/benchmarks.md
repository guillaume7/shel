# 5.2 Canonical Benchmarks: Phillips Baroclinic Shear Jet & Internal Kelvin Wave

All figures below are rendered directly from compiled **Rust `ShelEngine`** outputs (`src/wasm-engine/examples/export_ch05_two_layer.rs`).

---

## 5.2.1 Phillips Baroclinic Shear Jet (`b4-baroclinic-shear`)

A vertically sheared zonal Bickley jet ($u_1 = +U$, $u_2 = -U$) initialized in exact **thermal-wind balance** with a meridionally tilted pycnocline:

\begin{equation}
f\,(u_1 - u_2) = g'\,\pd{\eta_2}{y},
\label{eq:thermal-wind-2layer}
\end{equation}

is baroclinically unstable whenever the vertical shear exceeds the Phillips threshold and horizontal wavelength is comparable to $2\pi R_{d,1}$. Seeded with a small sinusoidal perturbation, the jet converts internal Available Potential Energy ($\mathrm{APE}_{\mathrm{int}}$) into growing mesoscale meanders and closed eddies:

<figure markdown="span">
  ![SHEL Rust 2.5D Phillips Baroclinic Shear Jet pycnocline eta2 and vertical shear maps](../assets/figures/ch05-baroclinic-shear-2d.png)
  <figcaption markdown="span"><strong>Fig. 5.2:</strong> Genuine compiled <strong>Rust <code>ShelEngine</code></strong> output for the <strong>Phillips Baroclinic Shear Jet</strong> (<code>b4-baroclinic-shear</code>, $96\times 48$, $\Delta x = 2\;\mathrm{km}$, $\rho_1 = 1025$, $\rho_2 = 1028\;\mathrm{kg\,m^{-3}}$, Beckers <code>U5/MP5</code> + <code>Cor4</code>, $t = 11.0\;\mathrm{hr}$). <strong>(a)</strong> Pycnocline displacement $\eta_2(x,y)$ and upper-layer velocity vectors $\uvec_1$ showing growing baroclinic meanders. <strong>(b)</strong> Baroclinic vertical shear magnitude $\lvert \uvec_1 - \uvec_2 \rvert$ concentrated along the undulating front.</figcaption>
</figure>

---

## 5.2.2 Coastally Trapped Internal Kelvin Wave (`b4-internal-kelvin`)

An internal pycnocline pulse ($\eta_2 = +14\;\mathrm{m}$) initialized against the southern wall ($y = 0$) in the Northern Hemisphere ($f_0 = 10^{-4}\;\mathrm{s^{-1}}$) propagates strictly **eastward** (keeping the coast to its right) at the first internal wave speed $c_1 \approx 0.94\;\mathrm{m\,s^{-1}}$ ($\sim 45\times$ slower than a barotropic surface wave!) while decaying exponentially offshore on the exact internal Rossby radius $R_{d,1} = c_1 / f_0 \approx 9.4\;\mathrm{km}$:

\begin{equation}
\eta_2(x, y, t) = A_0\,e^{-y / R_{d,1}}\,F(x - c_1 t), \qquad v_1 = v_2 = 0.
\label{eq:internal-kelvin}
\end{equation}

<figure markdown="span">
  ![SHEL Rust 2.5D Coastally Trapped Internal Kelvin Wave 2D map and offshore trapping verification](../assets/figures/ch05-internal-kelvin-2d.png)
  <figcaption markdown="span"><strong>Fig. 5.3:</strong> Genuine compiled <strong>Rust <code>ShelEngine</code></strong> output for the <strong>Coastally Trapped Internal Kelvin Wave</strong> (<code>b4-internal-kelvin</code>, $128\times 48$, $\Delta x = 1.5\;\mathrm{km}$, $\nu = 0$ zero explicit viscosity with Beckers <code>U5/MP5</code> + <code>Cor4</code>, $t = 9.17\;\mathrm{hr}$). <strong>(a)</strong> Isolated 2D pycnocline map $\eta_2(x,y)$ showing the intact eastward-creeping coastal pulse. <strong>(b)</strong> Cross-shore amplitude profile matching the analytical exponential trapping $\exp(-y/R_{d,1})$ and theoretical phase speed $c_1$.</figcaption>
</figure>
