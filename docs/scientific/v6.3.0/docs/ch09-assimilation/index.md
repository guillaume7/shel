# Chapter 9 — Data Assimilation, Discrete Adjoints & Verification

SHEL includes an integrated **Inverse GFD & Data Assimilation Suite** (`src/wasm-engine/src/assimilation/`) providing real-time **Serial Stochastic Ensemble Kalman Filtering (EnKF)** with Gaspari–Cohn localization, **Exact Discrete Adjoint ($\mathcal{M}^T$)** sensitivity & 4D-Var inversion, and **Twin-Engine CPU/WebGPU Verification** governed by strict experiment contracts.

---

## 9.1 Serial Stochastic EnKF with Gaspari–Cohn Localization

Given an ensemble of $N_e$ nonlinear model trajectories $\{\mathbf{x}_k^f\}_{k=1}^{N_e}$ with sample mean $\bar{\mathbf{x}}^f$ and inflated anomaly matrix $\mathbf{X}' = \alpha\,(\mathbf{x}_k^f - \bar{\mathbf{x}}^f)$ ($\alpha \ge 1$ multiplicative inflation), the sample forecast error covariance is:

$$
\mathbf{P}^f = \frac{1}{N_e - 1}\,\mathbf{X}'\,(\mathbf{X}')^T.
$$

Because finite ensembles ($N_e \approx 16\text{–}32$) suffer from spurious long-range sampling correlations, SHEL applies **Schur-product covariance localization** using the fifth-order piecewise-rational **Gaspari & Cohn (1999)** compactly supported correlation function $\rho_{\mathrm{GC}}(r / c)$ (which vanishes identically for $r \ge 2c$):

$$
\rho_{\mathrm{GC}}(z) =
\begin{cases}
1 - \tfrac{5}{3} z^2 + \tfrac{5}{8} z^3 + \tfrac{1}{2} z^4 - \tfrac{1}{4} z^5, & 0 \le z \le 1, \\[6pt]
4 - 5z + \tfrac{5}{3} z^2 + \tfrac{5}{8} z^3 - \tfrac{1}{2} z^4 + \tfrac{1}{12} z^5 - \dfrac{2}{3z}, & 1 < z \le 2, \\[6pt]
0, & z > 2.
\end{cases}
$$

Observations $y_m^{\mathrm{obs}}$ (mooring buoys or satellite altimetry swaths) are assimilated **serially** one scalar measurement at a time (`src/wasm-engine/src/assimilation/enkf.rs`), avoiding any large matrix inversion:

$$
\begin{aligned}
\mathbf{K}_{\mathrm{loc}} &= \frac{\rho_{\mathrm{GC}}(r/c) \circ (\mathbf{P}^f \mathbf{H}_m^T)}{\mathbf{H}_m \mathbf{P}^f \mathbf{H}_m^T + \sigma_{\mathrm{obs}}^2}, \\[6pt]
\mathbf{x}_k^a &= \mathbf{x}_k^f + \mathbf{K}_{\mathrm{loc}}\,\bigl(y_m^{\mathrm{obs}} + \varepsilon_{k,m} - \mathbf{H}_m \mathbf{x}_k^f\bigr),
\qquad \varepsilon_{k,m} \sim \mathcal{N}(0, \sigma_{\mathrm{obs}}^2).
\end{aligned}
$$

Crucially, because $\mathbf{P}^f$ spans the coupled state vector $(\eta, u, v, C)$, assimilating **sea-surface elevation $\eta$ alone** automatically corrects the unobserved horizontal velocity field $(u, v)$ via geostrophic and gravity-wave cross-covariances $\mathbf{P}^f_{u,\eta}$.

---

## 9.2 Exact Discrete Adjoint ($\mathcal{M}^T$) & 4D-Var Sensitivity

For variational data assimilation (4D-Var) and backward source-sensitivity mapping (e.g., tracing an observed coastal pollutant back to its unknown release origin), SHEL implements the **exact hand-differentiated discrete transpose** $\mathcal{M}^T$ of both the linearized C-grid shallow-water operator and the 2D tracer advection–diffusion operator (`src/wasm-engine/src/assimilation/adjoint.rs`, `fourdvar.rs`).

Given a scalar objective functional $J(\mathbf{x}_N)$ at final time $t_N$, a single backward sweep of the adjoint state $\boldsymbol{\lambda}_n = \partial J / \partial \mathbf{x}_n$ yields the exact gradient with respect to every initial grid cell:

$$
\boldsymbol{\lambda}_{n-1} = \mathcal{M}_n^T\,\boldsymbol{\lambda}_n,
\qquad
\nabla_{\mathbf{x}_0} J = \boldsymbol{\lambda}_0.
$$

Every discrete adjoint operator is continuously audited in CI via the **exact dot-product identity** for arbitrary random perturbations $(\delta\mathbf{x}, \delta\mathbf{y})$:

$$
\frac{\bigl\lvert\langle \mathcal{M}\,\delta\mathbf{x},\,\delta\mathbf{y}\rangle - \langle \delta\mathbf{x},\,\mathcal{M}^T\,\delta\mathbf{y}\rangle\bigr\rvert}
{\bigl\lvert\langle \mathcal{M}\,\delta\mathbf{x},\,\delta\mathbf{y}\rangle\bigr\rvert}
< 10^{-12}.
$$

<figure markdown="span">
  ![SHEL Serial Stochastic EnKF and Exact Discrete Adjoint Architecture](../assets/stencils/stencil-enkf-adjoint.svg)
  <figcaption markdown="span"><strong>Fig. 9.1:</strong> Inverse GFD architecture in SHEL. <strong>(A)</strong> Serial Stochastic EnKF forecast–analysis cycle with multiplicative inflation and Gaspari–Cohn compact localization. <strong>(B)</strong> Forward trajectory tape ($\mathcal{M}_1\cdots\mathcal{M}_N$) and backward exact discrete adjoint sweep ($\mathcal{M}_N^T\cdots\mathcal{M}_1^T$) verified by the machine-precision dot-product identity.</figcaption>
</figure>
