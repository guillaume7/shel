# EnKF & Discrete Adjoint Guide for GFD Beginners

> **A zero-jargon-barrier, mathematically rigorous tutorial** for learning **Ensemble Kalman Filter (EnKF) Data Assimilation** and **Exact Discrete Adjoints ($\mathcal{M}^T$)** hands-on inside **SHEL v5.1 (`Tools → DA / Adjoint`)**.

---

## Why Inverse GFD? (The Big Picture)

Up to SHEL v5.0, everything we ran was a **forward problem**:

$$\text{Initial state } \mathbf{x}_0 \;\xrightarrow{\;\text{PDE Solver }\mathcal{M}\;}\; \text{Future state } \mathbf{x}_T$$

In the real ocean and atmosphere, we **never** know the exact initial state $\mathbf{x}_0$ at every grid point. Instead, we have:
- An **imperfect numerical model** (full spatial coverage, but wrong initial conditions or forcing $\Rightarrow$ forecast drifts away from reality), and
- **Sparse, noisy observations** (a few tide gauges, moored buoys, or a narrow satellite altimetry swath that only see a tiny fraction of the ocean — and usually only sea-surface height $\eta$, not velocity $u, v$).

**Inverse GFD** solves the two complementary halves of this real-world problem:

| Tool in SHEL | Direction in Time | Core Question Answered |
| :--- | :--- | :--- |
| **Ensemble Kalman Filter (EnKF)** | **Forward** (sequentially assimilating data as it arrives) | *"How do I blend sparse noisy buoys/satellites into my running model to recover the true 2D state — including unobserved currents $(u, v)$?"* |
| **Exact Discrete Adjoint ($\mathcal{M}^T$)** | **Backward** (reverse-mode exact transpose of the PDE) | *"Given a coastal storm surge or pollutant alert at $(x^*, y^*, T)$, which initial cells $(i, j)$ at $t = 0$ caused it?"* |

---

# Part I — The Ensemble Kalman Filter (EnKF) for Beginners

## 1. The Core Intuition: A Crowd of Parallel Forecasts

Suppose you are forecasting a rotating eddy in a shallow-water basin, and your starting guess is shifted 40 km off from reality.

If you run just **one** simulation (the **Free Run**), it has no idea how uncertain it is. When a buoy reports $\eta_{\text{obs}} = +0.18\text{ m}$ while your model predicts $+0.05\text{ m}$, should you trust the buoy, trust the model, or split the difference?

The **Ensemble Kalman Filter** (Evensen 1994; Burgers, van Leeuwen & Evensen 1998) solves this brilliantly:
1. Instead of running 1 model, run **$N$ parallel copies** of SHEL's C-grid shallow-water solver (say $N = 20$ **ensemble members**), each starting with slightly different initial conditions.
2. As the $N$ copies evolve through the PDE, they naturally **spread apart** where the flow is unstable or chaotic, and **stay tight** where the flow is predictable.
3. That **ensemble spread** IS your live, flow-dependent map of model uncertainty!

### The 1D Sanity Check (Scalar Kalman Gain)

Before looking at matrices, look at a single number. Suppose at one buoy:
- Your ensemble predicts $\bar{x}^f = 0.05\text{ m}$ with ensemble variance $P^f = \sigma_f^2$.
- The buoy measures $y = 0.18\text{ m}$ with instrument noise variance $R = \sigma_{\text{obs}}^2$.

The **optimal minimum-variance blend** (Kalman update) is simply a precision-weighted average:

$$K = \frac{P^f}{P^f + R}, \qquad x^a = x^f + K\,(y - x^f)$$

Check the two limits:
- **Accurate buoy, uncertain model ($P^f \gg R$):** $K \to 1 \Rightarrow x^a \approx y$ (pull strongly toward the buoy).
- **Noisy buoy, confident model ($P^f \ll R$):** $K \to 0 \Rightarrow x^a \approx x^f$ (mostly ignore the noisy buoy).

The difference $d = y - x^f$ is called the **Innovation** (how "surprised" the model was by the observation).

---

## 2. The 5-Step EnKF Cycle (Full 2D Equations)

In SHEL's Rust engine (`src/wasm-engine/src/assimilation/enkf.rs`), each state vector stacks the entire 2D grid of elevation, zonal velocity, and meridional velocity:

$$\mathbf{x}_k = \begin{bmatrix} \boldsymbol{\eta}_k \\ \mathbf{u}_k \\ \mathbf{v}_k \end{bmatrix} \in \mathbb{R}^{n_{\text{state}}}, \qquad k = 1, \dots, N$$

At every assimilation window (e.g., every 10 time steps), SHEL executes five steps:

### Step 1 — Ensemble Forecast
Advance every member $k = 1,\dots,N$ independently with the nonlinear shallow-water model $\mathcal{M}$:

$$\mathbf{x}_k^f(t_m) = \mathcal{M}\!\left(\mathbf{x}_k^a(t_{m-1})\right)$$

### Step 2 — Sample Mean & Multiplicative Inflation
Compute the ensemble mean $\bar{\mathbf{x}}^f$ and optionally stretch the perturbations by $\sqrt{1 + \alpha_{\mathrm{infl}}}$ so the ensemble does not collapse:

$$\bar{\mathbf{x}}^f = \frac{1}{N}\sum_{k=1}^{N}\mathbf{x}_k^f, \qquad \mathbf{x}_k^f \leftarrow \bar{\mathbf{x}}^f + \sqrt{1 + \alpha_{\mathrm{infl}}}\left(\mathbf{x}_k^f - \bar{\mathbf{x}}^f\right)$$

### Step 3 — Flow-Dependent Sample Covariance
From the $N$ ensemble anomalies $\mathbf{A}_k = \mathbf{x}_k^f - \bar{\mathbf{x}}^f$, the forecast error covariance is:

$$\mathbf{P}^f = \frac{1}{N - 1}\sum_{k=1}^{N}\mathbf{A}_k \mathbf{A}_k^T$$

Notice we never even need to store the giant $n_{\text{state}} \times n_{\text{state}}$ matrix $\mathbf{P}^f$! In SHEL's **Serial Stochastic EnKF**, each scalar observation $y_j$ is assimilated one at a time, requiring only a single vector inner product per observation.

### Step 4 — Localized Kalman Gain
Let $\mathbf{H}$ be the observation operator (picking out $\eta$ at the buoy or satellite pixel). To suppress spurious long-distance correlations caused by finite $N$, we apply the **Gaspari–Cohn (1999)** compact-support correlation taper $\boldsymbol{\rho}_{\mathrm{GC}}$ via elementwise (Schur) product $\circ$:

$$\mathbf{K} = \bigl(\boldsymbol{\rho}_{\mathrm{GC}} \circ \mathbf{P}^f\bigr)\mathbf{H}^T \left(\mathbf{H}\bigl(\boldsymbol{\rho}_{\mathrm{GC}} \circ \mathbf{P}^f\bigr)\mathbf{H}^T + R\right)^{-1}$$

### Step 5 — Stochastic Perturbed-Observation Update
Each member receives its own synthetic observation noise $\epsilon_k \sim \mathcal{N}(0, R)$ (Burgers et al. 1998 — without this perturbation, the updated ensemble variance shrinks too fast!):

$$\mathbf{x}_k^a = \mathbf{x}_k^f + \mathbf{K}\left(y + \epsilon_k - \mathbf{H}\mathbf{x}_k^f\right)$$

---

## 3. The "Magic" of Cross-Variate Updates (Reconstructing Unobserved Currents)

In SHEL's `DA / Adjoint` Studio, the buoys and satellite swath **ONLY observe sea-surface height $\eta$**. There are **zero current meters**. Yet if you watch the **Unobs $u$ RMSE** readout, it drops by **45–75%** alongside $\eta$!

**How is that possible?**

Because every ensemble member obeys the shallow-water momentum equations:
- Where a member has a higher sea-surface bump $\eta$, geostrophic balance ($f\hat{\mathbf{k}}\times\mathbf{u} \approx -g\nabla\eta$) and gravity-wave phase relations automatically give that member a matching swirl velocity $(u, v)$.
- Therefore, the cross-covariance $\mathrm{Cov}(u_{i,j}, \eta_{\text{buoy}})$ inside $\mathbf{P}^f$ is **nonzero and physically structured**!
- When the buoy corrects $\eta$, the Kalman Gain $\mathbf{K}$ automatically pushes the unobserved $(u, v)$ fields into dynamical balance with the corrected sea surface.

---

## 4. The Two Essential Guardrails: Localization & Inflation

If you run a naive EnKF with $N = 16$ members on a $32 \times 32$ grid (over $3{,}000$ state variables), two classic failure modes appear immediately. Knowing how to diagnose and fix them is 80% of practical data assimilation:

### Guardrail A: Gaspari–Cohn Localization ($L_{\mathrm{loc}}$)
With only $N = 16$ samples, two grid cells on opposite sides of the ocean can randomly correlate by $\pm 0.3$ just by coin-flip luck. Updating a distant cell from an unrelated buoy injects garbage waves everywhere.

**Fix:** Multiply $\mathbf{P}^f$ by the smooth 5th-order piecewise polynomial **Gaspari–Cohn (1999)** taper $\rho_{\mathrm{GC}}(z)$, where $z = r / L_{\mathrm{loc}}$:

$$\rho_{\mathrm{GC}}(z) = \begin{cases}
1 - \frac{5}{3}z^2 + \frac{5}{8}z^3 + \frac{1}{2}z^4 - \frac{1}{4}z^5 & 0 \le z \le 1 \\[4pt]
-\frac{2}{3}z^{-1} + 4 - 5z + \frac{5}{3}z^2 + \frac{5}{8}z^3 - \frac{1}{2}z^4 + \frac{1}{12}z^5 & 1 < z \le 2 \\[4pt]
0 & z > 2
\end{cases}$$

It equals $1$ at the buoy ($r = 0$), rolls off smoothly like a Gaussian, and is **strictly zero** beyond $r = 2 L_{\mathrm{loc}}$.

### Guardrail B: Multiplicative Inflation ($\alpha_{\mathrm{infl}}$)
Because $N$ is finite and the model is imperfect, repeated updates can shrink the ensemble spread too aggressively ($P^f \to 0$). Once $P^f \ll R$, the Kalman Gain $K \to 0$: the filter becomes **arrogant**, ignores all new observations, and drifts away (**Filter Divergence**).

**Fix:** Gently inflate anomalies by $\sqrt{1 + \alpha_{\mathrm{infl}}}$ (e.g., $\alpha_{\mathrm{infl}} = 0.04\text{–}0.10$) before each assimilation cycle so the ensemble retains healthy spread.

---

# Part II — Exact Discrete Adjoints ($\mathcal{M}^T$) & Backward Source Inversion

## 5. Forward Sensitivity vs. Backward Adjoint

Now suppose you switch from forecasting to **attribution**:
> *"A storm surge hit harbor $(x^*, y^*)$ at hour $T$. Or a coastal sensor at $(x^*, y^*)$ detected a chemical plume at hour $T$. Where in the ocean at $t = 0$ did it come from?"*

Define a scalar objective $J(\mathbf{x}_T)$ (for example, $J = \eta(x^*, y^*, T)$ or $J = C(x^*, y^*, T)$). We want the **gradient map** $\nabla_{\mathbf{x}_0} J$ across all $M \approx 1{,}000$ grid cells.

- **Finite Differences:** Perturb cell $(1,1)$ and run the forward model; perturb cell $(1,2)$ and run again… **$1{,}000$ forward simulations**!
- **Exact Discrete Adjoint:** Linearize the forward steps $\delta\mathbf{x}_T = \mathcal{M}_{T-1}\cdots\mathcal{M}_1\mathcal{M}_0\,\delta\mathbf{x}_0$ and apply the **exact matrix transpose in reverse chronological order**:

$$\boldsymbol{\lambda}_0 = \mathcal{M}_0^T \mathcal{M}_1^T \cdots \mathcal{M}_{T-1}^T \,\boldsymbol{\lambda}_T, \qquad \boldsymbol{\lambda}_T = \nabla_{\mathbf{x}_T} J$$

**Cost: ONE single backward sweep** — regardless of whether your grid has $1{,}000$ or $10{,}000{,}000$ cells!

## 6. The Dot-Product Verification Test (Machine Precision)

How do you prove a hand-coded discrete adjoint has **zero bugs**? Every linear operator $\mathcal{M}$ and its transpose $\mathcal{M}^T$ must satisfy the Euclidean inner-product identity for arbitrary random perturbations $\delta\mathbf{x}_0$ and $\boldsymbol{\lambda}_T$:

$$\left\langle \mathcal{M}\,\delta\mathbf{x}_0,\; \boldsymbol{\lambda}_T \right\rangle \equiv \left\langle \delta\mathbf{x}_0,\; \mathcal{M}^T \boldsymbol{\lambda}_T \right\rangle$$

In SHEL (`src/wasm-engine/src/assimilation/adjoint.rs`), we display the live relative error:

$$\epsilon_{\mathrm{adj}} = \frac{\left|\langle \mathcal{M}\delta\mathbf{x}_0,\, \boldsymbol{\lambda}_T\rangle - \langle \delta\mathbf{x}_0,\, \mathcal{M}^T\boldsymbol{\lambda}_T\rangle\right|}{\left|\langle \mathcal{M}\delta\mathbf{x}_0,\, \boldsymbol{\lambda}_T\rangle\right|} \approx 10^{-14} \text{ to } 10^{-15}$$

If even a single boundary face or Coriolis sign were wrong in the transpose, $\epsilon_{\mathrm{adj}}$ would jump from $10^{-14}$ to $10^{-1}$.

---

# Part III — 4 Hands-On Exercises in SHEL's `DA / Adjoint` Studio

Open SHEL, click **`Tools → DA / Adjoint`** in the top bar, and try these four guided experiments:

### Exercise 1: Your First OSSE (Watch Cross-Variate Velocity Reconstruction!)
1. Stay on the **EnKF OSSE** tab with defaults (`Buoys`, $N = 20$, $L_{\mathrm{loc}} = 6$, $\alpha_{\mathrm{infl}} = 0.05$).
2. Click **Play** and watch the three side-by-side panels:
   - **Left:** **Nature Run (Truth)** — the hidden real ocean.
   - **Middle:** **Free Run (No DA)** — your unassisted forecast with an initial error.
   - **Right:** **EnKF Analysis** — your assimilated forecast with buoy markers overlaid.
3. Observe the live metrics: **EnKF $\eta$ RMSE** plunges **60–85% below Free Run RMSE**, and **Unobs $u$ RMSE** drops sharply too — even though the buoys never measure velocity!

### Exercise 2: Mooring Buoys vs. Satellite Altimetry Swath
1. Switch **Observation Network** from `Mooring Buoys` to `Satellite Swath` and click **Reset + Play**.
2. Watch the sweeping altimeter ground-track stripe cross the basin (just like NASA/CNES **SWOT** and **Jason-3**).
3. Compare how localized corrections radiate smoothly outward along the swath versus stationary buoys.

### Exercise 3: Break the Filter on Purpose (Filter Divergence & Spurious Noise)
1. Set **Ensemble Size $N = 6$**, **Localization Radius $L_{\mathrm{loc}} = 30$** (nearly turned off), and **Inflation $\alpha_{\mathrm{infl}} = 0.00$**.
2. Click **Reset + Play** and watch noisy speckles appear far from the buoys as spurious long-range correlations corrupt the field.
3. Now restore $L_{\mathrm{loc}} = 5\text{–}7$ and $\alpha_{\mathrm{infl}} = 0.05$ and observe the immediate stabilization.

### Exercise 4: Trace a Coastal Surge & Pinpoint a Hidden Pollutant Leak
1. Switch to **Coastal Surge Adjoint (SWE)** and click **Compute Adjoint**.
   - Inspect the live **Dot-Product Error** (`~1e-14`, machine precision!) and the sensitivity map $\partial\eta(x^*,y^*,T)/\partial\eta_0$ showing the exact gravity-wave corridors feeding the target harbor.
2. Switch to **Pollutant Source Inversion (Tracer Adjoint)** and click **Compute Adjoint**.
   - Given only a downstream sensor detection at $(x^*, y^*, T)$, the backward advection–diffusion adjoint sweeps upstream against the flow and highlights the **exact hidden leak location**!

---

## Recommended Reading & References

- **Evensen, G. (1994).** *Sequential data assimilation with a nonlinear quasi-geostrophic model using Monte Carlo methods to forecast error statistics.* Journal of Geophysical Research: Oceans, 99(C5), 10143–10162.
- **Burgers, G., van Leeuwen, P. J., & Evensen, G. (1998).** *Analysis scheme in the Ensemble Kalman Filter.* Monthly Weather Review, 126(6), 1719–1724.
- **Gaspari, G., & Cohn, S. E. (1999).** *Construction of correlation functions in two and three dimensions.* Quarterly Journal of the Royal Meteorological Society, 125(554), 723–757.
- **Talagrand, O., & Courtier, P. (1987).** *Variational assimilation of meteorological observations with the adjoint vorticity equation.* QJRMS, 113(478), 1311–1328.
- **Asch, M., Bocquet, M., & Nodet, M. (2016).** *Data Assimilation: Methods, Algorithms, and Applications.* SIAM.
