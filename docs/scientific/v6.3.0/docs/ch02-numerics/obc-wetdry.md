# 2.5 Open Boundary Conditions & Mass-Conserving Wetting/Drying

Regional ocean simulations require open boundaries that transmit outgoing gravity and Rossby waves cleanly without spurious reflection while optionally prescribing external tides or geostrophic inflows.

<figure markdown="span">
  ![Open boundary condition stencil and ROMS/Uchiyama wetting and drying gate](../assets/stencils/stencil-obc-wetdry.svg)
  <figcaption markdown="span"><strong>Fig. 2.6:</strong> <strong>(a)</strong> East open boundary stencil showing the interior cosine sponge zone, boundary U-face ($i=M$), and Flather / Orlanski radiation formulas. <strong>(b)</strong> ROMS / Uchiyama dynamic wet-face gating: water floods freely from a wet cell into a lower dry cell (Case 1), while a dry cell is strictly prevented from draining further (Case 2).</figcaption>
</figure>

---

## 2.5.1 Flather (1976) Characteristic Radiation & Active Geostrophic Inflow

For a 1D linearized gravity wave traveling outward across a boundary with outward unit normal $\nhat$ and phase speed $c = \sqrt{gH}$, the outgoing Riemann invariant satisfies $u_n - \sqrt{g/H}\,\eta = 0$ (East/North, $\nhat = +\hat{\mathbf{e}}$) or $u_n + \sqrt{g/H}\,\eta = 0$ (West/South, $\nhat = -\hat{\mathbf{e}}$).

Setting the incoming characteristic to match an external target state $(u_{\mathrm{ext}}, \eta_{\mathrm{ext}})$ yields the **Flather OBC** (with signs verified across MATLAB, Python, and Rust/WASM):

\begin{align}
u_{\mathrm{east}} &= u_{\mathrm{ext}} + \sqrt{\frac{g}{H}}\,\bigl(\eta_{M-1,j} - \eta_{\mathrm{ext}}\bigr), \label{eq:flather-east} \\
u_{\mathrm{west}} &= u_{\mathrm{ext}} - \sqrt{\frac{g}{H}}\,\bigl(\eta_{2,j} - \eta_{\mathrm{ext}}\bigr), \label{eq:flather-west} \\
v_{\mathrm{north}} &= v_{\mathrm{ext}} + \sqrt{\frac{g}{H}}\,\bigl(\eta_{i,N-1} - \eta_{\mathrm{ext}}\bigr), \label{eq:flather-north} \\
v_{\mathrm{south}} &= v_{\mathrm{ext}} - \sqrt{\frac{g}{H}}\,\bigl(\eta_{i,2} - \eta_{\mathrm{ext}}\bigr). \label{eq:flather-south}
\end{align}

### Active Geostrophic Inflow (`inflow_geostrophic`)

Standard passive Flather relaxes $(u, \eta) \to (0, 0)$, which collapses sustained channel jets (such as a Von Kármán island wake on an $f$- or $\beta$-plane). SHEL's **Active Geostrophic Inflow** sets $u_{\mathrm{ext}} = U_0$ and prescribes the exact geostrophically balanced cross-channel sea-surface tilt:

\begin{equation}
\eta_{\mathrm{ext}}(y) = \eta_{\mathrm{geo}}(y) = -\frac{U_0}{g}\left[f_0 (y - y_c) + \frac{1}{2}\beta (y - y_c)^2\right].
\label{eq:geostrophic-inflow}
\end{equation}

---

## 2.5.2 Orlanski (1976) Adaptive Radiation & Cosine Sponge Layer

When outgoing disturbances include dispersive or nonlinear waves with unknown phase speed, SHEL diagnoses the local phase speed $c_\phi$ from interior differences:

\begin{equation}
c_\phi = \operatorname{clamp}\!\left(-\frac{\partial_t \eta}{\partial_n \eta},\; 0,\; \frac{\Delta x}{\Delta t}\right), \qquad
\eta_B^{n+1} = \eta_B^n - \frac{c_\phi \Delta t}{\Delta x}\bigl(\eta_B^n - \eta_{\mathrm{int}}^n\bigr).
\label{eq:orlanski}
\end{equation}

To absorb residual oblique wave reflections over a $W$-cell buffer strip ($s \in [0, 1]$ from interior edge to boundary), SHEL applies a smooth **Martinsen–Engedahl cosine sponge**:

\begin{equation}
\phi^{n+1} \leftarrow \phi^{n+1} - w(s)\,\bigl(\phi^{n+1} - \phi_{\mathrm{ref}}\bigr), \qquad
w(s) = \frac{1}{2}\gamma\bigl(1 + \cos(\pi s)\bigr).
\label{eq:sponge}
\end{equation}

---

## 2.5.3 Mass-Conserving Wetting & Drying (ROMS / Uchiyama Thin-Film)

For intertidal flats, tsunami run-up, and coastal inundation on the C-grid (`wetdry.rs`), SHEL enforces strict water-depth positivity ($H \ge H_{\min}$) and exact global volume conservation via a three-step recipe:

1. **Dynamic Wet-Face Gating:** A U-face between cells $L$ and $R$ is open ($m_{u,\mathrm{wet}} = 1$) if and only if:

    \begin{equation}
    \begin{aligned}
    m_{u,\mathrm{wet}} = 1 \iff\;&(H_L > H_{\mathrm{dry}} \;\land\; H_R > H_{\mathrm{dry}}) \\
    &\lor (H_L > H_{\mathrm{dry}} \;\land\; \eta_L > \eta_R) \\
    &\lor (H_R > H_{\mathrm{dry}} \;\land\; \eta_R > \eta_L).
    \end{aligned}
    \label{eq:wetdry-gate}
    \end{equation}

2. **Donor-Cell Drainage Flux Limiter:** Compute total outgoing volume flux $Q_{\mathrm{out};\,i} = \sum_{\mathrm{out}} \max(0, F_{\mathrm{face}})$ per T-cell. If $\Delta t\,Q_{\mathrm{out};\,i} > \max(0, H_i - H_{\min})\,\Delta x\Delta y$, scale every outgoing face flux of cell $i$ uniformly by:

    \begin{equation}
    \alpha_i = \frac{\max(0,\; H_i - H_{\min})\,\Delta x\Delta y}{\Delta t\,Q_{\mathrm{out};\,i}} \in [0, 1].
    \label{eq:wetdry-limiter}
    \end{equation}

    Because the scaled flux is applied identically to both the donor and receiver cells, **total water volume is conserved to machine precision**!

3. **Shallow-Water Drag Ramp:** For thin films ($H_{\mathrm{face}} < H_{\mathrm{ramp}}$), bottom drag is amplified smoothly by $(H_{\mathrm{ramp}} / H_{\mathrm{face}})^2$ to prevent unphysical thin-film jets.
