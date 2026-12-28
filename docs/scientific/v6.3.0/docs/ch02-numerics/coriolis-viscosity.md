# 2.3 Coriolis & Viscous/Diffusive Operators

## 2.3.1 C-Grid Coriolis: 2nd-Order vs. Track 4 4th-Order Skew-Symmetric Kronecker

On an Arakawa C-grid, $u$ and $v$ live on staggered faces separated by $(\pm\Delta x/2, \pm\Delta y/2)$. Evaluating $-fv$ at a U-face (and $+fu$ at a V-face) therefore requires a 2D bilinear interpolation operator $\mathcal{I}_{x} \otimes \mathcal{I}_{y}$.

<figure markdown="span">
  ![2nd-order 4-point vs 4th-order 16-point Kronecker Coriolis stencil](../assets/stencils/stencil-coriolis-2vs4.svg)
  <figcaption markdown="span"><strong>Fig. 2.3:</strong> C-grid Coriolis interpolation stencils for evaluating $v$ at U-face $(i,j)$. <strong>(a)</strong> Classical 2nd-order 4-point average ($I_x^{(2)}\otimes I_y^{(2)}$). <strong>(b)</strong> SHEL <strong>Track 4</strong> 4th-order skew-symmetric Kronecker stencil ($I_x^{(4)}\otimes I_y^{(4)}$) with 16-point Lagrange weights $w_p^{(4)} w_q^{(4)}$ summing to unity and conserving kinetic energy to machine precision.</figcaption>
</figure>

### Classical 2nd-Order 4-Point Stencil (`C2`)

The 1D 2-point midpoint operator $I^{(2)}$ has weights $w^{(2)} = [\tfrac{1}{2}, \tfrac{1}{2}]$, yielding the 4-point C-grid average:

\begin{equation}
\bar{v}_{i,j}^{(2)} = \frac{1}{4}\bigl(v_{i-1,j} + v_{i,j} + v_{i-1,j+1} + v_{i,j+1}\bigr).
\label{eq:coriolis-2}
\end{equation}

In transport form (Espelid et al., 2000), weighting by face thickness $H_v$ preserves exact discrete kinetic energy conservation: $\sum_U u\,(-f\overline{H_v v}) + \sum_V v\,(+f\overline{H_u u}) = 0$.

### Track 4: 4th-Order Skew-Symmetric Kronecker Coriolis (`C4`)

For eddy-resolving 3D baroclinic flows, the $\mathcal{O}(\Delta x^2)$ truncation error of $\eqref{eq:coriolis-2}$ attenuates the discrete Coriolis frequency by $\cos^2(k\Delta x/2)$, causing phase and anisotropy distortion on poorly resolved mesoscale eddies. SHEL **Track 4** replaces $I^{(2)}$ with the symmetric 4-point Lagrange operator $I^{(4)}$ (`CORIOLIS_W4` in `numerics.rs`):

\begin{equation}
w^{(4)} = \left[-\frac{1}{16},\; +\frac{9}{16},\; +\frac{9}{16},\; -\frac{1}{16}\right], \qquad
\bar{v}_{i,j}^{(4)} = \sum_{p=0}^{3}\sum_{q=0}^{3} w_p^{(4)} w_q^{(4)}\,v_{i-2+p,\,j-1+q}.
\label{eq:coriolis-4}
\end{equation}

!!! abstract "Proof: Exact Machine-Precision Kinetic Energy Conservation"
    Define the 2D Kronecker interpolation matrix $K_4 \equiv I_x^{(4)} \otimes I_y^{(4)}$ mapping $V$-face values to $U$-faces. Because $w^{(4)}$ is palindromic ($w_p^{(4)} = w_{3-p}^{(4)}$), the transpose operator mapping $U$-faces back to $V$-faces is identically $K_4^T = (I_x^{(4)})^T \otimes (I_y^{(4)})^T$. Therefore, for constant $f$ (or $f$-weighted inner product):

    $$
    \langle \uvec,\, \mathcal{C}_4 \uvec \rangle
    = \mathbf{u}^T (-f K_4 \mathbf{v}) + \mathbf{v}^T (+f K_4^T \mathbf{u})
    = -f\,\mathbf{u}^T K_4 \mathbf{v} + f\,(\mathbf{u}^T K_4 \mathbf{v})^T
    = 0.
    $$

    Every interior U/V pair cancels pairwise to IEEE-754 machine precision ($\sim 10^{-16}$)! Within one cell of a land boundary ($m_T = 0$), SHEL smoothly falls back to the 2nd-order symmetric stencil so the skew-symmetry holds across arbitrary coastlines.

---

## 2.3.2 Harmonic Viscosity, Biharmonic Hyperviscosity & True No-Slip Walls

<figure markdown="span">
  ![Laplacian 5-point, Biharmonic 13-point, and True No-Slip Wall stencils](../assets/stencils/stencil-laplacian-biharmonic.svg)
  <figcaption markdown="span"><strong>Fig. 2.4:</strong> Horizontal viscous operators in SHEL. <strong>(a)</strong> 5-point harmonic Laplacian ($\propto \nu k^2$). <strong>(b)</strong> 13-point biharmonic hyperviscosity ($\propto \nu_4 k^4$), computed as two masked passes of $\nabla_h^2$. <strong>(c)</strong> True no-slip tangential wall shear using strictly positive wet face depth $H_{u,\mathrm{wet}} > 0$ and Dirichlet ghost reflection $u_{\mathrm{ghost}} = -u_{i,j}$.</figcaption>
</figure>

### Harmonic Laplacian Diffusion (5-Point)

In conservative flux form on a U-face:

\begin{equation}
\begin{aligned}
\left.\pd{(Hu)}{t}\right|_{\mathrm{visc}} = \nu\Biggl[
  &\frac{H_{i,j}(u_{i+1,j} - u_{i,j}) - H_{i-1,j}(u_{i,j} - u_{i-1,j})}{\Delta x^2} \\
  &+ \frac{H_{q;\,i,j+1}(u_{i,j+1} - u_{i,j}) - H_{q;\,i,j}(u_{i,j} - u_{i,j-1})}{\Delta y^2}
\Biggr].
\end{aligned}
\label{eq:disc-laplacian}
\end{equation}

### Biharmonic Hyperviscosity (13-Point)

Harmonic viscosity damps Fourier modes as $\nu k^2$, erasing small resolved vortices ($r \sim 4\text{–}8\Delta x$). Biharmonic hyperviscosity damps as $\nu_4 k^4$, confining dissipation near the grid cutoff $k_{\max} = \pi/\Delta x$:

\begin{equation}
\left.\pd{(Hu)}{t}\right|_{\mathrm{biharm}} = -\nu_4\,H_u\,\nabla_h^2\!\bigl(\nabla_h^2 u^{n-1}\bigr), \qquad
\nu_4 = \frac{1}{4}\,\nu\,\Delta x\,\Delta y.
\label{eq:disc-biharmonic}
\end{equation}

This choice matches Laplacian damping at $2\Delta x$ while damping a $4\Delta x$ eddy **$4\times$ less** and an $8\Delta x$ eddy **$16\times$ less**!

### Smagorinsky Nonlinear Eddy Viscosity

When adaptive subgrid closure is enabled, horizontal eddy viscosity scales locally with the resolved strain-rate tensor:

\begin{equation}
\nu_S = (C_S \Delta)^2 \sqrt{2\left(\pd{u}{x}\right)^2 + 2\left(\pd{v}{y}\right)^2 + \left(\pd{u}{y} + \pd{v}{x}\right)^2}, \qquad
\Delta = \sqrt{\Delta x\,\Delta y}.
\label{eq:smagorinsky}
\end{equation}

### True No-Slip Tangential Wall Shear Stress

Whenever an active wet U-face ($m_{U;\,i,j} = 1$) borders a masked land cell to the North or South ($m_{U;\,i,j\pm 1} = 0$), enforcing $u_{\mathrm{wall}} = 0$ at distance $\Delta y/2$ adds the wall shear drag:

\begin{equation}
\left.\pd{(Hu)}{t}\right|_{\mathrm{wall}} = -\frac{\nu\,H_{u,\mathrm{wet}}}{\Delta y^2}\,u_{i,j}^{n-1}, \qquad
H_{u,\mathrm{wet}} = \max\!\left(0,\; \frac{H_{i-1,j}^{n-1} + H_{i,j}^{n-1}}{2}\right) > 0.
\label{eq:noslip-wall}
\end{equation}

!!! warning "Numerical Recipe: Never Read Land-Cell Bathymetry ($d = -99\;\mathrm{m}$)"
    In `momentum.rs`, $H_{u,\mathrm{wet}}$ is computed strictly from the wet face's own neighboring wet T-cells—never from the masked land neighbor whose bathymetry sentinel is $d = -99\;\mathrm{m}$ (which would invert the drag sign and cause instantaneous exponential blow-up!).
