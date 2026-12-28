# SHEL — Legacy Scientific Documentation (2010–2026)

**Author:** Guillaume Riflet *(Original edition 2010, Instituto Superior Técnico, Universidade de Lisboa; audited & errata-corrected edition 2026)*

!!! info "Archived Legacy Edition"
    You are viewing the **Legacy (2010–2026)** edition of the SHEL Scientific Documentation, covering the original 2D barotropic shallow-water equations model (MATLAB/Octave, Python, and early Rust/WASM extensions).

    For the complete 6-mode documentation (**1D**, **2D**, **2.5D**, **3D**, **2D Planetary**, **3D Planetary**) with full discrete stencil diagrams and live experiment runs, switch to **[v6.3.0 (latest)](../v6.3.0/)** using the version selector in the top bar.

!!! note "2026 Errata Revision"
    This legacy scientific documentation has been audited against the cross-calibrated MATLAB/Octave, Python, and Rust/WASM engines. Corrected items include:

    - Eastern Flather normal-velocity sign ($+\sqrt{g/H}\,\eta$)
    - Dimensional depth scaling in tangential velocity radiation
    - Arakawa C-grid index and array-dimension consistency
    - Continuity land-mask parentheses
    - Advection–diffusion central Laplacian sign
    - 2D radial Helmholtz polar metric term
    - Linearized potential vorticity units and hyperbolic Okubo–Weiss sign

## Contents of the Legacy Edition

| Section | Topics Covered |
| :--- | :--- |
| **[Abstract & Keywords](abstract.md)** | Scope, educational purpose, Arakawa C-grid Leapfrog–Asselin design |
| **[Part 1: Model Description](part1-model.md)** | Continuous 2D SWE, bottom/wind stress, C-grid mesh, null-flux / no-slip / radiative OBCs, discrete numerical scheme |
| **[Part 2: Model Validation](part2-validation.md)** | Gaussian bell-shaped bump test case, energy partitioning, geometric & similitude laws, volume/momentum/vorticity/energy conservation |
| **[Part 3: Advanced Analysis](part3-analysis.md)** | Viscous energy decay & half-time scaling, radiative OBCs, geostrophic equilibrium, Okubo–Weiss scalar diagnostics |
| **[Part 4: Numerical Extensions (2010–2026)](part4-extensions.md)** | Biharmonic hyperviscosity & true no-slip wall shear, MUSCL-TVD tracers, wetting & drying, Godunov FV (`HLL`/`Rusanov`), 6-term RHS force balance, $\beta$-plane gyres, two-layer (2.5D) SWE |
| **[Conclusions & Bibliography](references.md)** | Summary conclusions and full scientific references |

## Launch SHEL Live Lab

- **GitHub Pages (Production Mirror):** [https://guillaume7.github.io/shel/](https://guillaume7.github.io/shel/)
- **Cloudflare Workers (Production):** [https://shel-wasm-lab.guillaume-riflet.workers.dev](https://shel-wasm-lab.guillaume-riflet.workers.dev)
- **Source Repository:** [github.com/guillaume7/shel](https://github.com/guillaume7/shel)
