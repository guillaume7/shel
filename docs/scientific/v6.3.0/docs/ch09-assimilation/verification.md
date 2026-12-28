# 9.3 Verification, OSSE Benchmarks & Twin-Engine Parity

## 9.3.1 Compiled Rust EnKF OSSE & Discrete Adjoint Audit

Running the genuine compiled Rust `EnkfSystem` (`src/wasm-engine/examples/export_ch09_assimilation.rs`) on a $32\times 32$ rotating geostrophic-bump OSSE with $N_e = 16$ ensemble members, an intentionally biased/shifted initial ensemble, and **only 9 sea-surface elevation ($\eta$) mooring buoys** over 12 assimilation cycles demonstrates both rapid observed-variable error collapse and cross-variate reconstruction of the unobserved zonal velocity $u$. Simultaneously, `verify_swe_adjoint_dot_product` verifies the exact discrete SWE adjoint $\mathcal{M}^T$ across horizon lengths $N \in [1, 40]$ steps to $\sim 10^{-15}\text{–}10^{-14}$ relative error:

<figure markdown="span">
  ![SHEL Rust Serial EnKF OSSE RMSE reduction and exact discrete SWE adjoint dot-product audit](../assets/figures/ch09-enkf-adjoint.png)
  <figcaption markdown="span"><strong>Fig. 9.2:</strong> Genuine compiled <strong>Rust</strong> inverse-GFD verification (<code>export_ch09_assimilation.rs</code>). <strong>(a)</strong> Basin-wide sea-surface elevation RMSE ($\eta$, cm): free run (dashed red) vs. 16-member Serial EnKF (solid blue) assimilating 9 $\eta$-only buoys. <strong>(b)</strong> Cross-variate RMSE of the <em>unobserved</em> velocity component $u$ (cm/s), demonstrating spontaneous dynamical velocity reconstruction via $\mathbf{P}^f_{u,\eta}$. <strong>(c)</strong> Exact discrete SWE adjoint dot-product identity error across $N = 1\text{–}40$ steps, remaining near IEEE-754 double-precision machine epsilon ($\ll 10^{-12}$ CI gate).</figcaption>
</figure>

---

## 9.3.2 Twin-Engine CPU / WebGPU Parity & Experiment Setup Sheets

SHEL v6.3.0 enforces reproducibility across every mode and compute backend through two governance pillars:

1. **Twin-Engine Parity (`src/wasm-engine` vs. `src/web-lab/src/gpu/`):** Both the Rust/WASM CPU engine (`strict_f64` / `mixed_f64_f32`) and the WGSL WebGPU compute-shader engine execute identical discrete C-grid stencils, Track 3 background-splitting + Knuth `TwoSum` compensated summation, and Track 4 `Cor4` + `U5/MP5` fluxes. Cross-backend parity tests verify that WebGPU `f32` trajectories match the `strict_f64` reference within tight $L_\infty$ tolerances on quiescent seamounts, lock-exchange gravity currents, and baroclinic eddies.
2. **Experiment Setup Sheets (`shel-experiment-contract/v1`):** Every canonical benchmark in the SHEL Experiment Atlas carries a machine-checked JSON contract specifying the exact grid dimensions, bathymetry, forcing, numerical schemes, and quantitative pass/fail acceptance gates (conservation drift, analytical phase speed, $L_2$ error, or $\Delta\mathrm{RPE}$ ceiling), audited automatically on every pull request by `cargo test --release` and `npm run test`.
