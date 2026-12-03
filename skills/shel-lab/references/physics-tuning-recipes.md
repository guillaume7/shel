# SHEL Physics Tuning Recipes & Numerical Diagnostics

Quantitative recipes for common shallow-water experiments and rapid diagnosis of numerical instabilities. All commands use `shel-lab` (`node tools/shel-lab-cli/bin/shel-lab.mjs`).

---

## 1. Geostrophic Adjustment (`IC-B`)

**Goal:** Radiate fast Poincaré gravity waves out through open boundaries while leaving a balanced rotating geostrophic vortex over topography.

**Key scaling:**
- $c_{\max} = \sqrt{g H_{\max}}$; at $H = 120\text{ m}$, $c_{\max} \approx 34.3\text{ m/s}$.
- Rossby deformation radius $R_d = c_{\max}/|f_0| \approx 343\text{ km}$ at $f_0 = 10^{-4}\text{ s}^{-1}$ ($\phi \approx 43.3^\circ$).
- For clean adjustment inside the domain, choose Gaussian bump width $\sigma \lesssim R_d$ and ensure $\sigma \ge 4\Delta x$.
- Use 4-sided `radiative` (Sommerfeld GWE) open boundaries so Poincaré waves exit cleanly.

```bash
shel-lab init --preset IC-B --out icb.json
shel-lab validate --in icb.json
shel-lab run --in icb.json --steps 400 --sample-every 10 --fields eta,speed,curl_t,pv_t --out ./out-icb/
shel-lab share-url --in icb.json
```

**What to verify in `out-icb/summary.json`:**
- `unstable: false`, `maxCfl < 0.1`
- Initial potential energy converts partly into kinetic energy as gravity waves radiate; residual geostrophic bump persists at center.

---

## 2. Closed-Basin Energy Half-Life & Viscosity Sweep

**Goal:** Reproduce the SHEL horizontal viscosity energy-decay curve ($t_{1/2}$ vs. $\nu$) in a strictly mass-conserving closed basin.

**Key scaling:**
- Set all 4 sides to `closed_freeslip` (volume conserved to $< 10^{-14}$ relative drift).
- Check explicit Leapfrog diffusion number $\text{Di}_\nu = \nu \Delta t / \Delta x^2$:
  - For $\Delta x = 2000\text{ m}$, $\Delta t = 2\text{ s}$, $\nu = 5000\text{ m}^2/\text{s}$: $\text{Di}_\nu = 5000 \times 2 / 4\times 10^6 = 0.0025 \ll 0.08$ (very safe!).

```bash
shel-lab init --preset IC-B --out closed-basin.json
shel-lab patch --in closed-basin.json \
  --set boundaryConditions.sides.north.kind=closed_freeslip \
  --set boundaryConditions.sides.south.kind=closed_freeslip \
  --set boundaryConditions.sides.east.kind=closed_freeslip \
  --set boundaryConditions.sides.west.kind=closed_freeslip
shel-lab sweep --in closed-basin.json \
  --param physics.viscosity.nu --values 50,500,5000 \
  --steps 500 --sample-every 10 --out ./sweep-nu/
```

Inspect `./sweep-nu/sweep_summary.csv`:
- `totalVolumeRelDrift` remains $< 10^{-12}$ across all runs.
- `energyHalfLifeSec` decreases monotonically as $\nu$ increases.

---

## 3. Coastal Tidal Inlet / Estuary Flooding (`TIDE`)

**Goal:** Drive a semi-diurnal $M_2$ tide ($T = 44714\text{ s} \approx 12.42\text{ h}$) across intertidal mudflats with mass-conserving Wetting & Drying.

**Key scaling:**
- Western open boundary: `kind = "flather"`, `externalEta = { enabled: true, amplitude: 1.4, periodSec: 44714, phaseRad: 0 }`.
- Other 3 sides: `closed_noslip` with `noslipWalls = true`.
- Wetting & drying thresholds: `hDry = 0.05 m`, `hMin = 1e-4 m`, `dragRampDepth = 0.4 m` (ramps bottom drag smoothly in shallow films to prevent velocity spikes).
- Log-law bottom friction (`loglaw_matlab`, `roughnessLb = 0.02 m`) provides realistic tidal damping over mudflats.

```bash
shel-lab init --preset TIDE --out tide.json
# Example: amplify to spring tide (2.0 m) and re-validate CFL
shel-lab patch --in tide.json \
  --set boundaryConditions.sides.west.externalEta.amplitude=2.0
shel-lab validate --in tide.json
shel-lab run --in tide.json --steps 600 --sample-every 20 --fields eta,H,speed,wet_mask --out ./out-tide/
```

---

## 4. Tsunami / Shoaling Wave Beach Run-Up (`RUNUP`)

**Goal:** Propagate a shoaling wave crest onto an exposed sloping beach, tracking shoreline inundation (`wetCellFraction`) and run-up height without NaNs or negative depths.

**Key scaling:**
- Enable `wettingDrying.enabled = true` with `hDry = 0.05 m`, `dragRampDepth = 0.35 m`.
- Keep offshore boundary `west.kind = "radiative"` so reflected energy exits cleanly; keep lateral/upland walls `closed_freeslip`.
- Use fine coastal spacing ($\Delta x = \Delta y = 200\text{ m}$ or smaller) and keep $\text{CFL} \le 0.30$ because steepening waves locally increase $H = d + \eta$ and $U$.

```bash
shel-lab init --preset RUNUP --out runup.json
shel-lab validate --in runup.json
shel-lab run --in runup.json --steps 200 --sample-every 5 --fields eta,H,wet_mask --out ./out-runup/
```

**Verify:** `wetCellFraction` varies dynamically in `telemetry.csv` and every entry of `H_final.csv` is $\ge 0$.

---

## 5. Wind-Driven Rotating Shelf & Ekman Set-Up (`C-SU`)

**Goal:** Spin up Ekman transport and inertial oscillations ($T_i = 2\pi / |f_0| \approx 17.3\text{ h}$ at $43.8^\circ\text{N}$) under steady wind stress.

**Key scaling:**
- SHEL piecewise wind drag (`matlab_piecewise`): $C_d = 1.2\times 10^{-3}$ for $|U_{10}| < 11\text{ m/s}$, ramps linearly up to $2.115\times 10^{-3}$ at $25\text{ m/s}$.
- Wind stress $\boldsymbol{\tau} = \rho_{\text{air}} C_d |\mathbf{U}_{10}| \mathbf{U}_{10}$.
- To inspect **coastal wind set-up** (sea-surface tilt against a coast), close the downwind boundary (`east.kind = "closed_freeslip"`) while keeping the offshore boundary `radiative` or `flather`.

```bash
shel-lab init --preset C-SU --out wind-setup.json
shel-lab patch --in wind-setup.json \
  --set physics.wind.uWind=12 \
  --set physics.wind.vWind=0 \
  --set boundaryConditions.sides.east.kind=closed_freeslip
shel-lab validate --in wind-setup.json
shel-lab run --in wind-setup.json --steps 300 --sample-every 10 --fields eta,u_t,v_t,curl_t --out ./out-wind/
```

---

## 6. Island Wake & Vortex Shedding (`WAKE`)

**Goal:** Shed alternating cyclonic/anticyclonic von Kármán eddies behind a no-slip cylindrical island.

**Key scaling:**
- Effective island Reynolds number $\text{Re}_D = U_0 (2 R) / \nu$. For `WAKE` ($U_0 = 0.65\text{ m/s}$, $D = 11\text{ km}$, $\nu = 35\text{ m}^2/\text{s}$), $\text{Re}_D \approx 204$ — squarely in the periodic vortex-shedding regime!
- Keep `east.sponge.enabled = true` (`widthCells = 5`, `gamma = 0.04`) so vortices exiting downstream do not reflect upstream pressure shocks.
- Keep `noslipWalls = true` so the island boundary layer generates vorticity.

```bash
shel-lab init --preset WAKE --out wake.json
shel-lab run --in wake.json --steps 400 --sample-every 20 --fields curl_t,okubo_weiss,tracer --out ./out-wake/
```

---

## 7. Diagnosing & Fixing Numerical Blow-Ups

| Symptom | Most Likely Cause | Immediate Fix |
| --- | --- | --- |
| Rapid exponential growth in `maxEta` / `totalEnergy`, `unstable: true` within 5–30 steps | Gravity-wave CFL violation ($\text{CFL}_{2\text{D}} \gtrsim 1$) | Run `shel-lab validate --in scenario.json` and patch `time.dt` to `suggestedSafeDt` (target 1D $\text{CFL} \le 0.40$). |
| High-frequency checkerboard oscillation exploding on fine grids | Explicit Laplacian viscosity instability ($\text{Di}_\nu = \nu \Delta t / \Delta x^2 > 0.25$) | Reduce `physics.viscosity.nu` or lower `time.dt` until `viscNumber <= 0.08`. |
| Odd-even time splitting (sawtooth in `telemetry.csv` step-to-step energy) | Leapfrog computational mode with too-small Asselin filter | Increase `time.asselinNu` to `0.10–0.15`, or switch `time.integrator` to `rk2_heun`. |
| Grid-scale spatial ripples behind sharp fronts/islands (`DAM`, `WAKE`) | High cell Péclet number ($\text{Pe}_{\text{num}} = U\Delta x/\nu \gg 2$) with centered advection | Increase `physics.viscosity.nu` slightly, refine grid, or set `physics.advection.scheme=upwind_first`. |
| Spurious wave reflections bouncing back from open boundaries | `neumann` or untuned `radiative` boundary on strong oblique/eddy outflow | Switch side `kind` to `flather` and enable `sponge.enabled=true` (`widthCells=5..8`, `gamma=0.04..0.08`). |
| Velocity spikes or NaNs near shoreline (`H -> 0`) | Wetting & drying disabled on shallow/sloping bathymetry, or `dragRampDepth` too small | Set `wettingDrying.enabled=true`, `hDry=0.05`, `hMin=1e-4`, `dragRampDepth=0.35`, and reduce `time.dt` by 30%. |
