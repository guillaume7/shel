# SHEL Automated Paper Benchmark Tables (Track 1 + Track 2)

- **Generated:** `2026-12-24T00:22:11.498Z`
- **Host:** `linux / x64` — `AMD Ryzen 7 8845HS w/ Radeon 780M Graphics`
- **Reproduce Command:** `cd src/web-lab && npm run benchmark:paper`

## Table 1 — Track 2 Canonical GFD Verification Ladder (*GMD* / *JOSS*)

| Benchmark | Category | Grid | Steps | ms/step | Metric 1 | Metric 2 | Status |
|---|---|---|---:|---:|---|---|---|
| `williamson_2` | planetary_2d | C24x6 | 100 | 1.042 | l2_eta_error = `1.680e-5` | max_speed_ms = `38.617` | PASS |
| `williamson_6` | planetary_2d | C24x6 | 100 | 0.991 | rel_mass_drift = `4.636e-15` | max_speed_ms = `99.925` | PASS |
| `galewsky_jet` | planetary_2d | C28x6 | 100 | 1.353 | rel_mass_drift = `4.014e-15` | max_speed_ms = `79.915` | PASS |
| `held_suarez_3d` | planetary_3d | C24x6x6 | 60 | 20.207 | rel_mass_drift = `6.691e-15` | max_speed_ms = `41.249` | PASS |
| `earth_3d_ocean` | planetary_3d | C24x6x6 | 60 | 7.056 | rel_mass_drift = `1.219e-14` | max_speed_ms = `0.573` | PASS |
| `haney_sigma_linear_pg` | baroclinic_hpge | 40x40x8 | 100 | 13.746 | spurious_max_spd3d_ms = `2.373e-2` | delta_rpe_j = `6.498e+8` | PASS |
| `haney_sigma_cubic_spline_pg` | baroclinic_hpge | 40x40x8 | 100 | 13.923 | spurious_max_spd3d_ms = `2.371e-2` | delta_rpe_j = `6.492e+8` | PASS |
| `haney_zlevel_lopped` | baroclinic_hpge | 40x40x8 | 100 | 11.627 | spurious_max_spd3d_ms = `2.327e-2` | delta_rpe_j = `6.277e+9` | PASS |
| `haney_hybrid_sigma_top` | baroclinic_hpge | 40x40x8 | 100 | 11.893 | spurious_max_spd3d_ms = `2.327e-2` | delta_rpe_j = `6.277e+9` | PASS |
| `ilicak_lock_exchange_u1` | baroclinic_mixing | 48x12x10 | 100 | 2.449 | delta_rpe_j = `1.023e+7` | mixing_power_w = `2.045e+4` | PASS |
| `ilicak_lock_exchange_u2` | baroclinic_mixing | 48x12x10 | 100 | 5.106 | delta_rpe_j = `1.037e+6` | mixing_power_w = `2.074e+3` | PASS |
| `ilicak_lock_exchange_u3` | baroclinic_mixing | 48x12x10 | 100 | 4.607 | delta_rpe_j = `9.296e+5` | mixing_power_w = `1.859e+3` | PASS |
| `ilicak_lock_exchange_u5` | baroclinic_mixing | 48x12x10 | 100 | 5.857 | delta_rpe_j = `-3.356e+6` | mixing_power_w = `-6.711e+3` | PASS |
| `precision_mixed_f64_f32_vs_strict_f64` | baroclinic_precision | 48x12x10 | 120 | 4.718 | l2_rel_salt_diff = `5.060e-8` | speedup_f64_over_f32 = `1` | PASS |

## Table 2 — Track 1 Real Iberian Steep-Margin Factorial Matrix (*Ocean Modelling*)

| Site | V-Coord | Precision | Adv | ms/step | max\|u₃D\| (m/s) | mean SSS (psu) | ΔRPE (J) | M_num (W) | Stable |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `tagus-estuary-shelf` | `sigma` | `mixed_f64_f32` | U1 | 9.542 | 0.0183 | 34.515 | `6.684e+10` | `2.619e+8` | PASS |
| `tagus-estuary-shelf` | `sigma` | `mixed_f64_f32` | U3 | 21.467 | 0.0184 | 34.515 | `6.688e+10` | `2.621e+8` | PASS |
| `tagus-estuary-shelf` | `sigma` | `strict_f64` | U1 | 9.592 | 0.0183 | 34.515 | `6.684e+10` | `2.619e+8` | PASS |
| `tagus-estuary-shelf` | `sigma` | `strict_f64` | U3 | 20.926 | 0.0184 | 34.515 | `6.688e+10` | `2.621e+8` | PASS |
| `tagus-estuary-shelf` | `cartesian` | `mixed_f64_f32` | U1 | 6.317 | 0.0074 | 34.542 | `6.847e+10` | `2.683e+8` | PASS |
| `tagus-estuary-shelf` | `cartesian` | `mixed_f64_f32` | U3 | 13.106 | 0.0074 | 34.542 | `6.849e+10` | `2.684e+8` | PASS |
| `tagus-estuary-shelf` | `cartesian` | `strict_f64` | U1 | 6.103 | 0.0074 | 34.542 | `6.847e+10` | `2.683e+8` | PASS |
| `tagus-estuary-shelf` | `cartesian` | `strict_f64` | U3 | 13.048 | 0.0074 | 34.542 | `6.849e+10` | `2.684e+8` | PASS |
| `tagus-estuary-shelf` | `sigma_top` | `mixed_f64_f32` | U1 | 6.286 | 0.0107 | 34.519 | `6.595e+10` | `2.584e+8` | PASS |
| `tagus-estuary-shelf` | `sigma_top` | `mixed_f64_f32` | U3 | 13.685 | 0.0107 | 34.519 | `6.600e+10` | `2.586e+8` | PASS |
| `tagus-estuary-shelf` | `sigma_top` | `strict_f64` | U1 | 6.379 | 0.0107 | 34.519 | `6.595e+10` | `2.584e+8` | PASS |
| `tagus-estuary-shelf` | `sigma_top` | `strict_f64` | U3 | 13.581 | 0.0107 | 34.519 | `6.599e+10` | `2.586e+8` | PASS |
| `gibraltar-strait` | `sigma` | `mixed_f64_f32` | U1 | 7.811 | 0.0948 | 36.489 | `-6.402e+11` | `-2.078e+9` | PASS |
| `gibraltar-strait` | `sigma` | `mixed_f64_f32` | U3 | 19.285 | 0.0949 | 36.489 | `-6.383e+11` | `-2.072e+9` | PASS |
| `gibraltar-strait` | `sigma` | `strict_f64` | U1 | 7.945 | 0.0948 | 36.489 | `-6.441e+11` | `-2.091e+9` | PASS |
| `gibraltar-strait` | `sigma` | `strict_f64` | U3 | 18.857 | 0.0949 | 36.489 | `-6.438e+11` | `-2.090e+9` | PASS |
| `gibraltar-strait` | `cartesian` | `mixed_f64_f32` | U1 | 6.025 | 0.0854 | 36.474 | `-2.678e+11` | `-8.695e+8` | PASS |
| `gibraltar-strait` | `cartesian` | `mixed_f64_f32` | U3 | 13.181 | 0.0855 | 36.474 | `-2.697e+11` | `-8.755e+8` | PASS |
| `gibraltar-strait` | `cartesian` | `strict_f64` | U1 | 6.042 | 0.0854 | 36.474 | `-2.774e+11` | `-9.005e+8` | PASS |
| `gibraltar-strait` | `cartesian` | `strict_f64` | U3 | 13.921 | 0.0855 | 36.474 | `-2.790e+11` | `-9.058e+8` | PASS |
| `gibraltar-strait` | `sigma_top` | `mixed_f64_f32` | U1 | 5.977 | 0.0854 | 36.474 | `-2.866e+11` | `-9.305e+8` | PASS |
| `gibraltar-strait` | `sigma_top` | `mixed_f64_f32` | U3 | 13.492 | 0.0855 | 36.474 | `-2.884e+11` | `-9.364e+8` | PASS |
| `gibraltar-strait` | `sigma_top` | `strict_f64` | U1 | 6.042 | 0.0854 | 36.474 | `-2.968e+11` | `-9.636e+8` | PASS |
| `gibraltar-strait` | `sigma_top` | `strict_f64` | U3 | 14.377 | 0.0855 | 36.474 | `-2.983e+11` | `-9.687e+8` | PASS |
| `nazare-canyon` | `sigma` | `mixed_f64_f32` | U1 | 15.912 | 0.012 | 35.622 | `5.695e+10` | `4.777e+8` | PASS |
| `nazare-canyon` | `sigma` | `mixed_f64_f32` | U3 | 37.965 | 0.012 | 35.622 | `5.369e+10` | `4.504e+8` | PASS |
| `nazare-canyon` | `sigma` | `strict_f64` | U1 | 15.793 | 0.012 | 35.622 | `4.612e+10` | `3.869e+8` | PASS |
| `nazare-canyon` | `sigma` | `strict_f64` | U3 | 37.724 | 0.012 | 35.622 | `4.495e+10` | `3.771e+8` | PASS |
| `nazare-canyon` | `cartesian` | `mixed_f64_f32` | U1 | 7.962 | 0.0054 | 35.608 | `3.293e+10` | `2.763e+8` | PASS |
| `nazare-canyon` | `cartesian` | `mixed_f64_f32` | U3 | 17.036 | 0.0054 | 35.608 | `2.554e+10` | `2.142e+8` | PASS |
| `nazare-canyon` | `cartesian` | `strict_f64` | U1 | 8.233 | 0.0054 | 35.608 | `5.248e+10` | `4.403e+8` | PASS |
| `nazare-canyon` | `cartesian` | `strict_f64` | U3 | 17.817 | 0.0054 | 35.608 | `2.503e+10` | `2.100e+8` | PASS |
| `nazare-canyon` | `sigma_top` | `mixed_f64_f32` | U1 | 9.121 | 0.0064 | 35.606 | `4.151e+10` | `3.482e+8` | PASS |
| `nazare-canyon` | `sigma_top` | `mixed_f64_f32` | U3 | 19.066 | 0.0064 | 35.606 | `3.317e+10` | `2.783e+8` | PASS |
| `nazare-canyon` | `sigma_top` | `strict_f64` | U1 | 8.968 | 0.0064 | 35.606 | `5.833e+10` | `4.893e+8` | PASS |
| `nazare-canyon` | `sigma_top` | `strict_f64` | U3 | 20.046 | 0.0064 | 35.606 | `6.536e+10` | `5.483e+8` | PASS |
