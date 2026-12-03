# Snapshot Comparison Summary — `ORCH` (End-to-End `ModelRunner` Orchestration)

- Reference MATLAB snapshots: `docs/aibrain/calibration/T-FT/matlab` (`geobump2.mat` + wind + viscosity + Coriolis + radiative OBC + adaptive tracer)
- Python entry point under test: `ModelRunner(config)` (`src/python/shel/model/model_runner.py`), exercising:
  1. `ModelInitializer` (flat bathymetry, Gaussian elevation bump, cylinder tracer)
  2. `ModelRunner.run()` leapfrog loop with Asselin time filter and `H_old` cycling
  3. Wind forcing, horizontal viscosity, Coriolis, and MATLAB-mode radiative open boundaries (`flather` + `radiatelevel` + `radiatetan`)
  4. Running velocity average (`u_a`, `v_a`) and adaptive tracer sub-stepping (`compute_tracer_ft`, `dttr`)
  5. Scheduled NetCDF state snapshots (`state_000000.nc`, `state_000050.nc`, `state_000100.nc`) and Parquet diagnostics timeseries (`timeseries.parquet`)

## End-to-End Parity (Step 100, `t = 50000 s`, 2 adaptive tracer updates)

| Field | `L_inf` | Full `L2_rel` | Threshold | Status |
|---|---:|---:|---:|---|
| `eta` | `8.674e-17` | `6.867e-16` | `<= 1e-4` | PASS |
| `u` | `1.110e-16` | `9.047e-16` | `<= 1e-4` | PASS |
| `v` | `1.249e-16` | `4.774e-16` | `<= 1e-4` | PASS |
| `H` | `1.776e-15` | `1.518e-17` | `<= 1e-4` | PASS |
| `tracer` | `2.220e-16` | `6.575e-17` | `<= 1e-4` | PASS |

## Output Schedule & Integrity Verification

- NetCDF artifacts written on schedule (`output_interval=50`): `state_000000.nc`, `state_000050.nc`, `state_000100.nc` (all containing `eta`, `u`, `v`, `H`, `d`, and `tracer`).
- Parquet timeseries written: `timeseries.parquet` (`3 rows x 9 cols`: `time`, `step`, `kinetic_energy`, `potential_energy`, `total_energy`, `volume`, `max_elevation`, `min_elevation`, `max_velocity`), all finite and matching output steps `[0, 50, 100]` at times `[0.0, 25000.0, 50000.0]`.
- Adaptive tracer cadence matched Octave exactly (`tracer_iterations = 2` over 100 hydrodynamic steps).

## Overall

- Status: `PASS`
