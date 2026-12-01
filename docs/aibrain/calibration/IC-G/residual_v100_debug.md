# IC-G residual debug (v at step 100)

Date: 2026-02-22

## Summary

- Overall `v` mismatch at step 100 remains slightly above threshold.
- Boundary row (`ring 0`) mismatch is exactly zero.
- Residual is concentrated in near-boundary interior rings (`ring 1`, `ring 2`, ...), with monotonic decay away from boundaries.

## Metrics (MATLAB snapshot_000100 vs Python state_000100)

- `global_l2_rel`: `5.926571069151433e-04`
- `global_max_abs`: `3.7926239841699848e-06`

Per-ring metrics (`ring r` = points with min distance `r` to domain edge):

- `ring 0`: `n=104`, `l2_rel=0.0`, `max_abs=0.0`
- `ring 1`: `n=104`, `l2_rel=8.419920776013994e-03`, `max_abs=3.7926239841699848e-06`
- `ring 2`: `n=158`, `l2_rel=5.562662286030637e-03`, `max_abs=3.2482957747602646e-06`
- `ring 3`: `n=150`, `l2_rel=4.089823840549778e-03`, `max_abs=2.8971304611498004e-06`
- `ring 4`: `n=142`, `l2_rel=3.473915645761992e-03`, `max_abs=2.607234068374855e-06`
- `ring 5`: `n=134`, `l2_rel=3.207109769922042e-03`, `max_abs=2.3343401278255304e-06`
- `ring 6`: `n=126`, `l2_rel=2.8065839521794977e-03`, `max_abs=2.2890853333895156e-06`
- `ring 7`: `n=118`, `l2_rel=2.238980081776186e-03`, `max_abs=2.2476232168002765e-06`

## Interpretation

- The dominant residual is **not** a boundary-face enforcement failure.
- It is a near-boundary interior evolution mismatch, consistent with a subtle operator-level difference that accumulates over many steps.
- Together with prior `99->100` increment checks, this suggests inherited drift rather than a single-step boundary overwrite defect.
