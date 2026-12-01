#!/usr/bin/env python
"""Debug late-step MATLAB vs Python v residual and RHS terms.

Usage:
  /home/guillaume-riflet/git/shel/venv/bin/python devops/scripts/debug_late_step_v_terms.py \
    --matlab-dir docs/aibrain/calibration/IC-G/matlab \
    --python-dir docs/aibrain/calibration/IC-G/python \
    --python-config docs/aibrain/calibration/IC-G/python_config.yaml \
    --step 100 \
    --out-md docs/aibrain/calibration/IC-G/step100_v_terms_debug.md
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy.io
import xarray as xr
import yaml
from shel.model.forcings.surface import wind_stress_matlab
from shel.model.solvers.common.ministep import _advection_u, _advection_v
from shel.model.solvers.common.stencils import avg_x_t_to_u, avg_y_t_to_v
from shel.model.solvers.momentum.diffusion import viscous_tendency
from shel.model.solvers.momentum.friction import (
    apply_nonreversing_bottomstress_limiter,
    bottomstress_loglaw,
)
from shel.model.solvers.momentum.pressure import pressure_gradient
from shel.model.solvers.waterlevel.continuity import continuity_rhs


@dataclass
class Metrics:
    l_inf: float
    l2_rel: float
    bias: float


def _mat(path: Path) -> dict[str, np.ndarray]:
    raw = scipy.io.loadmat(path)
    out: dict[str, np.ndarray] = {}
    for k, v in raw.items():
        if k.startswith("__"):
            continue
        if isinstance(v, np.ndarray):
            out[k] = np.asarray(v, dtype=float)
    return out


def _py(path: Path) -> dict[str, np.ndarray]:
    with xr.open_dataset(path) as ds:
        return {
            "eta": np.asarray(ds["eta"].values, dtype=float),
            "u": np.asarray(ds["u"].values, dtype=float),
            "v": np.asarray(ds["v"].values, dtype=float),
            "H": np.asarray(ds["H"].values, dtype=float),
            "d": np.asarray(ds["d"].values, dtype=float),
        }


def _metrics(a: np.ndarray, b: np.ndarray) -> Metrics:
    diff = b - a
    diff_norm = float(np.linalg.norm(diff.ravel()))
    denom = max(float(np.linalg.norm(a.ravel())), float(np.linalg.norm(b.ravel())))
    if denom <= 1e-12:
        l2_rel = 0.0 if diff_norm <= 1e-12 else diff_norm
    else:
        l2_rel = float(diff_norm / denom)
    return Metrics(
        l_inf=float(np.max(np.abs(diff))),
        l2_rel=l2_rel,
        bias=float(np.mean(diff)),
    )


def _align(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, str]:
    candidates: list[tuple[str, np.ndarray]] = []
    if a.shape == b.shape:
        candidates.append(("native", a))
    if a.ndim == 2 and a.T.shape == b.shape:
        candidates.append(("transpose", a.T))
    if not candidates:
        return a, "none"
    best_label, best = candidates[0]
    best_l2 = _metrics(best, b).l2_rel
    for label, arr in candidates[1:]:
        l2 = _metrics(arr, b).l2_rel
        if l2 < best_l2:
            best_label, best, best_l2 = label, arr, l2
    return best, best_label


def _ring_mask(shape: tuple[int, int], ring: int) -> np.ndarray:
    ny, nx = shape
    mask = np.zeros(shape, dtype=bool)
    top = ring
    bot = ny - 1 - ring
    left = ring
    right = nx - 1 - ring
    if top > bot or left > right:
        return mask
    mask[top, left : right + 1] = True
    mask[bot, left : right + 1] = True
    mask[top : bot + 1, left] = True
    mask[top : bot + 1, right] = True
    return mask


def _rms(a: np.ndarray) -> float:
    return float(np.sqrt(np.mean(a * a)))


def _python_term_fields(py_prev: dict[str, np.ndarray], cfg: dict) -> dict[str, np.ndarray | float]:
    model = cfg.get("model", {})
    dt = float(model.get("timestep", 0.1))
    dt_eff = 2.0 * dt
    dx = float(cfg["grid"]["dx"])
    dy = float(cfg["grid"]["dy"])
    g = float(model.get("gravity", 9.81))
    nu = float(model.get("viscosity", 0.0))

    eta0, u0, v0, h0 = py_prev["eta"], py_prev["u"], py_prev["v"], py_prev["H"]
    d = py_prev["d"]

    rhs_eta = continuity_rhs(h0, u0, v0, dx, dy)
    eta1_pred = eta0 + dt_eff * rhs_eta
    h1_pred = eta1_pred + d

    pg_u, pg_v = pressure_gradient(eta0, h0, g, dx, dy)
    pg_u = np.where(np.isnan(pg_u), 0.0, pg_u)
    pg_v = np.where(np.isnan(pg_v), 0.0, pg_v)

    adv_u = _advection_u(u0, v0, h0, dx, dy)
    adv_v = _advection_v(u0, v0, h0, dx, dy)
    visc_u, visc_v = viscous_tendency(u0, v0, h0, nu, dx, dy)

    rhs_u = pg_u + adv_u + visc_u
    rhs_v = pg_v + adv_v + visc_v

    friction_mode = str(model.get("bottom_stress_scheme", "linear")).lower()
    fric_u = np.zeros_like(rhs_u)
    fric_v = np.zeros_like(rhs_v)
    if friction_mode == "loglaw":
        lb = float(model.get("bottom_roughness_length", model.get("lb", 0.01)))
        karman = float(model.get("karman_constant", model.get("karman", 0.4)))
        h_u = avg_x_t_to_u(h0)
        h_v = avg_y_t_to_v(h0)

        v_at_u = np.zeros_like(u0)
        v_at_u[:, 1:-1] = 0.25 * (v0[:-1, :-1] + v0[1:, :-1] + v0[:-1, 1:] + v0[1:, 1:])
        u_at_v = np.zeros_like(v0)
        u_at_v[1:-1, :] = 0.25 * (u0[:-1, :-1] + u0[:-1, 1:] + u0[1:, :-1] + u0[1:, 1:])

        stress_u = bottomstress_loglaw(u0, v_at_u, h_u, lb=lb, karman=karman)
        stress_v = bottomstress_loglaw(v0, u_at_v, h_v, lb=lb, karman=karman)

        mask_u = (h_u > 0.0).astype(float)
        mask_v = (h_v > 0.0).astype(float)

        rhs_u_after = apply_nonreversing_bottomstress_limiter(rhs_u, stress_u, mask_u)
        rhs_v_after = apply_nonreversing_bottomstress_limiter(rhs_v, stress_v, mask_v)
        fric_u = rhs_u_after - rhs_u
        fric_v = rhs_v_after - rhs_v
        rhs_u, rhs_v = rhs_u_after, rhs_v_after

    wind_u = np.zeros_like(rhs_u)
    wind_v = np.zeros_like(rhs_v)
    if str(model.get("wind_stress_scheme", "none")).lower() == "matlab":
        uwind = float(model.get("uwind", 0.0))
        vwind = float(model.get("vwind", 0.0))
        rho0 = float(model.get("rho0", 1000.0))
        rho_air = float(model.get("rho_air", 1.225))
        tau_u = wind_stress_matlab(uwind, vwind, rho0=rho0, rho_air=rho_air)
        tau_v = wind_stress_matlab(vwind, uwind, rho0=rho0, rho_air=rho_air)
        mask_u = (avg_x_t_to_u(h0) > 0.0).astype(float)
        mask_v = (avg_y_t_to_v(h0) > 0.0).astype(float)
        wind_u = mask_u * tau_u
        wind_v = mask_v * tau_v
        rhs_u = rhs_u + wind_u
        rhs_v = rhs_v + wind_v

    h0_u = avg_x_t_to_u(h0)
    h1_u = avg_x_t_to_u(h1_pred)
    h0_v = avg_y_t_to_v(h0)
    h1_v = avg_y_t_to_v(h1_pred)

    u1_pred = (u0 * h0_u + dt_eff * rhs_u) / np.where(np.abs(h1_u) < 1e-12, 1e-12, h1_u)
    v1_pred = (v0 * h0_v + dt_eff * rhs_v) / np.where(np.abs(h1_v) < 1e-12, 1e-12, h1_v)

    return {
        "rhs_eta": rhs_eta,
        "rhs_u_pg": pg_u,
        "rhs_u_adv": adv_u,
        "rhs_u_visc": visc_u,
        "rhs_u_fric": fric_u,
        "rhs_u_wind": wind_u,
        "rhs_u_total": rhs_u,
        "rhs_v_pg": pg_v,
        "rhs_v_adv": adv_v,
        "rhs_v_visc": visc_v,
        "rhs_v_fric": fric_v,
        "rhs_v_wind": wind_v,
        "rhs_v_total": rhs_v,
        "rhs_v_rms": _rms(rhs_v),
        "v1_pred_rms": _rms(v1_pred),
        "u1_pred_rms": _rms(u1_pred),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matlab-dir", type=Path, required=True)
    parser.add_argument("--python-dir", type=Path, required=True)
    parser.add_argument("--python-config", type=Path, required=True)
    parser.add_argument("--step", type=int, required=True)
    parser.add_argument("--prev-step", type=int, default=None)
    parser.add_argument("--python-prev-step", type=int, default=None)
    parser.add_argument("--out-md", type=Path, required=True)
    args = parser.parse_args()

    prev_step = (args.step - 1) if args.prev_step is None else int(args.prev_step)
    python_prev_step = (
        (args.step - 1) if args.python_prev_step is None else int(args.python_prev_step)
    )

    m_prev_path = args.matlab_dir / f"snapshot_{prev_step:06d}.mat"
    m_prev = _mat(m_prev_path) if m_prev_path.exists() else None
    m_curr = _mat(args.matlab_dir / f"snapshot_{args.step:06d}.mat")
    mt_curr = _mat(args.matlab_dir / f"terms_for_step_{args.step:06d}.mat")

    p_prev = _py(args.python_dir / f"state_{python_prev_step:06d}.nc")
    p_curr = _py(args.python_dir / f"state_{args.step:06d}.nc")

    cfg = yaml.safe_load(args.python_config.read_text(encoding="utf-8"))
    p_terms = _python_term_fields(p_prev, cfg)

    report: list[str] = [
        f"# Late-step v debug (step {args.step})",
        "",
        f"- MATLAB snapshots: `{args.matlab_dir}`",
        f"- Python snapshots: `{args.python_dir}`",
        f"- Python previous step for RHS reconstruction: `{python_prev_step}`",
        "",
    ]

    if m_prev is not None:
        report.extend([
            f"## Increment parity ({prev_step}->{args.step})",
            "",
        ])

        dm = np.asarray(m_curr["v"], dtype=float) - np.asarray(m_prev["v"], dtype=float)
        dp = np.asarray(p_curr["v"], dtype=float) - np.asarray(
            _py(args.python_dir / f"state_{prev_step:06d}.nc")["v"],
            dtype=float,
        )
        dm_aligned, align = _align(dm, dp)
        inc_m = _metrics(dm_aligned, dp)
        report.append(
            f"- `v increment` align={align} L_inf={inc_m.l_inf:.3e} L2_rel={inc_m.l2_rel:.3e} bias={inc_m.bias:.3e}"
        )
    else:
        report.extend([
            f"## Increment parity ({prev_step}->{args.step})",
            "",
            f"- skipped: missing MATLAB snapshot `{m_prev_path.name}`",
        ])

    report.extend([
        "",
        "## Absolute parity (v at step)",
        "",
    ])

    v_m = np.asarray(m_curr["v"], dtype=float)
    v_m_aligned, align_v = _align(v_m, p_curr["v"])
    full_m = _metrics(v_m_aligned, p_curr["v"])
    report.append(
        f"- `v absolute` align={align_v} L_inf={full_m.l_inf:.3e} L2_rel={full_m.l2_rel:.3e} bias={full_m.bias:.3e}"
    )

    report.extend(["", "## Ring localization (absolute v at step)", ""])
    for ring in range(0, 5):
        ring_mask = _ring_mask(p_curr["v"].shape, ring)
        if int(np.count_nonzero(ring_mask)) == 0:
            continue
        m_ring = v_m_aligned[ring_mask]
        p_ring = p_curr["v"][ring_mask]
        mm = _metrics(m_ring, p_ring)
        report.append(
            f"- `ring {ring}` count={int(np.count_nonzero(ring_mask))} L_inf={mm.l_inf:.3e} L2_rel={mm.l2_rel:.3e}"
        )

    report.extend(["", "## MATLAB vs Python RHS terms for step", ""])
    pairs = [
        ("rhs_v_pg", "rhs_v_pg"),
        ("rhs_v_adv", "rhs_v_adv"),
        ("rhs_v_visc", "rhs_v_visc"),
        ("rhs_v_fric", "rhs_v_fric"),
        ("rhs_v_wind", "rhs_v_wind"),
        ("rhs_v_total", "rhs_v_total"),
    ]

    ring1 = _ring_mask(p_curr["v"].shape, 1)
    for m_key, p_key in pairs:
        if m_key not in mt_curr or p_key not in p_terms:
            report.append(f"- `{m_key}`: missing on one side")
            continue
        m = np.asarray(mt_curr[m_key], dtype=float)
        p = np.asarray(p_terms[p_key], dtype=float)
        m_aligned_term, align_term = _align(m, p)
        if m_aligned_term.shape != p.shape:
            report.append(f"- `{m_key}`: shape mismatch matlab={m.shape} python={p.shape}")
            continue
        fm = _metrics(m_aligned_term, p)
        rm = _metrics(m_aligned_term[ring1], p[ring1])
        report.append(
            f"- `{m_key}` align={align_term} full(L_inf={fm.l_inf:.3e}, L2_rel={fm.l2_rel:.3e}) ring1(L_inf={rm.l_inf:.3e}, L2_rel={rm.l2_rel:.3e})"
        )

    report.extend([
        "",
        "## Python term RMS (from step-1 state)",
        "",
        f"- `rhs_v_rms`: {float(p_terms['rhs_v_rms']):.3e}",
        f"- `v1_pred_rms`: {float(p_terms['v1_pred_rms']):.3e}",
        f"- `u1_pred_rms`: {float(p_terms['u1_pred_rms']):.3e}",
        "",
    ])

    args.out_md.parent.mkdir(parents=True, exist_ok=True)
    args.out_md.write_text("\n".join(report), encoding="utf-8")
    print(args.out_md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
