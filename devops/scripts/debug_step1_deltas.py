#!/usr/bin/env python
"""Debug first-step (0->1) MATLAB vs Python deltas and Python RHS term balance.

Usage:
  python devops/scripts/debug_step1_deltas.py \
    --matlab-dir docs/aibrain/calibration/IC-B/matlab \
    --python-dir docs/aibrain/calibration/IC-B/python \
    --python-config docs/aibrain/calibration/IC-B/python_config.yaml \
    --out-md docs/aibrain/calibration/IC-B/step1_delta_debug.md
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


@dataclass
class Split:
    full: Metrics
    interior: Metrics
    boundary: Metrics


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


def _split_masks(shape: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    ny, nx = shape
    boundary = np.zeros((ny, nx), dtype=bool)
    boundary[0, :] = True
    boundary[-1, :] = True
    boundary[:, 0] = True
    boundary[:, -1] = True
    return ~boundary, boundary


def _split(a: np.ndarray, b: np.ndarray) -> Split:
    full = _metrics(a, b)
    if a.ndim != 2:
        return Split(full=full, interior=full, boundary=full)
    interior, boundary = _split_masks(a.shape)
    return Split(
        full=full,
        interior=_metrics(a[interior], b[interior]),
        boundary=_metrics(a[boundary], b[boundary]),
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


def _rms(a: np.ndarray) -> float:
    return float(np.sqrt(np.mean(a * a)))


def _python_term_fields(py0: dict[str, np.ndarray], py1: dict[str, np.ndarray], cfg: dict) -> dict[str, np.ndarray | float]:
    model = cfg.get("model", {})
    dt = float(model.get("timestep", 0.1))
    dt_eff = 2.0 * dt
    dx = float(cfg["grid"]["dx"])
    dy = float(cfg["grid"]["dy"])
    g = float(model.get("gravity", 9.81))
    nu = float(model.get("viscosity", 0.0))

    eta0, u0, v0, h0 = py0["eta"], py0["u"], py0["v"], py0["H"]
    d = py0["d"]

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
        "rhs_u_adv": adv_u,
        "rhs_v_adv": adv_v,
        "rhs_u_pg": pg_u,
        "rhs_v_pg": pg_v,
        "rhs_u_visc": visc_u,
        "rhs_v_visc": visc_v,
        "rhs_u_fric": fric_u,
        "rhs_v_fric": fric_v,
        "rhs_u_wind": wind_u,
        "rhs_v_wind": wind_v,
        "rhs_u_total": rhs_u,
        "rhs_v_total": rhs_v,
        "rhs_eta_rms": _rms(rhs_eta),
        "pg_u_rms": _rms(pg_u),
        "adv_u_rms": _rms(adv_u),
        "visc_u_rms": _rms(visc_u),
        "fric_u_rms": _rms(fric_u),
        "wind_u_rms": _rms(wind_u),
        "rhs_u_rms": _rms(rhs_u),
        "pg_v_rms": _rms(pg_v),
        "adv_v_rms": _rms(adv_v),
        "visc_v_rms": _rms(visc_v),
        "fric_v_rms": _rms(fric_v),
        "wind_v_rms": _rms(wind_v),
        "rhs_v_rms": _rms(rhs_v),
        "u1_pred_vs_actual_l2": _metrics(u1_pred, py1["u"]).l2_rel,
        "v1_pred_vs_actual_l2": _metrics(v1_pred, py1["v"]).l2_rel,
        "eta1_pred_vs_actual_l2": _metrics(eta1_pred, py1["eta"]).l2_rel,
    }


def _append_term_comparison(report: list[str], matlab_terms: dict[str, np.ndarray], python_terms: dict[str, np.ndarray | float]) -> None:
    report.extend(["", "## MATLAB vs Python RHS terms at step 1", ""])

    pairs = [
        ("rhs_eta", "rhs_eta"),
        ("rhs_u_pg", "rhs_u_pg"),
        ("rhs_u_adv", "rhs_u_adv"),
        ("rhs_u_visc", "rhs_u_visc"),
        ("rhs_u_fric", "rhs_u_fric"),
        ("rhs_u_wind", "rhs_u_wind"),
        ("rhs_u_total", "rhs_u_total"),
        ("rhs_v_pg", "rhs_v_pg"),
        ("rhs_v_adv", "rhs_v_adv"),
        ("rhs_v_visc", "rhs_v_visc"),
        ("rhs_v_fric", "rhs_v_fric"),
        ("rhs_v_wind", "rhs_v_wind"),
        ("rhs_v_total", "rhs_v_total"),
    ]

    for m_key, p_key in pairs:
        if m_key not in matlab_terms or p_key not in python_terms:
            report.append(f"- `{m_key}`: missing on one side")
            continue

        m = np.asarray(matlab_terms[m_key], dtype=float)
        p = np.asarray(python_terms[p_key], dtype=float)
        m_aligned, align = _align(m, p)
        if m_aligned.shape != p.shape:
            report.append(f"- `{m_key}`: shape mismatch matlab={m.shape} python={p.shape}")
            continue
        s = _split(m_aligned, p)
        report.append(
            f"- `{m_key}` align={align} full(L_inf={s.full.l_inf:.3e}, L2_rel={s.full.l2_rel:.3e}, bias={s.full.bias:.3e}) "
            f"interior(L2_rel={s.interior.l2_rel:.3e}) boundary(L2_rel={s.boundary.l2_rel:.3e})"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matlab-dir", type=Path, required=True)
    parser.add_argument("--python-dir", type=Path, required=True)
    parser.add_argument("--python-config", type=Path, required=True)
    parser.add_argument("--out-md", type=Path, required=True)
    args = parser.parse_args()

    m0 = _mat(args.matlab_dir / "snapshot_000000.mat")
    m1 = _mat(args.matlab_dir / "snapshot_000001.mat")
    mt1 = _mat(args.matlab_dir / "terms_for_step_000001.mat")
    p0 = _py(args.python_dir / "state_000000.nc")
    p1 = _py(args.python_dir / "state_000001.nc")

    fields = ["eta", "u", "v"]
    report: list[str] = ["# Step-1 Delta Debug", "", "## MATLAB vs Python delta parity (0->1)", ""]

    for fld in fields:
        dm = np.asarray(m1[fld], dtype=float) - np.asarray(m0[fld], dtype=float)
        dp = np.asarray(p1[fld], dtype=float) - np.asarray(p0[fld], dtype=float)
        dm_aligned, align = _align(dm, dp)

        if fld == "eta":
            dm_use = dm_aligned - float(np.mean(dm_aligned))
            dp_use = dp - float(np.mean(dp))
            norm = "demean"
        else:
            dm_use, dp_use = dm_aligned, dp
            norm = "raw"

        s = _split(dm_use, dp_use)
        report.append(
            f"- `{fld}` align={align} norm={norm} "
            f"full(L_inf={s.full.l_inf:.3e}, L2_rel={s.full.l2_rel:.3e}, bias={s.full.bias:.3e}) "
            f"interior(L2_rel={s.interior.l2_rel:.3e}) boundary(L2_rel={s.boundary.l2_rel:.3e})"
        )

    cfg = yaml.safe_load(args.python_config.read_text(encoding="utf-8"))
    terms = _python_term_fields(p0, p1, cfg)

    _append_term_comparison(report, mt1, terms)

    report.extend([
        "",
        "## Python RHS term RMS at step 0",
        "",
        f"- `rhs_eta_rms`: {terms['rhs_eta_rms']:.3e}",
        f"- `U terms`: PG={terms['pg_u_rms']:.3e}, Adv={terms['adv_u_rms']:.3e}, Visc={terms['visc_u_rms']:.3e}, Fric={terms['fric_u_rms']:.3e}, Wind={terms['wind_u_rms']:.3e}, Total={terms['rhs_u_rms']:.3e}",
        f"- `V terms`: PG={terms['pg_v_rms']:.3e}, Adv={terms['adv_v_rms']:.3e}, Visc={terms['visc_v_rms']:.3e}, Fric={terms['fric_v_rms']:.3e}, Wind={terms['wind_v_rms']:.3e}, Total={terms['rhs_v_rms']:.3e}",
        "",
        "## Python internal consistency check (predicted step1 vs actual step1)",
        "",
        f"- `eta_pred_l2_rel`: {terms['eta1_pred_vs_actual_l2']:.3e}",
        f"- `u_pred_l2_rel`: {terms['u1_pred_vs_actual_l2']:.3e}",
        f"- `v_pred_l2_rel`: {terms['v1_pred_vs_actual_l2']:.3e}",
        "",
    ])

    args.out_md.parent.mkdir(parents=True, exist_ok=True)
    args.out_md.write_text("\n".join(report), encoding="utf-8")
    print(args.out_md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
