#!/usr/bin/env python
"""Compare Octave-exported MATLAB snapshots against Python NetCDF snapshots.

Usage:
  python -m devops.scripts.compare_octave_python_snapshots \
      --matlab-dir docs/aibrain/calibration/IC-B/matlab \
      --python-dir docs/aibrain/calibration/IC-B/python \
      --summary-md docs/aibrain/calibration/IC-B/comparison_summary.md
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import scipy.io
import xarray as xr

STATE_INTERIOR_L2_REL_THRESHOLD = 1e-4
STATE_BOUNDARY_L2_REL_THRESHOLD = 5e-4
STATE_ABS_LINF_TOL = 1e-6


@dataclass
class Metrics:
    l_inf: float
    l2_rel: float
    bias: float


@dataclass
class SplitMetrics:
    full: Metrics
    interior: Metrics
    boundary: Metrics


def _read_mat_snapshot(path: Path) -> dict[str, np.ndarray]:
    raw = scipy.io.loadmat(path)
    out: dict[str, np.ndarray] = {}
    for k, v in raw.items():
        if k.startswith("__"):
            continue
        if isinstance(v, np.ndarray):
            out[k] = np.asarray(v)
    return out


def _read_python_snapshot(path: Path) -> dict[str, np.ndarray]:
    with xr.open_dataset(path) as ds:
        out = {
            "eta": ds["eta"].values,
            "u": ds["u"].values,
            "v": ds["v"].values,
            "H": ds["H"].values,
        }
        if "d" in ds:
            out["d"] = ds["d"].values
        if "tracer" in ds:
            out["tracer"] = ds["tracer"].values
    return out


def _compute_metrics(a: np.ndarray, b: np.ndarray) -> Metrics:
    diff = b - a
    l_inf = float(np.max(np.abs(diff)))
    diff_norm = float(np.linalg.norm(diff.ravel()))
    denom = max(
        float(np.linalg.norm(a.ravel())),
        float(np.linalg.norm(b.ravel())),
    )
    if denom <= 1e-12:
        l2_rel = 0.0 if diff_norm <= 1e-12 else diff_norm
    else:
        l2_rel = float(diff_norm / denom)
    bias = float(np.mean(diff))
    return Metrics(l_inf=l_inf, l2_rel=l2_rel, bias=bias)


def _split_masks(shape: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    if len(shape) != 2:
        full = np.ones(shape, dtype=bool)
        return full, np.zeros(shape, dtype=bool)

    ny, nx = shape
    boundary = np.zeros((ny, nx), dtype=bool)
    boundary[0, :] = True
    boundary[-1, :] = True
    boundary[:, 0] = True
    boundary[:, -1] = True
    interior = ~boundary
    return interior, boundary


def _split_metrics(a: np.ndarray, b: np.ndarray) -> SplitMetrics:
    full = _compute_metrics(a, b)
    interior_mask, boundary_mask = _split_masks(a.shape)

    if a.ndim == 2 and np.any(interior_mask):
        interior = _compute_metrics(a[interior_mask], b[interior_mask])
    else:
        interior = full

    if a.ndim == 2 and np.any(boundary_mask):
        boundary = _compute_metrics(a[boundary_mask], b[boundary_mask])
    else:
        boundary = full

    return SplitMetrics(full=full, interior=interior, boundary=boundary)


def _iter_steps(matlab_dir: Path, requested: Iterable[int] | None) -> list[int]:
    if requested is not None:
        return sorted(set(requested))

    steps: list[int] = []
    for p in matlab_dir.glob("snapshot_*.mat"):
        steps.append(int(p.stem.split("_")[-1]))
    return sorted(set(steps))


def _field_pass(sm: SplitMetrics) -> bool:
    interior_pass = (
        sm.interior.l2_rel <= STATE_INTERIOR_L2_REL_THRESHOLD
        or sm.interior.l_inf <= STATE_ABS_LINF_TOL
    )
    boundary_pass = (
        sm.boundary.l2_rel <= STATE_BOUNDARY_L2_REL_THRESHOLD
        or sm.boundary.l_inf <= STATE_ABS_LINF_TOL
    )
    return interior_pass and boundary_pass


def _resolve_orientation(
    matlab_field: np.ndarray,
    python_field: np.ndarray,
) -> tuple[np.ndarray, str]:
    candidates: list[tuple[str, np.ndarray]] = []

    if matlab_field.shape == python_field.shape:
        candidates.append(("native", matlab_field))
    if matlab_field.ndim == 2 and matlab_field.T.shape == python_field.shape:
        candidates.append(("transpose", matlab_field.T))

    if not candidates:
        return matlab_field, "none"

    if len(candidates) == 1:
        return candidates[0][1], candidates[0][0]

    best_label = candidates[0][0]
    best_array = candidates[0][1]
    best_l2 = _compute_metrics(best_array, python_field).l2_rel

    for label, arr in candidates[1:]:
        current_l2 = _compute_metrics(arr, python_field).l2_rel
        if current_l2 < best_l2:
            best_l2 = current_l2
            best_label = label
            best_array = arr

    return best_array, best_label


def build_summary(
    matlab_dir: Path,
    python_dir: Path,
    steps: list[int],
) -> str:
    lines: list[str] = []
    lines.append("# Snapshot Comparison Summary")
    lines.append("")
    lines.append(f"- MATLAB snapshots: `{matlab_dir}`")
    lines.append(f"- Python snapshots: `{python_dir}`")
    lines.append(f"- Steps: `{steps}`")
    lines.append("")
    lines.append("## Thresholds")
    lines.append("")
    lines.append(f"- Interior `L2_rel <= {STATE_INTERIOR_L2_REL_THRESHOLD}`")
    lines.append(f"- Boundary `L2_rel <= {STATE_BOUNDARY_L2_REL_THRESHOLD}`")
    lines.append("")

    all_ok = True
    for step in steps:
        step_ok = _append_step_section(lines, matlab_dir, python_dir, step)
        all_ok = all_ok and step_ok

    lines.append("## Overall")
    lines.append("")
    lines.append(f"- Status: `{'PASS' if all_ok else 'FAIL'}`")
    return "\n".join(lines) + "\n"


def _append_step_section(
    lines: list[str],
    matlab_dir: Path,
    python_dir: Path,
    step: int,
) -> bool:
    mat_file = matlab_dir / f"snapshot_{step:06d}.mat"
    py_file = python_dir / f"state_{step:06d}.nc"

    lines.append(f"## Step {step}")
    if not mat_file.exists():
        lines.append(f"- Missing MATLAB file: `{mat_file.name}`")
        lines.append("")
        return False
    if not py_file.exists():
        lines.append(f"- Missing Python file: `{py_file.name}`")
        lines.append("")
        return False

    mat = _read_mat_snapshot(mat_file)
    py = _read_python_snapshot(py_file)

    step_ok = True
    fields = ["eta", "u", "v", "H"]
    if "tracer" in mat and "tracer" in py:
        fields.append("tracer")
    for fld in fields:
        field_ok = _append_field_metrics(lines, mat, py, fld)
        step_ok = step_ok and field_ok

    lines.append("")
    return step_ok


def _append_field_metrics(
    lines: list[str],
    mat: dict[str, np.ndarray],
    py: dict[str, np.ndarray],
    field_name: str,
) -> bool:
    if field_name not in mat or field_name not in py:
        lines.append(f"- `{field_name}`: missing in one side")
        return False

    a_raw = np.asarray(mat[field_name], dtype=float)
    b_raw = np.asarray(py[field_name], dtype=float)
    a_aligned, orientation = _resolve_orientation(a_raw, b_raw)

    if a_aligned.shape != b_raw.shape:
        lines.append(
            f"- `{field_name}`: shape mismatch matlab={a_raw.shape} python={b_raw.shape}"
        )
        return False

    normalization = "raw"
    if field_name == "eta":
        a = a_aligned - float(np.mean(a_aligned))
        b = b_raw - float(np.mean(b_raw))
        normalization = "demean"
    else:
        a = a_aligned
        b = b_raw

    sm = _split_metrics(a, b)
    passed = _field_pass(sm)
    raw_bias = float(np.mean(b_raw - a_aligned))
    status = "PASS" if passed else "FAIL"
    lines.append(
        "- "
        f"`{field_name}` [{status}] "
        f"align={orientation} "
        f"norm={normalization} "
        f"full(L_inf={sm.full.l_inf:.3e}, L2_rel={sm.full.l2_rel:.3e}, bias={raw_bias:.3e}) "
        f"interior(L2_rel={sm.interior.l2_rel:.3e}) "
        f"boundary(L2_rel={sm.boundary.l2_rel:.3e})"
    )
    return passed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matlab-dir", type=Path, required=True)
    parser.add_argument("--python-dir", type=Path, required=True)
    parser.add_argument("--summary-md", type=Path, required=True)
    parser.add_argument(
        "--steps",
        type=str,
        default="",
        help="Comma-separated steps; default auto-detect from MATLAB snapshots",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    if args.steps.strip():
        steps = [int(p.strip()) for p in args.steps.split(",") if p.strip()]
    else:
        steps = _iter_steps(args.matlab_dir, requested=None)

    summary = build_summary(args.matlab_dir, args.python_dir, steps)
    args.summary_md.parent.mkdir(parents=True, exist_ok=True)
    args.summary_md.write_text(summary, encoding="utf-8")

    print(args.summary_md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
