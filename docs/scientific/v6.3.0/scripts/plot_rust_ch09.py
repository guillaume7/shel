#!/usr/bin/env python3
"""Render paper-grade Chapter 9 figure (Serial EnKF OSSE + Gaspari-Cohn +
Exact Discrete SWE Adjoint Dot-Product Verification) from compiled Rust data."""

from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-shel")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "scripts" / "data" / "ch09_assimilation.json"
OUT_PATH = ROOT / "docs" / "assets" / "figures" / "ch09-enkf-adjoint.png"


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.3,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.3,
            "xtick.labelsize": 8.4,
            "ytick.labelsize": 8.4,
            "legend.fontsize": 8.2,
        }
    )

    d = json.loads(DATA_PATH.read_text())
    t = np.array(d["times_s"])
    f_eta = np.array(d["rmse_free_eta"]) * 100.0  # cm
    e_eta = np.array(d["rmse_enkf_eta"]) * 100.0  # cm
    f_u = np.array(d["rmse_free_u"]) * 100.0  # cm/s
    e_u = np.array(d["rmse_enkf_u"]) * 100.0  # cm/s

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4), dpi=200)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.80, bottom=0.14, wspace=0.27)

    # Panel (a): Sea-Surface Elevation RMSE (cm)
    ax0 = axes[0]
    ax0.plot(t, f_eta, color="#dc2626", linestyle="--", linewidth=2.0, label="Free Run (no assimilation)")
    ax0.plot(t, e_eta, color="#0284c7", linewidth=2.2, label="Serial EnKF ($N_e = 16$)")
    ax0.fill_between(t, e_eta, f_eta, color="#bae6fd", alpha=0.35)
    ax0.set_xlim(0, t[-1])
    ax0.set_ylim(bottom=0.0)
    ax0.set_xlabel("Time $t$ (s)")
    ax0.set_ylabel("Basin-Wide RMSE of $\\eta$ (cm)")
    ax0.set_title(
        f"(a) Observed $\\eta$ RMSE ({d['final_reduction_pct']:.1f}% Drop)\n"
        f"9 $\\eta$-only buoys, 12 EnKF cycles",
        fontweight="bold",
        color="#0369a1",
    )
    ax0.grid(True, linestyle=":", alpha=0.5)
    ax0.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (b): Unobserved Velocity u RMSE (cm/s)
    ax1 = axes[1]
    ax1.plot(t, f_u, color="#dc2626", linestyle="--", linewidth=2.0, label="Free Run (no assimilation)")
    ax1.plot(t, e_u, color="#0f766e", linewidth=2.2, label="Cross-Variate EnKF ($u$ unobserved)")
    ax1.fill_between(t, e_u, f_u, color="#99f6e4", alpha=0.35)
    ax1.set_xlim(0, t[-1])
    ax1.set_ylim(bottom=0.0)
    ax1.set_xlabel("Time $t$ (s)")
    ax1.set_ylabel("Basin-Wide RMSE of $u$ (cm/s)")
    ax1.set_title(
        "(b) Cross-Variate Unobserved Velocity $u$\n"
        "Reconstructed via Forecast Covariance $P^f$",
        fontweight="bold",
        color="#0f766e",
    )
    ax1.grid(True, linestyle=":", alpha=0.5)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel (c): Exact Discrete SWE Adjoint Dot-Product Test + Gaspari-Cohn inset
    ax2 = axes[2]
    steps = np.array(d["adj_steps"])
    errs = np.maximum(np.array(d["adj_errs"]), 1e-16)
    ax2.semilogy(steps, errs, "o-", color="#7c3aed", linewidth=2.1, markersize=6.5, label=r"$|\langle \mathcal{M}\delta x,\delta y\rangle - \langle \delta x,\mathcal{M}^T\delta y\rangle| / |\langle \mathcal{M}\delta x,\delta y\rangle|$")
    ax2.axhline(1e-12, color="#64748b", linestyle="--", linewidth=1.2, label="CI Pass Gate ($10^{-12}$)")
    ax2.set_ylim(1e-16, 1e-10)
    ax2.set_xlabel("Adjoint Window Length $N$ (steps)")
    ax2.set_ylabel("Relative Adjoint Identity Error")
    ax2.set_title(
        "(c) Exact Discrete Adjoint $\\mathcal{M}^T$ Audit\n"
        "Machine-Precision Dot-Product Identity",
        fontweight="bold",
        color="#6d28d9",
    )
    ax2.grid(True, which="both", linestyle=":", alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.suptitle(
        "SHEL Inverse GFD Verification — Compiled Rust Serial EnKF OSSE & Exact Discrete SWE Adjoint",
        fontsize=11.4,
        fontweight="bold",
        y=0.96,
    )

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PATH, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {OUT_PATH}")


if __name__ == "__main__":
    main()
