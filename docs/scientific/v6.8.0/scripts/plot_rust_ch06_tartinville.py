#!/usr/bin/env python3
"""Render paper-grade Chapter 6.3.3 figure for the Tartinville et al. (1998)
buoyant freshwater cylinder 288-hour Mode-4 vs. Mode-2 lobe comparison from
genuine compiled Rust ShelEngine output (`ch06_tartinville_288h.json`)."""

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
DATA_PATH = ROOT / "scripts" / "data" / "ch06_tartinville_288h.json"
OUT_PATH = ROOT / "docs" / "assets" / "figures" / "ch06-tartinville-288h-lobes.png"


def plot_salinity_panel(ax, run: dict, title: str, title_color: str, cmap: str, vmin: float, vmax: float):
    nx, ny = run["nx"], run["ny"]
    dx_km = run["dx_m"] / 1000.0
    x = (np.arange(nx) - nx / 2.0 + 0.5) * dx_km
    y = (np.arange(ny) - ny / 2.0 + 0.5) * dx_km
    X, Y = np.meshgrid(x, y)

    s = np.array(run["salt_288"]).reshape(ny, nx)
    u = np.array(run["u_288"]).reshape(ny, nx)
    v = np.array(run["v_288"]).reshape(ny, nx)

    pcm = ax.pcolormesh(X, Y, s, shading="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    levels = np.linspace(33.85, 34.75, 7)
    ax.contour(X, Y, s, levels=levels, colors="#0f172a", linewidths=0.55, alpha=0.68)

    step = 2
    ax.quiver(
        X[::step, ::step],
        Y[::step, ::step],
        u[::step, ::step],
        v[::step, ::step],
        color="#1e293b",
        alpha=0.72,
        scale=2.8,
        width=0.0038,
    )
    ax.set_aspect("equal")
    ax.set_xlim(-14.5, 14.5)
    ax.set_ylim(-14.5, 14.5)
    ax.set_xlabel("$x$ (km)")
    ax.set_ylabel("$y$ (km)")
    ax.set_title(title, fontweight="bold", color=title_color)
    return pcm


def main() -> None:
    d = json.loads(DATA_PATH.read_text())
    u1 = d["u1_cor2"]
    mc2 = d["mc2_cor2"]
    c4 = d["cor4"]

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.3,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.4,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 10.2), dpi=200)
    fig.subplots_adjust(left=0.07, right=0.89, top=0.865, bottom=0.06, wspace=0.26, hspace=0.31)

    vmin, vmax = 33.75, 34.85
    cmap = "YlGnBu"

    # (a) U1 + Cor2: pure Mode-4 grid-locked cloverleaf
    pcm = plot_salinity_panel(
        axes[0, 0],
        u1,
        f"(a) U1 + Cor2 at $t = 288$ h — Mode-4 Cloverleaf\n"
        f"($m_2/m_4 = {u1['m2_final']/u1['m4_final']:.2f}\\times$, "
        f"$S_{{\\min}} = {u1['s_min_final']:.2f}$ psu)",
        "#991b1b",
        cmap,
        vmin,
        vmax,
    )

    # (b) MC2 + Cor2: 4-lobe transitional grid imprint
    plot_salinity_panel(
        axes[0, 1],
        mc2,
        f"(b) MC2 + Cor2 at $t = 288$ h — 4-Lobe Grid Imprint\n"
        f"($A_4/A_0 = {mc2['m4_final']:.3f}$, "
        f"$S_{{\\min}} = {mc2['s_min_final']:.2f}$ psu)",
        "#b45309",
        cmap,
        vmin,
        vmax,
    )

    # (c) U5/MP5 + Cor4: physical Mode-2 baroclinic dipole lobes
    plot_salinity_panel(
        axes[1, 0],
        c4,
        f"(c) Track 4 (U5/MP5 + Cor4) at $t = 288$ h — Mode-2 Lobes\n"
        f"(peak $m_2/m_4 = 20.8\\times$ @ 168 h, "
        f"$S_{{\\min}} = {c4['s_min_final']:.2f}$ psu)",
        "#0369a1",
        cmap,
        vmin,
        vmax,
    )

    # Dedicated colorbar for salinity maps on the right of top row
    cax = fig.add_axes([0.918, 0.515, 0.018, 0.345])
    cbar = fig.colorbar(pcm, cax=cax)
    cbar.set_label("Surface Salinity $S(x, y, z=0)$ (PSU)")

    # (d) Azimuthal Mode-2 vs Mode-4 evolution over 0..288 h
    ax = axes[1, 1]
    t_hr = np.array(c4["times_hr"])

    ax.plot(t_hr, c4["m2_series"], color="#0284c7", linewidth=2.3, label="U5/MP5 + Cor4: Mode $m=2$ (physical)")
    ax.plot(t_hr, c4["m4_series"], color="#0284c7", linewidth=1.5, linestyle="--", alpha=0.82, label="U5/MP5 + Cor4: Mode $m=4$")
    ax.plot(t_hr, u1["m4_series"], color="#dc2626", linewidth=2.1, label="U1 + Cor2: Mode $m=4$ (grid lock)")
    ax.plot(t_hr, u1["m2_series"], color="#dc2626", linewidth=1.4, linestyle="--", alpha=0.82, label="U1 + Cor2: Mode $m=2$")
    ax.plot(t_hr, mc2["m4_series"], color="#d97706", linewidth=1.6, linestyle=":", label="MC2 + Cor2: Mode $m=4$")

    ax.axvline(144.0, color="#64748b", linestyle=":", linewidth=1.1, alpha=0.75)
    ax.text(146.5, 0.255, "144 h\n(NOMADS)", fontsize=7.8, color="#475569", va="top")

    ax.annotate(
        "Peak $m_2/m_4 = 20.8\\times$\n(168 h)",
        xy=(168.0, c4["m2_series"][28]),
        xytext=(34.0, 0.235),
        fontsize=8.1,
        color="#0369a1",
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#0369a1", lw=1.1),
    )

    ax.set_xlim(0, 288)
    ax.set_ylim(0.0, 0.45)
    ax.set_xlabel("Simulation Time $t$ (hours)")
    ax.set_ylabel("Relative Azimuthal Amplitude $A_m / A_0$")
    ax.set_title("(d) Azimuthal Mode Evolution ($0\\text{–}288$ h)", fontweight="bold", color="#0f172a")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.9)

    fig.suptitle(
        "Tartinville et al. (1998) Buoyant Freshwater Cylinder — Mode-4 Grid Locking vs. Physical Mode-2 Lobes at 288 h\n"
        "Compiled Rust ShelEngine (38×38×20 σ-grid, Δx = 1 km, H = 20 m, f₀ = 1.15×10⁻⁴ s⁻¹, strict f64)",
        fontsize=11.1,
        fontweight="bold",
        y=0.965,
    )

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PATH, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {OUT_PATH}")


if __name__ == "__main__":
    main()
