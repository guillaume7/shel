#!/usr/bin/env python3
"""
Paper-grade matplotlib figure renderer for SHEL v6.3.0 Chapter 6 (Mode 4: 3D Baroclinic Ocean).
Reads EXCLUSIVELY genuine compiled Rust ShelEngine outputs from `output/docs-sim-data/ch06_*.json`.
"""
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-shel")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = ROOT / "output" / "docs-sim-data"
FIG_DIR = Path(__file__).resolve().parents[1] / "docs" / "assets" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def plot_lock_exchange():
    d = json.loads((DATA_DIR / "ch06_lock_exchange_nh.json").read_text())
    nx, nz = int(d["nx"]), int(d["nz"])
    dx = float(d["dx"])
    t_s = float(d["time_s"])
    div_linf = float(d["nh_div_linf"])
    z_mid = np.asarray(d["z_mid_m"], dtype=np.float64)
    x = (np.arange(nx) + 0.5) * dx
    XX, ZZ = np.meshgrid(x, z_mid)

    T = np.asarray(d["temp_xz"], dtype=np.float64).reshape((nz, nx))
    U = np.asarray(d["u_xz"], dtype=np.float64).reshape((nz, nx))
    W = np.asarray(d["w_xz"], dtype=np.float64).reshape((nz, nx))

    fig, ax = plt.subplots(figsize=(12.2, 4.1), dpi=200, facecolor="#ffffff")
    im = ax.pcolormesh(XX, ZZ, T, cmap="RdYlBu_r", vmin=10.0, vmax=26.0, shading="auto")
    ax.contour(XX, ZZ, T, levels=[14.0, 18.0, 22.0], colors="#0f172a", linewidths=0.75, alpha=0.65)
    sx, sz = 7, 4
    ax.quiver(XX[::sz, ::sx], ZZ[::sz, ::sx], U[::sz, ::sx], W[::sz, ::sx],
              color="#0f172a", scale=12, width=0.0022, alpha=0.75)
    ax.set_xlim(0, nx * dx)
    ax.set_ylim(-float(d["depth"]), 0)
    ax.set_xlabel("Tank Distance $x$ [m]", fontsize=9.8, fontweight="bold")
    ax.set_ylabel("Depth $z$ [m]", fontsize=9.8, fontweight="bold")
    ax.set_title(
        f"SHEL Mode 4 (Rust Non-Hydrostatic Line-PCG, U5/MP5, $180\\times 56$) — Lock-Exchange Kelvin–Helmholtz Billows ($t = {t_s:.1f}$ s, $\\|\\nabla\\cdot\\mathbf{{u}}\\|_\\infty = {div_linf:.1e}$ s$^{{-1}}$)",
        fontsize=10.2, fontweight="bold", pad=8,
    )
    cb = fig.colorbar(im, ax=ax, pad=0.015, shrink=0.92)
    cb.set_label("Temperature $T$ [°C]", fontsize=9.2, fontweight="bold")

    fig.savefig(FIG_DIR / "ch06-lock-exchange-nh.png", bbox_inches="tight", dpi=200)
    plt.close(fig)
    print(f"[Rust Ch06 Lock-Exchange] T in [{T.min():.2f}, {T.max():.2f}] °C, max|w|={np.max(np.abs(W)):.3f} m/s")


def plot_verzicco():
    d = json.loads((DATA_DIR / "ch06_verzicco_vortex.json").read_text())
    nx, ny, nz = int(d["nx"]), int(d["ny"]), int(d["nz"])
    dx = float(d["dx"])
    t_hr = float(d["time_hr"])
    z_mid = np.asarray(d["z_mid_m"], dtype=np.float64)

    x_km = ((np.arange(nx) + 0.5) * dx) / 1e3
    y_km = ((np.arange(ny) + 0.5) * dx) / 1e3
    XX, YY = np.meshgrid(x_km, y_km)
    XXz, ZZz = np.meshgrid(x_km, z_mid)

    Ts = np.asarray(d["temp_surf"], dtype=np.float64).reshape((ny, nx))
    Us = np.asarray(d["u_surf"], dtype=np.float64).reshape((ny, nx))
    Vs = np.asarray(d["v_surf"], dtype=np.float64).reshape((ny, nx))
    Txz = np.asarray(d["temp_xz"], dtype=np.float64).reshape((nz, nx))

    vmin, vmax = float(Txz.min()), float(Ts.max())
    fig = plt.figure(figsize=(12.2, 4.9), dpi=200, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.15], wspace=0.22)

    ax1 = fig.add_subplot(gs[0, 0])
    im1 = ax1.pcolormesh(XX, YY, Ts, cmap="turbo", vmin=vmin, vmax=vmax, shading="auto")
    ax1.contour(XX, YY, Ts, levels=7, colors="#0f172a", linewidths=0.7, alpha=0.6)
    sq = 2
    ax1.quiver(XX[::sq, ::sq], YY[::sq, ::sq], Us[::sq, ::sq], Vs[::sq, ::sq],
               color="#ffffff", scale=3.2, width=0.0032, alpha=0.88)
    ax1.axhline(y_km[ny // 2], color="#ffffff", lw=1.2, ls="--")
    ax1.set_aspect("equal", "box")
    ax1.set_xlabel("$x$ East [km]", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("$y$ North [km]", fontsize=9.5, fontweight="bold")
    ax1.set_title(f"(a) Surface $T$ & Anticyclonic Velocity ($t = {t_hr:.2f}$ hr)", fontsize=10.2, fontweight="bold", pad=8)

    ax2 = fig.add_subplot(gs[0, 1])
    im2 = ax2.pcolormesh(XXz, ZZz, Txz, cmap="turbo", vmin=vmin, vmax=vmax, shading="auto")
    ax2.contour(XXz, ZZz, Txz, levels=8, colors="#0f172a", linewidths=0.75, alpha=0.65)
    ax2.set_xlabel("$x$ East [km] (Center Transect $y = L_y/2$)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Depth $z$ [m]", fontsize=9.5, fontweight="bold")
    ax2.set_title("(b) Vertical $(x, z)$ Buoyant Lens Collapse", fontsize=10.2, fontweight="bold", pad=8)
    cb = fig.colorbar(im2, ax=ax2, pad=0.02, shrink=0.9)
    cb.set_label("Temperature $T$ [°C]", fontsize=9.2, fontweight="bold")

    fig.suptitle("SHEL Mode 4 (Rust 3d_baroclinic, Track 4 Cor4 + U5/MP5 + Cubic-Spline PG) — Verzicco et al. (1997) Vortex",
                 fontsize=11.0, fontweight="bold", y=1.01, color="#0f172a")
    fig.savefig(FIG_DIR / "ch06-verzicco-vortex-3d.png", bbox_inches="tight", dpi=200)
    plt.close(fig)
    print(f"[Rust Ch06 Verzicco] T_surf in [{Ts.min():.2f}, {Ts.max():.2f}] °C, max|u_surf|={np.max(np.hypot(Us, Vs)):.3f} m/s")


if __name__ == "__main__":
    plot_lock_exchange()
    plot_verzicco()
