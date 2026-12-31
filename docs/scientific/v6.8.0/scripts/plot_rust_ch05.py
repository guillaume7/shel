#!/usr/bin/env python3
"""
Paper-grade matplotlib figure renderer for SHEL v6.3.0 Chapter 5 (Mode 3: 2.5D Multi-Isopycnal).
Reads EXCLUSIVELY genuine compiled Rust ShelEngine outputs from `output/docs-sim-data/ch05_*.json`.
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


def plot_baroclinic_shear():
    d = json.loads((DATA_DIR / "ch05_baroclinic_shear.json").read_text())
    nx, ny = int(d["nx"]), int(d["ny"])
    dx, dy = float(d["dx"]), float(d["dy"])
    t_hr = float(d["time_hr"])

    x_km = ((np.arange(nx) + 0.5) * dx) / 1e3
    y_km = ((np.arange(ny) + 0.5) * dy) / 1e3
    XX, YY = np.meshgrid(x_km, y_km)

    eta2 = np.asarray(d["eta2"], dtype=np.float64).reshape((ny, nx))
    shear = np.asarray(d["shear"], dtype=np.float64).reshape((ny, nx))
    u1 = np.asarray(d["u1_c"], dtype=np.float64).reshape((ny, nx))
    v1 = np.asarray(d["v1_c"], dtype=np.float64).reshape((ny, nx))
    th = np.asarray(d["t_hr"], dtype=np.float64)
    ape = np.asarray(d["ape_hist"], dtype=np.float64)
    ke_tot = np.asarray(d["ke1_hist"], dtype=np.float64) + np.asarray(d["ke2_hist"], dtype=np.float64)

    fig = plt.figure(figsize=(12.6, 4.9), dpi=200, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1.0], wspace=0.24)

    # Panel (a): Pycnocline displacement eta_2 + upper-layer velocity quivers
    ax = fig.add_subplot(gs[0, 0])
    vmax = max(float(np.max(np.abs(eta2))), 1.0)
    im = ax.pcolormesh(XX, YY, eta2, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    ax.contour(XX, YY, eta2, levels=9, colors="#0f172a", linewidths=0.7, alpha=0.65)
    sq = 4
    ax.quiver(XX[::sq, ::sq], YY[::sq, ::sq], u1[::sq, ::sq], v1[::sq, ::sq],
              color="#0f172a", scale=12, width=0.0028, alpha=0.8)
    ax.set_aspect("equal", "box")
    ax.set_xlim(0, nx * dx / 1e3)
    ax.set_ylim(0, ny * dy / 1e3)
    ax.set_xlabel("$x$ East [km]", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("$y$ North [km]", fontsize=9.5, fontweight="bold")
    ax.set_title(f"(a) SHEL Rust — Pycnocline $\\eta_2(x,y)$ & $\\mathbf{{u}}_1$ ($t = {t_hr:.1f}$ hr)",
                 fontsize=10.2, fontweight="bold", pad=8)
    cb = fig.colorbar(im, ax=ax, pad=0.02, shrink=0.86)
    cb.set_label("Pycnocline $\\eta_2$ [m]", fontsize=9.2, fontweight="bold")

    # Panel (b): Baroclinic Shear |u1 - u2| + Energy conversion APE -> KE
    ax2 = fig.add_subplot(gs[0, 1])
    im2 = ax2.pcolormesh(XX, YY, shear, cmap="magma", vmin=0, vmax=max(float(np.max(shear)), 0.1), shading="auto")
    ax2.set_aspect("equal", "box")
    ax2.set_xlim(0, nx * dx / 1e3)
    ax2.set_ylim(0, ny * dy / 1e3)
    ax2.set_xlabel("$x$ East [km]", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("$y$ North [km]", fontsize=9.5, fontweight="bold")
    ax2.set_title("(b) Baroclinic Vertical Shear $|\\mathbf{u}_1 - \\mathbf{u}_2|$",
                  fontsize=10.2, fontweight="bold", pad=8)
    cb2 = fig.colorbar(im2, ax=ax2, pad=0.02, shrink=0.86)
    cb2.set_label("Shear $|\\mathbf{u}_1 - \\mathbf{u}_2|$ [m s$^{-1}$]", fontsize=9.0, fontweight="bold")

    fig.suptitle("SHEL Mode 3 (Rust 2.5d_isopycnal, Beckers U5/MP5 + Cor4) — Phillips Baroclinic Shear Jet",
                 fontsize=11.3, fontweight="bold", y=1.01, color="#0f172a")
    fig.savefig(FIG_DIR / "ch05-baroclinic-shear-2d.png", bbox_inches="tight", dpi=200)
    plt.close(fig)
    print(f"[Rust Ch05 Shear] max|eta2|={vmax:.2f} m, APE_0={ape[0]:.2e}, APE_end={ape[-1]:.2e}, KE_end={ke_tot[-1]:.2e}")


def plot_internal_kelvin():
    d = json.loads((DATA_DIR / "ch05_internal_kelvin.json").read_text())
    nx, ny = int(d["nx"]), int(d["ny"])
    dx, dy = float(d["dx"]), float(d["dy"])
    t_s = float(d["time_s"])
    c1 = float(d["c1_ms"])
    rd1_km = float(d["rd_internal_m"]) / 1e3

    x_km = ((np.arange(nx) + 0.5) * dx) / 1e3
    y_km = ((np.arange(ny) + 0.5) * dy) / 1e3
    XX, YY = np.meshgrid(x_km, y_km)

    eta2_0 = np.asarray(d["eta2_t0"], dtype=np.float64).reshape((ny, nx))
    eta2 = np.asarray(d["eta2"], dtype=np.float64).reshape((ny, nx))

    fig = plt.figure(figsize=(12.6, 4.7), dpi=200, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.24)

    # Panel (a): Isolated 2D map of coastally trapped internal Kelvin pulse
    ax = fig.add_subplot(gs[0, 0])
    vmax = max(float(np.max(np.abs(eta2))), 1.0)
    im = ax.pcolormesh(XX, YY, eta2, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    ax.contour(XX, YY, eta2, levels=np.linspace(2.0, vmax, 6), colors="#0f172a", linewidths=0.8)
    ax.axhline(rd1_km, color="#16a34a", lw=1.6, ls="--", label=f"Internal Rossby radius $R_{{d,1}} = {rd1_km:.1f}$ km")
    ax.set_aspect("equal", "box")
    ax.set_xlim(0, nx * dx / 1e3)
    ax.set_ylim(0, ny * dy / 1e3)
    ax.set_xlabel("$x$ Along-Shore East [km]", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("$y$ Cross-Shore North [km]", fontsize=9.5, fontweight="bold")
    ax.set_title(f"(a) SHEL Rust — Coastal Internal Kelvin Wave ($t = {t_s/3600:.2f}$ hr)",
                 fontsize=10.2, fontweight="bold", pad=8)
    cb = fig.colorbar(im, ax=ax, pad=0.02, shrink=0.84)
    cb.set_label("Pycnocline $\\eta_2$ [m]", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.2, frameon=True)

    # Panel (b): Offshore exponential trapping verification vs exp(-y / R_{d,1})
    ax2 = fig.add_subplot(gs[0, 1])
    i_peak = int(np.argmax(eta2[0, :]))
    i_peak0 = int(np.argmax(eta2_0[0, :]))
    x_shift_km = x_km[i_peak] - x_km[i_peak0]
    c1_meas = (x_shift_km * 1e3) / max(t_s, 1.0)
    prof_y = eta2[:, i_peak] / max(eta2[0, i_peak], 1e-6)
    exact_y = np.exp(-y_km / rd1_km)

    ax2.plot(y_km, exact_y, color="#0f172a", lw=2.2, ls="--", label=f"Analytical $\\exp(-y/R_{{d,1}})$")
    ax2.plot(y_km, prof_y, color="#0284c7", lw=2.2, label=f"SHEL Rust ($c_1 = {c1_meas:.2f}$ vs {c1:.2f} m/s)")
    ax2.axvline(rd1_km, color="#16a34a", lw=1.3, ls=":")
    ax2.set_xlim(0, 50)
    ax2.set_ylim(-0.05, 1.08)
    ax2.set_xlabel("Offshore Distance $y$ [km]", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Normalized Amplitude $\\eta_2(y) / \\eta_2(0)$", fontsize=9.5, fontweight="bold")
    ax2.set_title("(b) Cross-Shore Exponential Trapping Verification", fontsize=10.2, fontweight="bold", pad=8)
    ax2.grid(alpha=0.25, ls=":")
    ax2.legend(loc="upper right", fontsize=8.2, frameon=True)

    fig.suptitle("SHEL Mode 3 (Rust 2.5d_isopycnal, Beckers U5/MP5 + Cor4) — Coastally Trapped Internal Kelvin Wave",
                 fontsize=11.3, fontweight="bold", y=1.01, color="#0f172a")
    fig.savefig(FIG_DIR / "ch05-internal-kelvin-2d.png", bbox_inches="tight", dpi=200)
    plt.close(fig)
    print(f"[Rust Ch05 Kelvin] c1_meas={c1_meas:.3f} m/s vs theory c1={c1:.3f} m/s, Rd1={rd1_km:.2f} km")


if __name__ == "__main__":
    plot_baroclinic_shear()
    plot_internal_kelvin()
