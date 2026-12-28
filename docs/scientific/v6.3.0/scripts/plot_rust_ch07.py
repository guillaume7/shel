#!/usr/bin/env python3
"""Render paper-grade Chapter 7 figures (`2d_planetary` cubed-sphere)
from genuine compiled Rust `PlanetaryState` output (`ch07_planetary2d.json`)."""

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
DATA_PATH = ROOT / "scripts" / "data" / "ch07_planetary2d.json"
FIG_DIR = ROOT / "docs" / "assets" / "figures"


def plot_williamson6(w6: dict) -> None:
    nx, ny = w6["nx"], w6["ny"]
    lon = np.linspace(-180.0 + 180.0 / nx, 180.0 - 180.0 / nx, nx)
    lat = np.linspace(-90.0 + 90.0 / ny, 90.0 - 90.0 / ny, ny)
    LON, LAT = np.meshgrid(lon, lat)

    h = np.array(w6["h"]).reshape(ny, nx) / 1000.0  # km
    vort = np.array(w6["vort"]).reshape(ny, nx) * 1e5  # 10^-5 s^-1
    u = np.array(w6["u"]).reshape(ny, nx)
    v = np.array(w6["v"]).reshape(ny, nx)

    fig = plt.figure(figsize=(13.2, 5.5), dpi=200)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.22, top=0.79, bottom=0.10)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1], projection="polar")

    # Panel (a): Global Equirectangular Geopotential Height + Vorticity Contours + Wind Vectors
    pcm = ax0.pcolormesh(LON, LAT, h, shading="auto", cmap="Spectral_r", vmin=8.0, vmax=10.6)
    ax0.contour(LON, LAT, h, levels=np.linspace(8.2, 10.4, 12), colors="#0f172a", linewidths=0.55, alpha=0.65)
    sx, sy = 10, 6
    ax0.quiver(
        LON[::sy, ::sx],
        LAT[::sy, ::sx],
        u[::sy, ::sx],
        v[::sy, ::sx],
        color="#1e293b",
        alpha=0.68,
        scale=1100,
        width=0.0028,
    )
    ax0.set_xlim(-180, 180)
    ax0.set_ylim(-90, 90)
    ax0.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_yticks([-90, -60, -30, 0, 30, 60, 90])
    ax0.set_xlabel("Longitude (°)")
    ax0.set_ylabel("Latitude (°)")
    ax0.set_title(
        f"(a) Global Geopotential Height $h$ & Wind Vectors (Day 7)\n"
        f"mass drift = {w6['rel_mass_drift']:.1e}, energy drift = {w6['rel_energy_drift']:.2e}",
        fontweight="bold",
        color="#0f172a",
    )
    cbar = fig.colorbar(pcm, ax=ax0, orientation="horizontal", fraction=0.065, pad=0.17, aspect=36)
    cbar.set_label("Free-Surface Height $h$ (km)")

    # Panel (b): North Pole Polar Stereographic / Azimuthal view showing 4-fold symmetry across Polar Panel
    nh = lat >= 0.0
    lat_nh = lat[nh]
    h_nh = h[nh, :]
    # Wrap longitude seamlessly for polar plot
    lon_rad = np.deg2rad(np.append(lon, lon[0] + 360.0))
    h_wrap = np.hstack([h_nh, h_nh[:, :1]])
    colat = 90.0 - lat_nh  # 0 at North Pole, 90 at Equator
    TH, R = np.meshgrid(lon_rad, colat)

    ax1.pcolormesh(TH, R, h_wrap, shading="auto", cmap="Spectral_r", vmin=8.0, vmax=10.6)
    ax1.contour(TH, R, h_wrap, levels=np.linspace(8.2, 10.4, 12), colors="#0f172a", linewidths=0.6, alpha=0.7)
    ax1.set_ylim(0, 90)
    ax1.set_yticks([30, 60, 90])
    ax1.set_yticklabels(["60°N", "30°N", "0°"], fontsize=8, color="#334155")
    ax1.set_theta_zero_location("E")
    ax1.set_title(
        "(b) North-Pole View (0°–90°N)\nSeamless $m = 4$ Wave Across Polar Panel",
        fontweight="bold",
        color="#0369a1",
        pad=14,
    )

    fig.suptitle(
        "Williamson #6 (1992) Rossby–Haurwitz Wave ($m = 4$) — Compiled Rust Cubed-Sphere C32 (6×32×32, Day 7)",
        fontsize=11.3,
        fontweight="bold",
        y=0.99,
    )

    out = FIG_DIR / "ch07-williamson6-rh4.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out}")


def plot_galewsky_and_m2(gal: dict, m2: dict) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(11.6, 8.6), dpi=200)
    fig.subplots_adjust(left=0.07, right=0.88, top=0.91, bottom=0.07, hspace=0.34)

    # Panel (a): Galewsky et al. (2004) Barotropic Jet Instability (NH 10°N..80°N)
    nx, ny = gal["nx"], gal["ny"]
    lon = np.linspace(-180.0 + 180.0 / nx, 180.0 - 180.0 / nx, nx)
    lat = np.linspace(-90.0 + 90.0 / ny, 90.0 - 90.0 / ny, ny)
    LON, LAT = np.meshgrid(lon, lat)
    vort = np.array(gal["vort"]).reshape(ny, nx) * 1e5  # 10^-5 s^-1

    ax0 = axes[0]
    vlim = max(12.0, float(np.percentile(np.abs(vort[lat >= 10.0]), 99.5)))
    pcm0 = ax0.pcolormesh(LON, LAT, vort, shading="auto", cmap="RdBu_r", vmin=-vlim, vmax=vlim)
    ax0.contour(LON, LAT, vort, levels=np.linspace(-vlim, vlim, 11), colors="#0f172a", linewidths=0.4, alpha=0.45)
    ax0.set_xlim(-180, 180)
    ax0.set_ylim(10, 82)
    ax0.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_yticks([15, 30, 45, 60, 75])
    ax0.set_xlabel("Longitude (°)")
    ax0.set_ylabel("Latitude (°N)")
    ax0.set_title(
        f"(a) Galewsky, Scott & Polvani (2004) Barotropic Jet Roll-Up — C36, Day 6 "
        f"(mass drift = {gal['rel_mass_drift']:.1e}, $u_{{\\max}} = {gal['max_speed']:.1f}$ m/s)",
        fontweight="bold",
        color="#0369a1",
    )
    cax0 = fig.add_axes([0.895, 0.545, 0.017, 0.355])
    cb0 = fig.colorbar(pcm0, cax=cax0)
    cb0.set_label("Relative Vorticity $\\zeta$ ($10^{-5}\\,\\mathrm{s^{-1}}$)")

    # Panel (b): Earth Global M2 Lunar Tides with Continents (Day 5)
    nx2, ny2 = m2["nx"], m2["ny"]
    lon2 = np.linspace(-180.0 + 180.0 / nx2, 180.0 - 180.0 / nx2, nx2)
    lat2 = np.linspace(-90.0 + 90.0 / ny2, 90.0 - 90.0 / ny2, ny2)
    LON2, LAT2 = np.meshgrid(lon2, lat2)
    eta = np.array(m2["eta"]).reshape(ny2, nx2)
    mask = np.array(m2["mask"]).reshape(ny2, nx2)
    eta_masked = np.ma.masked_where(mask < 0.5, eta)

    ax1 = axes[1]
    cmap_tide = plt.get_cmap("coolwarm").copy()
    cmap_tide.set_bad(color="#cbd5e1")
    elim = max(0.8, float(np.percentile(np.abs(eta[mask >= 0.5]), 99.0)))
    pcm1 = ax1.pcolormesh(LON2, LAT2, eta_masked, shading="auto", cmap=cmap_tide, vmin=-elim, vmax=elim)
    ax1.contour(LON2, LAT2, mask, levels=[0.5], colors="#1e293b", linewidths=0.85)
    ax1.contour(LON2, LAT2, eta_masked, levels=[0.0], colors="#0f172a", linewidths=0.55, linestyles="--", alpha=0.7)
    ax1.set_xlim(-180, 180)
    ax1.set_ylim(-85, 85)
    ax1.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax1.set_yticks([-60, -30, 0, 30, 60])
    ax1.set_xlabel("Longitude (°)")
    ax1.set_ylabel("Latitude (°)")
    ax1.set_title(
        f"(b) Earth Global $M_2$ Lunar Tides with Continents — C32, Day 5 "
        f"(mass drift = {m2['rel_mass_drift']:.1e}, $\\eta \\in [{m2['min_eta']:.2f},\\,{m2['max_eta']:.2f}]$ m)",
        fontweight="bold",
        color="#0f766e",
    )
    cax1 = fig.add_axes([0.895, 0.08, 0.017, 0.355])
    cb1 = fig.colorbar(pcm1, cax=cax1)
    cb1.set_label("Tidal Sea-Surface Elevation $\\eta$ (m)")

    fig.suptitle(
        "Planetary 2D Cubed-Sphere Benchmarks — Compiled Rust PlanetaryState (Vector-Invariant Covariant SWE)",
        fontsize=11.5,
        fontweight="bold",
        y=0.965,
    )

    out = FIG_DIR / "ch07-galewsky-m2.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out}")


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.3,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
        }
    )
    d = json.loads(DATA_PATH.read_text())
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plot_williamson6(d["williamson_6"])
    plot_galewsky_and_m2(d["galewsky_jet"], d["earth_m2_tides"])


if __name__ == "__main__":
    main()
