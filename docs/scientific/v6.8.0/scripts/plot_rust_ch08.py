#!/usr/bin/env python3
"""Render paper-grade Chapter 8 figures (`3d_planetary` GCM & Global OGCM)
from genuine compiled Rust `Planetary3DState` output (`ch08_planetary3d.json`)."""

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
DATA_PATH = ROOT / "scripts" / "data" / "ch08_planetary3d.json"
FIG_DIR = ROOT / "docs" / "assets" / "figures"


def plot_held_suarez(hs: dict) -> None:
    nz = hs["nz"]
    lat_z = np.array(hs["lat_deg"])
    sig = np.array(hs["level_coords"])
    nlat = len(lat_z)

    u_2d = np.array(hs["zonal_mean_u_2d"]).reshape(nz, nlat)
    psi_2d = np.array(hs["zonal_mean_psi_2d"]).reshape(nz, nlat)

    nx, ny = hs["nx"], hs["ny"]
    lon = np.linspace(-180.0 + 180.0 / nx, 180.0 - 180.0 / nx, nx)
    lat = np.linspace(-90.0 + 90.0 / ny, 90.0 - 90.0 / ny, ny)
    LON, LAT = np.meshgrid(lon, lat)
    t_mid = np.array(hs["t_mid"]).reshape(ny, nx)
    u_mid = np.array(hs["u_mid"]).reshape(ny, nx)
    v_mid = np.array(hs["v_mid"]).reshape(ny, nx)

    fig = plt.figure(figsize=(13.6, 5.2), dpi=200)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.35], wspace=0.25, top=0.80, bottom=0.14)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    # Panel (a): Zonal-mean zonal wind u(lat, sigma) + overturning streamfunction Psi contours
    LATZ, SIGZ = np.meshgrid(lat_z, sig)
    ulim = max(25.0, float(np.max(np.abs(u_2d))))
    pcm0 = ax0.contourf(LATZ, SIGZ, u_2d, levels=np.linspace(-ulim, ulim, 21), cmap="RdBu_r", extend="both")
    psi_max = max(5.0, float(np.max(np.abs(psi_2d))))
    psi_levs = np.linspace(-0.85 * psi_max, 0.85 * psi_max, 9)
    psi_levs = psi_levs[np.abs(psi_levs) > 0.08 * psi_max]
    ax0.contour(LATZ, SIGZ, psi_2d, levels=psi_levs, colors="#0f172a", linewidths=0.8, alpha=0.75)
    ax0.invert_yaxis()
    ax0.set_xlim(-85, 85)
    ax0.set_xticks([-60, -30, 0, 30, 60])
    ax0.set_xlabel("Latitude (°)")
    ax0.set_ylabel("Vertical $\\sigma = p / p_s$")
    ax0.set_title(
        f"(a) Zonal-Mean Wind $\\bar{{u}}(\\phi,\\sigma)$ & Hadley $\\Psi$\n"
        f"($\\Psi_{{\\max}} = {hs['max_overturning_psi']:.1f}\\times 10^9$ kg/s)",
        fontweight="bold",
        color="#0369a1",
    )
    cb0 = fig.colorbar(pcm0, ax=ax0, orientation="horizontal", fraction=0.075, pad=0.19, aspect=26)
    cb0.set_label("Zonal-Mean Eastward Wind $\\bar{u}$ (m/s)")

    # Panel (b): Mid-tropospheric temperature & wind vectors
    pcm1 = ax1.pcolormesh(LON, LAT, t_mid, shading="auto", cmap="inferno", vmin=220, vmax=285)
    ax1.contour(LON, LAT, t_mid, levels=np.linspace(225, 280, 12), colors="#f8fafc", linewidths=0.5, alpha=0.55)
    sx, sy = 10, 6
    ax1.quiver(
        LON[::sy, ::sx],
        LAT[::sy, ::sx],
        u_mid[::sy, ::sx],
        v_mid[::sy, ::sx],
        color="#f8fafc",
        alpha=0.72,
        scale=650,
        width=0.0028,
    )
    ax1.set_xlim(-180, 180)
    ax1.set_ylim(-90, 90)
    ax1.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax1.set_yticks([-90, -60, -30, 0, 30, 60, 90])
    ax1.set_xlabel("Longitude (°)")
    ax1.set_ylabel("Latitude (°)")
    ax1.set_title(
        f"(b) Mid-Tropospheric Temperature & Wind ($\\sigma = {hs['sigma_mid']:.2f}$, Day 20)\n"
        f"(mass drift = {hs['rel_mass_drift']:.1e}, $|\\mathbf{{u}}|_{{\\max}} = {hs['max_speed']:.1f}$ m/s)",
        fontweight="bold",
        color="#0f172a",
    )
    cb1 = fig.colorbar(pcm1, ax=ax1, orientation="horizontal", fraction=0.075, pad=0.19, aspect=34)
    cb1.set_label("Air Temperature $T$ (K)")

    fig.suptitle(
        "Held & Suarez (1994) 3D Atmospheric σ-Coordinate GCM — Compiled Rust Cubed-Sphere (C20×8, Day 20)",
        fontsize=11.4,
        fontweight="bold",
        y=0.97,
    )

    out = FIG_DIR / "ch08-held-suarez-3d.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out}")


def plot_earth_ogcm(ogcm: dict) -> None:
    nx, ny = ogcm["nx"], ogcm["ny"]
    lon = np.linspace(-180.0 + 180.0 / nx, 180.0 - 180.0 / nx, nx)
    lat = np.linspace(-90.0 + 90.0 / ny, 90.0 - 90.0 / ny, ny)
    LON, LAT = np.meshgrid(lon, lat)

    sst = np.array(ogcm["sst"]).reshape(ny, nx)
    u0 = np.array(ogcm["u0"]).reshape(ny, nx)
    v0 = np.array(ogcm["v0"]).reshape(ny, nx)
    mask = np.array(ogcm["mask"]).reshape(ny, nx)

    sst_m = np.ma.masked_where(mask < 0.5, sst)
    u0_m = np.where(mask >= 0.5, u0, np.nan)
    v0_m = np.where(mask >= 0.5, v0, np.nan)

    nz = ogcm["nz"]
    lat_z = np.array(ogcm["lat_deg"])
    depth = np.array(ogcm["level_coords"]) / 1000.0  # km
    nlat = len(lat_z)
    t_2d = np.array(ogcm["zonal_mean_t_2d"]).reshape(nz, nlat)
    psi_2d = np.array(ogcm["zonal_mean_psi_2d"]).reshape(nz, nlat)

    fig = plt.figure(figsize=(13.6, 5.2), dpi=200)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.24, top=0.80, bottom=0.14)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    # Panel (a): Global SST & Ocean Current Vectors
    cmap_sst = plt.get_cmap("turbo").copy()
    cmap_sst.set_bad(color="#cbd5e1")
    pcm0 = ax0.pcolormesh(LON, LAT, sst_m, shading="auto", cmap=cmap_sst, vmin=-2.0, vmax=30.0)
    ax0.contour(LON, LAT, mask, levels=[0.5], colors="#1e293b", linewidths=0.85)
    sx, sy = 9, 5
    ax0.quiver(
        LON[::sy, ::sx],
        LAT[::sy, ::sx],
        u0_m[::sy, ::sx],
        v0_m[::sy, ::sx],
        color="#0f172a",
        alpha=0.78,
        scale=6.5,
        width=0.0028,
    )
    ax0.set_xlim(-180, 180)
    ax0.set_ylim(-85, 85)
    ax0.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_yticks([-60, -30, 0, 30, 60])
    ax0.set_xlabel("Longitude (°)")
    ax0.set_ylabel("Latitude (°)")
    ax0.set_title(
        f"(a) Global Surface Temperature (SST) & Ocean Currents (Day 40)\n"
        f"(Semi-Implicit $\\Delta t = 1200$ s, CFL = {ogcm['cfl']:.2f}, mass drift = {ogcm['rel_mass_drift']:.1e})",
        fontweight="bold",
        color="#0f766e",
    )
    cb0 = fig.colorbar(pcm0, ax=ax0, orientation="horizontal", fraction=0.075, pad=0.19, aspect=34)
    cb0.set_label("Sea-Surface Temperature SST (°C)")

    # Panel (b): Zonal-Mean Ocean Temperature & MOC Streamfunction
    LATZ, DEPZ = np.meshgrid(lat_z, depth)
    pcm1 = ax1.contourf(LATZ, DEPZ, t_2d, levels=np.linspace(0, 28, 15), cmap="turbo", extend="both")
    psi_max = max(4.0, float(np.max(np.abs(psi_2d))))
    psi_levs = np.linspace(-0.85 * psi_max, 0.85 * psi_max, 9)
    psi_levs = psi_levs[np.abs(psi_levs) > 0.10 * psi_max]
    ax1.contour(LATZ, DEPZ, psi_2d, levels=psi_levs, colors="#0f172a", linewidths=0.85, alpha=0.8)
    ax1.invert_yaxis()
    ax1.set_xlim(-78, 78)
    ax1.set_xticks([-60, -30, 0, 30, 60])
    ax1.set_xlabel("Latitude (°)")
    ax1.set_ylabel("Depth $z$ (km)")
    ax1.set_title(
        f"(b) Zonal-Mean Thermocline & MOC Streamfunction\n"
        f"($\\Psi_{{\\mathrm{{MOC,max}}}} = {ogcm['max_overturning_psi']:.1f}$ Sv, $|\\mathbf{{u}}|_{{\\max}} = {ogcm['max_speed']:.2f}$ m/s)",
        fontweight="bold",
        color="#0369a1",
    )
    cb1 = fig.colorbar(pcm1, ax=ax1, orientation="horizontal", fraction=0.075, pad=0.19, aspect=26)
    cb1.set_label("Zonal-Mean Ocean Temperature (°C)")

    fig.suptitle(
        "Earth 3D Global Baroclinic Ocean OGCM (ETOPO1 + Semi-Implicit Helmholtz PCG) — Compiled Rust C24×6, Day 40",
        fontsize=11.3,
        fontweight="bold",
        y=0.97,
    )

    out = FIG_DIR / "ch08-earth-ogcm-3d.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out}")


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.1,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
        }
    )
    d = json.loads(DATA_PATH.read_text())
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plot_held_suarez(d["held_suarez_3d"])
    plot_earth_ogcm(d["earth_3d_ocean"])


if __name__ == "__main__":
    main()
