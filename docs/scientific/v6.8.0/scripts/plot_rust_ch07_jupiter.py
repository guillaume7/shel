#!/usr/bin/env python3
"""Render paper-grade Chapter 7.4.3 figure for Jupiter Banded Jets + Great Red Spot
and Tidally Locked Exoplanet Superrotation from compiled Rust PlanetaryState output."""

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
DATA_PATH = ROOT / "scripts" / "data" / "ch07_jupiter_exo.json"
OUT_PATH = ROOT / "docs" / "assets" / "figures" / "ch07-jupiter-grs-exo.png"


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
    jup = d["jupiter_jets"]
    exo = d["tidally_locked"]

    fig, axes = plt.subplots(2, 1, figsize=(11.6, 8.7), dpi=200)
    fig.subplots_adjust(left=0.07, right=0.88, top=0.905, bottom=0.07, hspace=0.35)

    # Panel (a): Jupiter Banded Jets & Great Red Spot
    nx, ny = jup["nx"], jup["ny"]
    lon = np.linspace(-180.0 + 180.0 / nx, 180.0 - 180.0 / nx, nx)
    lat = np.linspace(-90.0 + 90.0 / ny, 90.0 - 90.0 / ny, ny)
    LON, LAT = np.meshgrid(lon, lat)
    q = np.array(jup["tracer"]).reshape(ny, nx)
    u = np.array(jup["u"]).reshape(ny, nx)
    v = np.array(jup["v"]).reshape(ny, nx)

    ax0 = axes[0]
    pcm0 = ax0.pcolormesh(LON, LAT, q, shading="auto", cmap="YlOrRd", vmin=-1.1, vmax=2.2)
    ax0.contour(LON, LAT, q, levels=np.linspace(-0.8, 2.0, 9), colors="#451a03", linewidths=0.45, alpha=0.45)
    sx, sy = 10, 6
    ax0.quiver(
        LON[::sy, ::sx],
        LAT[::sy, ::sx],
        u[::sy, ::sx],
        v[::sy, ::sx],
        color="#1e293b",
        alpha=0.62,
        scale=2600,
        width=0.0026,
    )
    ax0.annotate(
        "Great Red Spot\n(anticyclone)",
        xy=(-30, -22),
        xytext=(-105, -62),
        fontsize=8.6,
        fontweight="bold",
        color="#7f1d1d",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff7ed", ec="#b91c1c", lw=0.9, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.3),
    )
    ax0.set_xlim(-180, 180)
    ax0.set_ylim(-85, 85)
    ax0.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_yticks([-60, -30, 0, 30, 60])
    ax0.set_xlabel("Longitude (°)")
    ax0.set_ylabel("Latitude (°)")
    ax0.set_title(
        f"(a) Jupiter Rhines-Scale Banded Jets & Great Red Spot — C36, $t = 100$ h (~10 Jovian days)\n"
        f"(mass drift = {jup['rel_mass_drift']:.1e}, $|\\mathbf{{u}}|_{{\\max}} = {jup['max_speed']:.1f}$ m/s)",
        fontweight="bold",
        color="#9a3412",
    )
    cax0 = fig.add_axes([0.895, 0.54, 0.017, 0.355])
    cb0 = fig.colorbar(pcm0, cax=cax0)
    cb0.set_label("Cloud-Band & Vortex Tracer $q$")

    # Panel (b): Tidally Locked Exoplanet (Showman & Polvani 2011)
    nx2, ny2 = exo["nx"], exo["ny"]
    lon2 = np.linspace(-180.0 + 180.0 / nx2, 180.0 - 180.0 / nx2, nx2)
    lat2 = np.linspace(-90.0 + 90.0 / ny2, 90.0 - 90.0 / ny2, ny2)
    LON2, LAT2 = np.meshgrid(lon2, lat2)
    h2 = np.array(exo["h"]).reshape(ny2, nx2) / 1000.0  # km
    u2 = np.array(exo["u"]).reshape(ny2, nx2)
    v2 = np.array(exo["v"]).reshape(ny2, nx2)

    ax1 = axes[1]
    pcm1 = ax1.pcolormesh(LON2, LAT2, h2, shading="auto", cmap="inferno")
    ax1.contour(LON2, LAT2, h2, levels=10, colors="#f8fafc", linewidths=0.5, alpha=0.5)
    ax1.quiver(
        LON2[::sy, ::sx],
        LAT2[::sy, ::sx],
        u2[::sy, ::sx],
        v2[::sy, ::sx],
        color="#f8fafc",
        alpha=0.72,
        scale=1800,
        width=0.0026,
    )
    ax1.plot(0.0, 0.0, marker="*", markersize=11, color="#fef08a", markeredgecolor="#0f172a", markeredgewidth=0.8)
    ax1.text(7.0, 8.0, "Substellar\n(0°, 0°)", fontsize=8.2, color="#fef08a", fontweight="bold")
    ax1.set_xlim(-180, 180)
    ax1.set_ylim(-85, 85)
    ax1.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax1.set_yticks([-60, -30, 0, 30, 60])
    ax1.set_xlabel("Longitude (°)")
    ax1.set_ylabel("Latitude (°)")
    ax1.set_title(
        f"(b) Tidally Locked Hot-Jupiter Exoplanet (Showman & Polvani 2011) — C32, Day 5\n"
        f"(equatorial superrotating jet & eastward hot-spot shift, $|\\mathbf{{u}}|_{{\\max}} = {exo['max_speed']:.1f}$ m/s)",
        fontweight="bold",
        color="#0369a1",
    )
    cax1 = fig.add_axes([0.895, 0.075, 0.017, 0.355])
    cb1 = fig.colorbar(pcm1, cax=cax1)
    cb1.set_label("Geopotential Height $h$ (km)")

    fig.suptitle(
        "Gas-Giant & Exoplanet Dynamics — Compiled Rust PlanetaryState (Cubed-Sphere Covariant SWE)",
        fontsize=11.4,
        fontweight="bold",
        y=0.968,
    )

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PATH, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {OUT_PATH}")


if __name__ == "__main__":
    main()
