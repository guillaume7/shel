#!/usr/bin/env python3
"""Render publication-grade 3D spherical globes directly from genuine compiled
Rust `PlanetaryState` (Ch. 7) and `Planetary3DState` (Ch. 8) simulation outputs."""

from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-shel")

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "scripts" / "data"
FIG_DIR = ROOT / "docs" / "assets" / "figures"


def render_globe(
    ax,
    field_2d: np.ndarray,
    cmap_name: str,
    vmin: float,
    vmax: float,
    elev: float,
    azim: float,
    title: str,
    title_color: str,
    mask_2d: np.ndarray | None = None,
    land_rgba=(0.76, 0.80, 0.85, 1.0),
) -> mcolors.Normalize:
    ny, nx = field_2d.shape
    # Pad longitude seamlessly to close the 360-degree seam
    lon = np.linspace(-np.pi, np.pi, nx + 1)
    lat = np.linspace(-0.5 * np.pi, 0.5 * np.pi, ny)
    LON, LAT = np.meshgrid(lon, lat)

    X = np.cos(LAT) * np.cos(LON)
    Y = np.cos(LAT) * np.sin(LON)
    Z = np.sin(LAT)

    f_pad = np.hstack([field_2d, field_2d[:, :1]])
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap(cmap_name)
    rgba = cmap(norm(f_pad))

    if mask_2d is not None:
        m_pad = np.hstack([mask_2d, mask_2d[:, :1]])
        land = m_pad < 0.5
        rgba[land] = land_rgba
        # Subtle topographic elevation boost on continents for crisp 3D relief
        r_boost = np.where(land, 1.012, 1.0)
        X = X * r_boost
        Y = Y * r_boost
        Z = Z * r_boost

    # Gentle Lambertian directional lighting relative to camera for 3D depth
    az_r = np.deg2rad(azim + 28.0)
    el_r = np.deg2rad(elev + 22.0)
    lx = np.cos(el_r) * np.cos(az_r)
    ly = np.cos(el_r) * np.sin(az_r)
    lz = np.sin(el_r)
    ndotl = np.clip(X * lx + Y * ly + Z * lz, 0.0, 1.0)
    shade = 0.52 + 0.48 * ndotl
    rgba[..., :3] = np.clip(rgba[..., :3] * shade[..., None], 0.0, 1.0)

    ax.plot_surface(
        X,
        Y,
        Z,
        rstride=1,
        cstride=1,
        facecolors=rgba,
        shade=False,
        antialiased=False,
        linewidth=0.0,
    )

    # Subtle latitude/longitude graticule wireframe
    th = np.linspace(0, 2 * np.pi, 180)
    for lat_deg in (-60, -30, 0, 30, 60):
        lr = np.deg2rad(lat_deg)
        r_g = 1.016
        ax.plot(
            r_g * np.cos(lr) * np.cos(th),
            r_g * np.cos(lr) * np.sin(th),
            np.full_like(th, r_g * np.sin(lr)),
            color="#ffffff",
            alpha=0.22 if lat_deg != 0 else 0.40,
            linewidth=0.55 if lat_deg != 0 else 0.8,
        )

    ax.view_init(elev=elev, azim=azim)
    ax.set_box_aspect((1, 1, 1))
    lim = 0.84
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_axis_off()
    ax.set_title(title, fontsize=9.8, fontweight="bold", color=title_color, pad=2)
    return norm


def build_ch07_globes() -> None:
    d2 = json.loads((DATA_DIR / "ch07_planetary2d.json").read_text())
    dj = json.loads((DATA_DIR / "ch07_jupiter_exo.json").read_text())

    w6 = d2["williamson_6"]
    jup = dj["jupiter_jets"]
    m2 = d2["earth_m2_tides"]

    fig = plt.figure(figsize=(14.0, 5.15), dpi=200, facecolor="white")
    gs = fig.add_gridspec(1, 3, wspace=0.04, left=0.02, right=0.98, top=0.84, bottom=0.14)

    # 1. Williamson #6 Rossby-Haurwitz m=4 (3D globe tilted toward North Pole)
    ax0 = fig.add_subplot(gs[0, 0], projection="3d")
    h_w6 = np.array(w6["h"]).reshape(w6["ny"], w6["nx"]) / 1000.0
    n0 = render_globe(
        ax0,
        h_w6,
        "Spectral_r",
        8.0,
        10.6,
        elev=48,
        azim=-35,
        title="(a) Williamson #6 ($m=4$)\nGeopotential Height $h$ (Day 7)",
        title_color="#0369a1",
    )
    sm0 = plt.cm.ScalarMappable(norm=n0, cmap="Spectral_r")
    cax0 = fig.add_axes([0.07, 0.09, 0.22, 0.026])
    cb0 = fig.colorbar(sm0, cax=cax0, orientation="horizontal")
    cb0.set_label("$h$ (km)", fontsize=8.5)
    cb0.ax.tick_params(labelsize=7.8)

    # 2. Jupiter Banded Jets & Great Red Spot (centered on 22°S, 30°W)
    ax1 = fig.add_subplot(gs[0, 1], projection="3d")
    q_jup = np.array(jup["tracer"]).reshape(jup["ny"], jup["nx"])
    n1 = render_globe(
        ax1,
        q_jup,
        "YlOrRd",
        -1.1,
        2.2,
        elev=-18,
        azim=-25,
        title="(b) Jupiter Banded Jets & GRS\nCloud-Band Tracer $q$ ($t = 100$ h)",
        title_color="#9a3412",
    )
    sm1 = plt.cm.ScalarMappable(norm=n1, cmap="YlOrRd")
    cax1 = fig.add_axes([0.39, 0.09, 0.22, 0.026])
    cb1 = fig.colorbar(sm1, cax=cax1, orientation="horizontal")
    cb1.set_label("Tracer $q$ (GRS & Bands)", fontsize=8.5)
    cb1.ax.tick_params(labelsize=7.8)

    # 3. Earth Global M2 Lunar Tides (Atlantic/Europe/Americas hemisphere)
    ax2 = fig.add_subplot(gs[0, 2], projection="3d")
    eta_m2 = np.array(m2["eta"]).reshape(m2["ny"], m2["nx"])
    mask_m2 = np.array(m2["mask"]).reshape(m2["ny"], m2["nx"])
    elim = max(0.65, float(np.percentile(np.abs(eta_m2[mask_m2 >= 0.5]), 99.0)))
    n2 = render_globe(
        ax2,
        eta_m2,
        "coolwarm",
        -elim,
        elim,
        elev=18,
        azim=-32,
        title="(c) Earth Global $M_2$ Tides\nTidal Elevation $\\eta$ (Day 5)",
        title_color="#0f766e",
        mask_2d=mask_m2,
    )
    sm2 = plt.cm.ScalarMappable(norm=n2, cmap="coolwarm")
    cax2 = fig.add_axes([0.71, 0.09, 0.22, 0.026])
    cb2 = fig.colorbar(sm2, cax=cax2, orientation="horizontal")
    cb2.set_label("$\\eta$ (m)", fontsize=8.5)
    cb2.ax.tick_params(labelsize=7.8)

    fig.suptitle(
        "Mode 5 (2d_planetary) — 3D Spherical Globe Renders from Compiled Rust PlanetaryState",
        fontsize=11.8,
        fontweight="bold",
        y=0.96,
    )

    out = FIG_DIR / "ch07-planetary2d-3d-globes.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out}")


def build_ch08_globes() -> None:
    d3 = json.loads((DATA_DIR / "ch08_planetary3d.json").read_text())
    hs = d3["held_suarez_3d"]
    ogcm = d3["earth_3d_ocean"]

    fig = plt.figure(figsize=(12.2, 5.4), dpi=200, facecolor="white")
    gs = fig.add_gridspec(1, 2, wspace=0.06, left=0.04, right=0.96, top=0.84, bottom=0.14)

    # 1. Held & Suarez (1994) 3D Atmospheric GCM
    ax0 = fig.add_subplot(gs[0, 0], projection="3d")
    t_mid = np.array(hs["t_mid"]).reshape(hs["ny"], hs["nx"])
    n0 = render_globe(
        ax0,
        t_mid,
        "inferno",
        220.0,
        285.0,
        elev=26,
        azim=-40,
        title="(a) Held & Suarez (1994) 3D Atmospheric GCM\nMid-Tropospheric Temperature $T$ ($\\sigma=0.56$, Day 20)",
        title_color="#0369a1",
    )
    sm0 = plt.cm.ScalarMappable(norm=n0, cmap="inferno")
    cax0 = fig.add_axes([0.13, 0.085, 0.30, 0.026])
    cb0 = fig.colorbar(sm0, cax=cax0, orientation="horizontal")
    cb0.set_label("Air Temperature $T$ (K)", fontsize=8.8)
    cb0.ax.tick_params(labelsize=8.0)

    # 2. Earth 3D Global Baroclinic Ocean OGCM (ETOPO1 + Semi-Implicit Helmholtz PCG)
    ax1 = fig.add_subplot(gs[0, 1], projection="3d")
    sst = np.array(ogcm["sst"]).reshape(ogcm["ny"], ogcm["nx"])
    mask = np.array(ogcm["mask"]).reshape(ogcm["ny"], ogcm["nx"])
    n1 = render_globe(
        ax1,
        sst,
        "turbo",
        -2.0,
        30.0,
        elev=16,
        azim=-35,
        title="(b) Earth 3D Global Ocean OGCM (ETOPO1)\nSea-Surface Temperature SST (C24×6, Day 40)",
        title_color="#0f766e",
        mask_2d=mask,
        land_rgba=(0.74, 0.78, 0.83, 1.0),
    )
    sm1 = plt.cm.ScalarMappable(norm=n1, cmap="turbo")
    cax1 = fig.add_axes([0.57, 0.085, 0.30, 0.026])
    cb1 = fig.colorbar(sm1, cax=cax1, orientation="horizontal")
    cb1.set_label("Sea-Surface Temperature SST (°C)", fontsize=8.8)
    cb1.ax.tick_params(labelsize=8.0)

    fig.suptitle(
        "Mode 6 (3d_planetary) — 3D Spherical Globe Renders from Compiled Rust Planetary3DState",
        fontsize=11.8,
        fontweight="bold",
        y=0.96,
    )

    out = FIG_DIR / "ch08-planetary3d-3d-globes.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out}")


def main() -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    build_ch07_globes()
    build_ch08_globes()


if __name__ == "__main__":
    main()
