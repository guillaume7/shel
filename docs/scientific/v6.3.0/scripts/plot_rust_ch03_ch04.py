#!/usr/bin/env python3
"""
Paper-grade matplotlib figure renderer for SHEL v6.3.0 Chapters 3 & 4.
Reads EXCLUSIVELY genuine simulation output exported by SHEL's compiled Rust engine
(`cargo run --release --example export_docs_figures` -> `output/docs-sim-data/*.json`).
"""
import json
import os
from datetime import datetime
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-shel")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

ROOT = Path(__file__).resolve().parents[4]
DATA_DIR = ROOT / "output" / "docs-sim-data"
GOTM_DIR = Path(__file__).resolve().parent / "gotm_ows_papa"
FIG_DIR = Path(__file__).resolve().parents[1] / "docs" / "assets" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def parse_gotm_profiles(path: Path, t_start: datetime, t_stop: datetime, z_mid: np.ndarray):
    t0_ts = t_start.timestamp()
    t1_ts = t_stop.timestamp()
    obs_days, obs_profs = [], []
    with path.open("r", encoding="utf-8") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            hp = header.strip().split()
            if len(hp) < 4:
                continue
            npts = int(hp[2])
            ts = datetime.strptime(f"{hp[0]} {hp[1]}", "%Y/%m/%d %H:%M:%S").timestamp()
            zr, tr = [], []
            for _ in range(npts):
                row = fh.readline().strip().split()
                if len(row) >= 2:
                    zr.append(float(row[0]))
                    tr.append(float(row[1]))
            if t0_ts - 2 * 86400 <= ts <= t1_ts + 2 * 86400 and len(zr) >= 5:
                order = np.argsort(zr)
                obs_days.append((ts - t0_ts) / 86400.0)
                obs_profs.append(np.interp(z_mid, np.asarray(zr)[order], np.asarray(tr)[order]))
    return np.asarray(obs_days), np.asarray(obs_profs)


def compute_mld(T_prof: np.ndarray, z_mid: np.ndarray, H: float, dT: float = 0.2) -> float:
    t_surf = T_prof[-1]
    for k in range(len(T_prof) - 2, -1, -1):
        if abs(t_surf - T_prof[k]) >= dT:
            return float(-z_mid[k])
    return H


def plot_ows_papa():
    data = json.loads((DATA_DIR / "ows_papa_1961.json").read_text())
    H = float(data["h_depth"])
    nz = int(data["nz"])
    z_mid = np.asarray(data["z_mid_m"], dtype=np.float64)
    T_shel = np.asarray(data["t_daily"], dtype=np.float64)  # (365, nz)
    n_days = T_shel.shape[0]
    days = np.arange(n_days, dtype=np.float64)

    t_start = datetime(1961, 3, 25, 0, 0, 0)
    t_stop = datetime(1962, 3, 25, 0, 0, 0)
    obs_days, obs_profs = parse_gotm_profiles(GOTM_DIR / "tprof.dat", t_start, t_stop, z_mid)
    T_obs = np.zeros_like(T_shel)
    for k in range(nz):
        T_obs[:, k] = np.interp(days, obs_days, obs_profs[:, k])

    mld_shel = np.array([compute_mld(T_shel[d], z_mid, H) for d in range(n_days)])
    mld_obs = np.array([compute_mld(T_obs[d], z_mid, H) for d in range(n_days)])

    rmse_all = float(np.sqrt(np.mean((T_shel - T_obs) ** 2)))
    rmse_sst = float(np.sqrt(np.mean((T_shel[:, -1] - T_obs[:, -1]) ** 2)))
    bias_all = float(np.mean(T_shel - T_obs))
    print(f"[Rust OWS Papa] RMSE = {rmse_all:.2f} °C, SST RMSE = {rmse_sst:.2f} °C, Bias = {bias_all:+.2f} °C")

    vmin, vmax = 4.0, 15.0
    levels = np.linspace(vmin, vmax, 45)
    iso_levels = [5, 6, 7, 8, 9, 10, 11, 12, 13, 14]
    month_days = [7, 37, 68, 98, 129, 160, 190, 221, 251, 282, 313, 341]
    month_lbls = ["Apr\n61", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec", "Jan\n62", "Feb", "Mar"]

    fig = plt.figure(figsize=(13.6, 5.4), dpi=200, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.045], wspace=0.14)
    TT, ZZ = np.meshgrid(days, z_mid)

    ax1 = fig.add_subplot(gs[0, 0])
    cf1 = ax1.contourf(TT, ZZ, T_shel.T, levels=levels, cmap="turbo", vmin=vmin, vmax=vmax, extend="both")
    cs1 = ax1.contour(TT, ZZ, T_shel.T, levels=iso_levels, colors="#0f172a", linewidths=0.7, alpha=0.68)
    ax1.clabel(cs1, inline=True, fontsize=7.5, fmt="%d°C")
    ax1.plot(days, -mld_shel, color="#ffffff", lw=1.8, ls="--", label="SHEL MLD ($\\Delta T = 0.2^\\circ$C)")
    ax1.set_ylim(-150, 0)
    ax1.set_xlim(0, 364)
    ax1.set_xticks(month_days)
    ax1.set_xticklabels(month_lbls, fontsize=8.5, fontweight="bold")
    ax1.set_ylabel("Depth $z$ [m]", fontsize=10, fontweight="bold", color="#0f172a")
    ax1.set_xlabel("Date (1961-03-25 to 1962-03-25)", fontsize=9.5, fontweight="bold")
    ax1.set_title(f"(a) SHEL Rust Engine (GOTM $k$–$\\varepsilon$, $N_z={nz}$)\nRMSE = {rmse_all:.2f}°C · SST RMSE = {rmse_sst:.2f}°C",
                  fontsize=10.2, fontweight="bold", pad=8)
    ax1.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="#0f172a", labelcolor="white", framealpha=0.82)

    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    ax2.contourf(TT, ZZ, T_obs.T, levels=levels, cmap="turbo", vmin=vmin, vmax=vmax, extend="both")
    cs2 = ax2.contour(TT, ZZ, T_obs.T, levels=iso_levels, colors="#0f172a", linewidths=0.7, alpha=0.68)
    ax2.clabel(cs2, inline=True, fontsize=7.5, fmt="%d°C")
    ax2.plot(days, -mld_obs, color="#ffffff", lw=1.8, ls="--", label="Observed MLD ($\\Delta T = 0.2^\\circ$C)")
    ax2.set_ylim(-150, 0)
    ax2.set_xlim(0, 364)
    ax2.set_xticks(month_days)
    ax2.set_xticklabels(month_lbls, fontsize=8.5, fontweight="bold")
    ax2.tick_params(labelleft=False)
    ax2.set_xlabel("Date (1961-03-25 to 1962-03-25)", fontsize=9.5, fontweight="bold")
    ax2.set_title("(b) Official GOTM OWS Papa Benchmark Observations\n(tprof.dat, 50°N 145°W, 1961–1962)",
                  fontsize=10.2, fontweight="bold", pad=8)
    ax2.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="#0f172a", labelcolor="white", framealpha=0.82)

    cax = fig.add_subplot(gs[0, 2])
    cb = fig.colorbar(cf1, cax=cax, ticks=np.arange(4.0, 15.5, 1.0))
    cb.set_label("Temperature $T$ [°C] (Shared Scale: 4–15 °C)", fontsize=9.5, fontweight="bold")

    fig.suptitle("OWS Papa (50°N, 145°W) 1-Year Benchmark — SHEL Rust Engine vs. Official GOTM Observations",
                 fontsize=11.5, fontweight="bold", y=1.01, color="#0f172a")
    fig.savefig(FIG_DIR / "ows-papa-annual-zt.png", bbox_inches="tight", dpi=200)
    plt.close(fig)


def plot_ekman():
    data = json.loads((DATA_DIR / "ekman_3d_spiral.json").read_text())
    f0 = float(data["f0"])
    nu_v = float(data["nu_v"])
    rho0 = float(data["rho0"])
    H = float(data["h_depth"])
    tau_y = float(data["tau_y"])
    z_mid = np.asarray(data["z_mid_m"], dtype=np.float64)
    u = np.asarray(data["u_ms"], dtype=np.float64)
    v = np.asarray(data["v_ms"], dtype=np.float64)
    nz = len(z_mid)
    delta_e = np.sqrt(2.0 * nu_v / f0)

    w_exact = (1j * tau_y) / (rho0 * np.sqrt(f0 * nu_v)) * np.exp(-1j * np.pi / 4.0) * np.exp((1.0 + 1j) * z_mid / delta_e)
    u_ex, v_ex = w_exact.real, w_exact.imag
    err = float(np.max(np.hypot(u - u_ex, v - v_ex)))
    print(f"[Rust Ekman 3D] max |u_rust - u_exact| = {err:.2e} m/s")

    fig = plt.figure(figsize=(12.8, 5.8), dpi=200, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.32)
    ax3d = fig.add_subplot(gs[0, 0], projection="3d")
    ax3d.set_facecolor("#ffffff")

    lim = 0.14
    for gx in [-lim, -lim / 3, lim / 3, lim]:
        ax3d.plot([gx, gx], [-lim, lim], [0, 0], color="#cbd5e1", lw=0.7, alpha=0.7)
        ax3d.plot([gx, gx], [-lim, lim], [-H, -H], color="#e2e8f0", lw=0.6, alpha=0.6)
    for gy in [-lim, -lim / 3, lim / 3, lim]:
        ax3d.plot([-lim, lim], [gy, gy], [0, 0], color="#cbd5e1", lw=0.7, alpha=0.7)
        ax3d.plot([-lim, lim], [gy, gy], [-H, -H], color="#e2e8f0", lw=0.6, alpha=0.6)
    for cx, cy in [(-lim, -lim), (lim, -lim), (lim, lim), (-lim, lim)]:
        ax3d.plot([cx, cx], [cy, cy], [-H, 0], color="#cbd5e1", lw=0.8, ls=":")

    ax3d.plot([0, 0], [0, 0], [-H, 0], color="#334155", lw=1.4)
    cmap = plt.get_cmap("plasma_r")
    ax3d.plot(u, v, z_mid, color="#0369a1", lw=2.4)
    for k in range(0, nz, 3):
        frac = (z_mid[k] + H) / H
        ax3d.quiver(0, 0, z_mid[k], u[k], v[k], 0, color=cmap(0.15 + 0.8 * frac), lw=1.5, arrow_length_ratio=0.22)
    ax3d.quiver(0, 0, 4.0, 0, 0.125, 0, color="#0f766e", lw=2.8, arrow_length_ratio=0.22)
    ax3d.text(0.008, 0.13, 6.0, "Wind $\\boldsymbol{\\tau}^w$ (North)", color="#0f766e", fontsize=9, fontweight="bold")
    ax3d.plot(u, v, np.full_like(z_mid, -H), color="#94a3b8", lw=1.4, ls="--")

    ax3d.set_xlim(-lim, lim)
    ax3d.set_ylim(-lim, lim)
    ax3d.set_zlim(-H, 10)
    ax3d.set_xlabel("$u$ East [m s$^{-1}$]", fontsize=9, fontweight="bold", labelpad=8)
    ax3d.set_ylabel("$v$ North [m s$^{-1}$]", fontsize=9, fontweight="bold", labelpad=8)
    ax3d.set_zlabel("Depth $z$ [m]", fontsize=9, fontweight="bold", labelpad=8)
    ax3d.set_title("(a) SHEL Rust 3D Ekman Spiral ($3\\times 3\\times 80$, $50^\\circ$N)", fontsize=10.2, fontweight="bold", pad=10)
    ax3d.view_init(elev=22, azim=-52)

    ax2 = fig.add_subplot(gs[0, 1])
    ax2.axhline(0, color="#94a3b8", lw=0.9)
    ax2.axvline(0, color="#94a3b8", lw=0.9)
    ax2.plot(u_ex, v_ex, color="#0f172a", lw=2.2, ls="--", label="Analytical Ekman (1905)")
    sc = ax2.scatter(u[::2], v[::2], c=-z_mid[::2], cmap="viridis_r", s=34, zorder=4, label="SHEL Rust Engine (TDMA)")
    ax2.plot(u, v, color="#0284c7", lw=1.2, alpha=0.7)

    ax2.annotate("", xy=(0, 0.115), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="#0f766e", lw=2.4))
    ax2.text(0.004, 0.112, "Wind $\\boldsymbol{\\tau}^w$", color="#0f766e", fontsize=9.2, fontweight="bold")
    ax2.annotate("", xy=(u[-1], v[-1]), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="#dc2626", lw=2.2))
    ax2.text(u[-1] + 0.004, v[-1] + 0.005, "$\\mathbf{u}(0)$ (45° right)", color="#dc2626", fontsize=9, fontweight="bold")
    ax2.annotate("", xy=(0.112, 0), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="#7c3aed", lw=2.4))
    ax2.text(0.062, -0.013, "Net Ekman Transport $M_E$ (90° right)", color="#7c3aed", fontsize=8.6, fontweight="bold", ha="center")

    cb2 = fig.colorbar(sc, ax=ax2, pad=0.04, shrink=0.84)
    cb2.set_label("Depth $|z|$ [m] ($\\delta_E = 21.2$ m)", fontsize=9, fontweight="bold")
    ax2.set_aspect("equal", "box")
    ax2.set_xlim(-0.04, 0.135)
    ax2.set_ylim(-0.04, 0.135)
    ax2.set_xlabel("$u$ East [m s$^{-1}$]", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("$v$ North [m s$^{-1}$]", fontsize=9.5, fontweight="bold")
    ax2.set_title("(b) Hodograph: SHEL Rust vs. Ekman (1905)", fontsize=10.2, fontweight="bold", pad=10)
    ax2.grid(alpha=0.25, ls=":")
    ax2.legend(loc="lower left", fontsize=8.5, frameon=True)

    fig.suptitle("SHEL Mode 1 (1d_column / 3×3×80) — Rust Engine Ekman Spiral & Analytical Verification",
                 fontsize=11.5, fontweight="bold", y=0.98, color="#0f172a")
    fig.savefig(FIG_DIR / "ekman-3d-spiral.png", bbox_inches="tight", dpi=200)
    plt.close(fig)


def plot_dambreak():
    data = json.loads((DATA_DIR / "dambreak_fv_hll.json").read_text())
    nx, ny = int(data["nx"]), int(data["ny"])
    dx, dy = float(data["dx"]), float(data["dy"])
    t_s = float(data["time_s"])
    dam_x = float(data["dam_x_m"])
    H = np.asarray(data["h"], dtype=np.float64).reshape((ny, nx))
    u = np.asarray(data["u_c"], dtype=np.float64).reshape((ny, nx))
    v = np.asarray(data["v_c"], dtype=np.float64).reshape((ny, nx))
    wall = np.asarray(data["wall_mask"], dtype=bool).reshape((ny, nx))

    x = (np.arange(nx) + 0.5) * dx
    y = (np.arange(ny) + 0.5) * dy
    XX, YY = np.meshgrid(x, y)
    H_plot = np.ma.masked_where(wall, H)

    fig = plt.figure(figsize=(11.4, 4.8), dpi=200, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.24)

    ax = fig.add_subplot(gs[0, 0])
    im = ax.pcolormesh(XX, YY, H_plot, cmap="YlGnBu_r", vmin=1.0, vmax=10.2, shading="auto")
    ax.contour(XX, YY, np.where(wall, np.nan, H), levels=[2.5, 4.0, 5.5, 7.0, 8.5], colors="#0f172a", linewidths=0.7, alpha=0.6)
    ax.pcolormesh(XX, YY, np.ma.masked_where(~wall, np.ones_like(H)), cmap="Greys", vmin=0, vmax=1.6, shading="auto")
    sq = 6
    ax.quiver(XX[::sq, ::sq], YY[::sq, ::sq], np.where(wall, 0, u)[::sq, ::sq], np.where(wall, 0, v)[::sq, ::sq],
              color="#0f172a", scale=110, width=0.0028, alpha=0.8)
    ax.axhline(75.0, color="#dc2626", lw=1.2, ls="--", label="Centerline $y = 75$ m")
    ax.set_aspect("equal", "box")
    ax.set_xlim(0, nx * dx)
    ax.set_ylim(0, ny * dy)
    ax.set_xlabel("$x$ [m]", fontsize=9.8, fontweight="bold")
    ax.set_ylabel("$y$ [m]", fontsize=9.8, fontweight="bold")
    ax.set_title(f"(a) SHEL Rust fv_hll — $H(x,y)$ ($t = {t_s:.2f}$ s)", fontsize=10.2, fontweight="bold", pad=8)
    cb = fig.colorbar(im, ax=ax, pad=0.02, shrink=0.86)
    cb.set_label("Water Depth $H$ [m]", fontsize=9.2, fontweight="bold")
    ax.legend(loc="lower right", fontsize=8.2, frameon=True)

    ax2 = fig.add_subplot(gs[0, 1])
    jm = ny // 2
    Hl = H[jm, :]
    Fr = np.abs(u[jm, :]) / np.sqrt(9.81 * np.maximum(Hl, 1e-3))
    ax2.fill_between(x, 0, Hl, color="#bae6fd", alpha=0.65)
    ax2.plot(x, Hl, color="#0369a1", lw=2.2, label="Depth $H(x, y_c)$ [m]")
    ax2.axvline(dam_x, color="#64748b", lw=1.2, ls=":", label=f"Dam Breach ($x = {dam_x:.0f}$ m)")
    ax2.set_xlim(0, nx * dx)
    ax2.set_ylim(0, 11.2)
    ax2.set_xlabel("$x$ [m]", fontsize=9.8, fontweight="bold")
    ax2.set_ylabel("Water Depth $H$ [m]", fontsize=9.5, fontweight="bold", color="#0369a1")
    ax2.grid(alpha=0.25, ls=":")

    ax2r = ax2.twinx()
    ax2r.plot(x, Fr, color="#dc2626", lw=1.6, ls="--", label="Froude $\\mathrm{Fr} = |u|/\\sqrt{gH}$")
    ax2r.axhline(1.0, color="#dc2626", lw=0.9, ls=":", alpha=0.6)
    ax2r.set_ylabel("Froude Number $\\mathrm{Fr}$", fontsize=9.5, fontweight="bold", color="#dc2626")
    ax2r.set_ylim(0, 1.8)
    ax2r.tick_params(axis="y", colors="#dc2626")
    ax2.set_title("(b) Centerline Rarefaction Fan & Shock Bore", fontsize=10.2, fontweight="bold", pad=8)

    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2r.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, loc="upper right", fontsize=8.0, frameon=True)

    fig.suptitle("SHEL Mode 2 (Rust fv_hll + Audusse MUSCL) — 2D Partial Dam Break",
                 fontsize=11.5, fontweight="bold", y=1.01, color="#0f172a")
    fig.savefig(FIG_DIR / "dambreak-fv-2d-map.png", bbox_inches="tight", dpi=200)
    plt.close(fig)


def plot_stommel_munk():
    data = json.loads((DATA_DIR / "stommel_munk_gyre.json").read_text())
    nx, ny = int(data["nx"]), int(data["ny"])
    dx, dy = float(data["dx"]), float(data["dy"])
    H0 = float(data["depth0"])

    x_km = ((np.arange(nx) + 0.5) * dx) / 1e3
    y_km = ((np.arange(ny) + 0.5) * dy) / 1e3
    XX, YY = np.meshgrid(x_km, y_km)

    def streamfunction_sv(u_arr, v_arr):
        u2 = np.asarray(u_arr, dtype=np.float64).reshape((ny, nx))
        v2 = np.asarray(v_arr, dtype=np.float64).reshape((ny, nx))
        # Integrate transport ψ(x,y) = -∫_0^y H0 u dy' (and average with ∫_0^x H0 v dx') in Sv
        psi_y = -np.cumsum(u2 * H0 * dy, axis=0) / 1e6
        psi_x = np.cumsum(v2 * H0 * dx, axis=1) / 1e6
        psi = 0.5 * (psi_y + psi_x)
        psi -= np.min(psi)
        return psi, u2, v2

    psi_s, u_s, v_s = streamfunction_sv(data["stommel"]["u_c"], data["stommel"]["v_c"])
    psi_m, u_m, v_m = streamfunction_sv(data["munk"]["u_c"], data["munk"]["v_c"])
    eta_s = np.asarray(data["stommel"]["eta"], dtype=np.float64).reshape((ny, nx)) * 100.0  # cm
    eta_m = np.asarray(data["munk"]["eta"], dtype=np.float64).reshape((ny, nx)) * 100.0     # cm

    vmax = max(float(np.max(np.abs(eta_s))), float(np.max(np.abs(eta_m))), 1e-3)
    print(f"[Rust Gyres] Stommel max|η|={np.max(np.abs(eta_s)):.2f} cm, max|v_W|={np.max(np.abs(v_s[:, :8])):.3f} m/s | Munk max|η|={np.max(np.abs(eta_m)):.2f} cm, max|v_W|={np.max(np.abs(v_m[:, :8])):.3f} m/s")

    fig = plt.figure(figsize=(12.8, 4.9), dpi=200, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.045], wspace=0.18)

    for idx, (ax_i, eta_cm, u2, v2, title, delta_km, col_d, lbl_d) in enumerate([
        (0, eta_s, u_s, v_s, "(a) SHEL Rust — Stommel (1948) Gyre\nLinear Bottom Drag ($\\delta_S = r/\\beta$)",
         data["stommel"]["delta_km"], "#0284c7", "$\\delta_S = 220$ km"),
        (1, eta_m, u_m, v_m, "(b) SHEL Rust — Munk (1950) Gyre\nLateral Viscosity + No-Slip ($\\delta_M = (\\nu/\\beta)^{1/3}$)",
         data["munk"]["delta_km"], "#7c3aed", "$\\delta_M = 232$ km"),
    ]):
        ax = fig.add_subplot(gs[0, ax_i])
        cf = ax.contourf(XX, YY, eta_cm, levels=np.linspace(-vmax, vmax, 31), cmap="RdBu_r", extend="both")
        ax.contour(XX, YY, eta_cm, levels=9, colors="#0f172a", linewidths=0.75, alpha=0.75)
        ax.streamplot(x_km, y_km, u2, v2, color="#1e293b", density=1.1, linewidth=0.85, arrowsize=0.9)
        ax.axvline(delta_km, color=col_d, lw=1.8, ls="--", label=lbl_d)
        ax.set_xlim(0, nx * dx / 1e3)
        ax.set_ylim(0, ny * dy / 1e3)
        ax.set_xlabel("$x$ East [km]", fontsize=9.5, fontweight="bold")
        if idx == 0:
            ax.set_ylabel("$y$ North [km]", fontsize=9.5, fontweight="bold")
        else:
            ax.tick_params(labelleft=False)
        ax.set_title(title, fontsize=10.0, fontweight="bold", pad=8)
        ax.legend(loc="upper right", fontsize=8.2, frameon=True)

    cax = fig.add_subplot(gs[0, 2])
    cb = fig.colorbar(cf, cax=cax)
    cb.set_label("Sea-Surface Elevation $\\eta$ [cm]", fontsize=9.5, fontweight="bold")

    fig.suptitle("SHEL Mode 2 (Rust semi_implicit_adi) — β-Plane Wind-Driven Gyre & Western Boundary Intensification",
                 fontsize=11.3, fontweight="bold", y=1.01, color="#0f172a")
    fig.savefig(FIG_DIR / "stommel-munk-gyre-2d-map.png", bbox_inches="tight", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    plot_ows_papa()
    plot_ekman()
    plot_dambreak()
    plot_stommel_munk()
    print("All 4 Chapter 3 & 4 figures rendered from genuine Rust ShelEngine output!")
