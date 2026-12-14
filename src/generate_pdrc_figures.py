#!/usr/bin/env python3
"""Reproducible Matplotlib figure generator for Tropical PFAS-Free PDRC.

Computes the 2.5-30 um spectral radiance exchange curves (Fig. 4a) and the
100 x 57 2D optical feasibility contour grid over R_solar x broadband eps
(Fig. 4b) directly from src/calc_p03_pdrc_cooling.py, verifies exact numerical
closure against outputs/p03_results_summary.json, and generates all three
publication figures (.svg, .pdf, 600 DPI .png):

  1. fig_p01_nature_mechanism.{svg,pdf,png}
  2. fig_p01_nature_cliff_envelope.{svg,pdf,png}
  3. fig_p01_nature_voc_payback.{svg,pdf,png}

Usage:
  python src/generate_pdrc_figures.py                     # write into figures/
  python src/generate_pdrc_figures.py --out-dir ./tmp_fig # write into custom dir
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import calc_p03_pdrc_cooling as pdrc_model

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "mathtext.fontset": "stixsans",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "font.size": 8.0,
    "axes.titlesize": 8.6,
    "axes.labelsize": 8.2,
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "legend.fontsize": 7.1,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.pad": 3.5,
    "ytick.major.pad": 4.0,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

NPG_NAVY = "#3C5488"
NPG_TINT = "#DCE3F0"
NPG_TEAL = "#00A087"
NPG_RED = "#E64B35"
NPG_SKY = "#4DBBD5"
NPG_SLATE = "#8491B4"
NPG_AMBER = "#B45309"
NPG_DARK = "#1F2937"
NPG_MAROON = "#7A1F2B"


def style_ax(ax, box: bool = False) -> None:
    if not box:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color("#222222")
            ax.spines[sp].set_linewidth(0.75)
    else:
        for sp in ("top", "right", "left", "bottom"):
            ax.spines[sp].set_color("#222222")
            ax.spines[sp].set_linewidth(0.75)
    ax.grid(False)


def panel_lbl(ax, letter: str, x: float = -0.15, y: float = 1.04) -> None:
    ax.text(
        x, y, letter, transform=ax.transAxes, ha="left", va="bottom",
        fontsize=9.5, fontweight="bold", color="#000000",
    )


def box(
    ax, x: float, y: float, w: float, h: float, title: str, body: str,
    fc: str = "#F9FAFB", ec: str = "#3C5488", tc: str = "#111111",
    lw: float = 0.8, tsz: float = 7.4, bsz: float = 7.0,
) -> None:
    p = FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.014",
        facecolor=fc, edgecolor=ec, linewidth=lw,
    )
    ax.add_patch(p)
    ax.text(x + w / 2, y + h * 0.76, title, ha="center", va="center", fontsize=tsz, fontweight="bold", color=tc)
    ax.text(x + w / 2, y + h * 0.34, body, ha="center", va="center", fontsize=bsz, color="#222222", linespacing=1.24)


def arrow(ax, x1: float, y1: float, x2: float, y2: float, color: str = "#222222", lw: float = 1.3) -> None:
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=10, color=color, linewidth=lw))


def save_fig(fig, out_dir: pathlib.Path, stem: str) -> None:
    base = out_dir / stem
    fig.savefig(str(base.with_suffix(".svg")), bbox_inches="tight", pad_inches=0.04)
    fig.savefig(str(base.with_suffix(".pdf")), bbox_inches="tight", pad_inches=0.04)
    fig.savefig(str(base.with_suffix(".png")), dpi=600, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print(f"  [OK FIG] {stem}.svg + .pdf + .png (600 dpi)")


def plot_mechanism(out_dir: pathlib.Path) -> None:
    """Two-panel schematic: 4-layer PFAS-free porous stack & hardware thermal-coupling logic."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.05, 3.85), gridspec_kw={"width_ratios": [1.14, 1.0]})
    fig.subplots_adjust(left=0.01, right=0.99, top=0.96, bottom=0.03, wspace=0.06)
    for ax in (ax1, ax2):
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")

    ax1.text(0.01, 0.99, "a", ha="left", va="top", fontsize=9.5, fontweight="bold", color="#000000")
    ax1.text(0.065, 0.99, "PFAS-free porous stack & tropical radiative exchange", ha="left", va="top", fontsize=7.6, fontweight="bold")
    ax1.add_patch(patches.Rectangle((0.02, 0.81), 0.96, 0.13, fc="#EBF4FA", ec=NPG_NAVY, lw=0.7))
    ax1.text(0.50, 0.875, "Deep space sink (~3 K) | 8–13 μm transparency window", ha="center", va="center", fontsize=7.2, fontweight="bold", color=NPG_NAVY)

    ax1.add_patch(patches.Rectangle((0.02, 0.66), 0.96, 0.14, fc="#F8FAFC", ec="#94A3B8", lw=0.7, ls="--"))
    ax1.text(
        0.46, 0.73,
        "Humid equatorial layer (PWV ~41 mm; 5,119 atm·cm)\n"
        + r"Downward $P_{\mathrm{atm}} \approx 402\;\mathrm{W\,m^{-2}}$ narrows cooling to ~35 $\mathrm{W\,m^{-2}}$",
        ha="center", va="center", fontsize=7.2, color=NPG_RED, fontweight="bold",
    )

    ax1.add_patch(patches.Rectangle((0.03, 0.45), 0.94, 0.065, fc="#E6F4F1", ec=NPG_TEAL, lw=0.8))
    ax1.text(
        0.50, 0.482,
        r"Layer 1: PFAS-free siloxane / nano-$\mathrm{SiO_2}$ shield (target WCA ≥ 150°)",
        ha="center", va="center", fontsize=7.2, fontweight="bold", color=NPG_TEAL,
    )

    ax1.add_patch(patches.Rectangle((0.03, 0.24), 0.94, 0.21, fc="white", ec=NPG_NAVY, lw=0.9))
    pore_coords = [
        (0.08, 0.275, 0.013), (0.14, 0.270, 0.010), (0.21, 0.278, 0.014), (0.29, 0.272, 0.011),
        (0.37, 0.276, 0.013), (0.45, 0.270, 0.010), (0.54, 0.277, 0.014), (0.62, 0.272, 0.011),
        (0.70, 0.276, 0.013), (0.78, 0.270, 0.010), (0.85, 0.278, 0.014), (0.91, 0.272, 0.011),
    ]
    for px, py, pr in pore_coords:
        ax1.add_patch(plt.Circle((px, py), pr, fc="#E2E8F0", ec=NPG_NAVY, lw=0.45))
    ax1.text(
        0.50, 0.375,
        r"Layers 2–3 (200–300 μm): $\mathrm{BaSO_4}$ / $\mathrm{SiO_2}$ / $h$-BN + 0.2–5 μm pores" + "\n"
        + r"Mie scatter (target $R_{\mathrm{solar}} \geq 0.970$) + phonon emission (ε ≥ 0.90)",
        ha="center", va="center", fontsize=7.2, fontweight="bold", color="#111111",
    )

    ax1.add_patch(patches.Rectangle((0.03, 0.16), 0.94, 0.08, fc="#E5E7EB", ec="#4B5563", lw=0.7))
    ax1.text(0.50, 0.20, "Layer 4: ISO 12944 C4/C5M epoxy primer on steel skin", ha="center", va="center", fontsize=7.1, color="#111111")

    arrow(ax1, 0.22, 0.65, 0.28, 0.52, color=NPG_AMBER, lw=1.6)
    arrow(ax1, 0.28, 0.52, 0.34, 0.65, color=NPG_AMBER, lw=1.6)
    ax1.text(0.11, 0.585, "Solar\n0.3–2.5 μm", ha="center", va="center", fontsize=7.1, color=NPG_AMBER, fontweight="bold")

    arrow(ax1, 0.93, 0.52, 0.93, 0.81, color=NPG_TEAL, lw=1.7)
    ax1.text(0.79, 0.585, "LWIR out\n8–13 μm", ha="center", va="center", fontsize=7.1, color=NPG_TEAL, fontweight="bold")

    ax1.add_patch(FancyBboxPatch((0.03, 0.02), 0.94, 0.11, boxstyle="round,pad=0.01", fc="#FDF2F2", ec=NPG_RED, lw=0.75))
    ax1.text(
        0.50, 0.075,
        r"Fouling cliff: −0.050 $R_{\mathrm{solar}}$ adds +50 $\mathrm{W\,m^{-2}}$ noon load," + "\n"
        + r"erasing cooling below $R_{\mathrm{solar}} = 0.970$ (unverified hypothesis).",
        ha="center", va="center", fontsize=7.2, color=NPG_RED,
    )

    ax2.text(0.01, 0.99, "b", ha="left", va="top", fontsize=9.5, fontweight="bold", color="#000000")
    ax2.text(0.07, 0.99, "Thermal-coupling hardware pivot", ha="left", va="top", fontsize=7.6, fontweight="bold")
    box(
        ax2, 0.02, 0.67, 0.96, 0.26, r"REJECTED: Insulated SG Roof ($U = 0.5\;\mathrm{W\,m^{-2}\,K^{-1}}$)",
        "Insulation decouples cooling from indoor chillers.\n"
        + r"10,000 $\mathrm{m^2}$ roof saves 20,232 kWh/yr (8.17 t $\mathrm{CO_2}$/yr)" + "\n"
        + "→ 37.1-yr payback; fails MAS SLGS materiality.",
        fc="#FDF2F2", ec=NPG_RED, tc=NPG_MAROON, tsz=7.2, bsz=7.2,
    )
    box(
        ax2, 0.02, 0.35, 0.96, 0.26, r"TARGET A: Outdoor 40-ft BESS ($U = 1.2\;\mathrm{W\,m^{-2}\,K^{-1}}$)",
        r"75 $\mathrm{m^2}$ steel skin coupled directly to HVAC." + "\n"
        + "Skin drops 41.9 → 29.3 °C (1,377 kWh/yr vs grey).\n"
        + "Viable via OEM pre-coating (1.8–3.0 yr payback).",
        fc="#EBF5F3", ec=NPG_TEAL, tc="#0F6B5B", tsz=7.2, bsz=7.2,
    )
    box(
        ax2, 0.02, 0.03, 0.96, 0.26, r"TARGET B: Un-VRU'd 10 m VOC Tank ($U = 4.0$)",
        "Diurnal swing drives EPA AP-42 breathing losses.\n"
        + "Fresh PDRC cuts toluene −48.0% vs white (−82.1% grey).\n"
        + r"Needs ≥ USD 5/kg specialty solvents & $R_{\mathrm{solar}} > 0.95$.",
        fc="#EEF2F7", ec=NPG_NAVY, tc=NPG_NAVY, tsz=7.2, bsz=7.2,
    )

    save_fig(fig, out_dir, "fig_p01_nature_mechanism")


def plot_cliff_and_envelope(p03: dict, out_dir: pathlib.Path) -> None:
    """Four-panel (2x2) thermal & envelope composite computed from calc_p03_pdrc_cooling.py:
    a: Spectral radiance exchange (2.5-30 um, Dry desert vs Singapore clear sky)
    b: 2D (R_solar x broadband eps -> P_net) feasibility contour in Singapore clear sky
    c: 10,000 m2 Singapore roof U-value decoupling
    d: 40-ft BESS annual HVAC electricity savings."""
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(7.05, 5.25))
    fig.subplots_adjust(left=0.095, right=0.885, top=0.925, bottom=0.095, wspace=0.35, hspace=0.42)

    # --- Panel a: Exact spectral radiance exchange (2.5-30 um) ---
    lam_um = pdrc_model.LAM_UM
    lam_m = pdrc_model.LAM_M
    eps_s = pdrc_model.surface_emissivity(lam_um, 0.95, 0.95)
    inv_cos = (1.0 / pdrc_model.COS_THETA)[:, None]

    def spec_fluxes(t_amb_c: float, tau_w: float, tau_s: float):
        t_k = t_amb_c + 273.15
        tau_z = pdrc_model.atm_zenith_transmittance(lam_um, tau_w, tau_s, 0.03)
        eps_atm_ang = 1.0 - (tau_z[None, :] ** inv_cos)
        ang_int = np.trapezoid(eps_atm_ang * pdrc_model.ANG_WEIGHT[:, None], pdrc_model.THETA, axis=0)
        i_amb = pdrc_model.planck_spectral_radiance(lam_m, t_k)
        p_rad_m = np.pi * eps_s * i_amb          # W m^-2 m^-1
        p_atm_m = eps_s * i_amb * ang_int        # W m^-2 m^-1
        # Exact full-band (2.5-50 um) integral verification against frozen JSON (R=0.984, G=1000)
        p_net_check = float(np.trapezoid(p_rad_m - p_atm_m, lam_m)) - (1.0 - 0.984) * 1000.0
        return p_rad_m * 1e-6, p_atm_m * 1e-6, p_net_check  # W m^-2 um^-1

    p_rad_dry, p_atm_dry, pnet_dry = spec_fluxes(30.0, 0.85, 0.45)
    p_rad_sg, p_atm_sg, pnet_sg = spec_fluxes(32.0, 0.50, 0.04)
    cr = p03["climate_regime_comparison"]
    ref_dry = next(r for r in cr if r["regime"] == "dry_desert_clear" and r["emitter"] == "broadband_pdrc_984")
    ref_sg = next(r for r in cr if r["regime"] == "sg_tropical_clear" and r["emitter"] == "broadband_pdrc_984")
    assert abs(round(pnet_dry, 2) - ref_dry["p_net_at_tamb_w_m2"]) == 0.0, "Dry spectral integral mismatch"
    assert abs(round(pnet_sg, 2) - ref_sg["p_net_at_tamb_w_m2"]) == 0.0, "SG spectral integral mismatch"

    m30 = lam_um <= 30.0
    lw_um = lam_um[m30]
    m_win = (lw_um >= 8.0) & (lw_um <= 13.0)
    ax1.axvline(8.0, color="#888888", ls=":", lw=0.7, zorder=1)
    ax1.axvline(13.0, color="#888888", ls=":", lw=0.7, zorder=1)
    ax1.fill_between(lw_um, p_atm_dry[m30], p_rad_dry[m30], where=m_win, color="#A8DDD2", alpha=0.58, zorder=1)
    ax1.fill_between(lw_um, p_atm_sg[m30], p_rad_sg[m30], where=m_win, color=NPG_NAVY, alpha=0.28, zorder=2)
    ax1.plot(lw_um, p_rad_dry[m30], color="#666666", lw=0.75, ls=":", zorder=3)
    ax1.plot(lw_um, p_rad_sg[m30], color="#111111", lw=1.35, label="Surface (32 °C, ε = 0.95)", zorder=4)
    ax1.plot(lw_um, p_atm_sg[m30], color=NPG_RED, lw=1.20, label="SG clear (35.4 W/m²)", zorder=4)
    ax1.plot(lw_um, p_atm_dry[m30], color=NPG_TEAL, lw=1.15, ls="--", label="Dry desert (107.4 W/m²)", zorder=4)
    ax1.text(10.5, 39.6, "8–13 μm\nwindow", ha="center", va="top", fontsize=6.7, fontweight="bold", color=NPG_NAVY)
    ax1.set_xlim(3.5, 30.0)
    ax1.set_ylim(0, 41.2)
    ax1.set_xlabel("Wavelength, λ (μm)", fontsize=7.8)
    ax1.set_ylabel("Spectral flux (" + r"$\mathrm{W\,m^{-2}}$" + " μm" + r"$^{-1}$" + ")", fontsize=7.8)
    ax1.legend(loc="upper right", fontsize=6.5, handlelength=1.25, borderaxespad=0.20, labelspacing=0.25)
    style_ax(ax1, box=False)
    panel_lbl(ax1, "a", x=-0.16, y=1.05)

    # --- Panel b: 2D Optical Feasibility Contour (R_solar x broadband eps -> P_net) ---
    t_sg_k = 32.0 + 273.15

    def exact_net_ir(e_val: float) -> float:
        return pdrc_model.compute_radiative_fluxes(
            t_sg_k, t_sg_k, float(e_val), float(e_val), 0.50, 0.04, cloud_fraction=0.0
        )["net_ir_at_ts_w_m2"]

    # Verify exact closure against all 7 R_solar anchors and all 4 emittance anchors in frozen JSON
    net_ir_095 = exact_net_ir(0.95)
    for row in p03["solar_reflectance_sensitivity_sg"]:
        p_chk = round(net_ir_095 - (1.0 - row["r_solar"]) * 1000.0, 2)
        assert abs(p_chk - row["broadband_p_net_tamb_w_m2"]) == 0.0, f"R_solar anchor mismatch: {row['r_solar']}"
    for row in p03["emittance_hc_sweep"]:
        p_chk = round(exact_net_ir(row["eps_8_13"]) - (1.0 - 0.975) * 1000.0, 2)
        assert abs(p_chk - row["broadband_p_net_tamb_w_m2"]) == 0.0, f"Emittance anchor mismatch: {row['eps_8_13']}"

    r_vec = np.linspace(0.83, 1.00, 100)
    e_vec = np.linspace(0.70, 0.98, 57)
    net_ir_vec = np.array([exact_net_ir(ev) for ev in e_vec])
    rr, ee = np.meshgrid(r_vec, e_vec)
    zz = net_ir_vec[:, None] - (1.0 - rr) * 1000.0

    div_cmap = LinearSegmentedColormap.from_list(
        "npg_div_cool",
        ["#C0392B", "#E64B35", "#F39C8A", "#FDECE8", "#FFFFFF", "#CFECE6", "#66C7B5", "#00A087"],
    )
    levels = [-120, -90, -60, -30, -15, 0, 10, 20, 30, 40, 50]
    norm = TwoSlopeNorm(vmin=-120, vcenter=0.0, vmax=50)
    cf = ax2.contourf(rr, ee, zz, levels=levels, cmap=div_cmap, norm=norm, extend="both")
    cs0 = ax2.contour(rr, ee, zz, levels=[0.0], colors=["#111111"], linewidths=[1.45], zorder=4)
    ax2.clabel(cs0, fmt={0.0: "0"}, fontsize=7.0, inline=True, inline_spacing=2, manual=[(0.958, 0.77)])

    # Overlaid baseline reference anchors (broadband eps = 0.95)
    anchors_b = [
        (0.985, 0.95, "Fresh\n0.985", (0.996, 0.855), "right", NPG_NAVY),
        (0.970, 0.95, "Cutoff\n0.970", (0.977, 0.755), "center", NPG_NAVY),
        (0.941, 0.95, "Nie\n0.941", (0.918, 0.850), "center", "#222222"),
        (0.860, 0.95, "Aged*\n0.860", (0.865, 0.850), "center", NPG_MAROON),
    ]
    for rx, ex, txt, (tx, ty), ha_a, col in anchors_b:
        ax2.plot(rx, ex, "o", color=col, ms=3.8, mec="white", mew=0.5, zorder=6)
        ax2.annotate(
            txt, xy=(rx, ex), xytext=(tx, ty),
            ha=ha_a, va="center", fontsize=6.4, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=col, lw=0.45, alpha=0.88),
            arrowprops=dict(arrowstyle="->", color=col, lw=0.65, shrinkA=1, shrinkB=2.5),
            zorder=7,
        )

    ax2.set_xlim(0.83, 1.00)
    ax2.set_ylim(0.70, 0.98)
    ax2.set_xticks([0.84, 0.88, 0.92, 0.96, 1.00])
    ax2.set_xlabel(r"Solar reflectance, $R_{\mathrm{solar}}$ (−)", fontsize=7.8)
    ax2.set_ylabel("Broadband ε (ε" + r"$_{\mathrm{8–13}}$" + " = ε" + r"$_{\mathrm{out}}$" + ")", fontsize=7.6)
    ax2.set_title(
        r"$T_{\mathrm{s}} = T_{\mathrm{amb}} = 32$" + " °C, " + r"$G = 1,000\;\mathrm{W\,m^{-2}}$",
        fontsize=7.5, pad=4.0, color="#222222",
    )
    style_ax(ax2, box=True)
    panel_lbl(ax2, "b", x=-0.16, y=1.05)

    # External right colourbar axis
    pos2 = ax2.get_position()
    cax = fig.add_axes([pos2.x1 + 0.014, pos2.y0, 0.017, pos2.height])
    cb = fig.colorbar(cf, cax=cax, ticks=[-120, -60, 0, 20, 40])
    cb.ax.tick_params(labelsize=6.6, width=0.6, length=2.5, pad=2.0)
    cb.outline.set_linewidth(0.65)
    cb.set_label(r"$P_{\mathrm{net}}$ ($\mathrm{W\,m^{-2}}$)", fontsize=7.6, labelpad=3.0)

    # --- Panel c: 10,000 m² Singapore roof U-value decoupling ---
    u_rows = p03["building_roof_engineering_check"]["coupled_envelope_u_value_cases"]
    us = [str(r["u_roof_w_m2k"]) for r in u_rows]
    co2_w = [r["fresh_pdrc_vs_conv_white"]["co2_t_yr"] for r in u_rows]
    pb_w = [r["fresh_pdrc_vs_conv_white"]["payback_yr"] for r in u_rows]
    cols = [NPG_RED if u == "0.5" else NPG_NAVY for u in us]
    bars = ax3.bar(us, co2_w, width=0.56, color=cols, edgecolor="#111111", lw=0.75)
    ax3.axhline(92.16, color=NPG_RED, ls="--", lw=1.0, label="Refuted uncoupled claim (92.2 t/yr)")
    for b, pb in zip(bars, pb_w):
        h = b.get_height()
        ax3.text(b.get_x() + b.get_width() / 2, h + 2.6, f"{h:.1f} t\n({pb:.0f} yr)", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#111111")
    ax3.set_xlabel(r"Roof transmittance, $U$ ($\mathrm{W\,m^{-2}\,K^{-1}}$)", fontsize=7.8)
    ax3.set_ylabel(r"Avoided $\mathrm{CO_2}$ vs white ($\mathrm{t\,yr^{-1}}$)", fontsize=7.8)
    ax3.set_ylim(0, 114)
    ax3.legend(loc="upper left", bbox_to_anchor=(0.0, 0.99), fontsize=7.0, handlelength=1.2)
    style_ax(ax3, box=False)
    panel_lbl(ax3, "c", x=-0.16, y=1.03)

    # --- Panel d: 40-ft BESS annual HVAC electricity savings ---
    bess = p03["outdoor_bess_enclosure_scenario"]
    bess650 = bess["clear_sky_650w_sensitivity"]
    cats_b = ["vs Aged grey\n(41.9 → 29.3 °C)", "vs Good white\n(33.6 → 29.3 °C)"]
    s450 = [round(bess["elec_saved_vs_grey_kwh_yr"]), round(bess["elec_saved_vs_white_kwh_yr"])]
    s650 = [round(bess650["elec_saved_vs_grey_kwh_yr"]), round(bess650["elec_saved_vs_white_kwh_yr"])]
    xb = np.arange(2)
    wb = 0.32
    bb1 = ax4.bar(xb - wb / 2, s450, wb, color=NPG_NAVY, edgecolor="#111111", lw=0.75, label=r"Mean $G = 450\;\mathrm{W\,m^{-2}}$")
    bb2 = ax4.bar(xb + wb / 2, s650, wb, color=NPG_TEAL, edgecolor="#111111", lw=0.75, label=r"Clear $G = 650\;\mathrm{W\,m^{-2}}$")
    for grp in (bb1, bb2):
        for b in grp:
            h = b.get_height()
            ax4.text(b.get_x() + b.get_width() / 2, h + 45, f"{h:,}", ha="center", va="bottom", fontsize=7.1, fontweight="bold", color="#111111")
    ax4.set_xticks(xb)
    ax4.set_xticklabels(cats_b, fontsize=7.1)
    ax4.set_ylabel(r"40-ft BESS HVAC saved ($\mathrm{kWh\,yr^{-1}}$)", fontsize=7.8)
    ax4.set_ylim(0, 2380)
    ax4.legend(loc="upper right", fontsize=7.5, handlelength=1.1)
    style_ax(ax4, box=False)
    panel_lbl(ax4, "d", x=-0.16, y=1.03)

    save_fig(fig, out_dir, "fig_p01_nature_cliff_envelope")


def plot_voc_and_payback(p03: dict, out_dir: pathlib.Path) -> None:
    """Two-panel supplementary figure: EPA AP-42 toluene standing losses & preliminary payback sensitivity."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.05, 3.05))
    fig.subplots_adjust(left=0.10, right=0.98, top=0.90, bottom=0.17, wspace=0.46)

    v_rows = p03["voc_tank_breathing_loss_sensitivity"]
    labels = ["Aged\ngrey", "Aged\nwhite", "Good\nwhite", "Fouled\nPDRC", "Fresh\nPDRC"]
    losses = [r["toluene_standing_loss_kg_yr"] for r in v_rows]
    cols = [NPG_SLATE, NPG_TINT, NPG_NAVY, NPG_AMBER, NPG_TEAL]
    bars = ax1.bar(labels, losses, width=0.56, color=cols, edgecolor="#111111", lw=0.75)
    bars[1].set_edgecolor(NPG_NAVY)
    for b, v in zip(bars, losses):
        ax1.text(b.get_x() + b.get_width() / 2, v + 34, f"{v:.0f}", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#111111")
    ax1.annotate(
        "−48.0% vs white\n(−82.1% vs grey)", xy=(4, 385), xytext=(2.85, 1300),
        fontsize=7.0, fontweight="bold", color=NPG_TEAL, ha="center",
        arrowprops=dict(arrowstyle="->", color=NPG_TEAL, lw=0.8),
    )
    ax1.annotate(
        "Fouled: −10.9%", xy=(3, 565), xytext=(1.95, 970),
        fontsize=7.0, fontweight="bold", color=NPG_AMBER, ha="center",
        arrowprops=dict(arrowstyle="->", color=NPG_AMBER, lw=0.8),
    )
    ax1.set_ylabel(r"Toluene standing loss ($\mathrm{kg\,yr^{-1}}$)")
    ax1.set_ylim(0, 1740)
    ax1.tick_params(axis="x", labelsize=7.0)
    style_ax(ax1, box=False)
    panel_lbl(ax1, "a", x=-0.16, y=1.03)

    cases = [
        "Tank (USD 5/kg)\nvs aged white",
        "Tank (USD 5/kg)\nvs good white",
        "BESS OEM\nvs grey",
        "BESS retrofit\nvs grey",
        "BESS retrofit\nvs white",
        "Tank (USD 1/kg)\nvs good white",
    ]
    pbs = [1.1, 2.6, 3.0, 5.4, 16.0, 25.7]
    cols2 = [NPG_TEAL, NPG_TEAL, NPG_NAVY, NPG_AMBER, NPG_RED, NPG_MAROON]
    y = np.arange(len(cases))
    b2 = ax2.barh(y, pbs, height=0.58, color=cols2, edgecolor="#111111", lw=0.75)
    ax2.axvline(3.0, color="#222222", ls="--", lw=0.9, label="Industrial gate (3 yr)")
    for b, v in zip(b2, pbs):
        cy = b.get_y() + b.get_height() / 2
        if v < 2.2:
            ax2.annotate(
                f"{v:.1f} yr", xy=(v + 0.15, cy), xytext=(4.3, cy), va="center",
                fontsize=7.2, fontweight="bold", color="#111111",
                arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6),
            )
        else:
            ax2.text(max(v + 0.65, 3.5), cy, f"{v:.1f} yr", va="center", fontsize=7.2, fontweight="bold", color="#111111")
    ax2.set_yticks(y)
    ax2.set_yticklabels(cases, fontsize=7.0)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 32)
    ax2.set_xlabel("Base simple payback (yr)")
    ax2.legend(loc="upper right", fontsize=7.0, handlelength=1.4)
    style_ax(ax2, box=False)
    panel_lbl(ax2, "b", x=-0.26, y=1.03)

    save_fig(fig, out_dir, "fig_p01_nature_voc_payback")


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate Tropical PDRC publication figures from frozen solver outputs.")
    parser.add_argument(
        "--json",
        type=pathlib.Path,
        default=REPO_ROOT / "outputs" / "p03_results_summary.json",
        help="Path to p03_results_summary.json (default: outputs/p03_results_summary.json)",
    )
    parser.add_argument(
        "--out-dir",
        type=pathlib.Path,
        default=REPO_ROOT / "figures",
        help="Output directory for SVG/PDF/PNG figures (default: figures/)",
    )
    args = parser.parse_args()

    p03 = json.loads(args.json.read_text(encoding="utf-8"))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Loaded baseline JSON: {args.json}")
    plot_mechanism(args.out_dir)
    plot_cliff_and_envelope(p03, args.out_dir)
    plot_voc_and_payback(p03, args.out_dir)
    print("All 3 PDRC publication figures generated and anchor assertions passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
