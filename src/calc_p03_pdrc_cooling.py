"""
Project 03: Space-Radiative Cooling Metamaterial
First-Principles Spectral Radiative Heat Balance, Tropical Attenuation,
Building Envelope U-Value Coupling, SLL Materiality, and VOC Tank / BESS Checks.

Author: Agent 3 (Project 03)
Python: 3.12 (numpy, scipy, json, math only)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import brentq

# =============================================================================
# 1. PHYSICAL CONSTANTS (Exact SI 2019 redefinition)
# =============================================================================
H_PLANCK = 6.62607015e-34       # J*s
C_LIGHT = 2.99792458e8          # m/s
K_BOLTZ = 1.380649e-23          # J/K
SIGMA_SB = 5.670374419e-8       # W/(m^2*K^4)
R_GAS = 8.314462618             # J/(mol*K)

# Spectral wavelength grid: 2.5 to 50.0 um (covers 97.03% of 305.15 K blackbody flux)
LAM_UM = np.linspace(2.5, 50.0, 2000)
LAM_M = LAM_UM * 1e-6

# Polar angle grid for hemispherical integration: 0 to pi/2 (avoid exact pi/2 singularity)
THETA = np.linspace(0.0, np.pi / 2.0 - 1e-4, 90)
COS_THETA = np.cos(THETA)
SIN_THETA = np.sin(THETA)
# Hemispherical weight = 2 * pi * sin(theta) * cos(theta) * dtheta (integrates to pi)
ANG_WEIGHT = 2.0 * np.pi * SIN_THETA * COS_THETA


def planck_spectral_radiance(lam_m: np.ndarray, temp_k: float) -> np.ndarray:
    """Spectral blackbody radiance I_{b,lambda}(T) in W/(m^2 * sr * m)."""
    c1 = 2.0 * H_PLANCK * (C_LIGHT ** 2)
    c2 = (H_PLANCK * C_LIGHT) / K_BOLTZ
    exponent = np.clip(c2 / (lam_m * temp_k), 0.0, 700.0)
    return c1 / ((lam_m ** 5) * np.expm1(exponent))


def atm_zenith_transmittance(lam_um: np.ndarray, tau_win: float, tau_sec: float, tau_out: float = 0.03) -> np.ndarray:
    """
    Piecewise-smooth spectral zenith transmittance model across 2.5-50 um:
    - Primary atmospheric window: 8.0-13.0 um (with 9.4-9.8 um O3 absorption dip ~0.65x)
    - Secondary window: 16.0-22.0 um (open in dry desert, closed in humid tropics)
    - Opaque H2O / CO2 bands: <8 um, 13-16 um, >22 um
    Literature-calibrated to MODTRAN Tropical (5,119.4 atm-cm) vs Dry/Subarctic profiles
    and Berdahl & Martin (1984) clear-sky total emissivity.
    """
    tau = np.full_like(lam_um, tau_out, dtype=float)
    # Smooth window edges (0.25 um transition)
    w1 = 0.5 * (np.tanh((lam_um - 8.0) / 0.25) - np.tanh((lam_um - 13.0) / 0.25))
    # Ozone 9.6 um notch (~15-30% absorption in 9.3-9.9 um)
    o3_notch = 1.0 - 0.22 * np.exp(-((lam_um - 9.6) / 0.35) ** 2)
    w2 = 0.5 * (np.tanh((lam_um - 16.5) / 0.4) - np.tanh((lam_um - 21.5) / 0.4))
    tau = np.clip(tau + w1 * (tau_win * o3_notch - tau_out) + w2 * (tau_sec - tau_out), 0.005, 0.98)
    return tau


def surface_emissivity(lam_um: np.ndarray, eps_win: float, eps_out: float) -> np.ndarray:
    """Spectral surface emissivity: broadband (eps_out == eps_win) or selective (eps_out << eps_win)."""
    w1 = 0.5 * (np.tanh((lam_um - 8.0) / 0.20) - np.tanh((lam_um - 13.0) / 0.20))
    return np.clip(eps_out + w1 * (eps_win - eps_out), 0.01, 0.99)


def compute_radiative_fluxes(
    t_surf_k: float,
    t_amb_k: float,
    eps_win: float,
    eps_out: float,
    tau_win: float,
    tau_sec: float,
    tau_out: float = 0.03,
    cloud_fraction: float = 0.0,
    cloud_base_temp_offset_k: float = -8.0,
) -> Dict[str, float]:
    """
    Compute hemispherical spectral radiative cooling terms:
      P_rad(T_s), P_atm(T_amb, PWV, clouds), and spectral band breakdown.
    Under cloudy fraction f_c, downwelling radiance blends clear-sky radiance with
    optically thick cloud base emission at T_cloud = T_amb + cloud_base_temp_offset_k.
    """
    tau_z = atm_zenith_transmittance(LAM_UM, tau_win, tau_sec, tau_out)
    eps_s = surface_emissivity(LAM_UM, eps_win, eps_out)

    # Angular atmospheric emissivity: 1 - tau_z^(1/cos(theta))
    # Shape: (n_theta, n_lam)
    inv_cos = (1.0 / COS_THETA)[:, None]
    eps_atm_ang = 1.0 - (tau_z[None, :] ** inv_cos)

    # Clear-sky radiance I_atm_clear and cloud-base radiance
    i_surf = planck_spectral_radiance(LAM_M, t_surf_k)
    i_amb = planck_spectral_radiance(LAM_M, t_amb_k)
    i_cloud = planck_spectral_radiance(LAM_M, t_amb_k + cloud_base_temp_offset_k)

    # Surface emission (isotropic hemispherical: integral over angle gives pi)
    p_rad_spec = np.pi * eps_s * i_surf
    p_rad = float(np.trapezoid(p_rad_spec, LAM_M))

    # Clear-sky downwelling absorbed by surface
    ang_int_eps_atm = np.trapezoid(eps_atm_ang * ANG_WEIGHT[:, None], THETA, axis=0)
    p_atm_clear_spec = eps_s * i_amb * ang_int_eps_atm
    p_atm_cloud_spec = np.pi * eps_s * i_cloud * 0.96  # clouds ~0.96 emissivity

    p_atm_spec = (1.0 - cloud_fraction) * p_atm_clear_spec + cloud_fraction * p_atm_cloud_spec
    p_atm = float(np.trapezoid(p_atm_spec, LAM_M))

    # Effective sky emissivity (defined relative to blackbody at T_amb over full band)
    p_bb_amb = float(np.trapezoid(np.pi * i_amb, LAM_M))
    p_sky_down_bb = float(
        np.trapezoid(
            (1.0 - cloud_fraction) * i_amb * ang_int_eps_atm
            + cloud_fraction * np.pi * i_cloud * 0.96,
            LAM_M,
        )
    )
    eps_sky_eff = p_sky_down_bb / p_bb_amb

    # Band decomposition (8-13 um vs outside 8-13 um)
    mask_win = (LAM_UM >= 8.0) & (LAM_UM <= 13.0)
    p_rad_win = float(np.trapezoid(p_rad_spec[mask_win], LAM_M[mask_win]))
    p_atm_win = float(np.trapezoid(p_atm_spec[mask_win], LAM_M[mask_win]))
    p_rad_out = p_rad - p_rad_win
    p_atm_out = p_atm - p_atm_win

    return {
        "p_rad_w_m2": p_rad,
        "p_atm_w_m2": p_atm,
        "p_rad_win_8_13_w_m2": p_rad_win,
        "p_atm_win_8_13_w_m2": p_atm_win,
        "p_rad_out_w_m2": p_rad_out,
        "p_atm_out_w_m2": p_atm_out,
        "net_ir_at_ts_w_m2": p_rad - p_atm,
        "eps_sky_eff": eps_sky_eff,
    }


def net_cooling_power(
    t_surf_k: float,
    t_amb_k: float,
    r_solar: float,
    g_solar: float,
    h_c: float,
    eps_win: float,
    eps_out: float,
    tau_win: float,
    tau_sec: float,
    cloud_fraction: float = 0.0,
) -> float:
    rad = compute_radiative_fluxes(
        t_surf_k, t_amb_k, eps_win, eps_out, tau_win, tau_sec, cloud_fraction=cloud_fraction
    )
    p_solar = (1.0 - r_solar) * g_solar
    p_nonrad = h_c * (t_amb_k - t_surf_k)
    return rad["p_rad_w_m2"] - rad["p_atm_w_m2"] - p_solar - p_nonrad


def solve_equilibrium_temp(
    t_amb_k: float,
    r_solar: float,
    g_solar: float,
    h_c: float,
    eps_win: float,
    eps_out: float,
    tau_win: float,
    tau_sec: float,
    cloud_fraction: float = 0.0,
) -> float:
    """Solve P_net(T_s) = 0 for steady-state surface temperature T_s [K]."""
    def residual(ts_k: float) -> float:
        return net_cooling_power(
            ts_k, t_amb_k, r_solar, g_solar, h_c, eps_win, eps_out, tau_win, tau_sec, cloud_fraction
        )
    return float(brentq(residual, t_amb_k - 40.0, t_amb_k + 80.0))


def solve_coupled_roof_temp(
    t_amb_k: float,
    t_in_k: float,
    r_solar: float,
    g_solar: float,
    h_c_ext: float,
    u_cond: float,
    eps_win: float,
    eps_out: float,
    tau_win: float,
    tau_sec: float,
    cloud_fraction: float = 0.0,
) -> Tuple[float, float]:
    """
    Solve coupled exterior roof surface balance including conduction into building:
      P_rad(T_s) - P_atm(T_amb) + h_c_ext*(T_s - T_amb) + U_cond*(T_s - T_in) - (1-R_solar)*G = 0
    Returns (T_s [K], q_in_building [W/m^2]).
    """
    def residual(ts_k: float) -> float:
        rad = compute_radiative_fluxes(
            ts_k, t_amb_k, eps_win, eps_out, tau_win, tau_sec, cloud_fraction=cloud_fraction
        )
        p_solar = (1.0 - r_solar) * g_solar
        q_conv_out = h_c_ext * (ts_k - t_amb_k)
        q_cond_in = u_cond * (ts_k - t_in_k)
        return rad["p_rad_w_m2"] - rad["p_atm_w_m2"] + q_conv_out + q_cond_in - p_solar

    ts_k = float(brentq(residual, t_in_k - 30.0, t_amb_k + 80.0))
    q_in = u_cond * (ts_k - t_in_k)
    return ts_k, q_in


def antoine_vp_kpa(temp_c: float, a: float, b: float, c: float) -> float:
    """
    Antoine equation: log10(P_mmHg) = A - B / (T_C + C), converted to kPa (1 mmHg = 0.1333223874 kPa).
    """
    log10_p_mmhg = a - b / (temp_c + c)
    p_mmhg = 10.0 ** log10_p_mmhg
    return p_mmhg * 0.1333223874


def main() -> None:
    results: Dict = {
        "metadata": {
            "project": "Project 03 — Space-Radiative Cooling Metamaterial",
            "script": "calc_p03_pdrc_cooling.py",
            "python_version": "3.12",
            "provenance_legend": {
                "measured": "Direct official SG or laboratory physical measurements",
                "literature_derived": "Parameters extracted from verified peer-reviewed papers or EPA/NIST/EMA/MAS documents",
                "assumed": "Engineering boundary conditions & parametric assumptions explicitly stated",
                "hypothetical": "Scenario/projection runs for stress-testing performance boundaries",
            },
        }
    }

    # -------------------------------------------------------------------------
    # A. Climate Regimes Comparison (Dry Desert vs Singapore Clear vs SG Cloudy)
    # -------------------------------------------------------------------------
    regimes = {
        "dry_desert_clear": {
            "label": "Dry Desert Clear-Sky (PWV ~10 mm / ~1,244 atm-cm)",
            "t_amb_c": 30.0,
            "g_solar": 1000.0,
            "tau_win": 0.85,
            "tau_sec": 0.45,
            "cloud_fraction": 0.0,
            "provenance": "literature_derived (MODTRAN desert profile / Raman 2014 / Berdahl-Martin Td~5C)",
        },
        "sg_tropical_clear": {
            "label": "Singapore Tropical Clear-Sky (PWV ~41 mm / 5,119.4 atm-cm)",
            "t_amb_c": 32.0,
            "g_solar": 1000.0,
            "tau_win": 0.50,
            "tau_sec": 0.04,
            "cloud_fraction": 0.0,
            "provenance": "literature_derived (MODTRAN Tropical 5,119.4 atm-cm, Nwaji 2024; Han 2020/2022)",
        },
        "sg_tropical_partly_cloudy": {
            "label": "Singapore Tropical Partly Cloudy (PWV ~41 mm + 35% cloud cover)",
            "t_amb_c": 31.0,
            "g_solar": 750.0,
            "tau_win": 0.48,
            "tau_sec": 0.04,
            "cloud_fraction": 0.35,
            "provenance": "assumed/hypothetical tropical daytime cloud-forcing scenario",
        },
    }

    # Reference high-performance broadband vs selective emitter at R_solar = 0.984 (Han et al. 2022)
    emitters = {
        "broadband_pdrc_984": {"eps_win": 0.95, "eps_out": 0.95, "r_solar": 0.984, "label": "Broadband PDRC (R=0.984, eps=0.95, Han 2022 BaSO4/PVDF)"},
        "selective_pdrc_984": {"eps_win": 0.95, "eps_out": 0.10, "r_solar": 0.984, "label": "Ideal Selective PDRC (R=0.984, eps_8-13=0.95, eps_out=0.10)"},
    }

    climate_comparison = []
    for r_key, r_cfg in regimes.items():
        t_amb_k = r_cfg["t_amb_c"] + 273.15
        for e_key, e_cfg in emitters.items():
            rad_amb = compute_radiative_fluxes(
                t_amb_k, t_amb_k, e_cfg["eps_win"], e_cfg["eps_out"],
                r_cfg["tau_win"], r_cfg["tau_sec"], cloud_fraction=r_cfg["cloud_fraction"]
            )
            p_solar = (1.0 - e_cfg["r_solar"]) * r_cfg["g_solar"]
            p_net_amb = rad_amb["net_ir_at_ts_w_m2"] - p_solar

            t_eq_hc0 = solve_equilibrium_temp(
                t_amb_k, e_cfg["r_solar"], r_cfg["g_solar"], 0.0,
                e_cfg["eps_win"], e_cfg["eps_out"], r_cfg["tau_win"], r_cfg["tau_sec"],
                cloud_fraction=r_cfg["cloud_fraction"]
            )
            t_eq_hc6 = solve_equilibrium_temp(
                t_amb_k, e_cfg["r_solar"], r_cfg["g_solar"], 6.0,
                e_cfg["eps_win"], e_cfg["eps_out"], r_cfg["tau_win"], r_cfg["tau_sec"],
                cloud_fraction=r_cfg["cloud_fraction"]
            )
            t_eq_hc12 = solve_equilibrium_temp(
                t_amb_k, e_cfg["r_solar"], r_cfg["g_solar"], 12.0,
                e_cfg["eps_win"], e_cfg["eps_out"], r_cfg["tau_win"], r_cfg["tau_sec"],
                cloud_fraction=r_cfg["cloud_fraction"]
            )

            climate_comparison.append({
                "regime": r_key,
                "regime_label": r_cfg["label"],
                "emitter": e_key,
                "emitter_label": e_cfg["label"],
                "t_amb_c": r_cfg["t_amb_c"],
                "g_solar_w_m2": r_cfg["g_solar"],
                "eps_sky_eff": round(rad_amb["eps_sky_eff"], 4),
                "p_rad_at_tamb_w_m2": round(rad_amb["p_rad_w_m2"], 2),
                "p_atm_absorbed_w_m2": round(rad_amb["p_atm_w_m2"], 2),
                "p_net_ir_8_13_w_m2": round(rad_amb["p_rad_win_8_13_w_m2"] - rad_amb["p_atm_win_8_13_w_m2"], 2),
                "p_net_ir_out_w_m2": round(rad_amb["p_rad_out_w_m2"] - rad_amb["p_atm_out_w_m2"], 2),
                "p_solar_abs_w_m2": round(p_solar, 2),
                "p_net_at_tamb_w_m2": round(p_net_amb, 2),
                "delta_t_sub_hc0_c": round(t_amb_k - t_eq_hc0, 2),
                "delta_t_sub_hc6_c": round(t_amb_k - t_eq_hc6, 2),
                "delta_t_sub_hc12_c": round(t_amb_k - t_eq_hc12, 2),
            })

    results["climate_regime_comparison"] = climate_comparison

    # -------------------------------------------------------------------------
    # B. Solar Reflectance Degradation & Aging Cliff Sensitivity (Singapore Clear)
    # -------------------------------------------------------------------------
    t_sg_k = 32.0 + 273.15
    g_peak = 1000.0
    tau_sg_win = 0.50
    tau_sg_sec = 0.04

    r_solar_values = [
        (0.985, "Ultra-white fresh lab target (Han 2022 / Li 2021)"),
        (0.970, "SG tropical sub-ambient threshold (Han 2022 / i2Cool nominal)"),
        (0.950, "Fresh commercial PDRC film (SPACECOOL / aged BaSO4)"),
        (0.941, "Fresh co-extruded TPO/TiO2+PBE/BN (Nie et al. 2026)"),
        (0.900, "Mild tropical soiling / early biofouling"),
        (0.860, "2,800 h Xe-lamp + fouling (Nie et al. 2026)"),
        (0.830, "10-yr equivalent aging / standard white paint (EPA AP-42 good white)"),
    ]

    r_solar_sensitivity = []
    for r_val, note in r_solar_values:
        p_sol = (1.0 - r_val) * g_peak
        row = {
            "r_solar": r_val,
            "notes": note,
            "p_solar_abs_w_m2": round(p_sol, 2),
            "delta_p_solar_vs_0985_w_m2": round(p_sol - (1.0 - 0.985) * g_peak, 2),
        }
        for emit_tag, ew, eo in [("broadband", 0.95, 0.95), ("selective", 0.95, 0.10)]:
            p_net = net_cooling_power(t_sg_k, t_sg_k, r_val, g_peak, 0.0, ew, eo, tau_sg_win, tau_sg_sec)
            dt_hc0 = t_sg_k - solve_equilibrium_temp(t_sg_k, r_val, g_peak, 0.0, ew, eo, tau_sg_win, tau_sg_sec)
            dt_hc6 = t_sg_k - solve_equilibrium_temp(t_sg_k, r_val, g_peak, 6.0, ew, eo, tau_sg_win, tau_sg_sec)
            dt_hc12 = t_sg_k - solve_equilibrium_temp(t_sg_k, r_val, g_peak, 12.0, ew, eo, tau_sg_win, tau_sg_sec)
            row[f"{emit_tag}_p_net_tamb_w_m2"] = round(p_net, 2)
            row[f"{emit_tag}_dt_sub_hc0_c"] = round(dt_hc0, 2)
            row[f"{emit_tag}_dt_sub_hc6_c"] = round(dt_hc6, 2)
            row[f"{emit_tag}_dt_sub_hc12_c"] = round(dt_hc12, 2)
        r_solar_sensitivity.append(row)

    results["solar_reflectance_sensitivity_sg"] = r_solar_sensitivity

    # -------------------------------------------------------------------------
    # C. Parametric Sweep: eps_8-13, h_c, and tau_atm (Singapore baseline R=0.975)
    # -------------------------------------------------------------------------
    eps_sweep = []
    for eps_w in [0.95, 0.90, 0.80, 0.70]:
        for hc in [0.0, 6.0, 12.0]:
            dt_bb = t_sg_k - solve_equilibrium_temp(t_sg_k, 0.975, g_peak, hc, eps_w, eps_w, tau_sg_win, tau_sg_sec)
            dt_sel = t_sg_k - solve_equilibrium_temp(t_sg_k, 0.975, g_peak, hc, eps_w, 0.10, tau_sg_win, tau_sg_sec)
            p_bb = net_cooling_power(t_sg_k, t_sg_k, 0.975, g_peak, hc, eps_w, eps_w, tau_sg_win, tau_sg_sec)
            p_sel = net_cooling_power(t_sg_k, t_sg_k, 0.975, g_peak, hc, eps_w, 0.10, tau_sg_win, tau_sg_sec)
            eps_sweep.append({
                "eps_8_13": eps_w,
                "h_c_w_m2k": hc,
                "broadband_p_net_tamb_w_m2": round(p_bb, 2),
                "broadband_dt_sub_c": round(dt_bb, 2),
                "selective_p_net_tamb_w_m2": round(p_sel, 2),
                "selective_dt_sub_c": round(dt_sel, 2),
            })

    tau_sweep = []
    for tau_w in [0.85, 0.65, 0.50, 0.35]:
        tau_s = 0.45 if tau_w >= 0.80 else (0.15 if tau_w >= 0.60 else 0.04)
        p_bb = net_cooling_power(t_sg_k, t_sg_k, 0.975, g_peak, 6.0, 0.95, 0.95, tau_w, tau_s)
        dt_bb = t_sg_k - solve_equilibrium_temp(t_sg_k, 0.975, g_peak, 6.0, 0.95, 0.95, tau_w, tau_s)
        p_sel = net_cooling_power(t_sg_k, t_sg_k, 0.975, g_peak, 6.0, 0.95, 0.10, tau_w, tau_s)
        dt_sel = t_sg_k - solve_equilibrium_temp(t_sg_k, 0.975, g_peak, 6.0, 0.95, 0.10, tau_w, tau_s)
        tau_sweep.append({
            "tau_8_13": tau_w,
            "tau_16_22": tau_s,
            "broadband_p_net_tamb_w_m2": round(p_bb, 2),
            "broadband_dt_sub_hc6_c": round(dt_bb, 2),
            "selective_p_net_tamb_w_m2": round(p_sel, 2),
            "selective_dt_sub_hc6_c": round(dt_sel, 2),
        })

    results["emittance_hc_sweep"] = eps_sweep
    results["tau_atm_sweep"] = tau_sweep

    # -------------------------------------------------------------------------
    # D. Building Roof Cooling, Envelope U-Value Coupling & SLL Check (10,000 m^2)
    # -------------------------------------------------------------------------
    area_m2 = 10000.0
    hours_per_day = 10.0
    days_per_year = 365.0
    hours_yr = hours_per_day * days_per_year
    cop_chiller = 4.0
    fx_sgd_per_usd = 1.33
    tariff_gemini_audit_sgd_kwh = 0.25       # Gemini Neon Ref 73 audit comparison
    tariff_base_sgd_kwh = 0.24               # Shared SG baseline (S$0.24/kWh ~ US$180.45/MWh; US$180/MWh = S$0.2394/kWh)
    tariff_sp_q4_2026_sgd_kwh = 0.2859       # SP Group Q4 2026 regulated tariff (US$214.96/MWh)
    gef_kg_kwh = 0.404  # EMA Singapore 2025 Average Operating Margin (OM) GEF
    capex_sgd_m2 = 18.0
    capex_total_sgd = area_m2 * capex_sgd_m2

    # 1) Reproduce Gemini Neon idealized 1:1 baseline check (25 W/m^2, S$0.25/kWh)
    p_ideal_w_m2 = 25.0
    q_th_kwh_yr = area_m2 * p_ideal_w_m2 * hours_yr / 1000.0
    e_elec_kwh_yr = q_th_kwh_yr / cop_chiller
    savings_sgd_yr = e_elec_kwh_yr * tariff_gemini_audit_sgd_kwh
    co2_abated_t_yr = (e_elec_kwh_yr * gef_kg_kwh) / 1000.0
    simple_payback_yr = capex_total_sgd / savings_sgd_yr

    gemini_ideal_check = {
        "provenance": "assumed/hypothetical (Gemini Neon Ref 73 reproduction audit check)",
        "roof_area_m2": area_m2,
        "assumed_net_cooling_w_m2": p_ideal_w_m2,
        "daytime_hours_yr": hours_yr,
        "chiller_cop": cop_chiller,
        "electricity_tariff_sgd_kwh": tariff_gemini_audit_sgd_kwh,
        "sg_gef_2025_kg_kwh": gef_kg_kwh,
        "capex_sgd_m2": capex_sgd_m2,
        "capex_total_sgd": capex_total_sgd,
        "thermal_load_saved_kwh_yr": round(q_th_kwh_yr, 2),
        "electricity_saved_kwh_yr": round(e_elec_kwh_yr, 2),
        "cost_savings_sgd_yr": round(savings_sgd_yr, 2),
        "co2_abated_t_yr": round(co2_abated_t_yr, 3),
        "simple_payback_yr": round(simple_payback_yr, 2),
    }

    # 2) Coupled Envelope U-Value Analysis
    # CR-03: Singapore EMA/SERIS annual GHI baseline = 450 W/m^2 daytime avg (1,642.5 kWh/m^2/yr = 4.50 kWh/m^2/day);
    # 650 W/m^2 (2,372.5 kWh/m^2/yr) retained strictly as clear-sky upper-bound sensitivity.
    t_in_k = 24.0 + 273.15
    g_day_avg = 450.0
    g_day_clear_sky = 650.0
    hc_roof = 12.0

    # Roof surface benchmarks
    roof_coatings = {
        "aged_concrete_grey": {"r_solar": 0.40, "eps": 0.90, "label": "Uncoated/Aged Grey Concrete or Metal (R=0.40)"},
        "conventional_white": {"r_solar": 0.80, "eps": 0.90, "label": "Conventional White Paint (R=0.80, EPA average/good)"},
        "aged_pdrc": {"r_solar": 0.86, "eps": 0.93, "label": "Aged/Biofouled PDRC (R=0.86, ~2800h/3yr SG)"},
        "fresh_pdrc": {"r_solar": 0.975, "eps": 0.95, "label": "Fresh PDRC Metamaterial (R=0.975, eps=0.95)"},
    }

    u_values = [0.3, 0.5, 1.0, 1.5, 3.0]  # W/(m^2*K): insulated commercial -> uninsulated metal deck

    def run_envelope_coupling(g_irr_w_m2: float, tariff_sgd: float) -> List[Dict]:
        rows = []
        for u_val in u_values:
            res_c = {}
            for ck, cc in roof_coatings.items():
                ts_k, q_in = solve_coupled_roof_temp(
                    t_sg_k, t_in_k, cc["r_solar"], g_irr_w_m2, hc_roof, u_val,
                    cc["eps"], cc["eps"], tau_sg_win, tau_sg_sec, cloud_fraction=0.25
                )
                res_c[ck] = {"ts_c": ts_k - 273.15, "q_in_w_m2": q_in}

            dq_vs_white = res_c["conventional_white"]["q_in_w_m2"] - res_c["fresh_pdrc"]["q_in_w_m2"]
            dq_vs_grey = res_c["aged_concrete_grey"]["q_in_w_m2"] - res_c["fresh_pdrc"]["q_in_w_m2"]
            dq_aged_vs_white = res_c["conventional_white"]["q_in_w_m2"] - res_c["aged_pdrc"]["q_in_w_m2"]

            def annual_metrics(dq_w_m2: float) -> Dict[str, float]:
                q_th = area_m2 * dq_w_m2 * hours_yr / 1000.0
                e_el = q_th / cop_chiller
                sgd = e_el * tariff_sgd
                co2 = e_el * gef_kg_kwh / 1000.0
                payback = capex_total_sgd / sgd if sgd > 0 else float("inf")
                return {
                    "dq_w_m2": round(dq_w_m2, 2),
                    "elec_kwh_yr": round(e_el, 1),
                    "savings_sgd_yr": round(sgd, 1),
                    "co2_t_yr": round(co2, 2),
                    "payback_yr": round(payback, 2),
                }

            rows.append({
                "u_roof_w_m2k": u_val,
                "ts_grey_c": round(res_c["aged_concrete_grey"]["ts_c"], 2),
                "ts_white_c": round(res_c["conventional_white"]["ts_c"], 2),
                "ts_aged_pdrc_c": round(res_c["aged_pdrc"]["ts_c"], 2),
                "ts_fresh_pdrc_c": round(res_c["fresh_pdrc"]["ts_c"], 2),
                "fresh_pdrc_vs_conv_white": annual_metrics(dq_vs_white),
                "aged_pdrc_vs_conv_white": annual_metrics(dq_aged_vs_white),
                "fresh_pdrc_vs_aged_grey": annual_metrics(dq_vs_grey),
            })
        return rows

    envelope_coupling_rows = run_envelope_coupling(g_day_avg, tariff_base_sgd_kwh)
    envelope_coupling_clear_sky_650w = run_envelope_coupling(g_day_clear_sky, tariff_base_sgd_kwh)

    # CR-07: Electricity tariff sensitivity sweep on baseline G=450 W/m^2 (U=0.5 and U=1.0 roofs)
    tariff_cases = [
        ("Low renewable PPA (US$100/MWh)", 100.0 * fx_sgd_per_usd / 1000.0),
        ("SG industrial baseline (US$180/MWh)", 180.0 * fx_sgd_per_usd / 1000.0),
        ("SG shared baseline (S$0.24/kWh)", tariff_base_sgd_kwh),
        ("Gemini Neon audit (S$0.25/kWh)", tariff_gemini_audit_sgd_kwh),
        ("SP Q4 2026 tariff (S$0.2859/kWh)", tariff_sp_q4_2026_sgd_kwh),
    ]
    tariff_sensitivity = []
    u05_e_white = envelope_coupling_rows[1]["fresh_pdrc_vs_conv_white"]["elec_kwh_yr"]
    u05_e_grey = envelope_coupling_rows[1]["fresh_pdrc_vs_aged_grey"]["elec_kwh_yr"]
    u10_e_white = envelope_coupling_rows[2]["fresh_pdrc_vs_conv_white"]["elec_kwh_yr"]
    u10_e_grey = envelope_coupling_rows[2]["fresh_pdrc_vs_aged_grey"]["elec_kwh_yr"]
    for t_label, t_sgd in tariff_cases:
        tariff_sensitivity.append({
            "tariff_label": t_label,
            "tariff_sgd_kwh": round(t_sgd, 4),
            "tariff_usd_mwh": round(t_sgd * 1000.0 / fx_sgd_per_usd, 2),
            "u05_vs_white_savings_sgd_yr": round(u05_e_white * t_sgd, 1),
            "u05_vs_white_payback_yr": round(capex_total_sgd / (u05_e_white * t_sgd), 2),
            "u05_vs_grey_payback_yr": round(capex_total_sgd / (u05_e_grey * t_sgd), 2),
            "u10_vs_white_savings_sgd_yr": round(u10_e_white * t_sgd, 1),
            "u10_vs_white_payback_yr": round(capex_total_sgd / (u10_e_white * t_sgd), 2),
            "u10_vs_grey_payback_yr": round(capex_total_sgd / (u10_e_grey * t_sgd), 2),
        })

    # SLL materiality check (S$20M minimum SLGS threshold vs S$100M corporate SLL)
    sll_check = {
        "slgs_min_loan_sgd": 20_000_000.0,
        "slgs_grant_cap_sgd": 125_000.0,
        "example_reit_sll_sgd": 100_000_000.0,
        "ratchet_bps_typical": 5.0,
        "ratchet_value_sgd_yr": 100_000_000.0 * 0.0005,  # S$50,000/yr
        "co2_ideal_1to1_t_yr": round(co2_abated_t_yr, 2),
        "co2_realistic_insulated_u05_vs_white_t_yr": envelope_coupling_rows[1]["fresh_pdrc_vs_conv_white"]["co2_t_yr"],
        "co2_realistic_insulated_u10_vs_grey_t_yr": envelope_coupling_rows[2]["fresh_pdrc_vs_aged_grey"]["co2_t_yr"],
    }

    results["building_roof_engineering_check"] = {
        "annual_ghi_baseline_w_m2": g_day_avg,
        "annual_ghi_baseline_kwh_m2_yr": round(g_day_avg * hours_yr / 1000.0, 1),
        "shared_baseline_tariff_sgd_kwh": tariff_base_sgd_kwh,
        "gemini_neon_ideal_1to1": gemini_ideal_check,
        "coupled_envelope_u_value_cases": envelope_coupling_rows,
        "coupled_envelope_clear_sky_650w_sensitivity": envelope_coupling_clear_sky_650w,
        "electricity_tariff_sensitivity": tariff_sensitivity,
        "sll_materiality_check": sll_check,
    }

    # -------------------------------------------------------------------------
    # E. Fixed-Roof Chemical Storage Tank VOC Vapor-Pressure Sensitivity (CR-08)
    # -------------------------------------------------------------------------
    # Full EPA AP-42 Ch. 7.1 standing-loss scaling: L_S = 365 * V_V * W_V * K_E * K_S
    # Nighttime roof temperature T_{s,min} solved consistently via radiative balance.
    solvents = {
        "toluene": {"A": 6.95087, "B": 1342.31, "C": 219.187, "mw": 92.14, "provenance": "literature_derived (NIST Antoine)"},
        "n_hexane": {"A": 6.87776, "B": 1171.53, "C": 224.366, "mw": 86.18, "provenance": "literature_derived (NIST Antoine)"},
    }
    tank_coatings = [
        ("aged_grey_tank", 0.40, 0.85, "Aged grey/rusted steel tank (R=0.40)"),
        ("aged_white_tank", 0.66, 0.90, "EPA AP-42 aged white paint (alpha=0.34, R=0.66)"),
        ("good_white_tank", 0.83, 0.90, "EPA AP-42 good white paint (alpha=0.17, R=0.83)"),
        ("aged_pdrc_tank", 0.86, 0.93, "Aged/biofouled PDRC (R=0.86)"),
        ("fresh_pdrc_tank", 0.975, 0.95, "Fresh PDRC metamaterial (R=0.975)"),
    ]
    tank_assumptions = {
        "provenance": "assumed (explicitly tagged thermal & EPA AP-42 geometry assumptions)",
        "t_amb_day_c": 32.0,
        "g_peak_day_w_m2": 1000.0,
        "h_c_day_w_m2k": 12.0,
        "t_bulk_day_c": 31.0,
        "t_amb_night_c": 26.5,
        "t_bulk_night_c": 29.0,
        "h_c_night_w_m2k": 6.0,
        "u_tank_vapor_w_m2k": 4.0,
        "cloud_fraction_night": 0.25,
        "tank_diameter_m": 10.0,
        "vapor_space_outage_h_vo_m": 3.0,
        "p_atm_kpa": 101.325,
    }
    t_bulk_day_k = tank_assumptions["t_bulk_day_c"] + 273.15
    t_amb_night_k = tank_assumptions["t_amb_night_c"] + 273.15
    t_bulk_night_k = tank_assumptions["t_bulk_night_c"] + 273.15
    u_tank_vapor = tank_assumptions["u_tank_vapor_w_m2k"]
    h_vo_m = tank_assumptions["vapor_space_outage_h_vo_m"]
    v_vapor_m3 = 0.25 * math.pi * (tank_assumptions["tank_diameter_m"] ** 2) * h_vo_m
    h_vo_ft = h_vo_m * 3.28084

    tank_results = []
    for c_key, r_s, eps_s, label in tank_coatings:
        ts_day_k, _ = solve_coupled_roof_temp(
            t_sg_k, t_bulk_day_k, r_s, tank_assumptions["g_peak_day_w_m2"],
            tank_assumptions["h_c_day_w_m2k"], u_tank_vapor, eps_s, eps_s, tau_sg_win, tau_sg_sec
        )
        ts_night_k, _ = solve_coupled_roof_temp(
            t_amb_night_k, t_bulk_night_k, r_s, 0.0,
            tank_assumptions["h_c_night_w_m2k"], u_tank_vapor, eps_s, eps_s,
            tau_sg_win, tau_sg_sec, cloud_fraction=tank_assumptions["cloud_fraction_night"]
        )
        ts_day_c = ts_day_k - 273.15
        ts_night_c = ts_night_k - 273.15

        # Diurnal liquid surface temperature bounds (roof-coupled weighted average with bulk liquid)
        t_ls_max_c = 0.5 * (ts_day_c + tank_assumptions["t_bulk_day_c"])
        t_ls_min_c = 0.5 * (ts_night_c + tank_assumptions["t_bulk_night_c"])
        dt_vapor_c = t_ls_max_c - t_ls_min_c
        t_la_c = 0.5 * (t_ls_max_c + t_ls_min_c)
        t_la_k = t_la_c + 273.15

        entry = {
            "coating": c_key,
            "label": label,
            "r_solar": r_s,
            "eps_ir": eps_s,
            "peak_roof_temp_c": round(ts_day_c, 2),
            "night_roof_temp_c": round(ts_night_c, 2),
            "peak_liquid_surf_c": round(t_ls_max_c, 2),
            "min_liquid_surf_c": round(t_ls_min_c, 2),
            "avg_liquid_surf_c": round(t_la_c, 2),
            "diurnal_temp_swing_c": round(dt_vapor_c, 2),
        }
        for s_name, s_const in solvents.items():
            p_max = antoine_vp_kpa(t_ls_max_c, s_const["A"], s_const["B"], s_const["C"])
            p_min = antoine_vp_kpa(t_ls_min_c, s_const["A"], s_const["B"], s_const["C"])
            p_va = antoine_vp_kpa(t_la_c, s_const["A"], s_const["B"], s_const["C"])
            # EPA AP-42 vapor density W_V [kg/m^3], expansion factor K_E [-], vented saturation factor K_S [-]
            w_v = (s_const["mw"] * (p_va * 1000.0)) / ((R_GAS * 1000.0) * t_la_k)
            k_e = (dt_vapor_c / t_la_k) + ((p_max - p_min) / (tank_assumptions["p_atm_kpa"] - p_va))
            p_va_psia = p_va * 0.1450377377
            k_s = 1.0 / (1.0 + 0.053 * p_va_psia * h_vo_ft)
            ls_kg_yr = 365.0 * v_vapor_m3 * w_v * k_e * k_s
            entry[f"{s_name}_pva_kpa"] = round(p_va, 3)
            entry[f"{s_name}_pmax_kpa"] = round(p_max, 3)
            entry[f"{s_name}_dp_kpa"] = round(p_max - p_min, 3)
            entry[f"{s_name}_wv_kg_m3"] = round(w_v, 4)
            entry[f"{s_name}_ke_expansion"] = round(k_e, 5)
            entry[f"{s_name}_ks_saturation"] = round(k_s, 4)
            entry[f"{s_name}_standing_loss_kg_yr"] = round(ls_kg_yr, 1)
        tank_results.append(entry)

    # Compute relative reductions vs good white paint & aged grey using full AP-42 W_V * K_E * K_S
    ref_good_white = next(x for x in tank_results if x["coating"] == "good_white_tank")
    ref_aged_grey = next(x for x in tank_results if x["coating"] == "aged_grey_tank")
    for row in tank_results:
        for s_name in solvents:
            row[f"{s_name}_reduction_vs_good_white_pct"] = round(
                100.0 * (1.0 - row[f"{s_name}_standing_loss_kg_yr"] / ref_good_white[f"{s_name}_standing_loss_kg_yr"]), 1
            )
            row[f"{s_name}_reduction_vs_aged_grey_pct"] = round(
                100.0 * (1.0 - row[f"{s_name}_standing_loss_kg_yr"] / ref_aged_grey[f"{s_name}_standing_loss_kg_yr"]), 1
            )

    results["voc_tank_assumptions"] = tank_assumptions
    results["voc_tank_breathing_loss_sensitivity"] = tank_results

    # -------------------------------------------------------------------------
    # F. Outdoor Containerized BESS Enclosure Scenario (CR-03: G=450 W/m^2 base + 650 W/m^2 clear-sky)
    # -------------------------------------------------------------------------
    # 40-ft BESS container: 12.2m x 2.44m x 2.9m -> roof 29.8 m^2 + sunlit walls ~45 m^2 => 75 m^2 effective solar area
    # Internal HVAC maintains T_in = 25 C (COP = 3.0), U_enclosure = 1.2 W/(m^2*K) (lightly insulated steel container)
    bess_area_m2 = 75.0
    bess_u = 1.2
    bess_t_in_k = 25.0 + 273.15
    bess_cop = 3.0
    bess_cases = [
        ("standard_grey_bess", 0.45, 0.88),
        ("standard_white_bess", 0.80, 0.90),
        ("fresh_pdrc_bess", 0.975, 0.95),
    ]

    def run_bess(g_irr_w_m2: float) -> Dict:
        b_out = {}
        for b_key, r_s, eps_s in bess_cases:
            ts_k, q_in = solve_coupled_roof_temp(
                t_sg_k, bess_t_in_k, r_s, g_irr_w_m2, 12.0, bess_u, eps_s, eps_s, tau_sg_win, tau_sg_sec, cloud_fraction=0.25
            )
            b_out[b_key] = {"ts_c": round(ts_k - 273.15, 2), "q_in_w_m2": round(q_in, 2)}
        dq_grey = b_out["standard_grey_bess"]["q_in_w_m2"] - b_out["fresh_pdrc_bess"]["q_in_w_m2"]
        dq_white = b_out["standard_white_bess"]["q_in_w_m2"] - b_out["fresh_pdrc_bess"]["q_in_w_m2"]
        el_grey = (bess_area_m2 * dq_grey * hours_yr / 1000.0) / bess_cop
        el_white = (bess_area_m2 * dq_white * hours_yr / 1000.0) / bess_cop
        return {
            "g_day_avg_w_m2": g_irr_w_m2,
            "cases": b_out,
            "dq_vs_grey_w_m2": round(dq_grey, 2),
            "dq_vs_white_w_m2": round(dq_white, 2),
            "elec_saved_vs_grey_kwh_yr": round(el_grey, 1),
            "elec_saved_vs_white_kwh_yr": round(el_white, 1),
        }

    bess_base = run_bess(g_day_avg)
    bess_clear_650 = run_bess(g_day_clear_sky)
    bess_out = bess_base["cases"]
    dq_bess_vs_grey = bess_base["dq_vs_grey_w_m2"]
    dq_bess_vs_white = bess_base["dq_vs_white_w_m2"]
    bess_elec_saved_vs_grey = bess_base["elec_saved_vs_grey_kwh_yr"]
    bess_elec_saved_vs_white = bess_base["elec_saved_vs_white_kwh_yr"]

    results["outdoor_bess_enclosure_scenario"] = {
        "provenance": "hypothetical engineering scenario (baseline G=450 W/m^2 SERIS GHI + 650 W/m^2 clear-sky sensitivity)",
        "exposed_area_m2": bess_area_m2,
        "enclosure_u_w_m2k": bess_u,
        "hvac_cop": bess_cop,
        "cases": bess_out,
        "dq_vs_grey_w_m2": dq_bess_vs_grey,
        "dq_vs_white_w_m2": dq_bess_vs_white,
        "elec_saved_vs_grey_kwh_yr": bess_elec_saved_vs_grey,
        "elec_saved_vs_white_kwh_yr": bess_elec_saved_vs_white,
        "clear_sky_650w_sensitivity": bess_clear_650,
    }

    # -------------------------------------------------------------------------
    # Save JSON and Markdown summary
    # -------------------------------------------------------------------------
    out_dir = Path(__file__).resolve().parent
    json_path = out_dir / "p03_results_summary.json"
    md_path = out_dir / "p03_results_summary.md"

    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    # Build Markdown summary
    lines: List[str] = [
        "# Project 03: Reproducible Radiative Cooling & Engineering Results Summary",
        "",
        "Generated automatically by `calc_p03_pdrc_cooling.py` (Python 3.12, `numpy`/`scipy`).",
        "",
        "## 1. Climate Regime Comparison ($R_{\\text{solar}} = 0.984$, $\\varepsilon_{8\\text{--}13} = 0.95$)",
        "",
        "| Regime | Emitter | $\\varepsilon_{\\text{sky,eff}}$ | $P_{\\text{rad}}(T_{\\text{amb}})$ (W/m$^2$) | $P_{\\text{atm}}$ (W/m$^2$) | $P_{\\text{solar}}$ (W/m$^2$) | $P_{\\text{net}}(T_{\\text{amb}})$ (W/m$^2$) | $\\Delta T_{\\text{sub}}$ ($h_c=0$) | $\\Delta T_{\\text{sub}}$ ($h_c=6$) | $\\Delta T_{\\text{sub}}$ ($h_c=12$) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in climate_comparison:
        lines.append(
            f"| {r['regime']} | {r['emitter']} | {r['eps_sky_eff']:.3f} | {r['p_rad_at_tamb_w_m2']:.1f} | "
            f"{r['p_atm_absorbed_w_m2']:.1f} | {r['p_solar_abs_w_m2']:.1f} | {r['p_net_at_tamb_w_m2']:.1f} | "
            f"{r['delta_t_sub_hc0_c']:.2f} °C | {r['delta_t_sub_hc6_c']:.2f} °C | {r['delta_t_sub_hc12_c']:.2f} °C |"
        )

    lines.extend([
        "",
        "## 2. Solar Reflectance Degradation & Aging Cliff (Singapore Clear Sky, $T_{\\text{amb}}=32^\\circ\\text{C}, G=1000\\text{ W/m}^2$)",
        "",
        "| $R_{\\text{solar}}$ | Benchmark / Aging State | $P_{\\text{solar,abs}}$ (W/m$^2$) | Broadband $P_{\\text{net}}(T_{\\text{amb}})$ | Broadband $\\Delta T_{\\text{sub}}$ ($h_c=6$) | Selective $P_{\\text{net}}(T_{\\text{amb}})$ | Selective $\\Delta T_{\\text{sub}}$ ($h_c=6$) |",
        "|---:|---|---:|---:|---:|---:|---:|",
    ])
    for r in r_solar_sensitivity:
        lines.append(
            f"| {r['r_solar']:.3f} | {r['notes']} | {r['p_solar_abs_w_m2']:.1f} | "
            f"{r['broadband_p_net_tamb_w_m2']:.1f} W/m$^2$ | {r['broadband_dt_sub_hc6_c']:.2f} °C | "
            f"{r['selective_p_net_tamb_w_m2']:.1f} W/m$^2$ | {r['selective_dt_sub_hc6_c']:.2f} °C |"
        )

    lines.extend([
        "",
        f"## 3. Building Roof Cooling & Envelope $U$-Value Coupling ($10,000\\text{{ m}}^2$ SG Industrial Roof, $G_{{\\text{{avg}}}} = 450\\text{{ W/m}}^2$, S$0.24/kWh Base)",
        "",
        f"- **Gemini Neon Idealized 1:1 Baseline (`Ref 73` audit @ S$0.25/kWh)**: $25\\text{{ W/m}}^2 \\times 10,000\\text{{ m}}^2 \\times 3,650\\text{{ h/yr}} = {gemini_ideal_check['thermal_load_saved_kwh_yr']:,.0f}\\text{{ kWh}}_{{\\text{{th}}}}/\\text{{yr}} \\to \\text{{COP }}4.0 \\to {gemini_ideal_check['electricity_saved_kwh_yr']:,.0f}\\text{{ kWh}}_e/\\text{{yr}}$ "
        f"(**S${gemini_ideal_check['cost_savings_sgd_yr']:,.2f}/yr**, **{gemini_ideal_check['co2_abated_t_yr']:.2f} t CO$_2$/yr**, simple payback **{gemini_ideal_check['simple_payback_yr']:.2f} yr** at S$18/m$^2$).",
        "",
        "| Roof $U$-Value (W/m$^2$K) | $T_s$ Grey (°C) | $T_s$ White (°C) | $T_s$ Fresh PDRC (°C) | $\\Delta q_{\\text{in}}$ vs White (W/m$^2$) | Elec. Saved vs White (kWh/yr) | CO$_2$ Abated vs White (t/yr) | Payback vs White (yr) | $\\Delta q_{\\text{in}}$ vs Grey (W/m$^2$) | CO$_2$ vs Grey (t/yr) |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for row in envelope_coupling_rows:
        w = row["fresh_pdrc_vs_conv_white"]
        g = row["fresh_pdrc_vs_aged_grey"]
        lines.append(
            f"| {row['u_roof_w_m2k']:.1f} | {row['ts_grey_c']:.1f} | {row['ts_white_c']:.1f} | {row['ts_fresh_pdrc_c']:.1f} | "
            f"{w['dq_w_m2']:.2f} | {w['elec_kwh_yr']:,.0f} | {w['co2_t_yr']:.2f} | {w['payback_yr']:.1f} | "
            f"{g['dq_w_m2']:.2f} | {g['co2_t_yr']:.2f} |"
        )

    lines.extend([
        "",
        "### 3b. Electricity Tariff Sensitivity ($G_{\\text{avg}} = 450\\text{ W/m}^2$, $10,000\\text{ m}^2$)",
        "| Tariff Scenario | S$/kWh | US$/MWh | U=0.5 vs White (S$/yr) | U=0.5 Payback vs White (yr) | U=1.0 vs White (S$/yr) | U=1.0 Payback vs White (yr) |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ])
    for ts in tariff_sensitivity:
        lines.append(
            f"| {ts['tariff_label']} | {ts['tariff_sgd_kwh']:.4f} | {ts['tariff_usd_mwh']:.2f} | "
            f"{ts['u05_vs_white_savings_sgd_yr']:,.1f} | {ts['u05_vs_white_payback_yr']:.1f} | "
            f"{ts['u10_vs_white_savings_sgd_yr']:,.1f} | {ts['u10_vs_white_payback_yr']:.1f} |"
        )

    lines.extend([
        "",
        "## 4. Fixed-Roof Storage Tank VOC Breathing-Loss Sensitivity (Full EPA AP-42 $W_V \\cdot K_E \\cdot K_S$, $D=10\\text{ m}, H_{VO}=3\\text{ m}$)",
        "",
        "| Coating | $R_{\\text{solar}}$ | Day $T_s$ (°C) | Night $T_s$ (°C) | Toluene $K_E$ | Toluene $K_S$ | Toluene Loss (kg/yr) | Toluene vs Good White | Toluene vs Aged Grey | n-Hexane vs Good White |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for t in tank_results:
        lines.append(
            f"| {t['label']} | {t['r_solar']:.3f} | {t['peak_roof_temp_c']:.2f} | {t['night_roof_temp_c']:.2f} | "
            f"{t['toluene_ke_expansion']:.4f} | {t['toluene_ks_saturation']:.4f} | {t['toluene_standing_loss_kg_yr']:.1f} | "
            f"{t['toluene_reduction_vs_good_white_pct']:+.1f}% | {t['toluene_reduction_vs_aged_grey_pct']:+.1f}% | "
            f"{t['n_hexane_reduction_vs_good_white_pct']:+.1f}% |"
        )

    lines.extend([
        "",
        "## 5. Outdoor Containerized BESS Scenario (40-ft Container, $75\\text{ m}^2$, $U=1.2\\text{ W/m}^2\\text{K}$, COP=3.0, $G=450\\text{ W/m}^2$ Base)",
        "",
        f"- Surface temperatures: Standard Grey `{bess_out['standard_grey_bess']['ts_c']} °C`, Standard White `{bess_out['standard_white_bess']['ts_c']} °C`, Fresh PDRC `{bess_out['fresh_pdrc_bess']['ts_c']} °C`.",
        f"- Cooling flux reduction (`450 W/m^2` annual baseline): `{dq_bess_vs_grey:.2f} W/m^2` vs Grey (`{bess_elec_saved_vs_grey:,.0f} kWh_e/yr`), `{dq_bess_vs_white:.2f} W/m^2` vs White (`{bess_elec_saved_vs_white:,.0f} kWh_e/yr`).",
        f"- Clear-sky `650 W/m^2` upper-bound sensitivity: `{bess_clear_650['elec_saved_vs_grey_kwh_yr']:,.0f} kWh_e/yr` vs Grey, `{bess_clear_650['elec_saved_vs_white_kwh_yr']:,.0f} kWh_e/yr` vs White.",
    ])

    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"Wrote {json_path} and {md_path} successfully.")


if __name__ == "__main__":
    main()
