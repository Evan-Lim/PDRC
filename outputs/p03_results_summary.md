# Project 03: Reproducible Radiative Cooling & Engineering Results Summary

Generated automatically by `calc_p03_pdrc_cooling.py` (Python 3.12, `numpy`/`scipy`).

## 1. Climate Regime Comparison ($R_{\text{solar}} = 0.984$, $\varepsilon_{8\text{--}13} = 0.95$)

| Regime | Emitter | $\varepsilon_{\text{sky,eff}}$ | $P_{\text{rad}}(T_{\text{amb}})$ (W/m$^2$) | $P_{\text{atm}}$ (W/m$^2$) | $P_{\text{solar}}$ (W/m$^2$) | $P_{\text{net}}(T_{\text{amb}})$ (W/m$^2$) | $\Delta T_{\text{sub}}$ ($h_c=0$) | $\Delta T_{\text{sub}}$ ($h_c=6$) | $\Delta T_{\text{sub}}$ ($h_c=12$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| dry_desert_clear | broadband_pdrc_984 | 0.720 | 441.2 | 317.8 | 16.0 | 107.4 | 20.00 °C | 9.20 °C | 6.05 °C |
| dry_desert_clear | selective_pdrc_984 | 0.720 | 178.5 | 76.3 | 16.0 | 86.1 | 39.34 °C | 10.08 °C | 5.90 °C |
| sg_tropical_clear | broadband_pdrc_984 | 0.887 | 453.2 | 401.8 | 16.0 | 35.4 | 6.02 °C | 2.96 °C | 1.97 °C |
| sg_tropical_clear | selective_pdrc_984 | 0.887 | 183.8 | 136.8 | 16.0 | 31.0 | 12.10 °C | 3.58 °C | 2.11 °C |
| sg_tropical_partly_cloudy | broadband_pdrc_984 | 0.882 | 447.2 | 394.2 | 12.0 | 41.0 | 7.07 °C | 3.44 °C | 2.28 °C |
| sg_tropical_partly_cloudy | selective_pdrc_984 | 0.882 | 181.1 | 143.2 | 12.0 | 26.0 | 10.12 °C | 3.00 °C | 1.77 °C |

## 2. Solar Reflectance Degradation & Aging Cliff (Singapore Clear Sky, $T_{\text{amb}}=32^\circ\text{C}, G=1000\text{ W/m}^2$)

| $R_{\text{solar}}$ | Benchmark / Aging State | $P_{\text{solar,abs}}$ (W/m$^2$) | Broadband $P_{\text{net}}(T_{\text{amb}})$ | Broadband $\Delta T_{\text{sub}}$ ($h_c=6$) | Selective $P_{\text{net}}(T_{\text{amb}})$ | Selective $\Delta T_{\text{sub}}$ ($h_c=6$) |
|---:|---|---:|---:|---:|---:|---:|
| 0.985 | Ultra-white fresh lab target (Han 2022 / Li 2021) | 15.0 | 36.4 W/m$^2$ | 3.04 °C | 32.0 W/m$^2$ | 3.70 °C |
| 0.970 | SG tropical sub-ambient threshold (Han 2022 / i2Cool nominal) | 30.0 | 21.4 W/m$^2$ | 1.78 °C | 17.0 W/m$^2$ | 1.96 °C |
| 0.950 | Fresh commercial PDRC film (SPACECOOL / aged BaSO4) | 50.0 | 1.4 W/m$^2$ | 0.12 °C | -3.0 W/m$^2$ | -0.34 °C |
| 0.941 | Fresh co-extruded TPO/TiO2+PBE/BN (Nie et al. 2026) | 59.0 | -7.6 W/m$^2$ | -0.63 °C | -12.0 W/m$^2$ | -1.37 °C |
| 0.900 | Mild tropical soiling / early biofouling | 100.0 | -48.6 W/m$^2$ | -3.99 °C | -53.0 W/m$^2$ | -6.02 °C |
| 0.860 | 2,800 h Xe-lamp + fouling (Nie et al. 2026) | 140.0 | -88.6 W/m$^2$ | -7.22 °C | -93.0 W/m$^2$ | -10.50 °C |
| 0.830 | 10-yr equivalent aging / standard white paint (EPA AP-42 good white) | 170.0 | -118.6 W/m$^2$ | -9.60 °C | -123.0 W/m$^2$ | -13.83 °C |

## 3. Building Roof Cooling & Envelope $U$-Value Coupling ($10,000\text{ m}^2$ SG Industrial Roof, $G_{\text{avg}} = 450\text{ W/m}^2$, S$0.24/kWh Base)

- **Gemini Neon Idealized 1:1 Baseline (`Ref 73` audit @ S$0.25/kWh)**: $25\text{ W/m}^2 \times 10,000\text{ m}^2 \times 3,650\text{ h/yr} = 912,500\text{ kWh}_{\text{th}}/\text{yr} \to \text{COP }4.0 \to 228,125\text{ kWh}_e/\text{yr}$ (**S$57,031.25/yr**, **92.16 t CO$_2$/yr**, simple payback **3.16 yr** at S$18/m$^2$).

| Roof $U$-Value (W/m$^2$K) | $T_s$ Grey (°C) | $T_s$ White (°C) | $T_s$ Fresh PDRC (°C) | $\Delta q_{\text{in}}$ vs White (W/m$^2$) | Elec. Saved vs White (kWh/yr) | CO$_2$ Abated vs White (t/yr) | Payback vs White (yr) | $\Delta q_{\text{in}}$ vs Grey (W/m$^2$) | CO$_2$ vs Grey (t/yr) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 43.8 | 34.0 | 29.5 | 1.35 | 12,274 | 4.96 | 61.1 | 4.27 | 15.75 |
| 0.5 | 43.5 | 33.9 | 29.5 | 2.22 | 20,232 | 8.17 | 37.1 | 7.05 | 25.98 |
| 1.0 | 43.0 | 33.6 | 29.3 | 4.32 | 39,386 | 15.91 | 19.0 | 13.74 | 50.63 |
| 1.5 | 42.6 | 33.4 | 29.2 | 6.31 | 57,544 | 23.25 | 13.0 | 20.09 | 74.06 |
| 3.0 | 41.3 | 32.7 | 28.8 | 11.70 | 106,749 | 43.13 | 7.0 | 37.38 | 137.79 |

### 3b. Electricity Tariff Sensitivity ($G_{\text{avg}} = 450\text{ W/m}^2$, $10,000\text{ m}^2$)
| Tariff Scenario | S$/kWh | US$/MWh | U=0.5 vs White (S$/yr) | U=0.5 Payback vs White (yr) | U=1.0 vs White (S$/yr) | U=1.0 Payback vs White (yr) |
|---|---:|---:|---:|---:|---:|---:|
| Low renewable PPA (US$100/MWh) | 0.1330 | 100.00 | 2,690.9 | 66.9 | 5,238.3 | 34.4 |
| SG industrial baseline (US$180/MWh) | 0.2394 | 180.00 | 4,843.5 | 37.2 | 9,429.0 | 19.1 |
| SG shared baseline (S$0.24/kWh) | 0.2400 | 180.45 | 4,855.7 | 37.1 | 9,452.6 | 19.0 |
| Gemini Neon audit (S$0.25/kWh) | 0.2500 | 187.97 | 5,058.0 | 35.6 | 9,846.5 | 18.3 |
| SP Q4 2026 tariff (S$0.2859/kWh) | 0.2859 | 214.96 | 5,784.3 | 31.1 | 11,260.4 | 16.0 |

## 4. Fixed-Roof Storage Tank VOC Breathing-Loss Sensitivity (Full EPA AP-42 $W_V \cdot K_E \cdot K_S$, $D=10\text{ m}, H_{VO}=3\text{ m}$)

| Coating | $R_{\text{solar}}$ | Day $T_s$ (°C) | Night $T_s$ (°C) | Toluene $K_E$ | Toluene $K_S$ | Toluene Loss (kg/yr) | Toluene vs Good White | Toluene vs Aged Grey | n-Hexane vs Good White |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Aged grey/rusted steel tank (R=0.40) | 0.400 | 56.86 | 24.18 | 0.1121 | 0.6767 | 1480.1 | -190.6% | +0.0% | -190.7% |
| EPA AP-42 aged white paint (alpha=0.34, R=0.66) | 0.660 | 44.99 | 24.05 | 0.0697 | 0.7075 | 841.0 | -65.1% | +43.2% | -64.9% |
| EPA AP-42 good white paint (alpha=0.17, R=0.83) | 0.830 | 37.36 | 24.05 | 0.0449 | 0.7266 | 509.3 | +0.0% | +65.6% | +0.0% |
| Aged/biofouled PDRC (R=0.86) | 0.860 | 35.89 | 23.98 | 0.0405 | 0.7304 | 453.7 | +10.9% | +69.3% | +10.9% |
| Fresh PDRC metamaterial (R=0.975) | 0.975 | 30.62 | 23.93 | 0.0247 | 0.7433 | 264.9 | +48.0% | +82.1% | +47.8% |

## 5. Outdoor Containerized BESS Scenario (40-ft Container, $75\text{ m}^2$, $U=1.2\text{ W/m}^2\text{K}$, COP=3.0, $G=450\text{ W/m}^2$ Base)

- Surface temperatures: Standard Grey `41.89 °C`, Standard White `33.59 °C`, Fresh PDRC `29.32 °C`.
- Cooling flux reduction (`450 W/m^2` annual baseline): `15.09 W/m^2` vs Grey (`1,377 kWh_e/yr`), `5.13 W/m^2` vs White (`468 kWh_e/yr`).
- Clear-sky `650 W/m^2` upper-bound sensitivity: `1,964 kWh_e/yr` vs Grey, `668 kWh_e/yr` vs White.
