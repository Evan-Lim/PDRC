# Tropical PFAS-Free Passive Daytime Radiative Cooling (PDRC) — Computational & LaTeX Reproducibility Package

## Overview

This repository provides the reproducible Python radiative-transfer, coupled envelope-conduction, Battery Energy Storage System (BESS) cooling, and supplementary U.S. EPA AP-42 storage-tank evaporative loss simulation suite supporting our pre-experimental academic research proposal:

> **PFAS-Free Passive Daytime Radiative Cooling Coatings for Biofouling-Resistant Tropical Outdoor Infrastructure**<br>
> **Authors:** Evan Lim Hong Yan (UM, Electrical Engineering), Foo Zhang Ze (UPM, Forestry & Environment), Lian Yu Herng (USM, Bachelor in Computer Science [Intelligent Computing] with Honours), Darren Tan Yik Wei (UTM, Chemical & Energy Engineering), and Teoh Yi Hui (UniMAP, Accounting)<br>
> **Repository:** https://github.com/Evan-Lim/PDRC<br>
> *Author institutional contact emails are provided in the private faculty consultation PDF package and omitted from this public repository for privacy.*

### Plain-English Summary

Outdoor utility Battery Energy Storage System (BESS) enclosures in Malaysia and Singapore operate under intense year-round equatorial sunlight and high humidity. Conventional white coatings reflect only ~80–83% of sunlight and rapidly darken under nocturnal dew and tropical algal biofilms (*Chlorella* / *Trentepohlia*), increasing cooling electricity loads. We propose a spray-applicable, **PFAS-free, non-biocidal passive daytime radiative cooling (PDRC)** composite coating with **proposed performance targets** of solar reflectance `R_solar ≥ 0.970` (`0.3–2.5 μm`) and atmospheric-window spectral emittance `ε_8–13 ≥ 0.90` (`8–13 μm`), topped with a water-repellent siloxane/nano-`SiO2` layer (`WCA ≥ 150°` target) to shed dew without leachable heavy-metal biocides.

Our deterministic Python model (`src/calc_p03_pdrc_cooling.py`) shows that high equatorial water vapour (`~41 mm PWV`) lowers idealised peak cooling power by 67% relative to dry climates (`107.4 → 35.4 W m⁻²`) and that low-`U` insulated commercial roofs (`U = 0.5 W m⁻² K⁻¹`) decouple exterior cooling from chiller load (`20,232 kWh yr⁻¹`, `37.1-yr` payback). Consequently, **tropical outdoor BESS enclosures** (`U = 1.2 W m⁻² K⁻¹`) serve as our sole **primary research and experimental target**, while fixed-roof VOC storage tanks (`U = 4.0 W m⁻² K⁻¹`, EPA AP-42) are retained strictly as a **supplementary computational case study**.

All numerical predictions reported in the proposal are deterministic computational outputs generated prior to physical laboratory synthesis. **No physical coating coupons, UV–Vis–NIR/FTIR optical spectra, biofouling assays, or supplier quotations have been completed by the team.** Stage 1 laboratory validation focuses on fabricating ~24 flat coupons (WP1) and measuring `0.3–2.5 μm` reflectance and `8–13 μm` spectral emittance (WP2; noting that portable ASTM C1371 emissometry provides broadband total hemispherical screening only, not spectrally resolved `8–13 μm` spectroscopy).

> **Filename provenance note:** The solver retains its original immutable filename `calc_p03_pdrc_cooling.py` (and output `p03_results_summary.json`) from our multi-topic screening phase (`p03` = third screened engineering model) so that SHA-256 checksums and traceability to the frozen calculation baseline remain unbroken.

---

## Repository Structure

```text
PDRC_Research_Supplementary/
├── README.md                              # Reproducibility & LaTeX collaboration guide
├── requirements.txt                       # Minimal Python dependencies (numpy, scipy)
├── .gitignore                             # Python & VS Code LaTeX Workshop ignore rules
├── src/
│   └── calc_p03_pdrc_cooling.py           # Exact immutable Python physics & AP-42 solver (825 lines)
├── outputs/
│   ├── p03_results_summary.json           # Full machine-readable model outputs (675 numeric values)
│   ├── p03_results_summary.md             # Summary Markdown table report
│   └── verification_run.log               # Isolated reproduction log & SHA-256 checksums
├── figures/                               # Publication-grade vector (SVG/PDF) & 300 DPI PNG figures
└── latex/                                 # Editable LaTeX proposal for VS Code LaTeX Workshop / Overleaf
    ├── Tropical_PDRC_Research_Proposal.tex
    ├── references.bib
    └── figures/                           # PDF/JPG assets referenced by main .tex file
```

---

## Quick Reproduction Instructions

### 1. Environment Setup (Python 3.10–3.12)
```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# macOS / Linux:
source .venv/bin/activate

pip install -r requirements.txt
```

### 2. Run the Physics & Engineering Model
```bash
python src/calc_p03_pdrc_cooling.py
```
> **Path note:** `calc_p03_pdrc_cooling.py` writes `p03_results_summary.json` and `p03_results_summary.md` relative to its script location (`Path(__file__).resolve().parent`). Running the script inside `src/` writes outputs to `src/`; compare against `outputs/p03_results_summary.json` to verify bit-for-bit numerical equivalence (`max |delta| = 0.00e+00` across all 675 finite outputs).

### 3. Collaborate on the LaTeX Proposal in VS Code
1. Install the **LaTeX Workshop** extension in VS Code (with TeX Live or MiKTeX) or upload the `latex/` folder to Overleaf.
2. Open `latex/Tropical_PDRC_Research_Proposal.tex` and compile with `pdflatex -> bibtex -> pdflatex -> pdflatex`.

---

## Traceability Map: Code & JSON Keys → Proposal Sections, Tables & Figures

| Script Function / JSON Key | Proposal Section | Proposal Table / Figure | Description |
| :--- | :--- | :--- | :--- |
| `planck_spectral_radiance`, `atm_zenith_transmittance`, `compute_radiative_fluxes` (`climate_regime_comparison`) | Sec. 6 | Fig. 4a, Table 5 | Hemispherical spectral integration (`2.5–50.0 μm`, 2,000 wavelength × 90 polar angle points) contrasting dry desert (`107.4 W m⁻²`) vs. Singapore clear sky (`35.4 W m⁻²`) |
| `net_cooling_power`, `solve_equilibrium_temp` (`solar_reflectance_sensitivity_sg`, `emittance_hc_sweep`) | Sec. 6, Sec. 8 | Fig. 4b, Table 5 | 2D daytime net cooling feasibility over `R_solar` (0.83–1.00) × broadband `ε` (0.70–0.98) and `R_solar = 0.950` zero-cooling cutoff |
| `solve_coupled_roof_temp` (`building_roof_engineering_check`) | Sec. 6, App. A | Fig. 4c, Table 5, Table A1 | Coupled surface balance (`U = 0.3–3.0 W m⁻² K⁻¹`) showing `20,232 kWh yr⁻¹` (`8.17 t CO₂ yr⁻¹`, `37.1 yr` payback) on insulated SG roofs (`U = 0.5`) |
| `outdoor_bess_enclosure_scenario` | Sec. 6, Sec. 11.2 | Fig. 4d, Fig. 5b, Table 5, Table 10 | 40-ft BESS (`75 m²`, `U = 1.2`, `COP = 3.0`): skin drop `41.89 → 29.32 °C`, `468–1,377 kWh yr⁻¹` (`450 W m⁻²`), OEM incremental payback `1.8–3.0 yr` |
| `antoine_vp_kpa` (`voc_tank_breathing_loss_sensitivity`) | Sec. 6, Sec. 11.2 | Fig. 5a, Fig. 5b, Table 5, Table 10 | Full EPA AP-42 Ch. 7.1 standing evaporative loss (`D = 10 m`, `U = 4.0`): toluene `−48.0%` vs. white (`−82.1%` vs. grey), falling to `−10.9%` if biofouled to `R = 0.860` |

---

## Checksums & Verification Metadata

- **Verified Python Runtime:** Python `3.12.10`, NumPy `2.5.4`, SciPy `1.18.1`
- **`src/calc_p03_pdrc_cooling.py` SHA-256:** `da736c89600d0185052dafda2a2d50bc7d85fd95528d0264a2b25795962c0410`
- **`outputs/p03_results_summary.json` SHA-256:** `8e420cda1e1e6750f6cdcca98a2858856e69f7c630eaff9df691020a1820df54`
- **Reproducibility Audit:** `675/675` finite numeric outputs reproduced identically (`max |delta| = 0.00e+00`, logged in `outputs/verification_run.log`).
