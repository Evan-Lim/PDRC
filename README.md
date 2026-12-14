# Tropical PFAS-Free Passive Daytime Radiative Cooling (PDRC)

**PFAS-Free Passive Daytime Radiative Cooling Coatings for Biofouling-Resistant Tropical Outdoor Infrastructure**

> **Pre-Experimental Research Proposal & Reproducibility Repository** (13th SMU Lee Kuan Yew Global Business Plan Competition — Beta Track)<br>
> **Status:** Computational Modelling & Pre-Experimental Design Stage *(no physical coupons, laboratory optical spectra, biofouling assays, or supplier quotations completed to date)*

<p align="center">
  <a href="#research-overview"><b>Overview</b></a> ·
  <a href="#graphical-abstract"><b>Graphical Abstract</b></a> ·
  <a href="#key-computational-results"><b>Key Results</b></a> ·
  <a href="#supplementary-analysis"><b>Supplementary Case</b></a> ·
  <a href="#reproducibility"><b>Reproducibility</b></a> ·
  <a href="#repository-structure"><b>Structure</b></a> ·
  <a href="#research-status--limitations"><b>Limitations</b></a> ·
  <a href="#release-integrity"><b>Integrity</b></a>
</p>

### Research Team

| Member | University & Programme |
| :--- | :--- |
| **Evan Lim Hong Yan** *(Team Lead)* | Universiti Malaya (UM) — Department of Electrical Engineering |
| **Foo Zhang Ze** | Universiti Putra Malaysia (UPM) — Faculty of Forestry and Environment |
| **Lian Yu Herng** | Universiti Sains Malaysia (USM) — Bachelor in Computer Science (Intelligent Computing) with Honours |
| **Darren Tan Yik Wei** | Universiti Teknologi Malaysia (UTM) — Faculty of Chemical and Energy Engineering |
| **Teoh Yi Hui** | Universiti Malaysia Perlis (UniMAP) — Faculty of Business and Communication (Accounting) |

*Author institutional contact emails are provided in the private faculty consultation PDF package (`Tropical_PDRC_Research_Proposal.pdf` and `PDRC_Laboratory_Collaboration_Plan.pdf`) and intentionally omitted from this public repository for privacy.*

---

## Research Overview

* **The Tropical Engineering Problem:** Outdoor utility **Battery Energy Storage System (BESS)** enclosures in Malaysia and Singapore operate under intense year-round equatorial irradiance and high atmospheric humidity (`~41 mm` precipitable water vapour). Conventional white industrial coatings reflect only `~80–83%` of sunlight and suffer rapid optical darkening from nocturnal dew condensation and tropical algal biofilms (*Chlorella* / *Trentepohlia*), elevating enclosure skin temperatures and auxiliary HVAC electricity demand.
* **Why Tropical Outdoor BESS Enclosures (Primary Target):** Our coupled thermal-envelope simulations show that well-insulated commercial building roofs (`U = 0.5 W m⁻² K⁻¹`) thermally decouple exterior cooling from indoor chiller savings (`20,232 kWh yr⁻¹`, `37.1-yr` simple payback). In contrast, steel outdoor BESS enclosures (`U = 1.2 W m⁻² K⁻¹`, year-round continuous thermal management) exhibit substantially stronger thermal coupling to exterior coating reflectance, establishing **tropical outdoor BESS enclosures** as our sole **primary research and experimental target**.
* **Why a PFAS-Free, Non-Biocidal PDRC Coating:** We propose a spray-applicable porous polymer–inorganic composite with **proposed optical targets** of AM1.5G solar reflectance `R_solar ≥ 0.970` (`0.3–2.5 μm`) and atmospheric-window spectral emittance `ε_8–13 ≥ 0.90` (`8–13 μm`), protected by a fluorine-free hydrophobic siloxane/nano-`SiO2` topcoat (`WCA ≥ 150°` target) designed to shed nocturnal dew and delay biofouling without regulated PFAS or leachable heavy-metal biocides.

---

## Graphical Abstract

<p align="center">
  <img src="figures/fig_p01_nature_mechanism.png" alt="Proposed 4-layer PFAS-free PDRC coating architecture and substrate thermal-coupling scoping schematic" width="840">
</p>

<p align="center"><em><b>Figure 1 (Proposed Architecture &amp; Scoping Logic):</b> Four-layer spray-applicable PFAS-free PDRC coating stack illustrating solar back-scattering (<code>0.3–2.5 μm</code>), longwave infrared emission through the <code>8–13 μm</code> atmospheric transparency window, non-biocidal siloxane/nano-<code>SiO2</code> moisture shedding, and the thermal-coupling rationale for targeting outdoor BESS enclosures over insulated commercial roofs. Conceptual pre-experimental design schematic.</em></p>

---

## Key Computational Results

> **Pre-Experimental Modelling Notice:** All numerical values and curves below are **deterministic computational model predictions** produced by `src/calc_p03_pdrc_cooling.py` prior to laboratory synthesis. They define quantitative engineering hypotheses and target specifications, **not experimental measurements**.

<p align="center">
  <img src="figures/fig_p01_nature_cliff_envelope.png" alt="Four-panel computational radiative-transfer, 2D optical feasibility contour, roof U-value decoupling, and BESS cooling results" width="860">
</p>

<p align="center"><em><b>Figure 2 (Computational Model Outputs — Pre-Experimental):</b> (<b>a</b>) Analytical spectral radiance exchange (<code>2.5–30 μm</code>) calibrated to MODTRAN humidity profiles showing <code>67%</code> equatorial cooling attenuation from dry desert (<code>107.4 W m⁻²</code>) to Singapore clear sky (<code>35.4 W m⁻²</code>); (<b>b</b>) 2D daytime net cooling feasibility map across <code>R_solar × broadband ε</code> identifying the tropical zero-cooling boundary near <code>R_solar = 0.950</code>; (<b>c</b>) coupled roof thermal decoupling versus envelope <code>U</code>-value; and (<b>d</b>) modelled annual HVAC electricity savings for a 40-ft tropical outdoor BESS enclosure (<code>75 m²</code>, <code>U = 1.2 W m⁻² K⁻¹</code>, <code>COP = 3.0</code>).</em></p>

### Model Highlights & Traceability to Proposal

| Solver Function / JSON Key (`src/calc_p03_pdrc_cooling.py`) | Proposal Mapping | Key Modelled Output *(Computational Prediction)* |
| :--- | :--- | :--- |
| `planck_spectral_radiance`, `atm_zenith_transmittance`, `compute_radiative_fluxes` (`climate_regime_comparison`) | Sec. 6 · Fig. 4a, Table 5 | Equatorial humidity (`~41 mm PWV`, `ε_sky,eff = 0.887`) lowers idealised peak cooling power by `67%` vs. dry desert (`107.4 → 35.4 W m⁻²` at `R_solar = 0.970`, `G = 1,000 W m⁻²`). |
| `net_cooling_power`, `solve_equilibrium_temp` (`solar_reflectance_sensitivity_sg`, `emittance_hc_sweep`) | Sec. 6, 8 · Fig. 4b, Table 5 | Net sub-ambient cooling in Singapore clear sky collapses below `R_solar ≈ 0.950` (`+50 W m⁻²` parasitic solar load per `0.050` reflectance loss), explaining why biofouling resistance is mission-critical. |
| `solve_coupled_roof_temp` (`building_roof_engineering_check`) | Sec. 6, App. A · Fig. 4c, Table A1 | Insulated Singapore commercial roofs (`U = 0.5 W m⁻² K⁻¹`) save `20,232 kWh yr⁻¹` (`8.17 t CO₂ yr⁻¹`, `37.1-yr` payback), confirming low-`U` roofs are economically decoupled. |
| `outdoor_bess_enclosure_scenario` | Sec. 6, 11.2 · Fig. 4d, Fig. 5b, Table 10 | 40-ft BESS enclosure (`75 m²`, `U = 1.2 W m⁻² K⁻¹`): peak skin temperature drops `41.89 → 29.32 °C`, saving `468–1,377 kWh yr⁻¹` (`450 W m⁻²` annual daytime mean); preliminary OEM incremental payback `1.8–3.0 yr` *(unquoted cost estimates)*. |

---

## Supplementary Analysis

Fixed-roof petrochemical VOC storage tanks (`U = 4.0 W m⁻² K⁻¹`, modelled via U.S. EPA AP-42 Chapter 7.1) are retained strictly as a **supplementary computational case study** to illustrate biofouling sensitivity on uninsulated metallic industrial assets. They are **not** part of the primary Stage 1 BESS experimental validation scope.

<details>
<summary><b>Click to expand: Supplementary Computational Case Study — Fixed-Roof VOC Storage Tanks (EPA AP-42) &amp; Preliminary Payback Sensitivity</b></summary>

<br>

<p align="center">
  <img src="figures/fig_p01_nature_voc_payback.png" alt="Supplementary EPA AP-42 VOC tank standing loss comparison and preliminary industrial payback sensitivity" width="800">
</p>

<p align="center"><em><b>Figure 3 (Supplementary Computational Case Study — Pre-Experimental):</b> (<b>a</b>) Modelled U.S. EPA AP-42 Ch. 7.1 standing evaporative losses for a 10 m diameter fixed-roof tank (<code>U = 4.0 W m⁻² K⁻¹</code>): fresh PDRC reduces modelled toluene standing loss by <code>48.0%</code> vs. conventional white (<code>82.1%</code> vs. grey), falling sharply to <code>10.9%</code> if biofouling degrades reflectance to <code>R_solar = 0.860</code>; (<b>b</b>) preliminary simple payback sensitivity across industrial asset classes using literature/unquoted cost estimates (requires supplier validation).</em></p>

* **Traceability:** `antoine_vp_kpa` (`voc_tank_breathing_loss_sensitivity`) → Proposal Sec. 6 & Sec. 11.2, Fig. 5a–b, Table 5, Table 10.

</details>

---

## Reproducibility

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

* **Outputs & Parity Check:** `calc_p03_pdrc_cooling.py` writes `p03_results_summary.json` (675 numeric outputs) and `p03_results_summary.md` relative to its script directory (`src/`). Compare generated values against the frozen reference archive in `outputs/p03_results_summary.json` to confirm exact numerical reproducibility.
* **Filename Provenance Note:** The solver retains its original immutable filename `calc_p03_pdrc_cooling.py` (`p03` = third screened engineering model during early topic screening) so that SHA-256 checksums and traceability to the frozen calculation baseline remain unbroken.

### 3. Regenerate Figures & 2D Contours (Optional)

```bash
python src/generate_pdrc_figures.py
# Or test into a temporary folder without touching figures/:
python src/generate_pdrc_figures.py --out-dir ./tmp_figures
```

* Computes the `2.5–30 μm` spectral radiance curves (Fig. 4a) and `100 × 57` 2D `(R_solar × broadband ε)` feasibility contour (Fig. 4b) directly from `src/calc_p03_pdrc_cooling.py`, verifies exact closure against `outputs/p03_results_summary.json`, and exports `.svg`, `.pdf`, and 600 DPI `.png` files.

### 4. Automated End-to-End Verification

```bash
python extra/verify_reproducibility.py --with-figures
```

* Runs the solver and figure script in an isolated temporary sandbox without modifying repository files, verifying exact `675/675` numerical parity and anchor assertions (archived baseline log in [`extra/verification_run.log`](extra/verification_run.log)).

### 5. Compile the LaTeX Proposal (VS Code LaTeX Workshop / Overleaf)

1. Install the **LaTeX Workshop** extension in VS Code (with TeX Live or MiKTeX) or upload `latex/` to Overleaf.
2. Open `latex/Tropical_PDRC_Research_Proposal.tex` and build via `pdflatex -> bibtex -> pdflatex -> pdflatex`.

---

## Repository Structure

Core publishable submission files (`latex/`, `src/`, `outputs/`, `figures/`) are kept clean at the repository root, while supporting verification scripts, logs, and checksum manifests are organised in `extra/`.

```text
PDRC/
├── README.md                              # Project overview, visual highlights & reproduction guide
├── LICENSE                                # Repository license
├── requirements.txt                       # Minimal Python dependencies (numpy, scipy, matplotlib)
├── .gitignore                             # Python & LaTeX Workshop ignore rules
├── src/                                   # Core computational & figure-generation code
│   ├── calc_p03_pdrc_cooling.py           # Immutable Python radiative-transfer, BESS & AP-42 solver (825 lines)
│   └── generate_pdrc_figures.py           # Portable 2D contour, spectral & multi-panel Matplotlib figure script
├── outputs/                               # Core published simulation datasets
│   ├── p03_results_summary.json           # Machine-readable frozen model outputs (675 numeric values)
│   └── p03_results_summary.md             # Structured summary table output
├── figures/                               # Publication-grade vector (SVG/PDF) & PNG figures
│   ├── fig_p01_nature_mechanism.{png,svg,pdf}       # Graphical Abstract (4-layer PFAS-free PDRC & scoping)
│   ├── fig_p01_nature_cliff_envelope.{png,svg,pdf}  # 4-panel spectral, 2D contour, roof & BESS outputs
│   ├── fig_p01_nature_voc_payback.{png,svg,pdf}     # Supplementary EPA AP-42 & payback sensitivity
│   └── p01_*.jpg                                    # Attributed reference imagery used inside LaTeX manuscript
├── latex/                                 # Publishable editable LaTeX manuscript source
│   ├── Tropical_PDRC_Research_Proposal.tex          # Editable LaTeX manuscript (26 IEEE citations)
│   ├── references.bib                               # Verified 26-entry BibTeX bibliography
│   └── figures/                                     # PDF/JPG assets linked by the .tex source
└── extra/                                 # Supporting verification tools, logs & release metadata
    ├── README.md                                    # Index of supporting reproducibility materials
    ├── verify_reproducibility.py                    # Isolated sandbox solver & figure parity verifier
    ├── verification_run.log                         # Archived anonymised reproduction & SHA-256 log
    └── RELEASE_MANIFEST_SHA256.md                   # SHA-256 checksum manifest across release artifacts
```

---

## Research Status & Limitations

To ensure transparent academic review, please note the exact boundary between completed computational work and proposed laboratory validation:

* **Pre-Experimental Stage:** All optical, thermal, energy, and evaporative results are analytical/computational model outputs only.
* **No Physical Coating Fabrication Completed:** No PFAS-free binder–pigment formulations or flat coated coupons have been synthesised to date.
* **No Laboratory Measurements Completed:** No `UV–Vis–NIR` integrating-sphere (`0.3–2.5 μm`) reflectance spectra, `FTIR` (`8–13 μm`) spectral emittance measurements, water contact angle tests, or tropical biofouling assays have been executed. *(In our Stage 1 Laboratory Collaboration Plan, portable `ASTM C1371` thermal emissometry is explicitly restricted to a preliminary broadband total hemispherical screening fallback and is not treated as spectrally resolved `8–13 μm` atmospheric-window emittance spectroscopy.)*
* **No Supplier-Validated Commercial Quotations:** Industrial coating costs and simple payback estimates (`1.8–3.0 yr` OEM incremental BESS case) rely on literature/engineering ranges and have not yet been validated by toll-blender or EPC quotations.
* **No Confirmed Host Laboratory Yet:** Supervised laboratory access, instrument scheduling, and faculty collaboration remain under academic consultation.

---

## Release Integrity

* **Verified Python Runtime:** Python `3.12.10`, NumPy `2.5.4`, SciPy `1.18.1`
* **Frozen Solver (`src/calc_p03_pdrc_cooling.py`) SHA-256:**<br>
  `da736c89600d0185052dafda2a2d50bc7d85fd95528d0264a2b25795962c0410`
* **Frozen Output (`outputs/p03_results_summary.json`) SHA-256:**<br>
  `8e420cda1e1e6750f6cdcca98a2858856e69f7c630eaff9df691020a1820df54`
* **Full Release Checksums:** See [`extra/RELEASE_MANIFEST_SHA256.md`](extra/RELEASE_MANIFEST_SHA256.md) for SHA-256 hashes covering the public reproducibility package (`PDRC_Research_Supplementary.zip`) and the private faculty consultation deliverables (`Tropical_PDRC_Research_Proposal.pdf`, `PDRC_Laboratory_Collaboration_Plan.pdf`, and `Tropical_PDRC_Research_Proposal.docx`).
