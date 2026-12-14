# Extra Supporting Materials (Verification, Logs & Checksum Manifest)

This directory contains supporting verification utilities, isolated reproduction logs, and SHA-256 release integrity metadata that accompany—but are kept separate from—the core publishable manuscript, computation scripts, numerical outputs, and figures in the repository root (`latex/`, `src/`, `outputs/`, `figures/`).

## Contents

* `verify_reproducibility.py` — Standalone verification script that executes `src/calc_p03_pdrc_cooling.py` in an isolated temporary sandbox, verifies numerical parity across all 675 finite outputs against `outputs/p03_results_summary.json`, and optionally re-runs `src/generate_pdrc_figures.py` (`--with-figures`) to validate every spectral and 2D contour anchor assertion.
* `verification_run.log` — Archived anonymised reproduction output and SHA-256 parity record.
* `RELEASE_MANIFEST_SHA256.md` — Complete SHA-256 checksum manifest covering the public repository artifacts, supplementary ZIP archive, and private faculty consultation PDF/DOCX deliverables.

## Quick Verification Command

```bash
# Verify physics solver parity (675/675 finite outputs)
python extra/verify_reproducibility.py

# Verify solver parity + figure regeneration & anchor assertions in a temp sandbox
python extra/verify_reproducibility.py --with-figures
```
