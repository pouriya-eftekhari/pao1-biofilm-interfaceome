# PAO1 Biofilm Interfaceome: Geometric–Evolutionary Mapping (PeSTo × ESM-2)

[![License: MIT (Code)](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25308277.svg)](https://doi.org/10.5281/zenodo.25308277)
[![Python 3.13](https://img.shields.io/badge/Python-3.13-3776AB.svg)](https://www.python.org/)

Code and reproducible analysis pipeline accompanying the manuscript:

> **Integrative Geometric and Evolutionary Mapping of the *Pseudomonas aeruginosa* PAO1 Biofilm Interfaceome Using PeSTo and ESM-2 to Prioritize Anti-Biofilm Targets**
>
> **Pouriya Eftekhari**¹*, **Maryam Mobarak Qamsari**², **Yunes Ghasempour Ghezelbolaghi**³, **Hakim MohammadRassoul Jamshidi Borkhani**⁴, **Mahdi Jafari Kangi**⁵
>
> ¹ Department of Biotechnology, Amol University of Special Modern Technologies, Amol, Iran
> ² Department of Microbial Biotechnology, Faculty of Biotechnology, Amol University of Special Modern Technologies, Amol, Iran
> ³ Islamic Azad University, E-Campus, Tehran, Iran
> ⁴ Department of Industrial Biotechnology, School of Life Science Engineering, College of Interdisciplinary Science and Technology, University of Tehran, Tehran, Iran
> ⁵ Department of Industrial Engineering, K. N. Toosi University of Technology, Tehran, Iran
> *Corresponding author: `pouriyaeftekhari3911@gmail.com`

---

## Overview

This repository provides a modular Python pipeline combining five-channel geometric interface prediction (**PeSTo**, checkpoint `i_v4_1_2021-09-07_11-21`) with two-tier protein language model evolutionary profiling (**ESM-2 650M**, `facebook/esm2_t33_650M_UR50D`) across **174 curated AlphaFold DB v6 structures** (**64,997 residues**) from the *P. aeruginosa* PAO1 biofilm (`KEGG: pae02025`) and quorum-sensing (`KEGG: pae02024`) pathways.

### Key Results (Release v2.0.0 — Synchronized with Manuscript v2.4)

| Evaluation Axis | Primary Metric / Finding |
| :--- | :--- |
| **Curated Sub-Proteome** | 174 AlphaFold DB v6 structures (64,997 residues; mean pLDDT = 89.60; 80 biofilm-only, 72 QS-only, 22 dual-pathway); 15,139 unique hotspots (*p* ≥ 0.7) forming 712 3D patches. |
| **SASA-Controlled Conservation** | Paired protein-level Wilcoxon (*B* = 10,000) & CR1 protein-clustered OLS (adjusted for pLDDT, RSA, and 20-AA composition): all 5 interface classes exceed exposed non-interface surfaces (*q* ≤ 0.011; Ion Δ = +0.1699, Ligand Δ = +0.1406, DNA/RNA +0.0717, Lipid +0.0633, PPI +0.0532). |
| **Ligand / Active Sites (*n* = 40)** | Prespecified `CFIS_mask`: ROC = 0.911, PR = 0.326 (+75.4% PR vs. `P2Rank v2.4.2`, *p* = 0.004). Nested-CV-selected (5/5 folds) `PeSTo × C_mask`: ROC = 0.913, PR = 0.363 (+94.9% PR vs. `P2Rank`, *p* = 0.0018; +38.9% vs. `PeSTo Only`, *p* = 0.028, *q*_all = 0.053). |
| **DNA-Binding (*n* = 13)** | Prespecified `CFIS_mask` (5/5 nested CV): ROC = 0.763, PR = 0.445 (+12.7% PR vs. `PeSTo Only`, *q*_5ch = 0.012). |
| **Metal-Ion (*n* = 21) & PPI (*n* = 35/33 PDBs)** | Geometry alone matches fusion on metal ions (ROC = 0.939) and outperforms `CFIS_WT` on experimental PPI contacts (ROC = 0.876 vs. 0.868, *q*_5ch = 0.025). |
| **Pre-2021 Overlap & Post-2021 Holdout** | MMseqs2 pre-2021-09-07 screening + post-2021 PPI holdout (8 proteins / 7 complexes, including 2 strictly unseen `<30%` ID subunits `PslE`/`PslD` in cryo-EM `9V75`) support PeSTo geometric generalization. |
| **Two-Tier Human Selectivity** | Local `BLASTp` vs. 20,327 reviewed human Swiss-Prot proteins (81.6% zero hit) + **Foldseek** (`afdb_swissprot` v6, `taxId 9606`) across 19 prioritized targets flags distant human folds (e.g., PDK3 in GacS, COQ6 in PqsH) while identifying the N-terminal PhzE1 ion/ligand domain, CsrA/RsmA, HcpA, TssC1, and PA1658 as structurally distinct priorities. |

---

## Repository Structure

```text
pao1-biofilm-interfaceome/
├── config.json                     # Central paths, thresholds, and random seed (42)
├── requirements.txt                # Python package dependencies
├── LICENSE                         # MIT License (code only; see Data Licensing below)
├── CITATION.cff                    # Machine-readable citation metadata
├── scripts/
│   ├── 01_fetch_and_qc.py          # Dynamic KEGG/UniProt/AFDB v6 fetch & QC
│   ├── ...                         # PeSTo, ESM-2 (Tier 1 & 2), CFIS, clustering, BLASTp, PyMOL
│   ├── 16_round2_minor_fixes.py    # Canonical target, clustering sensitivity & PDB PPI checks
│   └── 17_level2_reviewer_audit.py # Vectorized B=10,000 bootstrap, BH-FDR, Nested CV, P2Rank, SASA OLS, Foldseek
└── results/
    ├── tables/                     # Derived summary CSVs (Tables S1–S8, S_SASA, S5C Foldseek, S6C, S7C)
    └── figures/                    # Publication-grade 300-DPI figures (Figures 1–5, Figure S1)
```

---

## Installation & Reproducibility

### 1. Python Environment
```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. External Tools
* **PeSTo** (`i_v4_1_2021-09-07_11-21`): Install from the official PeSTo repository (Krapp et al., *Nat. Commun.* 2023).
* **P2Rank v2.4.2**: Download release binary (`prank`) from [rdk/p2rank](https://github.com/rdk/p2rank) (requires Java ≥ 11).
* **fpocket**: Install via Bioconda (`micromamba create -p fpocket_env -c conda-forge -c bioconda fpocket`).
* **NCBI BLAST+**: Install via apt/conda (`blastp`, `makeblastdb`) for local human Swiss-Prot screening.
* **Foldseek**: Queried programmatically via the public Foldseek API (`3diaa` mode, `afdb_swissprot` v6, `taxfilter=9606`).
* **PyMOL**: Open-source PyMOL (`pymol-open-source`) for headless 3D pocket rendering.

### 3. Running the Pipeline
All stochastic steps (10,000-replicate shared-draw protein-level cluster bootstrap, 5-fold protein-grouped nested CV, and plot jitter) use `RANDOM_SEED = 42`. Run scripts sequentially from `scripts/01_fetch_and_qc.py` through `scripts/17_level2_reviewer_audit.py` after updating paths in `config.json`.

---

## Licensing and Upstream Data Terms

* **Code License (MIT):** All original Python scripts, configuration templates, analysis notebooks, and plotting/PyMOL rendering scripts in this repository are released under the [MIT License](LICENSE).
* **Upstream Biological Databases (Not Covered by MIT):** Primary biological inputs and derived pathway or annotation records originating from **KEGG** (`pae02025`, `pae02024`), **UniProtKB**, **AlphaFold DB v6**, and **RCSB PDB** are **not** redistributed under the MIT License and remain subject to their respective upstream database terms of use. KEGG pathway lists and structural files are fetched dynamically via their official REST APIs by the pipeline scripts and are excluded from version control via `.gitignore`.

---

## Citation

If you use this code or derived tables, please cite the accompanying manuscript and Zenodo archive (see [`CITATION.cff`](CITATION.cff)).
