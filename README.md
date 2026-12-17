# PAO1 Biofilm Interfaceome (`PeSTo × ESM-2`)

[![License: MIT](https://img.shields.io/badge/License-MIT-1B365D.svg)](LICENSE)
[![Python 3.13](https://img.shields.io/badge/Python-3.13-2B6CB0.svg)](requirements.txt)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25308277.svg)](https://doi.org/10.5281/zenodo.25308277)

**Integrative Geometric and Evolutionary Mapping of the *Pseudomonas aeruginosa* PAO1 Biofilm Interfaceome Using PeSTo and ESM-2 to Prioritize Anti-Biofilm Targets**

This repository contains the complete, reproducible computational pipeline, configuration files, statistical audits, 3D PyMOL rendering scripts, and curated supplementary datasets accompanying our manuscript mapping the five-channel binding interfaceome of *Pseudomonas aeruginosa* PAO1 biofilm formation (`KEGG: pae02025`) and quorum sensing (`KEGG: pae02024`).

---

## Key Scientific Highlights

* **Curated Structural Sub-Proteome:** 174 quality-controlled AlphaFold DB v6 models (64,997 residues; mean pLDDT = 89.60) spanning biofilm-only (80), quorum-sensing-only (72), and dual-pathway bridge (22) proteins.
* **SASA-Controlled Evolutionary Constraint:** Relative to solvent-exposed non-interface surfaces (`RSA ≥ 20%`, Tien et al. 2013; median conservation = 0.792), all five PeSTo interface classes (Ion, Ligand, DNA/RNA, PPI, and Lipid) exhibit markedly stronger ESM-2 evolutionary conservation (two-sided Mann–Whitney *U*, *p* ≤ 1.53 × 10⁻⁶⁷).
* **Complete Five-Channel Validation (1,000-Replicate Protein-Level Cluster Bootstrap):**
  * **Ligand / Active Sites (*n* = 40):** `PeSTo × C_mask` achieves **ROC-AUC = 0.913** and **PR-AUC = 0.363**, outperforming PeSTo alone by **+38.9% PR-AUC** (cluster *p* = 0.034; Wilcoxon *p* = 0.0014) and `fpocket Score` by **+279.4% PR-AUC** (cluster *p* = 0.002).
  * **Metal-Ion (*n* = 21):** ROC-AUC = **0.940** (`CFIS_mask`), PR-AUC = **0.575** (`PeSTo Only`, 58× over random).
  * **DNA-Binding (*n* = 13):** `CFIS_mask` achieves ROC-AUC = **0.763**, PR-AUC = **0.445** (**+12.7% PR-AUC** vs. PeSTo, cluster *p* = 0.002).
  * **Lipid Transmembrane (*n* = 38):** `CFIS` achieves ROC-AUC = **0.877**, PR-AUC = **0.683** (0.926 across all 174 proteins).
  * **Experimental PDB PPI (*n* = 35 proteins from 33 unique multimeric complexes):** ROC-AUC = **0.876** (`PeSTo Only`) / **0.868** (`CFIS`).
* **Data-Leakage & Temporal Holdout Audits:** MMseqs2 screening against pre-`2021-09-07` PDB structures shows evolutionary fusion yields a **10× larger PR-AUC gain (+12.1% vs. +1.2%)** when exact pre-2021 crystal templates are absent; post-2021 temporal holdout (8 proteins from 7 complexes solved in 2022–2026, including 2 strictly unseen `<30% ID` subunits `PslE`/`PslD` in cryo-EM `9V75`) confirms generalization.
* **Actionable Anti-Biofilm Prioritization:** `fpocket` druggability, local NCBI BLASTp against 20,327 reviewed *Homo sapiens* Swiss-Prot proteins (**81.6% zero human homology**), and KEGG/Tn-seq essentiality separation (**93.7% non-essential anti-virulence**) prioritize **PqsH** (*D* = 0.95), **PhzE1** (*D* = 0.84), **GacS** (*D* = 0.63), **PelA**, **AlgA**, **MucR**, and **CsrA/RsmA**.

---

## Repository Structure

```text
pao1-biofilm-interfaceome/
├── config.json                                         # Centralized portable paths, QC thresholds & model metadata
├── requirements.txt                                    # Python package dependencies (matching Table S8)
├── CITATION.cff                                        # Machine-readable citation metadata (GitHub & Zenodo)
├── LICENSE                                             # MIT License
├── README.md                                           # Project documentation & reproduction guide
├── scripts/
│   ├── 01_fetch_and_qc.py                              # KEGG/UniProt curation, AFDB v6 download & pLDDT QC
│   ├── 02_run_pesto.py                                 # 5-channel PeSTo (i_v4_1) inference & N-term index repair
│   ├── 03_run_esm2.py                                  # Two-tier ESM-2 (650M) WT & masked hotspot profiling
│   ├── 04_compute_cfis.py                              # Parameter-free CFIS fusion, 3D patches & 5 Å novelty audit
│   ├── 05_validate_and_plot.py                         # Initial positive-control benchmark & PyMOL B-factor PDBs
│   ├── 05b_polish_figures.py                           # Initial figure visual polish
│   ├── 06_assemble_manuscript.py                       # Programmatic pilot manuscript assembly
│   ├── 06b_graphical_abstract.py                       # Pilot graphical abstract generator
│   ├── 07_export_docx.py                               # Pilot DOCX exporter
│   ├── 08_render_3d_fig5.py                            # Initial headless PyMOL dual-view renderer
│   ├── 10_rev_stats_and_sasa.py                        # 3-ch aligned bench, 7-model ablation, cluster boot & SASA
│   ├── 11_rev_leakage_lipid_ppi.py                     # Pre-2021 MMseqs2 leakage, Lipid TM & 35-protein PDB PPI
│   ├── 12_rev_tier2_benchmark.py                       # Full Tier-2 single-site masked ESM-2 (21,100 bench aa)
│   ├── 13_rev_clustering_and_refs.py                   # 8 clustering regimes (AvgLink) & 16 canonical target audit
│   ├── 14_rev_druggability_selectivity.py              # fpocket baseline, Human Swiss-Prot BLASTp & essentiality
│   ├── 15_rev_rebuild_figures.py                       # Unified final figure rebuild wrapper
│   ├── 15a_fig1_landscape.py                           # Final Figure 1 (712 patches + SASA-matched conservation)
│   ├── 15b_fig2_benchmark.py                           # Final Figure 2 (3-ch Tier-2 ROC/PR + 5-channel validation)
│   ├── 15c_fig3_discovery.py                           # Final Figure 3 (593 unannotated patches + Top 3/channel)
│   ├── 15d_fig4_coupling.py                            # Final Figure 4 (Off-diagonal coupling + KEGG modules)
│   ├── 15e_fig5_3d_pymol.py                            # Final Figure 5 (PyMOL studio renders + vector callouts)
│   ├── 15f_graphical_abstract.py                       # Final Graphical Abstract (300 DPI PNG + vector PDF)
│   ├── 15g_figS1_diagnostics.py                        # Final Supplementary Figure S1 (4-panel diagnostics)
│   └── 16_round2_minor_fixes.py                        # Round-2 audit: Tier-2 vs fpocket, 8/5/2 holdout, %Cov fix
├── data/
│   └── 01_metadata/                                    # Curated PAO1 protein roster, QC summary & UniProt sites
├── outputs/
│   ├── 03_cfis/                                        # Surface patch tables & prioritized hotspot ledgers
│   └── 04_revision/                                    # Revision JSON audits (R1–R5), SASA & fpocket summaries
└── results/
    ├── figures/                                        # Final 300-DPI PNG & vector PDF figures (GA, Figs 1–5, S1)
    ├── tables/                                         # Machine-readable CSV tables & final multi-sheet Excel workbook
    └── pymol_structures/                               # CFIS-colored PDB structures for flagship targets
```

> **Note on Large Intermediate Files:** Raw downloaded AlphaFold PDBs, large Parquet residue matrices, and local BLAST databases are excluded from Git tracking via `.gitignore` and are deterministically regenerated by running the pipeline scripts from step 01. All final summary tables, JSON audit logs, and the complete multi-sheet workbook (`PAO1_Biofilm_Interfaceome_Supplementary_Data_Final.xlsx`) are included directly in `results/tables/`.

---

## Installation & Requirements

### 1. Python Environment (Verified Stack — Supplementary Table S8)
```bash
conda create -n pao1-interfaceome python=3.13 -y
conda activate pao1-interfaceome
pip install -r requirements.txt
```

### 2. External Structural & Sequence Tools
* **PeSTo (`i_v4_1_2021-09-07_11-21`):** Clone the official [PeSTo repository](https://github.com/LBM-EPFL/PeSTo) and verify the `PESTO_REPO` path in `scripts/02_run_pesto.py`.
* **fpocket, NCBI BLAST+, and headless PyMOL:**
```bash
conda install -c conda-forge fpocket pymol-open-source -y
conda install -c bioconda blast -y
```

### 3. Hardware Notes
* **GPU Steps (`02_run_pesto.py`, `03_run_esm2.py`, `12_rev_tier2_benchmark.py`):** Executed on a single NVIDIA Tesla T4 (15 GB VRAM) in ~32 minutes total (PeSTo: 88 s; ESM-2 Tier 1: 12 s; ESM-2 Tier 2 hotspots: 14.4 min; ESM-2 Tier 2 full 57-protein benchmark: 15.8 min).
* **CPU Steps (all other scripts):** Run on standard multi-core CPU workstations or Google Colab CPU instances.

---

## Reproducing the Complete Pipeline

Run all scripts sequentially from the **repository root directory** (using the portable relative paths in `config.json`):

```bash
# Phase 1: Core Sub-Proteome Curation, PeSTo, ESM-2 & CFIS Patching
python scripts/01_fetch_and_qc.py
python scripts/02_run_pesto.py
python scripts/03_run_esm2.py
python scripts/04_compute_cfis.py
python scripts/05_validate_and_plot.py

# Phase 2: Complete 5-Channel Validation, Leakage, Clustering & Selectivity Audits
python scripts/10_rev_stats_and_sasa.py
python scripts/11_rev_leakage_lipid_ppi.py
python scripts/12_rev_tier2_benchmark.py
python scripts/13_rev_clustering_and_refs.py
python scripts/14_rev_druggability_selectivity.py
python scripts/16_round2_minor_fixes.py

# Phase 3: Publication-Grade Figures (300-DPI PNG + Vector PDF)
python scripts/15a_fig1_landscape.py
python scripts/15b_fig2_benchmark.py
python scripts/15c_fig3_discovery.py
python scripts/15d_fig4_coupling.py
python scripts/15e_fig5_3d_pymol.py
python scripts/15f_graphical_abstract.py
python scripts/15g_figS1_diagnostics.py
```

All bootstrap and jitter routines use a fixed random seed (`seed = 42`), and residue-level index/amino-acid parity is asserted programmatically across all 64,997 residues.

---

## Citation

If you use this codebase, methodology, or curated dataset in your research, please cite our study and the Zenodo software archive:

```bibtex
@software{eftekhari2026pao1interfaceome,
  author       = {Eftekhari, Pouriya},
  title        = {{PAO1 Biofilm Interfaceome: Integrative Geometric and Evolutionary Mapping Using PeSTo and ESM-2}},
  year         = {2026},
  version      = {v1.0.0},
  publisher    = {Zenodo},
  url          = {https://github.com/pouriya-eftekhari/pao1-biofilm-interfaceome},
  doi          = {10.5281/zenodo.XXXXXXX}
}
```
*(Replace `10.5281/zenodo.XXXXXXX` with the minted Zenodo DOI after publishing release `v1.0.0`.)*

---

## License

This project is released under the [MIT License](LICENSE). Third-party tools and models (PeSTo, ESM-2, AlphaFold DB, fpocket, NCBI BLAST+, PyMOL) remain subject to their respective original licenses.
