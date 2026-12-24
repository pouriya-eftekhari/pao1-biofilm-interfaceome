# PAO1 Biofilm Interfaceome v2.1 (`wCFIS` Anti-Virulence Target Atlas)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25603594.svg)](https://doi.org/10.5281/zenodo.25603594)
[![Release](https://img.shields.io/badge/release-v2.1.0-0F766E.svg)](https://github.com/pouriya-eftekhari/pao1-biofilm-interfaceome/releases/tag/v2.1.0)
[![Audit](https://img.shields.io/badge/v2.1_Audit-14%2F14_PASS-15803D.svg)]()
[![Code License: MIT](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)
[![Data License: CC-BY-4.0](https://img.shields.io/badge/Data%20License-CC--BY--4.0-lightgrey.svg)](LICENSE)

An alignment-free, multimodal structural interfaceome and anti-virulence target discovery atlas covering **174 biofilm and quorum-sensing (QS) proteins** (**64,922 scored non-M1 residues**) of *Pseudomonas aeruginosa* PAO1.

This release (**`v2.1.0`**) archives the complete reproducible datasets, benchmark tables, AlphaFold 3 natural complex inputs, AutoDock Vina control docking outputs, PyMOL publication figures, and locked numerical audit manifest (`14/14 PASS`) accompanying our manuscript submitted to *Computational Biology and Chemistry*.

---

## Key Scientific Highlights (`v2.1.0`)

* **6-Channel Geometric & Evolutionary Interfaceome:** Integrates AlphaFold2 structures, 6-channel PeSTo (PPI, lipid, carbohydrate via PeSTo-Carbs, small-molecule ligand, metal ion, DNA/RNA), alignment-free ESM-2 (650M) masked conservation (`C_mask`) and mutational intolerance (`MI_mask`), and ProteinMPNN inverse-folding decoupling (`Δ_func = C_ESM-2 − C_MPNN`), rescuing lipid transmembrane interfaces (`q = 1.1 × 10⁻¹¹`).
* **Anti-Leakage `wCFIS` & Drug-Discovery Calibration:** Evaluated under 30%-identity homology-grouped nested cross-validation with surface-only 8 Å neighborhoods. On `Ligand_Active` (prevalence `2.151%`), calibrated `wCFIS` cuts Brier score **4.2×** vs. raw PeSTo (`0.0725 → 0.0173`), lowers ECE (`0.1708 → 0.0038`), and lifts `Precision@10` (`0.315 → 0.368`; `L2_meta = 0.415`, outperforming P2Rank `0.285` and fpocket `0.060`). On `Lipid_TM` (`25.011%`), `Precision@10` rises from `0.750` to `0.838` (`Brier: 0.1325 → 0.1163`). Zero-shot external BioLiP holo benchmark (`21` complexes) achieves `P2Rank × C_mask PR-AUC = 0.671`.
* **Clinical Pan-Genome & *In Vivo* CF Lung Validation:** Across **64,912** scored residues in RefSeq clinical *P. aeruginosa* proteomes, invariant sites (`SNP = 0`, `96.92%`) significantly exceed polymorphic sites (`SNP > 0`, `3.08%`) across `wCFIS` (paired surface `p = 7.5 × 10⁻⁸`), `C_mask` (`p = 5.5 × 10⁻²⁰`), `MI_mask` (`p = 4.3 × 10⁻¹⁹`), and `Δ_func` (`p = 6.7 × 10⁻¹⁰`). Interface hotspots (`p_max ≥ 0.70`) exhibit nearly half the polymorphism rate of exposed non-interface surfaces (`2.59%` vs. `4.71%`). Human cystic fibrosis lung RNA-seq (`GSE119356`) confirms *in vivo* expression of **169/174 (97.1%)** targets.
* **4D Pareto Target Discovery & 2D Resistance-Escape Mapping:** Hierarchical clustering (`10 Å` average linkage) resolves **3,251 sub-pockets** (`11` housekeeping controls separated; **2,632** novel anti-virulence pockets), yielding **63 Rank-1**, **210 Tier 1A** (`35` human-clean proteins), and **331 Tier 1B** (`60` selectivity-engineerable proteins) pockets. Exhaustive 2D mutational scanning (`532` mutants) identifies **0% escape-prone** catalytic anchors across 6/8 flagship pockets (e.g., PelA `D528`, `D530`, `H761`).
* **3D Structural Validation & Targeted Control Docking:**
  * Experimental homolog PDB audits: `PqsH/2X3N` (`1.36 Å` core Cα RMSD; `27/34` FAD contacts), `CsrA/2MF0` (`0.70 Å`; `23/23` RNA & `38/38` homodimer contacts), and `PhzE1/3R75` (`0.93 Å` chorismate-binding domain core RMSD; `11/11` Mg²⁺ & `20/20` BEZ/PYR contacts).
  * Targeted AutoDock Vina (`v1.2.5`, 3 independent seeds, exhaustiveness `16`, pH `7.4`) inside identical superposed pocket boxes confirms bacterial pocket preference in 3/3 flagship Tier 1B pairs:
    * `phzE1` vs. Human `P27708` (Chorismate): `−7.33` vs. `−5.28 kcal/mol` (`ΔΔG = −2.06 kcal/mol`)
    * `pelA` vs. Human `P52849` (GalNAc): `−6.15` vs. `−5.20 kcal/mol` (`ΔΔG = −0.95 kcal/mol`)
    * `rhlB` vs. Human `O75310` (dTDP-L-rhamnose): `−10.00` vs. `−9.53 kcal/mol` (`ΔΔG = −0.47 kcal/mol`)
    * Positive substrate control `PqsH + HHQ`: `−6.21 kcal/mol` (`3.51 Å` from core)

---

## Repository Structure

```text
├── README.md                              # Project overview & locked v2.1.0 summary
├── CITATION.cff                           # Machine-readable citation metadata (with Zenodo DOI)
├── LICENSE                                # MIT (code) & CC-BY-4.0 (data/atlas/figures)
├── requirements.txt                       # Pinned Python & CLI dependencies
├── metadata/
│   ├── results_manifest.json              # Complete locked numerical audit (14/14 PASS)
│   ├── Manuscript_Numbers_CheatSheet_v2_1.md
│   └── Figure_Legends_v2_1.md
├── tables/                                # 23 publication & supplementary CSV tables
├── figures/                               # 8 main figures + Graphical Abstract + Figure S1 (600 DPI PNG & PDF)
├── alphafold3_inputs/                     # Ready-to-run AlphaFold 3 Server JSON jobs
└── notebooks/                             # Complete analysis pipeline notebook (.ipynb)
```

---

## Reproducing the Environment

```bash
pip install -r requirements.txt
```

External structural and bioinformatics CLI tools used across the pipeline:
* **PeSTo** & **PeSTo-Carbs** (6th channel for EPS carbohydrates)
* **ProteinMPNN** (`v_48_020`)
* **Foldseek** & **MMseqs2**
* **P2Rank** & **fpocket**
* **Open-Source PyMOL** (`pymol-open-source`), **AutoDock Vina v1.2.5**, and **OpenBabel**

---

## Citation

If you use this atlas, code, or tables in your research, please cite the archived Zenodo release (`v2.1.0`):

> Eftekhari, P. (2026). *PAO1 Biofilm Interfaceome v2.1: Multimodal Structural Interfaceome and Anti-Virulence Target Atlas of Pseudomonas aeruginosa PAO1* (Version 2.1.0) [Dataset]. Zenodo. https://doi.org/10.5281/zenodo.25603594

```bibtex
@dataset{eftekhari_2026_pao1_interfaceome_v2_1,
  author       = {Eftekhari, Pouriya},
  title        = {{PAO1 Biofilm Interfaceome v2.1: Multimodal Structural Interfaceome and Anti-Virulence Target Atlas of Pseudomonas aeruginosa PAO1}},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v2.1.0},
  doi          = {10.5281/zenodo.25603594},
  url          = {[https://doi.org/10.5281/zenodo.25603594](https://doi.org/10.5281/zenodo.25603594)}
}
```
