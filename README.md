# PAO1 Biofilm Interfaceome v2.1 (`wCFIS` Anti-Virulence Target Atlas)

An alignment-free, multimodal structural interfaceome and anti-virulence target discovery atlas covering **174 biofilm and quorum-sensing (QS) proteins** (**64,922 scored non-M1 residues**) of *Pseudomonas aeruginosa* PAO1.

This release (`v2.1.0`) provides the complete reproducible datasets, benchmark tables, AlphaFold 3 complex inputs, AutoDock Vina control docking outputs, PyMOL publication figures, and locked numerical audit manifest (`14/14 PASS`) accompanying our manuscript submitted to *Computational Biology and Chemistry*.

## Key Scientific Highlights (`v2.1.0`)
- **6-Channel Geometric & Evolutionary Interfaceome:** AlphaFold2 + 6-channel PeSTo (incl. PeSTo-Carbs) + alignment-free ESM-2 (650M) + ProteinMPNN functional decoupling (`Delta_func = C_ESM-2 - C_MPNN`, rescuing lipid TM interfaces at `q = 1.1e-11`).
- **Anti-Leakage `wCFIS` & Calibration:** 30%-ID homology-grouped nested CV with surface-only 8 A neighborhoods. On `Ligand_Active` (`2.151%`), calibrated `wCFIS` cuts Brier 4.2x (`0.0725 -> 0.0173`), lowers ECE (`0.1708 -> 0.0038`), and lifts `P@10` (`0.315 -> 0.368`; `L2_meta = 0.415`). Zero-shot BioLiP holo (`21` complexes): `P2Rank x C_mask PR-AUC = 0.671`.
- **Clinical Pan-Genome & *In Vivo* CF Lung Validation:** Across `64,912` residues, invariant sites (`SNP=0`) significantly exceed polymorphic sites (`SNP>0`) in `wCFIS` (`p = 7.5e-8`), `C_mask` (`p = 5.5e-20`), `MI_mask` (`p = 4.3e-19`), and `Delta_func` (`p = 6.7e-10`); hotspot SNP rate `2.59%` vs. exposed non-interface surface `4.71%`. Human CF lung RNA-seq (`GSE119356`): `169/174 (97.1%)` expressed *in vivo*.
- **4D Pareto Discovery & Resistance-Escape Mapping:** `3,251` sub-pockets (`11` housekeeping separated; `2,632` novel), yielding `63` Rank-1, `210` Tier 1A (`35` human-clean proteins), and `331` Tier 1B (`60` selectivity-engineerable proteins). 2D mutational scanning (`532` mutants): `0%` escape-prone catalytic anchors across 6/8 flagship pockets.
- **3D Structural Validation & Targeted Vina Control Docking:** Experimental homolog PDBs (`PqsH/2X3N` `1.36 A`, `CsrA/2MF0` `0.70 A`, `PhzE1/3R75` `0.93 A` core RMSD). AutoDock Vina v1.2.5 (`3` seeds, `exhaustiveness=16`) confirms PAO1 preference in 3/3 Tier 1B pairs: `phzE1/P27708` (`ddG = -2.06 kcal/mol`), `pelA/P52849` (`-0.95 kcal/mol`), `rhlB/O75310` (`-0.47 kcal/mol`), plus `PqsH + HHQ` control (`-6.21 kcal/mol`).

## Reproducing the Environment
Install Python dependencies via `pip install -r requirements.txt`.
External CLI tools: PeSTo (+ PeSTo-Carbs), ProteinMPNN (`v_48_020`), Foldseek, MMseqs2, P2Rank, fpocket, PyMOL (`pymol-open-source`), AutoDock Vina v1.2.5, and OpenBabel.
