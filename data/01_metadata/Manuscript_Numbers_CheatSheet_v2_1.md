# PAO1 Biofilm Interfaceome v2.1 — Manifest-Locked Manuscript Numbers Cheat-Sheet
Generated UTC: 2026-12-24 02:44:06Z

## 1. Dataset & Structural QC (Phase 1)
- **Proteins:** 174 PAO1 biofilm/quorum-sensing proteins (163 non-essential anti-virulence; 11 housekeeping/export separated in Phase 3).
- **Residues:** 64,997 total AlphaFoldDB residues; 75 initiator Met-1 (`resseq == 1`) strictly masked -> **64,922** scored non-M1 residues.
- **Inverse Folding Decoupling (ProteinMPNN vs ESM-2):** Spearman rho = **0.3567** across 64,922 non-M1 residues.
- **6-Channel Hotspots (p >= 0.70, non-M1):** PPI = 9,076, Lipid = 4,161, Carbohydrate (Ch.6) = 2,270, Ligand = 1,849, Metal Ion = 930, DNA/RNA = 769.

## 2. Benchmarks & Statistical Validation (Phase 2)
### Five-Channel Homology-Grouped Nested CV (PR-AUC, 10,000-rep Cluster Bootstrap)
- **Global_3Ch_Aligned:** PeSTo=0.267 -> wCFIS=0.287 | ECE: 0.177 -> 0.003
- **Ligand_Active:** PeSTo=0.261 -> wCFIS=0.320 | ECE: 0.171 -> 0.004 | P2Rank=0.186, P2Rank*Cmask=0.233, fpocket=0.056
- **Metal_Ion:** PeSTo=0.575 -> wCFIS=0.569 | ECE: 0.139 -> 0.001
- **DNA_Binding:** PeSTo=0.395 -> wCFIS=0.462 | ECE: 0.112 -> 0.052
- **Lipid_TM:** PeSTo=0.663 -> wCFIS=0.710 | ECE: 0.095 -> 0.006
- **PPI_PDB:** PeSTo=0.731 -> wCFIS=0.726 | ECE: 0.096 -> 0.025

### Alignment-Free ESM-2 C_mask vs Deep UniRef50 MSA (57 Proteins, Median MSA depth = 1,481)
- **Global 3-Ch:** ESM-2 PR = 0.1570 vs MSA PR = 0.1104 (p = 0.0074)
- **Ligand/Active:** ESM-2 PR = 0.1956 vs MSA PR = 0.1217 (p = 0.0010)
- **Metal Ion:** ESM-2 PR = 0.1818 vs MSA PR = 0.0800 (p = 0.0088)
- **DNA Binding:** ESM-2 PR = 0.2144 vs MSA PR = 0.2068 (p = 0.6955)

### External Zero-Shot BioLiP Holo Benchmark (<4.5 A; n = 21 holo PDBs, 378 contacts)
- ESM-2 C_mask = 0.170 | PeSTo = 0.209 | wCFIS (Zero-Shot) = 0.241 | P2Rank = 0.328 | **P2Rank x C_mask = 0.375** (vs PeSTo p = 0.0474).

### Protein-Level SASA-Matched Enrichment & Lipid TM Rescue (delta_func)
- **Pooled (5-Ch):** paired ΔC_mask = +0.186 (q = 6.78e-24); paired Δ(Δ_func) = +0.131 (q = 4.49e-26).
- **Lipid TM Rescue:** Raw C_mask CR1 OLS β = 0.01 (q = 0.438, ns) -> **Δ_func CR1 OLS β = +0.13 (q = 1.13e-11)**.
- **Carbohydrate (Ch. 6):** paired ΔC_mask = +0.211 (n = 160, q = 2.36e-19); paired Δ(Δ_func) = +0.182 (q = 2.36e-19).

## 3. Discovery, Pan-Genome, GEO, Paralogs & Resistance-Escape (Phase 3)
- **10 A Average-Linkage Sub-Pockets:** **3,251** (6-channel) / **2,879** (5-channel); median size = **5.0 residues**, max = **19 residues**, median diameter = **10.2 A**.
- **Housekeeping Separation:** **11** proteins (227 sub-pockets) separated -> **163** anti-virulence proteins (**3,024** sub-pockets; **2,632** novel).
- **4D Pareto & Translational Tiers:** **63** strict Pareto Rank-1 sub-pockets; **Tier 1A (Human-Clean Druggable)** = **210** sub-pockets (**35** unique proteins); **Tier 1B (Selectivity-Handle)** = **331** sub-pockets (**60** unique proteins); Tier 2 = 1,198; Tier 3 = 893.
- **100-Strain RefSeq Pan-Genome Audit (Top 20):** Core prevalence = **90%–100%** (median **100/100** complete clinical/reference strains); median pocket residue conservation = **100.00%**.
- **In Vivo Human CF Lung RNA-seq (GSE119356, CPM-normalized):** **18/20** Top Tier 1A/1B targets actively detected in >=3/5 lung regions (median in vivo CPM = **46.2**, median percentile = **53.0%**; **8/8** flagship resistance-mapped pockets detected in **5/5** lung regions; e.g., `pelG` log2FC = **+3.68** in vivo vs in vitro).
- **Full PAO1 Chromosomal CDS Paralog Audit (5,572 loci, GCF_000006765.1):** Unique = 1,023 | Divergent Paralog = 1,166 | High-Pocket-Identity Dual-Target = 443 (correctly capturing `phzE1 [PA4214]` -> `phzE2 [PA1903]` at 100% pocket identity).
- **2D Resistance-Escape Mapping (Top 8 Pockets, 532 Single-Point Substitutions):** **6/8** pockets (`pslA, hcpA, pelA, phzE1, pelG, wspE`) exhibit **0.0%** escape-prone substitutions (`MPNN >= -1.5` & `ESM-2 >= -3.0`); overall escape-prone fraction = **1.50%** (strict: 0.56%; permissive: 2.26%).

## 4. Structural Translation & Selectivity Handles (Phase 4)
- **Domain-Anchored Superposition of 8 Tier 1B Pairs (TM >= 0.30):** Pocket shell (6 A) C-alpha RMSD = **0.71–3.70 A**; actionable selectivity handles = **5–14** per pocket.
- **Flagship 3D Pairs (Figure 8):** `phzE1` vs P27708 (TM=0.58, RMSD=2.22 A, 13 handles), `PA1611` vs Q15119 (TM=0.65, RMSD=0.74 A, 9 handles), `pelA` vs P52849 (TM=0.55, RMSD=3.28 A, 11 handles), `rhlB` vs O75310 (TM=0.86, RMSD=1.02 A, 5 handles).

## 5. Additional Locked Roadmap v2.1.0 Audits (Steps 1.4, 2.6, 3.3, 3.4, 3.5, 4.1, 4.5)
- **Step 1.4 BLASTp False-Negative Rate vs Global Foldseek:** BLASTp-none = 130 | Foldseek-rescued = 72 | **BLASTp FN rate = 55.38%**.
- **Step 2.6 Drug-Discovery Metrics (Ligand_Active, prevalence = 2.151%):** PeSTo (`EF@1%=23.09, P@10=0.315, Brier=0.0725, ECE=0.1708`) -> wCFIS_cal (`P@10=0.368, Brier=0.0173, ECE=0.0038`) & L2_meta (`EF@1%=23.09, EF@5%=12.89, P@10=0.415, Brier=0.0170`). Lipid TM prevalence = **25.011%** (`P@10: 0.750 -> 0.838, Brier: 0.1325 -> 0.1163`).
- **Step 3.3 Distal Sub-Pockets InterPro/Pfam + MucR Clarification:** 374/488 (76.6%) map to InterPro/Pfam domains (247 direct Pfam). **MucR (PA1727):** `23.61 Å` = distal GGDEF metal-ion pocket (`Q9I310_ion_P1`) from curated EAL; `21.81 Å` = adjacent GGDEF `dna_rna/protein` patch (`Q9I310_dna_rna_P1`) from EAL.
- **Step 3.4 Full 174-Protein Clinical Pan-Genome (SNP=0 vs SNP>0, n=64,912 residues):** Invariant (SNP=0) significantly higher than polymorphic (SNP>0) in `wCFIS` (surface paired p = 7.5e-8), `C_mask` (paired p = 5.5e-20), `MI_mask` (p = 4.3e-19), and `Delta_func` (p = 6.7e-10). Polymorphism rate: **2.59%** in hotspots vs **4.71%** in exposed non-interface surface.
- **Step 3.5 Classic Controls & Full-Proteome In Vivo CF Expression (GSE119356):** **169/174 (97.1%)** detected in >=3/5 human CF lung regions. Controls recovered: `LasR` (19/30 sites at p>=0.7, wCFIS=0.864, 434.7 CPM), `PqsR/MvfR` (15/20 sites, wCFIS=0.746, 36.3 CPM), `PqsD` (deep tunnel catalytic C113/H258 RSA<0.06 captured by P2Rank=0.782, fpocket=0.957, C_mask=0.984).
- **Step 4.1 Experimental Homolog PDB Validation & AF3 JSONs:** `PqsH/2X3N` (core RMSD=1.36 A; 27/34 FAD contacts, wCFIS 0.607 vs 0.030), `CsrA/2MF0` (core RMSD=0.70 A; 23/23 RNA & 38/38 dimer contacts), `PhzE1/3R75` (chorismate-binding domain core RMSD=0.93 A; 11/11 Mg2+ & 20/20 BEZ/PYR contacts, wCFIS 0.772 vs 0.066).
- **Step 4.5 Targeted AutoDock Vina Control Docking (3 seeds, exh=16):** PAO1 favored in 3/3 Tier 1B pairs: `phzE1` vs `P27708` (Chorismate: -7.33 vs -5.28, **ddG = -2.06 kcal/mol**), `pelA` vs `P52849` (GalNAc: -6.15 vs -5.20, **ddG = -0.95 kcal/mol**), `rhlB` vs `O75310` (dTDP-rhamnose: -10.00 vs -9.53, **ddG = -0.47 kcal/mol**); `PqsH + HHQ` control = **-6.21 kcal/mol** (3.51 A from core).
- **Step 5.2 PqsH / COQ6 Consistency Check:** Tier=N/A | BLASTp_top=O15229 (id=N/A) | Foldseek_TM=N/A | human_offtarget_flag=N/A
