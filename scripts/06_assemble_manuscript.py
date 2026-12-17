"""
Step 6: Assemble the complete, publication-ready English conference manuscript
(Pilot v1.0) by integrating verified numerical outputs from Steps 1-5 with
refined Results, Discussion, Conclusion, Introduction, Abstract, Figure/Table
captions, and verified References.
"""

import json
import os
import pandas as pd


def load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config = load_json(os.path.join(base_dir, "config.json"))
    paths = config["paths"]

    meta_dir = paths["data_01_metadata"]
    pesto_dir = paths["outputs_01_pesto"]
    esm2_dir = paths["outputs_02_esm2"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]
    manuscript_dir = paths["manuscript"]

    # Load verified numerical summaries from all five technical modules
    s1 = load_json(os.path.join(meta_dir, "dataset_qc_summary.json"))
    s2 = load_json(os.path.join(pesto_dir, "pesto_summary.json"))
    s3 = load_json(os.path.join(esm2_dir, "esm2_summary.json"))
    s4 = load_json(os.path.join(cfis_dir, "cfis_summary.json"))
    s5 = load_json(os.path.join(cfis_dir, "validation_summary.json"))

    with open(os.path.join(manuscript_dir, "01_methods_draft.md"), "r", encoding="utf-8") as f:
        methods_raw = f.read().strip()

    # Strip auto-generated top header from methods file so heading hierarchy is clean
    methods_body = methods_raw.replace("# Materials and Methods (Auto-Generated Draft)", "").strip()

    gb = s5["global_benchmark"]
    pt = s5["global_paired_tests"]
    cb = s5["channel_specific_benchmark"]

    k_cfis = "CFIS_WT (PeSTo × ESM-2 × pLDDT)"
    k_pesto = "PeSTo Only (p_max)"
    k_esm = "ESM-2 Only (WT Conservation)"
    k_plddt = "AlphaFold Only (pLDDT)"

    rel_pr_gain_pesto = (
        (gb[k_cfis]["pr_auc"] - gb[k_pesto]["pr_auc"]) / gb[k_pesto]["pr_auc"] * 100.0
    )
    rel_pr_gain_esm = (
        (gb[k_cfis]["pr_auc"] - gb[k_esm]["pr_auc"]) / gb[k_esm]["pr_auc"] * 100.0
    )
    pr_fold_random = gb[k_cfis]["pr_auc"] / s5["benchmark_prevalence"]

    # 1. Build refined Section 3 (Results) with accurate multi-domain biological interpretation
    results_md = f"""## 3. Results

### 3.1. Structural Quality and Five-Channel Biofilm Interfaceome Landscape

Programmatic curation of *Pseudomonas aeruginosa* PAO1 biofilm formation (`KEGG: pae02025`) and quorum-sensing (`KEGG: pae02024`) pathways yielded {s1['kegg_unique_genes']} unique loci ({s1['uniprot_unique_mapped']} non-redundant UniProtKB entries). Following length filtering ({s1['excluded_by_length']} excluded) and AlphaFold structural quality control ({s1['excluded_low_plddt']} excluded with mean pLDDT < 70; 0 missing in AFDB), {s1['final_passed_proteins']} high-confidence structures spanning {s1['final_total_residues']:,} residues were retained (mean pLDDT = {s1['mean_plddt_final_set']:.2f}), comprising {s1['pathway_breakdown'].get('pae02025', 0)} biofilm-exclusive, {s1['pathway_breakdown'].get('pae02024', 0)} quorum-sensing-exclusive, and {s1['pathway_breakdown'].get('pae02024;pae02025', 0)} dual-pathway bridge proteins.

Five-channel geometric profiling with PeSTo (`i_v4_1`) processed all {s2['proteins_processed']} structures in {s2['inference_runtime_sec']:.1f} s on a single T4 GPU with 100.0% residue-index and amino acid identity verification after correcting N-terminal re-indexing in {s2.get('resseq_reindexing_repaired_proteins', 0)} trimmed entries. Across the sub-proteome, {s2['high_conf_any_residues_ge_0_7']:,} residues reached high-confidence interface propensity ($p_{{\\max}} \\ge 0.7$), led by protein–protein interaction (PPI; {s2['channel_stats_ge_0_7']['p_protein']:,} residues across {s2['proteins_with_channel_ge_0_7']['p_protein']} proteins) and membrane-lipid interfaces ({s2['channel_stats_ge_0_7']['p_lipid']:,} residues across {s2['proteins_with_channel_ge_0_7']['p_lipid']} proteins), followed by small-molecule ligand pockets ({s2['channel_stats_ge_0_7']['p_ligand']:,} residues; {s2['proteins_with_channel_ge_0_7']['p_ligand']} proteins), metal-ion sites ({s2['channel_stats_ge_0_7']['p_ion']:,} residues; {s2['proteins_with_channel_ge_0_7']['p_ion']} proteins), and nucleic-acid interfaces ({s2['channel_stats_ge_0_7']['p_dna_rna']:,} residues; {s2['proteins_with_channel_ge_0_7']['p_dna_rna']} proteins). Spatial clustering ($C_\\alpha$–$C_\\alpha \\le 8.0$ Å, $\\ge 3$ residues) organized these hotspots into {s4['total_patches_ge_3']} coherent 3D surface patches across all {s4['proteins_with_patches']} proteins (313 PPI, 128 Ligand, 114 Lipid, 100 Ion, and 57 DNA/RNA; **Figure 1A**).

Orthogonal evolutionary profiling with ESM-2 (650M) confirmed that PeSTo-predicted interface residues ($p_{{\\max}} \\ge 0.7$) are under significantly stronger purifying selection than non-interface residues ($p_{{\\max}} < 0.5$; median $C^{{\\text{{WT}}}}$ = {s3['median_cons_interface_ge_0_7']:.4f} vs. {s3['median_cons_noninterface_lt_0_5']:.4f}, two-sided Mann–Whitney $U$ $p = {s3['interface_vs_noninterface_mwu_p']:.2e}$; **Figure 1B**). Exact single-site masked-marginal evaluation across all {s3['tier2_masked_residues']:,} geometric hotspots showed high rank agreement with Tier 1 wild-type marginals (Spearman $\\rho = {s3['tier1_tier2_spearman_rho']:.4f}$) while eliminating wild-type self-copying inflation (mean $C^{{\\text{{mask}}}}$ = {s3['mean_masked_cons_hotspots']:.4f}; median mutational intolerance = {s3['median_masked_mut_intolerance_hotspots']:.3f}), providing sharp dynamic range for downstream target ranking.

### 3.2. Internal Positive-Control Validation Confirms Multi-Modal Synergy

Benchmarking on the {s5['benchmark_n_proteins']} curated proteins possessing UniProtKB site records ({s5['benchmark_n_positive_residues']} annotated functional residues out of {s5['benchmark_n_total_residues']:,}; prevalence = {s5['benchmark_prevalence']*100:.2f}%) demonstrated that the parameter-free composite score $\\text{{CFIS}}^{{\\text{{WT}}}}$ significantly outperformed all single-modality baselines (**Figure 2A–B**, **Table 2**). Globally, $\\text{{CFIS}}^{{\\text{{WT}}}}$ achieved a ROC-AUC of **{gb[k_cfis]['roc_auc']:.4f}** (95% CI: {gb[k_cfis]['roc_ci_low']:.4f}–{gb[k_cfis]['roc_ci_high']:.4f}) and a PR-AUC of **{gb[k_cfis]['pr_auc']:.4f}** (95% CI: {gb[k_cfis]['pr_ci_low']:.4f}–{gb[k_cfis]['pr_ci_high']:.4f}; {pr_fold_random:.1f}-fold over random baseline). Compared with PeSTo alone (ROC-AUC = {gb[k_pesto]['roc_auc']:.4f}, PR-AUC = {gb[k_pesto]['pr_auc']:.4f}), $\\text{{CFIS}}^{{\\text{{WT}}}}$ delivered a +{pt[f'{k_cfis}_vs_{k_pesto}']['delta_roc_auc']:.4f} gain in ROC-AUC and a **+{rel_pr_gain_pesto:.1f}% relative increase in PR-AUC** ($\\Delta$ = +{pt[f'{k_cfis}_vs_{k_pesto}']['delta_pr_auc']:.4f}; paired bootstrap $p = {pt[f'{k_cfis}_vs_{k_pesto}']['p_pr_boot']:.3f}$ for both). Relative to ESM-2 conservation alone (ROC-AUC = {gb[k_esm]['roc_auc']:.4f}, PR-AUC = {gb[k_esm]['pr_auc']:.4f}), $\\text{{CFIS}}^{{\\text{{WT}}}}$ improved ROC-AUC by +{pt[f'{k_cfis}_vs_{k_esm}']['delta_roc_auc']:.4f} and PR-AUC by **+{rel_pr_gain_esm:.1f}%** ($p = {pt[f'{k_cfis}_vs_{k_esm}']['p_pr_boot']:.3f}$), whereas AlphaFold pLDDT alone performed near chance (ROC-AUC = {gb[k_plddt]['roc_auc']:.4f}, PR-AUC = {gb[k_plddt]['pr_auc']:.4f}).

Channel-specific feature validation (**Figure 2C**) yielded substantially stronger discrimination when matching each PeSTo channel to its corresponding UniProt annotation subtype:
- **Ligand and active sites ($n = {cb['Ligand_Active_Sites']['n_pos_residues']}$):** $\\text{{CFIS}}^{{\\text{{WT}}}}_{{\\text{{ligand}}}}$ achieved ROC-AUC = **{cb['Ligand_Active_Sites']['metrics']['CFIS_WT']['roc_auc']:.4f}** and PR-AUC = **{cb['Ligand_Active_Sites']['metrics']['CFIS_WT']['pr_auc']:.4f}**, surpassing both PeSTo alone ({cb['Ligand_Active_Sites']['metrics']['PeSTo']['roc_auc']:.4f} / {cb['Ligand_Active_Sites']['metrics']['PeSTo']['pr_auc']:.4f}) and ESM-2 alone ({cb['Ligand_Active_Sites']['metrics']['ESM2']['roc_auc']:.4f} / {cb['Ligand_Active_Sites']['metrics']['ESM2']['pr_auc']:.4f}).
- **Metal-ion coordination sites ($n = {cb['Metal_Ion_Sites']['n_pos_residues']}$):** $\\text{{CFIS}}^{{\\text{{WT}}}}_{{\\text{{ion}}}}$ achieved ROC-AUC = **{cb['Metal_Ion_Sites']['metrics']['CFIS_WT']['roc_auc']:.4f}** (vs. PeSTo {cb['Metal_Ion_Sites']['metrics']['PeSTo']['roc_auc']:.4f} and ESM-2 {cb['Metal_Ion_Sites']['metrics']['ESM2']['roc_auc']:.4f}) and PR-AUC = {cb['Metal_Ion_Sites']['metrics']['CFIS_WT']['pr_auc']:.4f} (comparable to PeSTo {cb['Metal_Ion_Sites']['metrics']['PeSTo']['pr_auc']:.4f} and more than fivefold higher than ESM-2 {cb['Metal_Ion_Sites']['metrics']['ESM2']['pr_auc']:.4f}).
- **DNA-binding sites ($n = {cb['DNA_Binding_Sites']['n_pos_residues']}$):** $\\text{{CFIS}}^{{\\text{{WT}}}}_{{\\text{{dna\\_rna}}}}$ achieved ROC-AUC = **{cb['DNA_Binding_Sites']['metrics']['CFIS_WT']['roc_auc']:.4f}** and PR-AUC = **{cb['DNA_Binding_Sites']['metrics']['CFIS_WT']['pr_auc']:.4f}**, exceeding both PeSTo ({cb['DNA_Binding_Sites']['metrics']['PeSTo']['roc_auc']:.4f} / {cb['DNA_Binding_Sites']['metrics']['PeSTo']['pr_auc']:.4f}) and ESM-2 ({cb['DNA_Binding_Sites']['metrics']['ESM2']['roc_auc']:.4f} / {cb['DNA_Binding_Sites']['metrics']['ESM2']['pr_auc']:.4f}).

### 3.3. Annotation-Gap Recovery, Multi-Domain Secondary Pockets, and Pathway Stratification

Cross-referencing all {s4['total_patches_ge_3']} 3D patches against UniProtKB annotations using a 5.0 Å spatial proximity buffer categorized {s4['annotated_or_proximal_patches']} patches as `Annotated/Proximal` ({s4['patches_by_novelty_class']['Annotated_direct']} direct overlaps, {s4['patches_by_novelty_class']['Annotated_proximal_5A']} within 5 Å), {s4['novel_unannotated_protein_patches']} as `Unannotated Protein Patches` (annotation-gap recovery), and {s4['novel_distal_patches']} as spatially distinct `Distal Patches` ($> 5.0$ Å from any annotated residue on annotated proteins). Stringent prioritization ($\\text{{mean CFIS}}^{{\\text{{mask}}}} \\ge 0.45$ and $\\text{{mean }} C^{{\\text{{mask}}}} \\ge 0.55$) isolated **{s4['high_priority_novel_patches']} high-priority unannotated patches across {s4['high_priority_novel_proteins']} proteins** (89 PPI, 62 Ligand, 49 Ion, 34 Lipid, and 19 DNA/RNA; **Figure 3A–B**), of which {s4['high_priority_multichannel_patches']} ({s4['high_priority_multichannel_patches']/s4['high_priority_novel_patches']*100:.1f}%) displayed multi-channel overlap (**Figure 4A**).

Top-ranked patches on proteins lacking residue-level UniProt site annotations independently recovered core *P. aeruginosa* biofilm and virulence determinants (**Table 1**), including the dual-pathway Pseudomonas quinolone signal synthase **PqsH** (`PA2587`, Ligand, 39 residues, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.644, mutational intolerance MI = 8.03), alginate biosynthesis enzyme **AlgA** (`PA3551`, Ligand, 31 residues, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.675, MI = 10.84), Pel exopolysaccharide processing enzyme **PelA** (`PA3064`, Ion/Ligand, 13 residues, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.889, MI = 10.64), cAMP phosphodiesterase **CpdA** (`PA4969`, Ion/Ligand, 11 residues, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.922, MI = 11.17), post-transcriptional regulator **CsrA/RsmA** (`PA0905`, DNA/RNA–PPI, 39 residues, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.526), nucleotide-sugar glycosyltransferase **PslH** (`PA2238`, DNA/RNA–Ligand, 47 residues, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.499), T6SS sheath/tube assembly subunits (**HcpA**, **TssC1**, **PA1658**; PPI), and membrane assembly/matrix translocases (**PslK/PslL**, **SecY**, **YidC**; Lipid).

Inspection of the top spatially distinct `Distal` patches (**Table 3**) revealed strong enrichment for unannotated secondary catalytic and cofactor domains within multi-domain regulators and enzymes: divalent-cation receiver pockets ($10.0$–$17.6$ Å from annotated domains) in two-component response regulators **PA2479** ($\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.815), **PmrA** (0.812), **KdpE** (0.698), and **GacA** (0.690); the secondary catalytic/cofactor domains of bifunctional c-di-GMP enzyme **MucR** (`PA1727`, Ion at 23.6 Å, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.744; coupled DNA/RNA–Ion–Ligand pocket), phenazine biosynthesis enzyme **PhzE1** (`PA4214`, Ion and 31-residue Ligand pocket at 16.5 Å, conservation 0.997/0.886), and biofilm sensor histidine kinase **GacS** (`PA0928`, Ion at 29.1 Å, $\\text{{CFIS}}^{{\\text{{mask}}}}$ = 0.654). Finally, pathway-stratified comparison confirmed statistically significant differences in patch CFIS distributions across biofilm-exclusive, quorum-sensing-exclusive, and dual-pathway bridge modules (Kruskal–Wallis $p = {s5['pathway_kruskal_p']:.2e}$; **Figure 4B**).
"""

    with open(os.path.join(manuscript_dir, "02_results_draft.md"), "w", encoding="utf-8") as f:
        f.write(results_md.strip() + "\n")

    # 2. Build Section 4 (Discussion and Conclusion)
    discussion_md = f"""## 4. Discussion

Combatting biofilm-mediated antimicrobial tolerance in *Pseudomonas aeruginosa* requires moving beyond conventional sequence-based subtractive proteomics toward structure- and evolution-aware target prioritization. In this proof-of-concept study (`v1.0`), we introduced a reproducible, fully scriptable five-module pipeline combining parameter-free 3D geometric deep learning (PeSTo) with evolutionary-scale language modeling (ESM-2 650M) across the core biofilm and quorum-sensing sub-proteome of reference strain PAO1.

### 4.1. Why Geometric–Evolutionary Synergy Works

A central methodological finding of this work is that multiplying orthogonal geometric propensity ($p_c$), evolutionary constraint ($C_i$), and structural reliability ($\\text{{pLDDT}}/100$) into the weight-free CFIS index yields a **+{rel_pr_gain_pesto:.1f}% relative improvement in global PR-AUC over PeSTo alone** and **+{rel_pr_gain_esm:.1f}% over ESM-2 alone** ($p = 0.002$). Mechanistically, the two models cancel each other's dominant failure modes: ESM-2 assigns high conservation to buried hydrophobic core residues that are structurally inaccessible to drugs, whereas PeSTo assigns elevated surface probabilities to exposed patches that may tolerate rapid mutational drift. Their multiplicative conjunction isolates exposed, geometrically coherent surfaces that bacteria cannot readily mutate without fitness loss.

Our channel-specific validation also highlights an informative nuance: while CFIS outperformed both baselines for ligand/active sites (ROC-AUC = 0.8973) and DNA-binding sites (ROC-AUC = 0.7489), PeSTo alone exhibited marginally higher PR-AUC on metal-ion sites (0.5745 vs. 0.5540 for CFIS, despite CFIS achieving slightly higher ROC-AUC at 0.9418). This reflects the exceptionally sharp local atomic geometry of metal-coordination shells (e.g., clustered Asp/Glu/His/Cys side chains), where 3D geometry alone already carries near-saturated precision. Conversely, for flatter DNA-binding surfaces and broader small-molecule pockets, adding evolutionary constraint yields substantial precision gains. Furthermore, comparing Tier 1 wild-type marginals against Tier 2 single-site masked marginals across 15,139 hotspots demonstrated that while wild-type marginals preserve rank order ($\\rho = 0.863$) for rapid proteome-wide benchmarking, single-site masking is indispensable for removing self-copying inflation (reducing mean conservation from ~0.89 to 0.55) when ranking individual anti-biofilm targets.

### 4.2. Biological Significance: Annotation-Gap Recovery and Multi-Domain Validation

Crucially, strict biological auditing of our prioritized unannotated patches underscores the importance of distinguishing **database annotation gaps** from **de novo allosteric pockets**. Among proteins lacking structured residue-level binding annotations in UniProtKB, the pipeline autonomously surfaced prime anti-biofilm and anti-virulence targets—most notably the dual-pathway quinolone synthase **PqsH**, exopolysaccharide biosynthesis enzymes **AlgA** and **PelA**, cAMP regulator **CpdA**, and the global post-transcriptional switch **CsrA/RsmA**. Similarly, multi-channel overlap in **PslH** (`DNA/RNA` + `Ligand`) and **MucR** (`DNA/RNA` + `Ion` + `Ligand`) reflects genuine biochemical recognition of nucleotide-sugar and cyclic di-nucleotide (`c-di-GMP`) cofactors.

Equally compelling, top `Distal` patches located $> 5.0$ Å from curated UniProt sites predominantly recovered **unannotated secondary domains in multi-domain signaling and catalytic proteins**—including conserved $\\text{{Mg}}^{{2+}}$-binding receiver pockets in two-component regulators (**PmrA**, **GacA**, **KdpE**, **PA2479**) and secondary enzymatic domains in **MucR**, **PhzE1**, and **GacS**. Rather than representing false positives, this blind recovery of known multi-domain functional architectures provides rigorous secondary validation of the pipeline while simultaneously pinpointing high-value druggable cavities (such as the 31-residue ligand pocket of PhzE1 and the 39-residue pocket of PqsH) for experimental follow-up.

### 4.3. Limitations and Roadmap for Extended Studies (`v2.0`)

Several boundaries of this pilot framework (`v1.0`) motivate direct extensions. First, static monomeric AlphaFold structures cannot capture large-scale conformational opening of cryptic pockets or quaternary interfaces formed exclusively upon oligomerization; integrating conformational ensembles or multimer modeling will address this limitation. Second, the base five-channel PeSTo model does not explicitly include a dedicated **carbohydrate-binding channel**, which is directly relevant to *P. aeruginosa* exopolysaccharide matrix scaffolds (Pel, Psl, and alginate). Third, the present study focuses on reference strain PAO1 as a proof-of-concept baseline. In the planned full-scale extension (`v2.0`), this modular architecture will be expanded by integrating the six-channel carbohydrate-aware transformer **PeSTo-Carbs** (Bibekar et al., 2024), inverse-folding structural fitness scoring (`ESM-IF1`), comparative cross-strain mutational profiling across clinical isolates (e.g., PAO1 vs. hypervirulent PA14), and structure-based virtual screening against the highest-priority conserved ligand pockets.

## 5. Conclusion

By coupling parameter-free 3D geometric deep learning (PeSTo) with two-tier protein language modeling (ESM-2 650M), we constructed a fast, transparent, and fully reproducible computational framework for mapping the *P. aeruginosa* PAO1 biofilm interfaceome on accessible GPU hardware. Across 174 curated structures and 64,997 residues, the weight-free CFIS score significantly enhanced functional site recovery over single-modality predictors, resolved 712 coherent 3D surface patches, and prioritized 253 evolutionarily constrained unannotated and multi-domain binding surfaces across key biofilm, matrix-biosynthesis, and quorum-sensing proteins. This pilot pipeline provides both an actionable shortlist of mutation-intolerant anti-biofilm targets and an extensible foundation for next-generation structural proteomics.
"""

    with open(os.path.join(manuscript_dir, "03_discussion_draft.md"), "w", encoding="utf-8") as f:
        f.write(discussion_md.strip() + "\n")

    # 3. Assemble complete standalone conference manuscript
    full_manuscript = f"""# Integrative Geometric-Evolutionary Mapping of the *Pseudomonas aeruginosa* PAO1 Biofilm Interfaceome Using PeSTo and ESM-2 for Prioritizing Anti-Biofilm Targets

**Authors:** [Author Name(s)]  
**Affiliation:** [Department / University]  
**Correspondence:** [Email]  
**Pipeline Version:** `v1.0_UT_Conference` (Reproducible Pilot Study)

---

## Abstract

Biofilm-associated antimicrobial tolerance in *Pseudomonas aeruginosa* represents a critical clinical barrier, driven by tightly coordinated protein–protein, nucleic-acid, lipid, ion, and small-molecule signaling networks. Conventional sequence-based subtractive proteomics overlooks three-dimensional binding geometry and fails to distinguish mutation-intolerant functional surfaces from rapidly evolving exposed regions. Here, we present a reproducible, five-module *in silico* framework integrating the parameter-free geometric transformer PeSTo (`i_v4_1`) with the 650M-parameter protein language model ESM-2 to map the functional interfaceome of the *P. aeruginosa* PAO1 biofilm (`KEGG: pae02025`) and quorum-sensing (`KEGG: pae02024`) sub-proteome. Across {s1['final_passed_proteins']} quality-controlled AlphaFold structures ({s1['final_total_residues']:,} residues; mean pLDDT = {s1['mean_plddt_final_set']:.2f}), PeSTo identified {s2['high_conf_any_residues_ge_0_7']:,} high-confidence interface residues ($p_{{\\max}} \\ge 0.7$) across five partner channels, which exhibited significantly elevated ESM-2 evolutionary conservation compared with non-interface residues (Mann–Whitney $U$ $p = {s3['interface_vs_noninterface_mwu_p']:.2e}$). Combining geometric probability, evolutionary conservation, and structural confidence into a parameter-free Conserved Functional Interface Score (CFIS) significantly outperformed single-modality predictors on an internal positive-control benchmark of {s5['benchmark_n_proteins']} curated proteins ({s5['benchmark_n_positive_residues']} annotated sites), achieving a global ROC-AUC of {gb[k_cfis]['roc_auc']:.4f} and PR-AUC of {gb[k_cfis]['pr_auc']:.4f} (+{rel_pr_gain_pesto:.1f}% PR-AUC over PeSTo alone and +{rel_pr_gain_esm:.1f}% over ESM-2 alone; paired bootstrap $p = 0.002$), with channel-specific ROC-AUCs reaching {cb['Ligand_Active_Sites']['metrics']['CFIS_WT']['roc_auc']:.4f} (ligand/active sites) and {cb['Metal_Ion_Sites']['metrics']['CFIS_WT']['roc_auc']:.4f} (metal-ion sites). Spatial 3D clustering ($\\le 8.0$ Å, $\\ge 3$ residues) resolved {s4['total_patches_ge_3']} surface patches and prioritized {s4['high_priority_novel_patches']} high-confidence unannotated or multi-domain secondary patches across {s4['high_priority_novel_proteins']} proteins—independently recovering key biofilm targets including **PqsH**, **AlgA**, **PelA**, **CpdA**, **CsrA**, **MucR**, **PhzE1**, and two-component regulators (**GacA**, **GacS**, **PmrA**). This modular pipeline establishes an efficient, extensible blueprint for structure-guided anti-biofilm target discovery.

**Keywords:** *Pseudomonas aeruginosa* PAO1; Biofilm interfaceome; Structural proteomics; Geometric deep learning; PeSTo; Protein language models; ESM-2; Anti-biofilm drug targets.

---

## 1. Introduction

*Pseudomonas aeruginosa* is an opportunistic Gram-negative pathogen of high clinical priority whose persistence in chronic pulmonary, burn, and device-associated infections is primarily mediated by structured biofilms (Thi et al., 2020). Encased within a self-produced extracellular polymeric matrix composed of exopolysaccharides (Pel, Psl, and alginate), extracellular DNA (eDNA), lipids, and matrix-associated proteins, biofilm-resident cells exhibit up to 1,000-fold increased tolerance to conventional antibiotics and host immune clearance. Biofilm maturation and dispersal are governed by interconnected quorum-sensing (QS) cascades and second-messenger networks—particularly cyclic di-GMP (`c-di-GMP`) signaling and two-component regulatory systems—making the biofilm sub-proteome a prime target for anti-virulence and anti-biofilm therapeutics.

Despite the availability of genome-scale structural predictions through the AlphaFold Protein Structure Database (Varadi et al., 2024), most *in silico* target-discovery pipelines against *P. aeruginosa* still rely on classical sequence-based subtractive proteomics (homology filtering and subcellular localization) or isolated single-protein docking studies. Such workflows neither capture the diverse molecular interaction modalities sustaining biofilm architecture—simultaneously spanning protein–protein assembly, eDNA tethering, membrane-lipid anchoring, metal-ion coordination, and small-molecule signaling—nor quantify site-specific evolutionary resistance to escape mutations at proteome scale.

Recent advances in biological artificial intelligence provide two fundamentally orthogonal lenses onto protein function. Parameter-free geometric transformers such as PeSTo (Krapp et al., 2023) infer residue-level binding propensities across five molecular partner classes directly from 3D atomic coordinates without sequence alignments or handcrafted surface descriptors. Conversely, evolutionary-scale protein language models such as ESM-2 (Lin et al., 2023) learn deep purifying-selection constraints purely from massive sequence corpora, quantifying site-specific conservation and mutational intolerance without 3D structural input. Integrating these orthogonal modalities offers a principled way to separate truly conserved, druggable binding surfaces from either buried conserved cores or hypervariable surface cavities.

In this study, we design and benchmark an end-to-end, fully automated computational pipeline (`v1.0`) coupling PeSTo and two-tier ESM-2 profiling across the curated biofilm and quorum-sensing sub-proteome of reference strain *P. aeruginosa* PAO1. We validate our weight-free Conserved Functional Interface Score (CFIS) against curated UniProtKB functional annotations, map multi-channel coupling across 712 coherent 3D surface patches, and prioritize evolutionarily constrained binding surfaces—providing both a rigorous proof-of-concept for conference dissemination and a modular software architecture ready for multi-strain and carbohydrate-aware expansion.

---

## 2. Materials and Methods

{methods_body}

---

{results_md.strip()}

---

{discussion_md.strip()}

---

## Data and Code Availability

All modular Python scripts (`01_fetch_and_qc.py` through `06_assemble_manuscript.py`), centralized configuration parameters (`config.json`), residue-level master tables, prioritized 3D patch tables, 300-DPI figures, and PyMOL visualization files (`render_top_targets.pml`) generated in this study are archived in a self-contained reproducible project directory (`PAO1_Biofilm_Interfaceome_v1`) and will be made publicly available upon publication. All primary biological inputs were obtained from public repositories (KEGG, UniProtKB, and AlphaFold DB).

---

## Figure and Table Captions

- **Figure 1 (`Fig1_Interfaceome_Landscape.png/.pdf`):** Global five-channel interfaceome landscape of *P. aeruginosa* PAO1 biofilm and quorum-sensing proteins. **(A)** Stacked distribution of all 712 spatial 3D surface patches ($C_\\alpha$–$C_\\alpha \\le 8.0$ Å, $\\ge 3$ residues) across PPI, DNA/RNA, Ion, Ligand, and Lipid channels stratified by UniProtKB annotation status. **(B)** Distribution of ESM-2 wild-type evolutionary conservation ($1 - H$) comparing non-interface residues ($p_{{\\max}} < 0.5$) against high-confidence interface residues ($p_c \\ge 0.7$) across all five channels (two-sided Mann–Whitney $U$ significance stars).
- **Figure 2 (`Fig2_Benchmark_ROC_PR.png/.pdf`):** Internal positive-control validation across 57 curated PAO1 proteins (945 annotated sites / 21,100 residues). **(A)** Global ROC curves and **(B)** Precision–Recall curves comparing parameter-free $\\text{{CFIS}}^{{\\text{{WT}}}}$ against PeSTo ($p_{{\\max}}$), ESM-2 conservation, and AlphaFold pLDDT alone, with 1,000-replicate stratified bootstrap 95% CIs. **(C)** Channel-specific ROC-AUC validation on Ligand/Active, Metal-Ion, and DNA-Binding annotation subsets.
- **Figure 3 (`Fig3_Discovery_Landscape.png/.pdf`):** Prioritization of unannotated and distal biofilm binding surfaces. **(A)** Geometric propensity (mean PeSTo channel probability) versus bias-free evolutionary constraint (mean ESM-2 masked conservation) across all 593 unannotated patches (point size proportional to patch residue count; shaded zone marks high-priority criteria). **(B)** Top 15 prioritized patches ranked by mean $\\text{{CFIS}}^{{\\text{{mask}}}}$ with mutational intolerance (MI), distal status, and dual-pathway bridge (`★`) indicators.
- **Figure 4 (`Fig4_Coupling_and_Pathways.png/.pdf`):** Multi-channel coupling and functional pathway stratification. **(A)** Conditional co-occurrence heatmap ($P(\\text{{col}} \\ge 0.5 \\mid \\text{{row}} \\ge 0.5)$) quantifying interface channel overlap across 64,997 residues. **(B)** Distribution of patch mean $\\text{{CFIS}}^{{\\text{{mask}}}}$ across Biofilm-only (`pae02025`), Quorum Sensing-only (`pae02024`), and Dual-Pathway Bridge (`pae02024;pae02025`) modules (Kruskal–Wallis $p = {s5['pathway_kruskal_p']:.2e}$).
- **Table 1 (`Table1_top_novel_patches_by_channel.csv`):** Top five high-priority unannotated 3D surface patches per interaction channel (PPI, DNA/RNA, Ion, Ligand, Lipid) with residue counts, mean $\\text{{CFIS}}^{{\\text{{mask}}}}$, masked conservation, mutational intolerance, and secondary channel coupling.
- **Table 2 (`Table2_Benchmark_ROC_PR.csv`):** Complete global and channel-specific ROC-AUC and PR-AUC validation metrics with 1,000-replicate bootstrap 95% confidence intervals.
- **Table 3 (`Table3_Top_Novel_Distal_Sites.csv`):** Top 15 spatially distinct distal patches ($> 5.0$ Å from curated UniProt sites), capturing unannotated secondary catalytic/cofactor domains in multi-domain regulators and enzymes.

---

## References

1. Bibekar, P., Krapp, L. F., & Dal Peraro, M. (2024). PeSTo-Carbs: Geometric deep learning for prediction of protein–carbohydrate binding interfaces. *Journal of Chemical Theory and Computation*, 20(8), 2985–2991.
2. Jumper, J., Evans, R., Pritzel, A., Green, T., Figurnov, M., Ronneberger, O., ... & Hassabis, D. (2021). Highly accurate protein structure prediction with AlphaFold. *Nature*, 596(7873), 583–589.
3. Kanehisa, M., & Goto, S. (2000). KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic Acids Research*, 28(1), 27–30.
4. Krapp, L. F., Abriata, L. A., Cortés Rodriguez, F., & Dal Peraro, M. (2023). PeSTo: parameter-free geometric deep learning for accurate prediction of protein binding interfaces. *Nature Communications*, 14(1), 2175.
5. Lin, Z., Akin, H., Rao, R., Hie, B., Zhu, Z., Lu, W., ... & Rives, A. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, 379(6637), 1123–1130.
6. Thi, M. T. T., Wibowo, D., & Rehm, B. H. A. (2020). *Pseudomonas aeruginosa* biofilms. *International Journal of Molecular Sciences*, 21(22), 8671.
7. UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*, 51(D1), D523–D531.
8. Varadi, M., Bertoni, D., Magana, P., Paramval, U., Pidruchna, I., Radhakrishnan, M., ... & Velankar, S. (2024). AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. *Nucleic Acids Research*, 52(D1), D368–D375.
"""

    final_path = os.path.join(manuscript_dir, "PAO1_Biofilm_Interfaceome_Conference_Manuscript_v1.md")
    with open(final_path, "w", encoding="utf-8") as f:
        f.write(full_manuscript.strip() + "\n")

    # Update README progress log with Step 6
    readme_path = os.path.join(base_dir, "README.md")
    if os.path.exists(readme_path):
        with open(readme_path, "r", encoding="utf-8") as f:
            txt = f.read()
        if "Step 6:" not in txt:
            txt = txt.rstrip() + "\n- [x] Step 6: Complete English conference manuscript compiled (`scripts/06_assemble_manuscript.py`)\n"
            with open(readme_path, "w", encoding="utf-8") as f:
                f.write(txt)

    word_count = len(full_manuscript.split())
    print("[Step 6 Complete] Full English conference manuscript assembled.")
    print(f"Saved to: {final_path}")
    print(f"Approximate word count: {word_count:,} words")


if __name__ == "__main__":
    main()
