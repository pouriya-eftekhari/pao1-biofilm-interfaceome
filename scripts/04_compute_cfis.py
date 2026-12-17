"""
Step 4: Parameter-free multi-modal fusion (CFIS), 3D spatial surface patch
clustering (CA-CA <= 8.0 A, size >= 3 residues), stringent 3D novelty
classification against UniProt annotations (5.0 A spatial buffer), and
automated Section 2.4 manuscript drafting.
"""

import json
import os
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist, pdist, squareform


CHANNELS = ["protein", "dna_rna", "ion", "ligand", "lipid"]
PATCH_PROB_THRESHOLD = 0.7
PATCH_DIST_CUTOFF_A = 8.0
PATCH_MIN_SIZE = 3
KNOWN_PROXIMITY_A = 5.0
NOVEL_HIGH_CONF_CFIS = 0.45
NOVEL_HIGH_CONF_CONS = 0.55


def load_config():
    """Load centralized pipeline configuration relative to script location."""
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config_path = os.path.join(base_dir, "config.json")
    with open(config_path, "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def extract_ca_coordinates(pdb_path):
    """Extract (resseq, x, y, z) coordinates from CA atoms of a cleaned PDB file."""
    coords = {}
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                resseq = int(line[22:26].strip())
                if resseq not in coords:
                    x = float(line[30:38].strip())
                    y = float(line[38:46].strip())
                    z = float(line[46:54].strip())
                    coords[resseq] = (x, y, z)
    return coords


def build_known_site_lookup(df_sites):
    """Build per-protein set of annotated residue indices and feature labels."""
    known_res_map = {}
    known_desc_map = {}
    if df_sites.empty:
        return known_res_map, known_desc_map

    for _, row in df_sites.iterrows():
        acc = row["uniprot_id"]
        start = int(row["start"])
        end = int(row["end"])
        ftype = str(row["feature_type"])
        lig = str(row["ligand"]) if pd.notna(row["ligand"]) and str(row["ligand"]).strip() else ""
        label = f"{ftype}({lig})" if lig else ftype

        known_res_map.setdefault(acc, set())
        known_desc_map.setdefault(acc, set()).add(label)
        for r in range(start, end + 1):
            known_res_map[acc].add(r)

    return known_res_map, known_desc_map


def update_methods_section_2_4(manuscript_dir, summary):
    """Idempotently append or update Section 2.4 in the English manuscript draft."""
    methods_path = os.path.join(manuscript_dir, "01_methods_draft.md")
    if os.path.exists(methods_path):
        with open(methods_path, "r", encoding="utf-8") as f:
            existing = f.read()
    else:
        existing = "# Materials and Methods (Auto-Generated Draft)\n"

    marker_start = "## 2.4. Multi-Modal CFIS Integration, 3D Spatial Patch Clustering, and Novelty Filtering"
    if marker_start in existing:
        existing = existing.split(marker_start)[0].rstrip() + "\n"

    sec_2_4 = f"""
{marker_start}

Geometric interface probabilities from PeSTo, evolutionary conservation scores from ESM-2, and local structural confidence from AlphaFold were integrated into a parameter-free Conserved Functional Interface Score (CFIS) bounded strictly on $[0, 1]$ for each residue $i$ and partner channel $c \\in \\{{\\text{{PPI, DNA/RNA, Ion, Ligand, Lipid}}\\}}$:

$$\\text{{CFIS}}_c(i) = p_c(i) \\times C_i \\times \\left(\\frac{{\\text{{pLDDT}}_i}}{{100}}\\right)$$

This multiplicative formulation acts as a weight-free logical conjunction requiring simultaneous geometric interface propensity, evolutionary constraint, and high structural reliability, thereby suppressing buried conserved core residues and poorly modeled or hypervariable surface regions without arbitrary hyperparameter tuning. Two complementary variants were computed: $\\text{{CFIS}}^{{\\text{{WT}}}}$ using Tier 1 wild-type conservation across all {summary['total_residues']:,} residues (reserved for unbiased proteome-wide ROC-AUC benchmarking in Step 5), and $\\text{{CFIS}}^{{\\text{{mask}}}}$ using Tier 2 single-site masked conservation across all {summary['hotspot_residues_evaluated']:,} high-confidence interface residues ($p_{{\\max}} \\ge {PATCH_PROB_THRESHOLD}$) for bias-free hotspot prioritization.

To suppress isolated single-residue noise and capture coherent three-dimensional binding surfaces, channel-specific hotspot residues ($p_c \\ge {PATCH_PROB_THRESHOLD}$) within each protein were clustered into connected spatial surface patches using a $C_\\alpha$–$C_\\alpha$ Euclidean distance cutoff of $\\le {PATCH_DIST_CUTOFF_A:.1f}$ Å, retaining patches comprising at least {PATCH_MIN_SIZE} residues. This procedure yielded {summary['total_patches_ge_3']:,} distinct 3D surface patches across {summary['proteins_with_patches']} proteins. To prevent false novelty claims around partially annotated active pockets, any patch containing a residue directly annotated in UniProtKB or located within ${KNOWN_PROXIMITY_A:.1f}$ Å ($C_\\alpha$ distance) of a known site was labeled as `Annotated/Proximal` ($n = {summary['annotated_or_proximal_patches']:,}$). The remaining {summary['unannotated_patches_total']:,} unannotated patches were stratified into `Novel_distal_site` (spatially distinct patches $> {KNOWN_PROXIMITY_A:.1f}$ Å from known sites on annotated proteins; $n = {summary['novel_distal_patches']:,}$) and `Novel_on_unannotated_protein` ($n = {summary['novel_unannotated_protein_patches']:,}$). High-priority novel anti-biofilm candidate patches were defined by mean $\\text{{CFIS}}^{{\\text{{mask}}}} \\ge {NOVEL_HIGH_CONF_CFIS:.2f}$ and mean $C^{{\\text{{mask}}}} \\ge {NOVEL_HIGH_CONF_CONS:.2f}$ ($n = {summary['high_priority_novel_patches']:,}$ patches across {summary['high_priority_novel_proteins']} proteins).
"""

    with open(methods_path, "w", encoding="utf-8") as f:
        f.write(existing.rstrip() + "\n" + sec_2_4.lstrip())
    print(f"[Manuscript Updated] Section 2.4 saved to: {methods_path}")


def update_readme_progress(base_dir):
    """Mark Step 4 complete in README.md."""
    readme_path = os.path.join(base_dir, "README.md")
    if not os.path.exists(readme_path):
        return
    with open(readme_path, "r", encoding="utf-8") as f:
        text = f.read()
    text = text.replace("- [ ] Step 4:", "- [x] Step 4:")
    with open(readme_path, "w", encoding="utf-8") as f:
        f.write(text)


def main():
    base_dir, config = load_config()
    paths = config["paths"]

    meta_dir = paths["data_01_metadata"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    pesto_dir = paths["outputs_01_pesto"]
    esm2_dir = paths["outputs_02_esm2"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]
    manuscript_dir = paths["manuscript"]

    # 1. Load Step 1, Step 2, and Step 3 tables
    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_plddt = pd.read_parquet(os.path.join(meta_dir, "residue_plddt.parquet"))
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))
    df_pesto = pd.read_parquet(os.path.join(pesto_dir, "pesto_scores.parquet"))
    df_esm2 = pd.read_parquet(os.path.join(esm2_dir, "esm2_scores.parquet"))

    # 2. Merge into unified residue-level master table and assert 100% integrity
    df = (
        df_pesto.merge(df_plddt, on=["uniprot_id", "resseq"], how="inner")
        .merge(df_esm2, on=["uniprot_id", "resseq"], how="inner")
    )
    if len(df) != len(df_plddt) or len(df) != len(df_pesto) or len(df) != len(df_esm2):
        raise ValueError(
            f"Master merge mismatch: merged={len(df)}, plddt={len(df_plddt)}, "
            f"pesto={len(df_pesto)}, esm2={len(df_esm2)}"
        )

    # 3. Attach CA 3D coordinates from cleaned PDB structures
    coord_rows = []
    for acc in df_meta["uniprot_id"].tolist():
        pdb_path = os.path.join(pdb_clean_dir, f"{acc}.pdb")
        c_map = extract_ca_coordinates(pdb_path)
        for resseq, (x, y, z) in c_map.items():
            coord_rows.append({"uniprot_id": acc, "resseq": resseq, "ca_x": x, "ca_y": y, "ca_z": z})
    df_coords = pd.DataFrame(coord_rows)
    df = df.merge(df_coords, on=["uniprot_id", "resseq"], how="inner")
    if len(df) != len(df_plddt):
        raise ValueError(f"Coordinate merge mismatch: {len(df)} vs {len(df_plddt)}")

    # 4. Annotate UniProt known functional sites at residue level
    known_res_map, known_desc_map = build_known_site_lookup(df_sites)
    df["is_known_site"] = [
        resseq in known_res_map.get(acc, set())
        for acc, resseq in zip(df["uniprot_id"], df["resseq"])
    ]
    df["protein_has_known_sites"] = df["uniprot_id"].isin(known_res_map.keys())

    # 5. Compute parameter-free CFIS (Tier 1 WT and Tier 2 Masked) per channel and overall
    q_struct = df["plddt"].to_numpy(dtype=np.float32) / 100.0
    c_wt = df["wt_conservation"].to_numpy(dtype=np.float32)
    c_mask = df["masked_conservation"].to_numpy(dtype=np.float32)

    for ch in CHANNELS:
        p_col = f"p_{ch}"
        p_vals = df[p_col].to_numpy(dtype=np.float32)
        df[f"cfis_wt_{ch}"] = p_vals * c_wt * q_struct
        df[f"cfis_masked_{ch}"] = p_vals * c_mask * q_struct

    df["cfis_wt_max"] = df["p_max"].to_numpy(dtype=np.float32) * c_wt * q_struct
    df["cfis_masked_max"] = df["p_max"].to_numpy(dtype=np.float32) * c_mask * q_struct

    # 6. Cluster 3D spatial surface patches (CA-CA <= 8.0 A, size >= 3) per protein & channel
    meta_lookup = df_meta.set_index("uniprot_id").to_dict(orient="index")
    patch_records = []

    for acc, grp in df.groupby("uniprot_id", sort=False):
        meta = meta_lookup[acc]
        has_known_on_prot = acc in known_res_map
        known_coords = (
            grp.loc[grp["is_known_site"], ["ca_x", "ca_y", "ca_z"]].to_numpy(dtype=np.float64)
            if has_known_on_prot
            else np.empty((0, 3), dtype=np.float64)
        )

        for ch in CHANNELS:
            p_col = f"p_{ch}"
            cfis_m_col = f"cfis_masked_{ch}"
            cfis_w_col = f"cfis_wt_{ch}"

            sub = grp[grp[p_col] >= PATCH_PROB_THRESHOLD].sort_values("resseq").reset_index(drop=True)
            if len(sub) < PATCH_MIN_SIZE:
                continue

            xyz = sub[["ca_x", "ca_y", "ca_z"]].to_numpy(dtype=np.float64)
            dist_mat = squareform(pdist(xyz, metric="euclidean"))
            adj = (dist_mat <= PATCH_DIST_CUTOFF_A).astype(np.int8)
            n_comp, labels = connected_components(adj, directed=False)

            patch_idx_in_ch = 0
            for comp_id in range(n_comp):
                idx = np.where(labels == comp_id)[0]
                if len(idx) < PATCH_MIN_SIZE:
                    continue

                patch_idx_in_ch += 1
                p_sub = sub.iloc[idx]
                p_xyz = xyz[idx]

                # Direct overlap & 3D spatial proximity to any UniProt known site
                n_direct_known = int(p_sub["is_known_site"].sum())
                if len(known_coords) > 0:
                    min_dist_to_known = float(cdist(p_xyz, known_coords).min())
                else:
                    min_dist_to_known = np.nan

                if n_direct_known > 0:
                    novelty_class = "Annotated_direct"
                    is_novel = False
                elif has_known_on_prot and np.isfinite(min_dist_to_known) and min_dist_to_known <= KNOWN_PROXIMITY_A:
                    novelty_class = "Annotated_proximal_5A"
                    is_novel = False
                elif has_known_on_prot:
                    novelty_class = "Novel_distal_site"
                    is_novel = True
                else:
                    novelty_class = "Novel_on_unannotated_protein"
                    is_novel = True

                # Check secondary channel overlap (>= 0.5) within this patch
                other_channels = [oc for oc in CHANNELS if oc != ch]
                secondary_hits = [
                    oc for oc in other_channels
                    if (p_sub[f"p_{oc}"] >= 0.5).sum() >= max(2, int(np.ceil(0.3 * len(p_sub))))
                ]

                # Format compact residue list (e.g., R45, D48, E112)
                top_res_df = p_sub.sort_values(cfis_m_col, ascending=False)
                top_res_str = ",".join(
                    f"{aa}{int(r)}" for aa, r in zip(top_res_df["wt_aa"].head(8), top_res_df["resseq"].head(8))
                )
                all_resseq_str = ",".join(str(int(r)) for r in p_sub["resseq"].tolist())

                mean_cfis_m = float(p_sub[cfis_m_col].mean())
                max_cfis_m = float(p_sub[cfis_m_col].max())
                mean_cons_m = float(p_sub["masked_conservation"].mean())
                mean_mut_intol = float(p_sub["masked_mut_intolerance"].mean())
                max_mut_intol = float(p_sub["masked_mut_intolerance"].max())

                # Composite patch priority score combining quality (mean CFIS) and coherent size (log-scaled)
                patch_priority = mean_cfis_m * np.log2(len(p_sub) + 1.0)

                patch_records.append({
                    "patch_id": f"{acc}_{ch}_P{patch_idx_in_ch}",
                    "uniprot_id": acc,
                    "locus_tag": meta["locus_tag"],
                    "gene_name": meta["gene_name"] if pd.notna(meta["gene_name"]) else "",
                    "protein_name": meta["protein_name"],
                    "pathways": meta["pathways"],
                    "channel": ch,
                    "n_residues": int(len(p_sub)),
                    "resseq_min": int(p_sub["resseq"].min()),
                    "resseq_max": int(p_sub["resseq"].max()),
                    "mean_p_channel": round(float(p_sub[p_col].mean()), 4),
                    "max_p_channel": round(float(p_sub[p_col].max()), 4),
                    "mean_plddt": round(float(p_sub["plddt"].mean()), 2),
                    "mean_wt_cons": round(float(p_sub["wt_conservation"].mean()), 4),
                    "mean_masked_cons": round(mean_cons_m, 4),
                    "mean_masked_wt_prob": round(float(p_sub["masked_wt_prob"].mean()), 4),
                    "mean_masked_mut_intol": round(mean_mut_intol, 4),
                    "max_masked_mut_intol": round(max_mut_intol, 4),
                    "mean_cfis_wt": round(float(p_sub[cfis_w_col].mean()), 4),
                    "mean_cfis_masked": round(mean_cfis_m, 4),
                    "max_cfis_masked": round(max_cfis_m, 4),
                    "patch_priority_score": round(float(patch_priority), 4),
                    "is_novel": is_novel,
                    "novelty_class": novelty_class,
                    "n_direct_known_residues": n_direct_known,
                    "min_dist_to_known_A": round(min_dist_to_known, 2) if np.isfinite(min_dist_to_known) else np.nan,
                    "secondary_channels_ge_0_5": ";".join(secondary_hits),
                    "top_residues": top_res_str,
                    "all_resseqs": all_resseq_str,
                })

    df_patches = pd.DataFrame(patch_records)
    df_patches = df_patches.sort_values(
        by=["mean_cfis_masked", "patch_priority_score"], ascending=[False, False]
    ).reset_index(drop=True)

    # 7. Filter high-priority novel anti-biofilm patches
    df_novel_all = df_patches[df_patches["is_novel"]].reset_index(drop=True)
    df_novel_hp = df_novel_all[
        (df_novel_all["mean_cfis_masked"] >= NOVEL_HIGH_CONF_CFIS)
        & (df_novel_all["mean_masked_cons"] >= NOVEL_HIGH_CONF_CONS)
    ].sort_values(by=["patch_priority_score", "mean_cfis_masked"], ascending=[False, False]).reset_index(drop=True)

    # Top 5 high-priority novel patches per channel (compact table for manuscript Table 1 inspection)
    top_by_channel_list = []
    for ch in CHANNELS:
        sub_ch = df_novel_hp[df_novel_hp["channel"] == ch].head(5).copy()
        if not sub_ch.empty:
            sub_ch["rank_in_channel"] = range(1, len(sub_ch) + 1)
            top_by_channel_list.append(sub_ch)
    df_top_by_channel = pd.concat(top_by_channel_list, ignore_index=True) if top_by_channel_list else pd.DataFrame()

    # 8. Export Step 4 outputs
    df.to_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"), index=False)
    df_patches.to_csv(os.path.join(cfis_dir, "surface_patches_all.csv"), index=False)
    df_novel_hp.to_csv(os.path.join(cfis_dir, "novel_hotspots_prioritized.csv"), index=False)
    df_top_by_channel.to_csv(os.path.join(tables_dir, "Table1_top_novel_patches_by_channel.csv"), index=False)

    # 9. Build structured summary JSON
    summary = {
        "total_proteins": int(df["uniprot_id"].nunique()),
        "total_residues": int(len(df)),
        "hotspot_residues_evaluated": int(df["is_masked_evaluated"].sum()),
        "known_annotated_residues_total": int(df["is_known_site"].sum()),
        "patch_clustering_params": {
            "p_channel_min": PATCH_PROB_THRESHOLD,
            "ca_dist_cutoff_A": PATCH_DIST_CUTOFF_A,
            "min_patch_size": PATCH_MIN_SIZE,
            "known_proximity_buffer_A": KNOWN_PROXIMITY_A,
            "high_priority_min_cfis_masked": NOVEL_HIGH_CONF_CFIS,
            "high_priority_min_masked_cons": NOVEL_HIGH_CONF_CONS,
        },
        "total_patches_ge_3": int(len(df_patches)),
        "proteins_with_patches": int(df_patches["uniprot_id"].nunique()),
        "patches_by_channel": df_patches["channel"].value_counts().to_dict(),
        "patches_by_novelty_class": df_patches["novelty_class"].value_counts().to_dict(),
        "annotated_or_proximal_patches": int((~df_patches["is_novel"]).sum()),
        "unannotated_patches_total": int(df_patches["is_novel"].sum()),
        "novel_distal_patches": int((df_patches["novelty_class"] == "Novel_distal_site").sum()),
        "novel_unannotated_protein_patches": int(
            (df_patches["novelty_class"] == "Novel_on_unannotated_protein").sum()
        ),
        "high_priority_novel_patches": int(len(df_novel_hp)),
        "high_priority_novel_proteins": int(df_novel_hp["uniprot_id"].nunique()) if not df_novel_hp.empty else 0,
        "high_priority_novel_by_channel": df_novel_hp["channel"].value_counts().to_dict() if not df_novel_hp.empty else {},
        "high_priority_multichannel_patches": int(
            (df_novel_hp["secondary_channels_ge_0_5"].str.len() > 0).sum()
        ) if not df_novel_hp.empty else 0,
    }

    with open(os.path.join(cfis_dir, "cfis_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # 10. Auto-update manuscript Section 2.4 and README progress log
    update_methods_section_2_4(manuscript_dir, summary)
    update_readme_progress(base_dir)

    print("\n=== STEP 4 CFIS SUMMARY ===")
    print(json.dumps(summary, indent=2))

    if not df_top_by_channel.empty:
        print("\n=== TOP 3 HIGH-PRIORITY NOVEL PATCHES PER CHANNEL ===")
        cols_show = [
            "channel", "uniprot_id", "locus_tag", "gene_name", "pathways",
            "n_residues", "mean_cfis_masked", "mean_masked_cons",
            "mean_masked_mut_intol", "novelty_class", "secondary_channels_ge_0_5", "protein_name"
        ]
        for ch in CHANNELS:
            sub_print = df_top_by_channel[df_top_by_channel["channel"] == ch].head(3)
            if not sub_print.empty:
                print(f"\n--- Channel: {ch.upper()} ---")
                print(sub_print[cols_show].to_string(index=False))


if __name__ == "__main__":
    main()
