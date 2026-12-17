"""
Revision Step R4 (Q1 Major Revision Package — CPU Only, < 1 min):
  1. Spatial Clustering Sensitivity Analysis: Connected Components (single-linkage)
     vs. Hierarchical Average-Linkage (10 A & 12 A) and DBSCAN (eps=8 A, min_samples=3),
     quantifying mitigation of single-linkage chaining on giant patches (PA1658,
     tssC1, pslK, secY, CsrA) and protein-level rank stability.
  2. Threshold & Formula Sensitivity: p_c in {0.6, 0.7, 0.8}, distance in {6, 8, 10} A,
     and size-weighted [mean(CFIS_mask) * log2(n+1)] vs unweighted [mean(CFIS_mask)].
  3. Canonical PAO1 Biofilm/QS Reference Target Audit (LasR, RhlR, PqsR/MvfR, WspR,
     PelD, BifA, Alg44, etc.) -> results/tables/TableS4_Canonical_PAO1_Targets.csv.
"""

import json
import os
import warnings
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import pdist, squareform
from scipy.stats import kendalltau, spearmanr
from sklearn.cluster import DBSCAN

warnings.filterwarnings("ignore")

CHANNELS = ["protein", "dna_rna", "ion", "ligand", "lipid"]
CHANNEL_LABELS = {
    "protein": "PPI",
    "dna_rna": "DNA/RNA",
    "ion": "Ion",
    "ligand": "Ligand",
    "lipid": "Lipid",
}

CANONICAL_LOCI = [
    ("PA1430", "lasR", "Quorum-sensing transcriptional activator LasR"),
    ("PA1432", "lasI", "Acyl-homoserine-lactone synthase LasI"),
    ("PA3477", "rhlR", "Quorum-sensing transcriptional regulator RhlR"),
    ("PA3476", "rhlI", "Acyl-homoserine-lactone synthase RhlI"),
    ("PA1003", "pqsR (mvfR)", "PQS quorum-sensing transcriptional regulator MvfR/PqsR"),
    ("PA0996", "pqsA", "Anthranilate-CoA ligase PqsA"),
    ("PA0999", "pqsD", "3-oxoacyl-[acyl-carrier-protein] synthase III PqsD"),
    ("PA2587", "pqsH", "2-heptyl-3-hydroxy-4(1H)-quinolone synthase PqsH"),
    ("PA3702", "wspR", "Diguanylate cyclase response regulator WspR"),
    ("PA3061", "pelD", "c-di-GMP receptor protein PelD"),
    ("PA3064", "pelA", "Pel exopolysaccharide deacetylase/hydrolase PelA"),
    ("PA4367", "bifA", "c-di-GMP phosphodiesterase BifA"),
    ("PA3542", "alg44", "Alginate biosynthesis c-di-GMP receptor Alg44"),
    ("PA1727", "mucR", "Bifunctional DGC/PDE regulator MucR"),
    ("PA0905", "csrA (rsmA)", "Post-transcriptional regulator CsrA/RsmA"),
    ("PA2586", "gacA", "Global two-component response regulator GacA"),
]


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def extract_ca_coordinates(pdb_path):
    coords = {}
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                resseq = int(line[22:26].strip())
                if resseq not in coords:
                    coords[resseq] = (
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    )
    return coords


def cluster_points(xyz, method="cc", cutoff=8.0, min_size=3):
    """Return list of index arrays (each >= min_size) for a 3D point cloud."""
    n = len(xyz)
    if n < min_size:
        return []

    if method == "cc":
        dist_mat = squareform(pdist(xyz))
        adj = (dist_mat <= cutoff).astype(int)
        n_comp, labels = connected_components(adj, directed=False)
        clusters = [np.where(labels == cid)[0] for cid in range(n_comp)]
    elif method == "average":
        Z = linkage(pdist(xyz), method="average")
        labels = fcluster(Z, t=cutoff, criterion="distance")
        clusters = [np.where(labels == cid)[0] for cid in np.unique(labels)]
    elif method == "dbscan":
        labels = DBSCAN(eps=cutoff, min_samples=min_size).fit_predict(xyz)
        clusters = [np.where(labels == cid)[0] for cid in np.unique(labels) if cid != -1]
    else:
        raise ValueError(f"Unknown clustering method: {method}")

    return [c for c in clusters if len(c) >= min_size]


def run_clustering_regime(df_res, ca_map, p_thresh=0.7, method="cc", cutoff=8.0, min_size=3):
    """Run clustering across all 174 proteins and return patch-level and protein-level tables."""
    patches = []
    for acc, sub_prot in df_res.groupby("uniprot_id", sort=False):
        c_dict = ca_map[acc]
        for ch in CHANNELS:
            hot = sub_prot[sub_prot[f"p_{ch}"] >= p_thresh]
            if len(hot) < min_size:
                continue
            resseqs = hot["resseq"].astype(int).to_numpy()
            xyz = np.array([c_dict[r] for r in resseqs], dtype=np.float64)
            clusters = cluster_points(xyz, method=method, cutoff=cutoff, min_size=min_size)

            cfis_arr = hot[f"cfis_wt_{ch}"].to_numpy(dtype=np.float64)
            c_wt_arr = hot["wt_conservation"].to_numpy(dtype=np.float64)
            cfis_m_arr = hot[f"cfis_masked_{ch}"].to_numpy(dtype=np.float64)
            c_m_arr = hot["masked_conservation"].to_numpy(dtype=np.float64)

            for idx_arr in clusters:
                sz = len(idx_arr)
                m_cfis_wt = float(np.mean(cfis_arr[idx_arr]))
                m_c_wt = float(np.mean(c_wt_arr[idx_arr]))
                # Use masked scores if available (p_thresh >= 0.7), else WT fallback
                if np.all(np.isfinite(cfis_m_arr[idx_arr])):
                    m_cfis = float(np.mean(cfis_m_arr[idx_arr]))
                    m_cons = float(np.mean(c_m_arr[idx_arr]))
                else:
                    m_cfis = m_cfis_wt
                    m_cons = m_c_wt

                patches.append({
                    "uniprot_id": acc,
                    "channel": ch,
                    "n_residues": sz,
                    "mean_cfis": m_cfis,
                    "mean_cons": m_cons,
                    "priority_weighted": m_cfis * np.log2(sz + 1.0),
                    "priority_unweighted": m_cfis,
                })

    df_p = pd.DataFrame(patches)
    sizes = df_p["n_residues"].to_numpy()
    summary = {
        "p_thresh": p_thresh,
        "method": method,
        "cutoff_A": cutoff,
        "total_patches": int(len(df_p)),
        "proteins_with_patches": int(df_p["uniprot_id"].nunique()),
        "median_size": round(float(np.median(sizes)), 1),
        "iqr_size": [round(float(np.percentile(sizes, 25)), 1), round(float(np.percentile(sizes, 75)), 1)],
        "max_size": int(np.max(sizes)),
        "patches_gt_50aa": int((sizes > 50).sum()),
        "patches_gt_100aa": int((sizes > 100).sum()),
    }
    return df_p, summary


def main():
    base_dir, config = load_config()
    paths = config["paths"]
    meta_dir = paths["data_01_metadata"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")
    os.makedirs(rev_dir, exist_ok=True)

    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    df_patches_orig = pd.read_csv(os.path.join(cfis_dir, "surface_patches_all.csv"))
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))

    print("[R4.1] Loading CA coordinates for all 174 PDB structures...")
    ca_map = {
        acc: extract_ca_coordinates(os.path.join(pdb_clean_dir, f"{acc}.pdb"))
        for acc in df_meta["uniprot_id"]
    }

    # 1. Compare clustering algorithms & thresholds
    regimes = [
        ("Baseline_CC_8A_p0.7", 0.7, "cc", 8.0),
        ("AvgLinkage_10A_p0.7", 0.7, "average", 10.0),
        ("AvgLinkage_12A_p0.7", 0.7, "average", 12.0),
        ("DBSCAN_8A_min3_p0.7", 0.7, "dbscan", 8.0),
        ("CC_6A_p0.7", 0.7, "cc", 6.0),
        ("CC_10A_p0.7", 0.7, "cc", 10.0),
        ("CC_8A_p0.6", 0.6, "cc", 8.0),
        ("CC_8A_p0.8", 0.8, "cc", 8.0),
    ]

    regime_dfs = {}
    regime_summaries = []
    all_accs = df_meta["uniprot_id"].tolist()

    def prot_score_vector(df_p, col="priority_weighted"):
        best_map = df_p.groupby("uniprot_id")[col].max().to_dict()
        return np.array([best_map.get(a, 0.0) for a in all_accs], dtype=np.float64)

    base_df, base_sum = run_clustering_regime(df_res, ca_map, 0.7, "cc", 8.0)
    base_vec = prot_score_vector(base_df, "priority_weighted")
    base_top25 = set(base_df.groupby("uniprot_id")["priority_weighted"].max().nlargest(25).index)

    for r_name, pt, meth, cut in regimes:
        df_p, summ = run_clustering_regime(df_res, ca_map, pt, meth, cut)
        regime_dfs[r_name] = df_p
        vec = prot_score_vector(df_p, "priority_weighted")
        rho, _ = spearmanr(base_vec, vec)
        top25 = set(df_p.groupby("uniprot_id")["priority_weighted"].max().nlargest(25).index)
        jaccard_25 = len(base_top25 & top25) / len(base_top25 | top25)
        summ["regime"] = r_name
        summ["spearman_vs_baseline"] = round(float(rho), 4)
        summ["top25_overlap"] = f"{len(base_top25 & top25)}/25"
        summ["top25_jaccard"] = round(float(jaccard_25), 3)
        regime_summaries.append(summ)

    df_reg_sum = pd.DataFrame(regime_summaries)[[
        "regime", "total_patches", "proteins_with_patches", "median_size",
        "iqr_size", "max_size", "patches_gt_50aa", "patches_gt_100aa",
        "spearman_vs_baseline", "top25_overlap",
    ]]
    df_reg_sum.to_csv(os.path.join(tables_dir, "TableR4_Clustering_Sensitivity.csv"), index=False)

    # Check how the 5 giant chained patches behave under Average-Linkage (10A & 12A) and DBSCAN (8A)
    giant_cases = [
        ("Q9I367", "PA1658", "protein"),
        ("Q9I748", "tssC1", "protein"),
        ("Q9I1M8", "pslK", "lipid"),
        ("Q9HWF5", "secY", "lipid"),
        ("O69078", "csrA", "dna_rna"),
    ]
    chaining_rows = []
    for acc, gene, ch in giant_cases:
        row_c = {"gene": gene, "uniprot_id": acc, "channel": CHANNEL_LABELS[ch]}
        for r_name in ["Baseline_CC_8A_p0.7", "AvgLinkage_10A_p0.7", "AvgLinkage_12A_p0.7", "DBSCAN_8A_min3_p0.7"]:
            sub = regime_dfs[r_name][(regime_dfs[r_name]["uniprot_id"] == acc) & (regime_dfs[r_name]["channel"] == ch)]
            sizes_s = sorted(sub["n_residues"].tolist(), reverse=True)
            row_c[r_name] = f"{len(sizes_s)} patches (max={sizes_s[0] if sizes_s else 0}, sizes={sizes_s[:4]})"
        chaining_rows.append(row_c)
    df_chaining = pd.DataFrame(chaining_rows)

    # 2. Size-weighting formula sensitivity on all 593 novel patches:
    #    mean(CFIS_mask) * log2(n + 1)  vs  pure unweighted mean(CFIS_mask)
    df_novel_all = df_patches_orig[df_patches_orig["is_novel"]].copy()
    rho_formula, _ = spearmanr(df_novel_all["patch_priority_score"], df_novel_all["mean_cfis_masked"])
    tau_formula, _ = kendalltau(df_novel_all["patch_priority_score"], df_novel_all["mean_cfis_masked"])

    df_hp = df_novel_all[(df_novel_all["mean_cfis_masked"] >= 0.45) & (df_novel_all["mean_masked_cons"] >= 0.55)].copy()
    rho_hp, _ = spearmanr(df_hp["patch_priority_score"], df_hp["mean_cfis_masked"])
    top20_w = set(df_hp.nlargest(20, "patch_priority_score")["patch_id"])
    top20_u = set(df_hp.nlargest(20, "mean_cfis_masked")["patch_id"])

    # Per-channel top-3 overlap with vs without log2(n+1)
    ch_top3_comp = {}
    for ch in CHANNELS:
        sub_c = df_hp[df_hp["channel"] == ch]
        t3_w = sub_c.nlargest(3, "patch_priority_score")["gene_name"].fillna(sub_c["locus_tag"]).tolist()
        t3_u = sub_c.nlargest(3, "mean_cfis_masked")["gene_name"].fillna(sub_c["locus_tag"]).tolist()
        ch_top3_comp[CHANNEL_LABELS[ch]] = {
            "weighted_top3": t3_w,
            "unweighted_top3": t3_u,
            "overlap_count": int(len(set(t3_w) & set(t3_u))),
        }

    # 3. Canonical PAO1 Biofilm & Quorum-Sensing Reference Targets Audit (Table S4)
    canon_rows = []
    for locus, label, role in CANONICAL_LOCI:
        m_row = df_meta[df_meta["locus_tag"] == locus]
        if m_row.empty:
            canon_rows.append({"locus_tag": locus, "target": label, "status": "Not in KEGG pae02024/pae02025"})
            continue
        m_row = m_row.iloc[0]
        acc = m_row["uniprot_id"]
        sub_r = df_res[df_res["uniprot_id"] == acc]
        sub_p = df_patches_orig[df_patches_orig["uniprot_id"] == acc].sort_values(
            by=["patch_priority_score", "mean_cfis_masked"], ascending=[False, False]
        )
        n_known_res = int(sub_r["is_known_site"].sum())
        max_p_any = float(sub_r["p_max"].max())

        if not sub_p.empty:
            bp = sub_p.iloc[0]
            best_ch = CHANNEL_LABELS.get(bp["channel"], bp["channel"])
            best_sz = int(bp["n_residues"])
            best_cfis = round(float(bp["mean_cfis_masked"]), 3)
            best_cons = round(float(bp["mean_masked_cons"]), 3)
            best_mi = round(float(bp["mean_masked_mut_intol"]), 2)
            nov_cls = str(bp["novelty_class"])
            is_hp = bool(bp["is_novel"] and bp["mean_cfis_masked"] >= 0.45 and bp["mean_masked_cons"] >= 0.55)
            top_res = str(bp["top_residues"])
            # Also check if any patch on this protein is High-Priority Novel
            any_hp = bool(((sub_p["is_novel"]) & (sub_p["mean_cfis_masked"] >= 0.45) & (sub_p["mean_masked_cons"] >= 0.55)).any())
        else:
            best_ch, best_sz, best_cfis, best_cons, best_mi = "None (p<0.7)", 0, np.nan, np.nan, np.nan
            nov_cls, is_hp, any_hp, top_res = "No >=3-aa patch", False, False, ""

        canon_rows.append({
            "locus_tag": locus,
            "gene_label": label,
            "uniprot_id": acc,
            "pathways": m_row["pathways"],
            "length": int(len(sub_r)),
            "mean_plddt": round(float(sub_r["plddt"].mean()), 1),
            "uniprot_known_res": n_known_res,
            "total_patches": int(len(sub_p)),
            "best_channel": best_ch,
            "best_patch_aa": best_sz,
            "best_cfis_mask": best_cfis,
            "best_c_mask": best_cons,
            "best_mi": best_mi,
            "best_patch_class": nov_cls,
            "any_high_priority_novel": any_hp,
            "top_residues": top_res,
        })

    df_canon = pd.DataFrame(canon_rows)
    df_canon.to_csv(os.path.join(tables_dir, "TableS4_Canonical_PAO1_Targets.csv"), index=False)

    r4_summary = {
        "clustering_sensitivity": regime_summaries,
        "chaining_mitigation_examples": chaining_rows,
        "formula_sensitivity": {
            "all_593_novel_spearman_rho": round(float(rho_formula), 4),
            "all_593_novel_kendall_tau": round(float(tau_formula), 4),
            "high_priority_253_spearman_rho": round(float(rho_hp), 4),
            "high_priority_top20_overlap": f"{len(top20_w & top20_u)}/20",
            "per_channel_top3_comparison": ch_top3_comp,
        },
        "canonical_targets_count": int(len(df_canon)),
    }
    with open(os.path.join(rev_dir, "revision_R4_summary.json"), "w", encoding="utf-8") as f:
        json.dump(r4_summary, f, indent=2)

    # =========================================================================
    # CLEAN CONSOLE REPORT
    # =========================================================================
    print("\n" + "=" * 78)
    print("R4.1: CLUSTERING ALGORITHM & THRESHOLD SENSITIVITY (ANTI-CHAINING)")
    print("=" * 78)
    print(df_reg_sum.to_string(index=False))

    print("\n--- Giant Chained Patches Split Under Average-Linkage & DBSCAN ---")
    print(df_chaining.to_string(index=False))

    print("\n" + "=" * 78)
    print("R4.2: SIZE-WEIGHTING FORMULA SENSITIVITY [log2(n+1) vs Unweighted CFIS_mask]")
    print("=" * 78)
    print(json.dumps(r4_summary["formula_sensitivity"], indent=2))

    print("\n" + "=" * 78)
    print("R4.3: CANONICAL PAO1 BIOFILM & QUORUM-SENSING REFERENCE TARGETS (Table S4)")
    print("=" * 78)
    print(df_canon[[
        "locus_tag", "gene_label", "uniprot_id", "pathways", "uniprot_known_res",
        "total_patches", "best_channel", "best_patch_aa", "best_cfis_mask", "best_patch_class", "any_high_priority_novel"
    ]].to_string(index=False))

    print("\n[R4 COMPLETE] Saved TableR4_Clustering_Sensitivity.csv, TableS4_Canonical_PAO1_Targets.csv, revision_R4_summary.json.")


if __name__ == "__main__":
    main()
