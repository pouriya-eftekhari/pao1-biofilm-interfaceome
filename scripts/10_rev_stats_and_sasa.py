"""
Revision Step R1 (Q1 Major Revision Package — CPU Only):
  1. Aligned 3-channel global benchmark [max(Ligand, Ion, DNA/RNA)] vs 5-channel benchmark
  2. Full 7-model Ablation Study (including PeSTo x ESM-2 without pLDDT)
  3. Protein-level Cluster Bootstrap (1,000 replicates) + Per-protein Paired Wilcoxon tests
  4. BioPython Shrake-Rupley SASA / Tien-2013 RSA across all 174 PDBs (Exposed vs Buried Core)
  5. Supplementary Table S1 (all 8 excluded proteins) + exact environment/AFDB version audit
"""

import json
import os
import platform
import sys
import warnings
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.stats import mannwhitneyu, wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score

warnings.filterwarnings("ignore")

CHANNELS = ["protein", "dna_rna", "ion", "ligand", "lipid"]
CHANNEL_LABELS = {
    "protein": "PPI",
    "dna_rna": "DNA/RNA",
    "ion": "Ion",
    "ligand": "Ligand",
    "lipid": "Lipid",
}
BOOTSTRAP_N = 1000
RANDOM_SEED = 42

# Tien et al. (2013) PLOS ONE theoretical Maximum Allowed Solvent Accessibility (A^2)
TIEN_MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLU": 223.0, "GLN": 225.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def build_feature_specific_masks(df_bench, df_sites):
    """Exact channel-specific masks matching Step 5 (05_validate_and_plot.py)."""
    masks = {}
    specs = {
        "Ligand_Active_Sites": {
            "types": {"Binding site", "Active site", "Nucleotide binding"},
            "channel": "ligand",
            "exclude_metal_only": True,
        },
        "Metal_Ion_Sites": {
            "types": {"Metal binding", "Binding site"},
            "channel": "ion",
            "metal_only": True,
        },
        "DNA_Binding_Sites": {
            "types": {"DNA binding"},
            "channel": "dna_rna",
        },
    }
    metal_keywords = ("MG", "MN", "ZN", "FE", "CA", "CU", "CO", "NI", "NA", "K", "METAL", "DIVALENT", "ION")

    for label, cfg in specs.items():
        pos_pairs = set()
        for _, row in df_sites.iterrows():
            ftype = str(row["feature_type"])
            if ftype not in cfg["types"]:
                continue
            lig = str(row["ligand"]).upper() if pd.notna(row["ligand"]) else ""
            desc = str(row["description"]).upper() if pd.notna(row["description"]) else ""
            is_metal_rec = (ftype == "Metal binding") or any(
                kw in lig.split() or f" {kw}" in f" {lig}" or kw in desc for kw in metal_keywords
            )
            if cfg.get("metal_only") and not is_metal_rec:
                continue
            if cfg.get("exclude_metal_only") and is_metal_rec:
                continue
            for r in range(int(row["start"]), int(row["end"]) + 1):
                pos_pairs.add((row["uniprot_id"], r))

        prots_with_type = {p for p, _ in pos_pairs}
        sub = df_bench[df_bench["uniprot_id"].isin(prots_with_type)].copy().reset_index(drop=True)
        y_vec = np.array(
            [(acc, r) in pos_pairs for acc, r in zip(sub["uniprot_id"], sub["resseq"])],
            dtype=np.int8,
        )
        masks[label] = {
            "df": sub,
            "y": y_vec,
            "channel": cfg["channel"],
            "n_proteins": int(len(prots_with_type)),
            "n_pos": int(y_vec.sum()),
            "n_total": int(len(y_vec)),
        }
    return masks


def make_7_ablation_scores(p_arr, c_arr, q_arr):
    """Return all 7 combinations of PeSTo (p), ESM-2 (c), and AlphaFold pLDDT/100 (q)."""
    return {
        "CFIS (PeSTo x ESM-2 x pLDDT)": p_arr * c_arr * q_arr,
        "PeSTo x ESM-2 (no pLDDT)": p_arr * c_arr,
        "PeSTo x pLDDT": p_arr * q_arr,
        "ESM-2 x pLDDT": c_arr * q_arr,
        "PeSTo Only": p_arr,
        "ESM-2 Only": c_arr,
        "AlphaFold pLDDT Only": q_arr,
    }


def protein_cluster_bootstrap(prot_ids, y_true, scores_dict, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED):
    """
    Protein-level cluster bootstrap: resamples whole proteins with replacement
    to respect intra-protein residue correlation.
    """
    rng = np.random.default_rng(seed)
    y = np.asarray(y_true, dtype=np.int8)
    prot_arr = np.asarray(prot_ids)
    uniq_prots = np.unique(prot_arr)
    n_prots = len(uniq_prots)

    # Pre-index slices per protein for fast resampling
    prot_slices = []
    for pid in uniq_prots:
        idx = np.where(prot_arr == pid)[0]
        prot_slices.append((y[idx], {k: np.asarray(v, dtype=np.float64)[idx] for k, v in scores_dict.items()}))

    point = {}
    for k, s in scores_dict.items():
        s_arr = np.asarray(s, dtype=np.float64)
        point[k] = {
            "roc_auc": float(roc_auc_score(y, s_arr)),
            "pr_auc": float(average_precision_score(y, s_arr)),
        }

    boot_roc = {k: np.empty(n_boot, dtype=np.float64) for k in scores_dict}
    boot_pr = {k: np.empty(n_boot, dtype=np.float64) for k in scores_dict}

    b = 0
    while b < n_boot:
        draw = rng.integers(0, n_prots, size=n_prots)
        y_b = np.concatenate([prot_slices[i][0] for i in draw])
        if y_b.sum() == 0 or y_b.sum() == len(y_b):
            continue
        for k in scores_dict:
            s_b = np.concatenate([prot_slices[i][1][k] for i in draw])
            boot_roc[k][b] = roc_auc_score(y_b, s_b)
            boot_pr[k][b] = average_precision_score(y_b, s_b)
        b += 1

    metrics = {}
    for k in scores_dict:
        metrics[k] = {
            "roc_auc": round(point[k]["roc_auc"], 4),
            "roc_ci_low": round(float(np.percentile(boot_roc[k], 2.5)), 4),
            "roc_ci_high": round(float(np.percentile(boot_roc[k], 97.5)), 4),
            "pr_auc": round(point[k]["pr_auc"], 4),
            "pr_ci_low": round(float(np.percentile(boot_pr[k], 2.5)), 4),
            "pr_ci_high": round(float(np.percentile(boot_pr[k], 97.5)), 4),
        }

    # Key paired cluster-bootstrap comparisons
    pairs_to_test = [
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "PeSTo Only"),
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "ESM-2 Only"),
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "PeSTo x ESM-2 (no pLDDT)"),
        ("PeSTo x ESM-2 (no pLDDT)", "PeSTo Only"),
        ("PeSTo x ESM-2 (no pLDDT)", "ESM-2 Only"),
    ]
    paired = {}
    for k1, k2 in pairs_to_test:
        if k1 in boot_roc and k2 in boot_roc:
            d_roc = boot_roc[k1] - boot_roc[k2]
            d_pr = boot_pr[k1] - boot_pr[k2]
            p_roc = 2.0 * min((np.sum(d_roc <= 0) + 1) / (n_boot + 1), (np.sum(d_roc >= 0) + 1) / (n_boot + 1))
            p_pr = 2.0 * min((np.sum(d_pr <= 0) + 1) / (n_boot + 1), (np.sum(d_pr >= 0) + 1) / (n_boot + 1))
            rel_pr_pct = (point[k1]["pr_auc"] - point[k2]["pr_auc"]) / point[k2]["pr_auc"] * 100.0
            paired[f"{k1} vs {k2}"] = {
                "delta_roc": round(point[k1]["roc_auc"] - point[k2]["roc_auc"], 4),
                "p_roc_cluster": round(float(min(p_roc, 1.0)), 4),
                "delta_pr": round(point[k1]["pr_auc"] - point[k2]["pr_auc"], 4),
                "rel_pr_pct": round(float(rel_pr_pct), 2),
                "p_pr_cluster": round(float(min(p_pr, 1.0)), 4),
            }
    return metrics, paired


def residue_stratified_bootstrap(y_true, scores_dict, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED):
    """Standard residue-level stratified bootstrap for direct comparison with protein-level CIs."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y_true, dtype=np.int8)
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]

    boot_roc = {k: np.empty(n_boot, dtype=np.float64) for k in scores_dict}
    boot_pr = {k: np.empty(n_boot, dtype=np.float64) for k in scores_dict}

    for b in range(n_boot):
        b_idx = np.concatenate([
            rng.choice(pos_idx, size=len(pos_idx), replace=True),
            rng.choice(neg_idx, size=len(neg_idx), replace=True),
        ])
        y_b = y[b_idx]
        for k, s in scores_dict.items():
            s_b = np.asarray(s, dtype=np.float64)[b_idx]
            boot_roc[k][b] = roc_auc_score(y_b, s_b)
            boot_pr[k][b] = average_precision_score(y_b, s_b)

    paired = {}
    pairs = [
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "PeSTo Only"),
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "ESM-2 Only"),
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "PeSTo x ESM-2 (no pLDDT)"),
        ("PeSTo x ESM-2 (no pLDDT)", "PeSTo Only"),
    ]
    for k1, k2 in pairs:
        if k1 in boot_roc and k2 in boot_roc:
            d_roc = boot_roc[k1] - boot_roc[k2]
            d_pr = boot_pr[k1] - boot_pr[k2]
            p_roc = 2.0 * min((np.sum(d_roc <= 0) + 1) / (n_boot + 1), (np.sum(d_roc >= 0) + 1) / (n_boot + 1))
            p_pr = 2.0 * min((np.sum(d_pr <= 0) + 1) / (n_boot + 1), (np.sum(d_pr >= 0) + 1) / (n_boot + 1))
            paired[f"{k1} vs {k2}"] = {
                "p_roc_residue": round(float(min(p_roc, 1.0)), 4),
                "p_pr_residue": round(float(min(p_pr, 1.0)), 4),
            }
    return paired


def safe_wilcoxon(x, y):
    diff = np.asarray(x, dtype=np.float64) - np.asarray(y, dtype=np.float64)
    if np.allclose(diff, 0.0):
        return 1.0
    _, p = wilcoxon(x, y, alternative="two-sided", zero_method="wilcox")
    return float(p)


def per_protein_wilcoxon_eval(prot_ids, y_true, scores_dict):
    """Compute per-protein ROC-AUC and PR-AUC distributions and paired Wilcoxon tests."""
    y = np.asarray(y_true, dtype=np.int8)
    prot_arr = np.asarray(prot_ids)
    uniq_prots = np.unique(prot_arr)

    per_prot_roc = {k: [] for k in scores_dict}
    per_prot_pr = {k: [] for k in scores_dict}
    valid_prots = 0

    for pid in uniq_prots:
        idx = np.where(prot_arr == pid)[0]
        yp = y[idx]
        if yp.sum() == 0 or yp.sum() == len(yp):
            continue
        valid_prots += 1
        for k, s in scores_dict.items():
            sp = np.asarray(s, dtype=np.float64)[idx]
            per_prot_roc[k].append(float(roc_auc_score(yp, sp)))
            per_prot_pr[k].append(float(average_precision_score(yp, sp)))

    summary = {}
    for k in scores_dict:
        rocs = np.asarray(per_prot_roc[k])
        prs = np.asarray(per_prot_pr[k])
        summary[k] = {
            "n_proteins": valid_prots,
            "roc_mean": round(float(np.mean(rocs)), 4),
            "roc_sd": round(float(np.std(rocs, ddof=1)), 4),
            "roc_median": round(float(np.median(rocs)), 4),
            "roc_iqr": [round(float(np.percentile(rocs, 25)), 4), round(float(np.percentile(rocs, 75)), 4)],
            "pr_mean": round(float(np.mean(prs)), 4),
            "pr_sd": round(float(np.std(prs, ddof=1)), 4),
            "pr_median": round(float(np.median(prs)), 4),
            "pr_iqr": [round(float(np.percentile(prs, 25)), 4), round(float(np.percentile(prs, 75)), 4)],
        }

    wilcox_tests = {}
    pairs = [
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "PeSTo Only"),
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "ESM-2 Only"),
        ("CFIS (PeSTo x ESM-2 x pLDDT)", "PeSTo x ESM-2 (no pLDDT)"),
        ("PeSTo x ESM-2 (no pLDDT)", "PeSTo Only"),
    ]
    for k1, k2 in pairs:
        if k1 in per_prot_roc and k2 in per_prot_roc:
            d_roc = np.asarray(per_prot_roc[k1]) - np.asarray(per_prot_roc[k2])
            d_pr = np.asarray(per_prot_pr[k1]) - np.asarray(per_prot_pr[k2])
            wilcox_tests[f"{k1} vs {k2}"] = {
                "median_delta_roc": round(float(np.median(d_roc)), 4),
                "mean_delta_roc": round(float(np.mean(d_roc)), 4),
                "wins_roc": f"{int((d_roc > 0).sum())}/{valid_prots}",
                "p_wilcox_roc": round(safe_wilcoxon(per_prot_roc[k1], per_prot_roc[k2]), 6),
                "median_delta_pr": round(float(np.median(d_pr)), 4),
                "mean_delta_pr": round(float(np.mean(d_pr)), 4),
                "wins_pr": f"{int((d_pr > 0).sum())}/{valid_prots}",
                "p_wilcox_pr": round(safe_wilcoxon(per_prot_pr[k1], per_prot_pr[k2]), 6),
            }
    return summary, wilcox_tests


def compute_sasa_for_all_pdbs(df_res, pdb_clean_dir):
    """Compute Shrake-Rupley SASA and Tien-2013 RSA for every residue across all 174 PDBs."""
    parser = PDBParser(QUIET=True)
    sr = ShrakeRupley()
    rows = []

    for acc in df_res["uniprot_id"].unique():
        pdb_path = os.path.join(pdb_clean_dir, f"{acc}.pdb")
        struct = parser.get_structure(acc, pdb_path)
        model = struct[0]
        sr.compute(model, level="R")
        for chain in model:
            for res in chain:
                if res.id[0] != " ":
                    continue
                resseq = int(res.id[1])
                resname = res.get_resname().strip().upper()
                sasa = float(res.sasa)
                max_asa = TIEN_MAX_ASA.get(resname, 200.0)
                rsa = min(sasa / max_asa, 1.0)
                rows.append({
                    "uniprot_id": acc,
                    "resseq": resseq,
                    "sasa_A2": round(sasa, 3),
                    "rsa_tien2013": round(rsa, 4),
                })

    df_sasa = pd.DataFrame(rows)
    merged = df_res.merge(df_sasa, on=["uniprot_id", "resseq"], how="inner")
    if len(merged) != len(df_res):
        raise ValueError(f"SASA merge mismatch: {len(merged)} vs {len(df_res)}")
    return df_sasa, merged


def analyze_sasa_conservation(df_merged, rsa_cutoff=0.20):
    """Compare ESM-2 conservation of interfaces vs Exposed Non-Interface & Buried Core."""
    non_all = df_merged.loc[df_merged["p_max"] < 0.5, "wt_conservation"].to_numpy()
    non_exp = df_merged.loc[(df_merged["p_max"] < 0.5) & (df_merged["rsa_tien2013"] >= rsa_cutoff), "wt_conservation"].to_numpy()
    non_bur = df_merged.loc[(df_merged["p_max"] < 0.5) & (df_merged["rsa_tien2013"] < rsa_cutoff), "wt_conservation"].to_numpy()

    def mwu_stats(vals, ref):
        u_stat, pval = mannwhitneyu(vals, ref, alternative="two-sided")
        # Rank-biserial correlation r = 2U/(n1*n2) - 1 (positive means vals > ref)
        rbc = (2.0 * u_stat) / (len(vals) * len(ref)) - 1.0
        return {
            "median_diff": round(float(np.median(vals) - np.median(ref)), 4),
            "rank_biserial_r": round(float(rbc), 4),
            "p_value": float(pval),
        }

    out = {
        "rsa_cutoff": rsa_cutoff,
        "backgrounds": {
            "All_Non_Interface": {"n": int(len(non_all)), "median": round(float(np.median(non_all)), 4), "mean": round(float(np.mean(non_all)), 4)},
            "Exposed_Non_Interface": {"n": int(len(non_exp)), "median": round(float(np.median(non_exp)), 4), "mean": round(float(np.mean(non_exp)), 4)},
            "Buried_Core_Non_Interface": {"n": int(len(non_bur)), "median": round(float(np.median(non_bur)), 4), "mean": round(float(np.mean(non_bur)), 4)},
        },
        "exposed_vs_buried_core": mwu_stats(non_exp, non_bur),
        "groups": {},
    }

    test_groups = {"Pooled_Hotspots_p_ge_0.7": df_merged.loc[df_merged["p_max"] >= 0.7]}
    for ch in CHANNELS:
        test_groups[CHANNEL_LABELS[ch]] = df_merged.loc[df_merged[f"p_{ch}"] >= 0.7]

    for name, sub in test_groups.items():
        vals = sub["wt_conservation"].to_numpy()
        pct_exposed = float((sub["rsa_tien2013"] >= rsa_cutoff).mean() * 100.0)
        out["groups"][name] = {
            "n": int(len(vals)),
            "pct_exposed_rsa": round(pct_exposed, 1),
            "median_wt_cons": round(float(np.median(vals)), 4),
            "mean_wt_cons": round(float(np.mean(vals)), 4),
            "vs_Exposed_Non_Interface": mwu_stats(vals, non_exp),
            "vs_Buried_Core": mwu_stats(vals, non_bur),
            "vs_All_Non_Interface": mwu_stats(vals, non_all),
        }
    return out


def build_excluded_proteins_table(meta_dir, tables_dir):
    """Build Supplementary Table S1 listing all 8 excluded PAO1 proteins."""
    df_all = pd.read_csv(os.path.join(meta_dir, "kegg_uniprot_all.csv"))
    df_qc = pd.read_csv(os.path.join(meta_dir, "dataset_qc_full.csv"))

    # 7 excluded by length (present in df_all but not in df_qc)
    excl_len = df_all[~df_all["uniprot_id"].isin(df_qc["uniprot_id"])].copy()
    excl_len["mean_plddt"] = np.nan
    excl_len["af_version"] = ""
    excl_len["exclusion_stage"] = "Length Filter (outside 50-1,022 aa)"
    excl_len["exclusion_reason"] = np.where(
        excl_len["length"] < 50,
        "Sequence length < 50 aa",
        "Sequence length > 1,022 aa (exceeds ESM-2 1,024-token window)",
    )

    # 1 excluded by pLDDT QC
    excl_qc = df_qc[~df_qc["qc_pass"]].copy()
    excl_qc["exclusion_stage"] = "Structural QC (AlphaFold pLDDT)"
    excl_qc["exclusion_reason"] = excl_qc["reject_reason"].map(
        lambda r: "Global mean pLDDT < 70.0" if r == "low_plddt" else str(r)
    )

    cols = [
        "uniprot_id", "locus_tag", "gene_name", "protein_name", "pathways",
        "reviewed", "length", "mean_plddt", "exclusion_stage", "exclusion_reason",
    ]
    df_s1 = pd.concat([excl_len[cols], excl_qc[cols]], ignore_index=True).sort_values(
        by=["exclusion_stage", "length"], ascending=[True, False]
    ).reset_index(drop=True)

    out_csv = os.path.join(tables_dir, "TableS1_Excluded_Proteins.csv")
    df_s1.to_csv(out_csv, index=False)

    af_versions = df_qc["af_version"].value_counts().to_dict() if "af_version" in df_qc.columns else {}
    return df_s1, af_versions


def collect_env_versions():
    """Record exact software versions for Methods reproducibility section."""
    pkgs = ["numpy", "pandas", "scipy", "sklearn", "Bio", "matplotlib", "torch", "transformers"]
    vers = {"python": platform.python_version()}
    for p in pkgs:
        try:
            mod = __import__(p)
            vers[p] = getattr(mod, "__version__", "unknown")
        except Exception:
            vers[p] = "not_installed"
    return vers


def main():
    base_dir, config = load_config()
    paths = config["paths"]
    meta_dir = paths["data_01_metadata"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]

    rev_dir = os.path.join(base_dir, "outputs", "04_revision")
    os.makedirs(rev_dir, exist_ok=True)

    print("[R1] Loading master residue table & UniProt curated sites...")
    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))
    df_bench = df_res[df_res["protein_has_known_sites"]].copy().reset_index(drop=True)

    # Precompute 3-channel aligned PeSTo score: max(Ligand, Ion, DNA/RNA)
    p_3ch = np.maximum.reduce([
        df_bench["p_ligand"].to_numpy(dtype=np.float64),
        df_bench["p_ion"].to_numpy(dtype=np.float64),
        df_bench["p_dna_rna"].to_numpy(dtype=np.float64),
    ])
    p_5ch = df_bench["p_max"].to_numpy(dtype=np.float64)
    c_wt = df_bench["wt_conservation"].to_numpy(dtype=np.float64)
    q_plddt = df_bench["plddt"].to_numpy(dtype=np.float64) / 100.0
    y_global = df_bench["is_known_site"].astype(int).to_numpy()
    prots_global = df_bench["uniprot_id"].to_numpy()

    # 1 & 2 & 3. Run full 7-model ablation + cluster bootstrap + residue bootstrap + Wilcoxon
    # across 5 scopes: Global_3ch_Aligned, Global_5ch_Original, Ligand, Metal_Ion, DNA_Binding
    scopes = [
        ("Global_3ch_Aligned", prots_global, y_global, make_7_ablation_scores(p_3ch, c_wt, q_plddt)),
        ("Global_5ch_Original", prots_global, y_global, make_7_ablation_scores(p_5ch, c_wt, q_plddt)),
    ]

    feat_masks = build_feature_specific_masks(df_bench, df_sites)
    for label, info in feat_masks.items():
        ch = info["channel"]
        sub = info["df"]
        scores_ch = make_7_ablation_scores(
            sub[f"p_{ch}"].to_numpy(dtype=np.float64),
            sub["wt_conservation"].to_numpy(dtype=np.float64),
            sub["plddt"].to_numpy(dtype=np.float64) / 100.0,
        )
        scopes.append((label, sub["uniprot_id"].to_numpy(), info["y"], scores_ch))

    all_bench_results = {}
    ablation_rows = []
    wilcox_rows = []

    for scope_name, pids, y_vec, s_dict in scopes:
        print(f"[R1] Running 7-model Ablation + Protein Cluster Bootstrap + Wilcoxon on: {scope_name} ...")
        c_metrics, c_paired = protein_cluster_bootstrap(pids, y_vec, s_dict, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED)
        r_paired = residue_stratified_bootstrap(y_vec, s_dict, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED)
        pp_summary, pp_wilcox = per_protein_wilcoxon_eval(pids, y_vec, s_dict)

        all_bench_results[scope_name] = {
            "n_proteins": int(len(np.unique(pids))),
            "n_pos": int(y_vec.sum()),
            "n_total": int(len(y_vec)),
            "prevalence": round(float(np.mean(y_vec)), 5),
            "cluster_bootstrap_metrics": c_metrics,
            "cluster_paired_tests": c_paired,
            "residue_paired_pvalues": r_paired,
            "per_protein_summary": pp_summary,
            "per_protein_wilcoxon": pp_wilcox,
        }

        for m_name, st in c_metrics.items():
            pp = pp_summary[m_name]
            ablation_rows.append({
                "scope": scope_name,
                "n_proteins": int(len(np.unique(pids))),
                "n_pos": int(y_vec.sum()),
                "predictor": m_name,
                "roc_auc": st["roc_auc"],
                "roc_ci_cluster_low": st["roc_ci_low"],
                "roc_ci_cluster_high": st["roc_ci_high"],
                "pr_auc": st["pr_auc"],
                "pr_ci_cluster_low": st["pr_ci_low"],
                "pr_ci_cluster_high": st["pr_ci_high"],
                "per_prot_roc_median": pp["roc_median"],
                "per_prot_pr_median": pp["pr_median"],
            })

        for pair_lbl, w_st in pp_wilcox.items():
            cp = c_paired.get(pair_lbl, {})
            rp = r_paired.get(pair_lbl, {})
            wilcox_rows.append({
                "scope": scope_name,
                "comparison": pair_lbl,
                "pooled_delta_roc": cp.get("delta_roc"),
                "p_roc_residue_boot": rp.get("p_roc_residue"),
                "p_roc_cluster_boot": cp.get("p_roc_cluster"),
                "p_roc_wilcoxon": w_st["p_wilcox_roc"],
                "wins_roc": w_st["wins_roc"],
                "pooled_delta_pr": cp.get("delta_pr"),
                "pooled_rel_pr_pct": cp.get("rel_pr_pct"),
                "p_pr_residue_boot": rp.get("p_pr_residue"),
                "p_pr_cluster_boot": cp.get("p_pr_cluster"),
                "p_pr_wilcoxon": w_st["p_wilcox_pr"],
                "wins_pr": w_st["wins_pr"],
            })

    pd.DataFrame(ablation_rows).to_csv(os.path.join(tables_dir, "TableR1_Ablation_ClusterBoot.csv"), index=False)
    pd.DataFrame(wilcox_rows).to_csv(os.path.join(tables_dir, "TableR1_Paired_Tests_Summary.csv"), index=False)

    # 4. SASA / RSA computation across all 174 PDB structures
    print("[R1] Computing Shrake-Rupley SASA & Tien-2013 RSA across all 174 PDB structures...")
    df_sasa, df_merged = compute_sasa_for_all_pdbs(df_res, pdb_clean_dir)
    df_sasa.to_parquet(os.path.join(rev_dir, "residue_sasa.parquet"), index=False)

    sasa_20 = analyze_sasa_conservation(df_merged, rsa_cutoff=0.20)
    sasa_25 = analyze_sasa_conservation(df_merged, rsa_cutoff=0.25)

    # 5. Excluded proteins Table S1 + software/AFDB metadata
    print("[R1] Building Supplementary Table S1 (Excluded Proteins) & environment audit...")
    df_s1, af_versions = build_excluded_proteins_table(meta_dir, tables_dir)
    env_vers = collect_env_versions()

    r1_summary = {
        "created_utc_step1": config.get("created_utc", "unknown"),
        "afdb_versions_observed": af_versions,
        "environment_versions": env_vers,
        "benchmarks": all_bench_results,
        "sasa_conservation_rsa20": sasa_20,
        "sasa_conservation_rsa25": sasa_25,
        "excluded_proteins_count": int(len(df_s1)),
    }
    with open(os.path.join(rev_dir, "revision_R1_summary.json"), "w", encoding="utf-8") as f:
        json.dump(r1_summary, f, indent=2)

    # =========================================================================
    # CLEAN CONSOLE REPORT FOR IMMEDIATE INSPECTION
    # =========================================================================
    print("\n" + "=" * 78)
    print("R1.1: GLOBAL BENCHMARK — 3-CHANNEL ALIGNED vs 5-CHANNEL + FULL ABLATION")
    print("=" * 78)
    df_ab = pd.DataFrame(ablation_rows)
    for sc in ["Global_3ch_Aligned", "Global_5ch_Original", "Ligand_Active_Sites", "Metal_Ion_Sites", "DNA_Binding_Sites"]:
        print(f"\n--- {sc} ---")
        sub_p = df_ab[df_ab["scope"] == sc][[
            "predictor", "roc_auc", "roc_ci_cluster_low", "roc_ci_cluster_high",
            "pr_auc", "pr_ci_cluster_low", "pr_ci_cluster_high", "per_prot_roc_median", "per_prot_pr_median"
        ]]
        print(sub_p.to_string(index=False))

    print("\n" + "=" * 78)
    print("R1.2: PAIRED SIGNIFICANCE TESTS (RESIDUE BOOT vs PROTEIN CLUSTER BOOT vs WILCOXON)")
    print("=" * 78)
    df_w = pd.DataFrame(wilcox_rows)
    print(df_w.to_string(index=False))

    print("\n" + "=" * 78)
    print("R1.3: SASA-CONTROLLED CONSERVATION (RSA >= 20% EXPOSED vs RSA < 20% BURIED CORE)")
    print("=" * 78)
    print("Backgrounds:", json.dumps(sasa_20["backgrounds"], indent=2))
    print("Exposed vs Buried Core:", json.dumps(sasa_20["exposed_vs_buried_core"]))
    sasa_rows = []
    for gname, gst in sasa_20["groups"].items():
        sasa_rows.append({
            "Group": gname,
            "n": gst["n"],
            "%Exposed": gst["pct_exposed_rsa"],
            "Median_C_WT": gst["median_wt_cons"],
            "vs_Exposed_dMed": gst["vs_Exposed_Non_Interface"]["median_diff"],
            "vs_Exposed_p": f"{gst['vs_Exposed_Non_Interface']['p_value']:.2e}",
            "vs_Buried_dMed": gst["vs_Buried_Core"]["median_diff"],
            "vs_Buried_p": f"{gst['vs_Buried_Core']['p_value']:.2e}",
            "vs_AllNon_dMed": gst["vs_All_Non_Interface"]["median_diff"],
        })
    print(pd.DataFrame(sasa_rows).to_string(index=False))

    print("\n" + "=" * 78)
    print("R1.4: SUPPLEMENTARY TABLE S1 — ALL 8 EXCLUDED PAO1 PROTEINS")
    print("=" * 78)
    print(df_s1[["uniprot_id", "locus_tag", "gene_name", "length", "mean_plddt", "exclusion_reason", "protein_name"]].to_string(index=False))

    print("\n" + "=" * 78)
    print("R1.5: AFDB VERSION & SOFTWARE ENVIRONMENT AUDIT")
    print("=" * 78)
    print("AFDB versions:", af_versions)
    print("Config created_utc:", config.get("created_utc"))
    print("Software versions:", env_vers)
    print("\n[R1 COMPLETE] Outputs saved to outputs/04_revision/ and results/tables/")


if __name__ == "__main__":
    main()
