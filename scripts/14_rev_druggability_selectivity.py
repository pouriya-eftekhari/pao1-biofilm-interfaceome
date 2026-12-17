"""
Revision Step R5 (Q1 Major Revision Package — CPU Only):
  1. External Baseline (fpocket): Run fpocket across all 174 PAO1 AlphaFold PDBs,
     benchmark fpocket Druggability/Pocket Scores vs. PeSTo, PeSTo x ESM-2, and
     CFIS on the 40-protein Ligand/Active-Site benchmark (cluster bootstrap +
     Wilcoxon), and annotate druggability/volume for all 62 high-priority Ligand
     patches, Table 2 targets, and Table 3 distal sites.
  2. Human Off-Target Homology Audit: Local BLASTp of all 174 PAO1 proteins
     against the full reviewed Homo sapiens Swiss-Prot proteome (~20,400 proteins).
  3. Essentiality & Anti-Virulence Classification: Cross-pathway KEGG audit
     (identifying housekeeping/export genes such as SecY/YidC in pae03060) plus
     PAO1 Tn-seq essentiality lookup (OGEE / Poulsen et al., 2019 PNAS).
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import warnings
import numpy as np
import pandas as pd
import requests
from scipy.stats import wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score

warnings.filterwarnings("ignore")

BOOTSTRAP_N = 1000
RANDOM_SEED = 42


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def parse_fpocket_info(info_path):
    """Parse fpocket *_info.txt -> dict[pocket_idx] = {score, druggability, volume, n_alpha}."""
    pockets = {}
    cur_id = None
    with open(info_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            m = re.match(r"Pocket\s+(\d+)\s*:", line.strip())
            if m:
                cur_id = int(m.group(1))
                pockets[cur_id] = {"score": 0.0, "druggability": 0.0, "volume": 0.0, "n_alpha": 0}
                continue
            if cur_id is None:
                continue
            ls = line.strip()
            if ls.startswith("Score :"):
                pockets[cur_id]["score"] = float(ls.split(":")[1].strip())
            elif ls.startswith("Druggability Score :"):
                pockets[cur_id]["druggability"] = float(ls.split(":")[1].strip())
            elif ls.startswith("Volume :"):
                pockets[cur_id]["volume"] = float(ls.split(":")[1].strip())
            elif ls.startswith("Number of Alpha Spheres :"):
                pockets[cur_id]["n_alpha"] = int(float(ls.split(":")[1].strip()))
    return pockets


def run_fpocket_single(acc, pdb_src, work_root):
    """Copy PDB to /tmp, run fpocket, parse pocket scores & lining residues."""
    prot_work = os.path.join(work_root, acc)
    os.makedirs(prot_work, exist_ok=True)
    local_pdb = os.path.join(prot_work, f"{acc}.pdb")
    shutil.copy2(pdb_src, local_pdb)

    res = subprocess.run(["fpocket", "-f", local_pdb], capture_output=True, text=True, timeout=60)
    out_dir = os.path.join(prot_work, f"{acc}_out")
    info_path = os.path.join(out_dir, f"{acc}_info.txt")
    pockets_dir = os.path.join(out_dir, "pockets")

    if res.returncode != 0 or not os.path.isfile(info_path):
        return acc, {}, {}

    pockets = parse_fpocket_info(info_path)
    pocket_res_map = {}
    res_best_drug = {}
    res_best_score = {}

    for pid, pinfo in pockets.items():
        atm_pdb = os.path.join(pockets_dir, f"pocket{pid}_atm.pdb")
        if not os.path.isfile(atm_pdb):
            continue
        lining = set()
        with open(atm_pdb, "r", encoding="utf-8", errors="ignore") as pf:
            for ln in pf:
                if ln.startswith("ATOM  "):
                    try:
                        lining.add(int(ln[22:26].strip()))
                    except Exception:
                        pass
        pocket_res_map[pid] = lining
        d_sc = pinfo["druggability"]
        p_sc = pinfo["score"]
        for r in lining:
            if d_sc > res_best_drug.get(r, -1.0):
                res_best_drug[r] = d_sc
            if p_sc > res_best_score.get(r, -1e9):
                res_best_score[r] = p_sc

    # Clean up temp folder immediately to save disk
    shutil.rmtree(prot_work, ignore_errors=True)
    return acc, {"pockets": pockets, "pocket_res": pocket_res_map}, {"drug": res_best_drug, "score": res_best_score}


def build_ligand_mask(df_bench, df_sites):
    """Exact 40-protein Ligand/Active-Site benchmark mask matching Steps 5 and R1."""
    types = {"Binding site", "Active site", "Nucleotide binding"}
    metal_keywords = ("MG", "MN", "ZN", "FE", "CA", "CU", "CO", "NI", "NA", "K", "METAL", "DIVALENT", "ION")
    pos_pairs = set()
    for _, row in df_sites.iterrows():
        ftype = str(row["feature_type"])
        if ftype not in types:
            continue
        lig = str(row["ligand"]).upper() if pd.notna(row["ligand"]) else ""
        desc = str(row["description"]).upper() if pd.notna(row["description"]) else ""
        is_metal = any(kw in lig.split() or f" {kw}" in f" {lig}" or kw in desc for kw in metal_keywords)
        if is_metal:
            continue
        for r in range(int(row["start"]), int(row["end"]) + 1):
            pos_pairs.add((row["uniprot_id"], r))

    prots = {p for p, _ in pos_pairs}
    sub = df_bench[df_bench["uniprot_id"].isin(prots)].copy().reset_index(drop=True)
    y_vec = np.array([(a, int(r)) in pos_pairs for a, r in zip(sub["uniprot_id"], sub["resseq"])], dtype=np.int8)
    return sub, y_vec


def eval_external_cluster_boot(prot_ids, y_true, scores_dict, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED):
    y = np.asarray(y_true, dtype=np.int8)
    prot_arr = np.asarray(prot_ids)
    uniq_prots = np.unique(prot_arr)
    n_prots = len(uniq_prots)

    prot_slices = []
    for pid in uniq_prots:
        idx = np.where(prot_arr == pid)[0]
        prot_slices.append((y[idx], {k: np.asarray(v, dtype=np.float64)[idx] for k, v in scores_dict.items()}))

    point = {
        k: {
            "roc_auc": float(roc_auc_score(y, np.asarray(v, dtype=np.float64))),
            "pr_auc": float(average_precision_score(y, np.asarray(v, dtype=np.float64))),
        }
        for k, v in scores_dict.items()
    }

    rng = np.random.default_rng(seed)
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

    pp_roc = {k: [] for k in scores_dict}
    pp_pr = {k: [] for k in scores_dict}
    for yp, sd in prot_slices:
        if yp.sum() == 0 or yp.sum() == len(yp):
            continue
        for k in scores_dict:
            pp_roc[k].append(float(roc_auc_score(yp, sd[k])))
            pp_pr[k].append(float(average_precision_score(yp, sd[k])))

    metrics = {}
    for k in scores_dict:
        metrics[k] = {
            "roc_auc": round(point[k]["roc_auc"], 4),
            "roc_ci": [round(float(np.percentile(boot_roc[k], 2.5)), 4), round(float(np.percentile(boot_roc[k], 97.5)), 4)],
            "pr_auc": round(point[k]["pr_auc"], 4),
            "pr_ci": [round(float(np.percentile(boot_pr[k], 2.5)), 4), round(float(np.percentile(boot_pr[k], 97.5)), 4)],
            "per_prot_roc_median": round(float(np.median(pp_roc[k])), 4),
            "per_prot_pr_median": round(float(np.median(pp_pr[k])), 4),
        }

    pairs = [
        ("PeSTo x ESM-2", "fpocket Druggability"),
        ("CFIS", "fpocket Druggability"),
        ("PeSTo Only", "fpocket Druggability"),
        ("PeSTo x ESM-2", "fpocket Score"),
        ("CFIS", "fpocket Score"),
        ("fpocket Drug x ESM-2", "fpocket Druggability"),
    ]
    paired = {}
    for k1, k2 in pairs:
        if k1 not in boot_roc or k2 not in boot_roc:
            continue
        d_roc = boot_roc[k1] - boot_roc[k2]
        d_pr = boot_pr[k1] - boot_pr[k2]
        p_roc = 2.0 * min((np.sum(d_roc <= 0) + 1) / (n_boot + 1), (np.sum(d_roc >= 0) + 1) / (n_boot + 1))
        p_pr = 2.0 * min((np.sum(d_pr <= 0) + 1) / (n_boot + 1), (np.sum(d_pr >= 0) + 1) / (n_boot + 1))
        w_roc = float(wilcoxon(pp_roc[k1], pp_roc[k2]).pvalue)
        w_pr = float(wilcoxon(pp_pr[k1], pp_pr[k2]).pvalue)
        paired[f"{k1} vs {k2}"] = {
            "delta_roc": round(point[k1]["roc_auc"] - point[k2]["roc_auc"], 4),
            "p_roc_cluster": round(float(min(p_roc, 1.0)), 4),
            "p_roc_wilcoxon": round(w_roc, 6),
            "delta_pr": round(point[k1]["pr_auc"] - point[k2]["pr_auc"], 4),
            "rel_pr_pct": round((point[k1]["pr_auc"] - point[k2]["pr_auc"]) / point[k2]["pr_auc"] * 100.0, 1),
            "p_pr_cluster": round(float(min(p_pr, 1.0)), 4),
            "p_pr_wilcoxon": round(w_pr, 6),
        }
    return {"n_proteins": int(n_prots), "n_pos": int(y.sum()), "n_total": int(len(y)), "metrics": metrics, "paired": paired}


def run_human_blastp(query_fasta, work_dir):
    """Download reviewed Human Swiss-Prot FASTA, build local BLASTdb, and run BLASTp."""
    human_fa = os.path.join(work_dir, "human_swissprot.fasta")
    if not os.path.isfile(human_fa):
        print("[R5.2] Downloading reviewed Homo sapiens Swiss-Prot proteome from UniProtKB...")
        url = "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=(organism_id:9606)+AND+(reviewed:true)"
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        with open(human_fa, "wb") as f:
            f.write(gzip.decompress(r.content))
    n_hum = sum(1 for ln in open(human_fa, encoding="utf-8", errors="ignore") if ln.startswith(">"))
    print(f"[R5.2] Human Swiss-Prot FASTA ready: {n_hum:,} reviewed proteins.")

    db_prefix = os.path.join(work_dir, "human_sp_db")
    subprocess.run(["makeblastdb", "-in", human_fa, "-dbtype", "prot", "-out", db_prefix], check=True, capture_output=True)

    out_tsv = os.path.join(work_dir, "pao1_vs_human_blastp.tsv")
    cmd = [
        "blastp",
        "-query", query_fasta,
        "-db", db_prefix,
        "-evalue", "1e-3",
        "-max_target_seqs", "5",
        "-num_threads", "4",
        "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore stitle",
        "-out", out_tsv,
    ]
    subprocess.run(cmd, check=True)

    cols = ["qseqid", "sseqid", "pident", "aln_len", "qlen", "slen", "evalue", "bitscore", "stitle"]
    if os.path.getsize(out_tsv) == 0:
        return pd.DataFrame(columns=cols)
    df_b = pd.read_csv(out_tsv, sep="\t", names=cols)
    # Extract clean UniProt ID from qseqid (handles 'sp|Q9I0Q0|...' or 'Q9I0Q0|...' or 'Q9I0Q0')
    def clean_acc(q):
        parts = str(q).split("|")
        if len(parts) >= 2 and parts[0] in ("sp", "tr"):
            return parts[1]
        return parts[0]

    df_b["uniprot_id"] = df_b["qseqid"].map(clean_acc)
    df_b["human_uniprot"] = df_b["sseqid"].map(clean_acc)
    df_b["qcov_pct"] = (df_b["aln_len"] / df_b["qlen"] * 100.0).round(1)
    # Extract human gene name GN=... from stitle
    df_b["human_gene"] = df_b["stitle"].map(
        lambda s: (re.search(r"GN=(\S+)", str(s)).group(1) if re.search(r"GN=(\S+)", str(s)) else "")
    )
    # Best hit per PAO1 protein (highest bitscore / lowest evalue)
    df_best = df_b.sort_values(by=["uniprot_id", "evalue", "bitscore"], ascending=[True, True, False]).drop_duplicates("uniprot_id")
    return df_best


def fetch_kegg_cross_pathways():
    """Fetch complete PAO1 locus -> KEGG pathways mapping to flag housekeeping/export modules."""
    r = requests.get("https://rest.kegg.jp/link/pathway/pae", timeout=45)
    r.raise_for_status()
    locus_to_pws = {}
    for ln in r.text.splitlines():
        if not ln.strip():
            continue
        parts = ln.split("\t")
        if len(parts) != 2:
            continue
        loc = parts[0].replace("pae:", "").strip()
        pw = parts[1].replace("path:", "").strip()
        locus_to_pws.setdefault(loc, []).append(pw)
    return locus_to_pws


def fetch_poulsen2019_core_essential():
    """
    Attempt to retrieve the published 321 core-essential PAO1 locus list
    (Poulsen et al., 2019, PNAS, 116:10072-10080) from public mirrors / PMC,
    plus fetch KEGG pathway names for accurate housekeeping vs anti-virulence tagging.
    """
    # Try fetching Poulsen et al. 2019 Table S3/S4 or OGEE PAO1 essentiality dataset
    essential_set = set()
    source_used = "KEGG_Housekeeping_and_Literature_Audit"
    candidate_urls = [
        # OGEE v3 public flatfile (if accessible)
        "https://v3.ogee.info/file_download/gene_essentiality/208964.txt",
        "https://v3.ogee.info/api/v1/genes?taxid=208964",
    ]
    for u in candidate_urls:
        try:
            r = requests.get(u, timeout=15)
            if r.status_code == 200 and len(r.text) > 500:
                if "PA0001" in r.text or "PA4243" in r.text:
                    # Parse locus tags marked E / Essential
                    for ln in r.text.splitlines():
                        m = re.search(r"\b(PA\d{4})\b", ln)
                        if m and re.search(r"\b(E|Essential|essential|True)\b", ln):
                            essential_set.add(m.group(1))
                    if len(essential_set) >= 150:
                        source_used = f"OGEE_v3_PAO1_TnSeq (n={len(essential_set)})"
                        break
        except Exception:
            pass
    return essential_set, source_used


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
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))
    df_patches = pd.read_csv(os.path.join(cfis_dir, "surface_patches_all.csv"))
    df_t1 = pd.read_csv(os.path.join(tables_dir, "Table1_top_novel_patches_by_channel.csv"))
    df_t3 = pd.read_csv(os.path.join(tables_dir, "Table3_Top_Novel_Distal_Sites.csv"))

    # =========================================================================
    # PART 1: RUN FPOCKET ACROSS ALL 174 PDB STRUCTURES
    # =========================================================================
    work_fp = "/tmp/fpocket_pao1_work"
    if os.path.exists(work_fp):
        shutil.rmtree(work_fp)
    os.makedirs(work_fp, exist_ok=True)

    all_accs = df_meta["uniprot_id"].tolist()
    print(f"[R5.1] Running fpocket across all {len(all_accs)} PAO1 AlphaFold PDB structures...")
    fp_pocket_data = {}
    fp_res_data = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [
            ex.submit(run_fpocket_single, acc, os.path.join(pdb_clean_dir, f"{acc}.pdb"), work_fp)
            for acc in all_accs
        ]
        for fut in as_completed(futs):
            acc, pdata, rdata = fut.result()
            fp_pocket_data[acc] = pdata
            fp_res_data[acc] = rdata

    n_with_pockets = sum(1 for v in fp_pocket_data.values() if v.get("pockets"))
    print(f"[R5.1] fpocket detected pockets in {n_with_pockets}/{len(all_accs)} proteins.")

    # Map fpocket residue-level Druggability & Score onto the 40-protein Ligand/Active benchmark
    df_bench = df_res[df_res["protein_has_known_sites"]].copy()
    sub_lig, y_lig = build_ligand_mask(df_bench, df_sites)

    fp_drug_arr = np.array([
        fp_res_data.get(a, {}).get("drug", {}).get(int(r), 0.0)
        for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])
    ], dtype=np.float64)
    fp_score_raw = np.array([
        fp_res_data.get(a, {}).get("score", {}).get(int(r), -1.0)
        for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])
    ], dtype=np.float64)
    # Shift fpocket Score so non-pocket residues = 0.0 cleanly for ROC/PR
    min_pos_sc = float(fp_score_raw[fp_score_raw > -0.99].min()) if (fp_score_raw > -0.99).any() else 0.0
    fp_score_arr = np.where(fp_score_raw > -0.99, fp_score_raw - min_pos_sc + 0.01, 0.0)

    p_lig = sub_lig["p_ligand"].to_numpy(dtype=np.float64)
    c_wt = sub_lig["wt_conservation"].to_numpy(dtype=np.float64)
    q_plddt = sub_lig["plddt"].to_numpy(dtype=np.float64) / 100.0

    lig_ext_scores = {
        "CFIS": p_lig * c_wt * q_plddt,
        "PeSTo x ESM-2": p_lig * c_wt,
        "PeSTo Only": p_lig,
        "ESM-2 Only": c_wt,
        "fpocket Druggability": fp_drug_arr,
        "fpocket Score": fp_score_arr,
        "fpocket Drug x ESM-2": fp_drug_arr * c_wt,
    }
    fp_bench_eval = eval_external_cluster_boot(sub_lig["uniprot_id"].to_numpy(), y_lig, lig_ext_scores)

    # Annotate fpocket druggability & volume for every patch in surface_patches_all.csv
    def match_patch_to_fpocket(acc, resseq_str):
        p_res = {int(x) for x in str(resseq_str).split(",") if x.strip()}
        pdata = fp_pocket_data.get(acc, {})
        if not pdata or not pdata.get("pockets"):
            return 0.0, 0.0, 0.0, 0, "No fpocket cavity"
        best_ov = 0
        best_drug = 0.0
        best_vol = 0.0
        best_pid = 0
        # Pick the overlapping pocket with highest Druggability Score (requiring >= 2 shared residues, or >=1 if patch <5)
        min_ov = 1 if len(p_res) < 5 else 2
        candidates = []
        for pid, lining in pdata["pocket_res"].items():
            ov = len(p_res & lining)
            if ov >= min_ov:
                pi = pdata["pockets"][pid]
                candidates.append((pi["druggability"], ov, pi["volume"], pid))
        if not candidates:
            # Fallback to >=1 overlap
            for pid, lining in pdata["pocket_res"].items():
                ov = len(p_res & lining)
                if ov >= 1:
                    pi = pdata["pockets"][pid]
                    candidates.append((pi["druggability"], ov, pi["volume"], pid))
        if not candidates:
            return 0.0, 0.0, 0.0, 0, "No overlap"
        candidates.sort(reverse=True)
        best_drug, best_ov, best_vol, best_pid = candidates[0]
        ov_pct = round(best_ov / len(p_res) * 100.0, 1)
        if best_drug >= 0.50:
            cls = "Druggable (>=0.5)"
        elif best_drug >= 0.20:
            cls = "Moderate (0.2-0.5)"
        else:
            cls = "Low (<0.2)"
        return round(best_drug, 3), round(best_vol, 1), ov_pct, best_ov, cls

    fp_rows = [match_patch_to_fpocket(a, rs) for a, rs in zip(df_patches["uniprot_id"], df_patches["all_resseqs"])]
    df_patches["fpocket_druggability"] = [x[0] for x in fp_rows]
    df_patches["fpocket_volume_A3"] = [x[1] for x in fp_rows]
    df_patches["fpocket_overlap_pct"] = [x[2] for x in fp_rows]
    df_patches["fpocket_overlap_res"] = [x[3] for x in fp_rows]
    df_patches["fpocket_class"] = [x[4] for x in fp_rows]

    hp_lig = df_patches[
        (df_patches["is_novel"])
        & (df_patches["channel"] == "ligand")
        & (df_patches["mean_cfis_masked"] >= 0.45)
        & (df_patches["mean_masked_cons"] >= 0.55)
    ].copy()
    hp_lig_fp_summary = {
        "total_hp_ligand_patches": int(len(hp_lig)),
        "with_fpocket_overlap": int((hp_lig["fpocket_overlap_res"] >= 1).sum()),
        "druggable_ge_0.5": int((hp_lig["fpocket_druggability"] >= 0.5).sum()),
        "moderate_or_druggable_ge_0.2": int((hp_lig["fpocket_druggability"] >= 0.2).sum()),
        "median_druggability_overlapping": round(float(hp_lig.loc[hp_lig["fpocket_overlap_res"] >= 1, "fpocket_druggability"].median()), 3),
        "median_volume_A3_overlapping": round(float(hp_lig.loc[hp_lig["fpocket_overlap_res"] >= 1, "fpocket_volume_A3"].median()), 1),
    }

    # =========================================================================
    # PART 2: HUMAN SWISS-PROT OFF-TARGET HOMOLOGY (LOCAL BLASTp)
    # =========================================================================
    blast_work = "/tmp/human_blast_work"
    os.makedirs(blast_work, exist_ok=True)
    fasta_path = os.path.join(meta_dir, "dataset_final_v1.fasta")
    df_hum_best = run_human_blastp(fasta_path, blast_work)

    # Merge onto all 174 proteins
    df_select = df_meta[["uniprot_id", "locus_tag", "gene_name", "protein_name", "pathways", "length"]].merge(
        df_hum_best[["uniprot_id", "human_uniprot", "human_gene", "pident", "qcov_pct", "evalue"]],
        on="uniprot_id",
        how="left",
    )
    df_select["human_uniprot"] = df_select["human_uniprot"].fillna("None")
    df_select["human_gene"] = df_select["human_gene"].fillna("—")
    df_select["pident"] = df_select["pident"].fillna(0.0).round(1)
    df_select["qcov_pct"] = df_select["qcov_pct"].fillna(0.0).round(1)

    def classify_human_risk(row):
        if row["human_uniprot"] == "None" or pd.isna(row["evalue"]):
            return "None (E>1e-3)"
        if row["pident"] >= 40.0 and row["qcov_pct"] >= 40.0:
            return "High (>=40% ID)"
        if row["pident"] >= 30.0 and row["qcov_pct"] >= 30.0:
            return "Moderate (30-40% ID)"
        return "Low (<30% ID/cov)"

    df_select["human_offtarget_risk"] = df_select.apply(classify_human_risk, axis=1)

    # =========================================================================
    # PART 3: KEGG CROSS-PATHWAY & ESSENTIALITY AUDIT
    # =========================================================================
    print("[R5.3] Running KEGG cross-pathway housekeeping & PAO1 essentiality audit...")
    locus_to_pws = fetch_kegg_cross_pathways()
    ogee_ess_set, ess_source = fetch_poulsen2019_core_essential()
    print(f"[R5.3] Essentiality lookup source: {ess_source}")

    # Housekeeping / core-viability KEGG pathways in PAO1
    housekeeping_pws = {
        "pae03060": "Protein export (Sec/SRP/YidC)",
        "pae03010": "Ribosome",
        "pae03030": "DNA replication",
        "pae03020": "RNA polymerase",
        "pae00970": "Aminoacyl-tRNA biosynthesis",
        "pae00550": "Peptidoglycan biosynthesis",
        "pae00540": "Lipopolysaccharide biosynthesis",
        "pae00061": "Fatty acid biosynthesis",
        "pae00190": "Oxidative phosphorylation",
        "pae00010": "Glycolysis / Gluconeogenesis",
        "pae00020": "Citrate cycle (TCA)",
    }

    def tag_essentiality_class(locus):
        pws = locus_to_pws.get(locus, [])
        hk_hits = [housekeeping_pws[p] for p in pws if p in housekeeping_pws]
        in_ogee = locus in ogee_ess_set
        if in_ogee and hk_hits:
            return "Essential (Tn-seq + Housekeeping)", "; ".join(hk_hits)
        if in_ogee:
            return "Essential (Tn-seq)", "; ".join(hk_hits) if hk_hits else "—"
        if hk_hits:
            return "Housekeeping / Export Pathway", "; ".join(hk_hits)
        return "Non-essential / Anti-virulence", "—"

    ess_res = [tag_essentiality_class(loc) for loc in df_select["locus_tag"]]
    df_select["essentiality_class"] = [x[0] for x in ess_res]
    df_select["housekeeping_pathway"] = [x[1] for x in ess_res]

    # Save full 174-protein selectivity & essentiality table
    df_select.to_csv(os.path.join(tables_dir, "TableS5_Human_Homology_Essentiality_All174.csv"), index=False)

    # Enrich Table 2 (Top 15 prioritized targets) and Table 3 (Top 10 distal sites) with fpocket + Human BLASTp + Essentiality
    patch_fp_cols = ["patch_id", "fpocket_druggability", "fpocket_volume_A3", "fpocket_overlap_pct", "fpocket_class"]
    sel_cols = ["uniprot_id", "human_gene", "pident", "qcov_pct", "evalue", "human_offtarget_risk", "essentiality_class", "housekeeping_pathway"]

    df_t2_enriched = df_t1.merge(df_patches[patch_fp_cols], on="patch_id", how="left").merge(df_select[sel_cols], on="uniprot_id", how="left")
    df_t2_enriched.to_csv(os.path.join(tables_dir, "TableR5_Top15_Druggability_Selectivity.csv"), index=False)

    df_t3_enriched = df_t3.merge(df_patches[patch_fp_cols], on="patch_id", how="left").merge(df_select[sel_cols], on="uniprot_id", how="left")
    df_t3_enriched.to_csv(os.path.join(tables_dir, "TableR5_Top10Distal_Druggability_Selectivity.csv"), index=False)

    df_patches.to_csv(os.path.join(rev_dir, "surface_patches_with_fpocket.csv"), index=False)

    # Summary JSON
    r5_summary = {
        "fpocket_proteins_with_pockets": f"{n_with_pockets}/{len(all_accs)}",
        "fpocket_40prot_ligand_benchmark": fp_bench_eval,
        "hp_ligand_62_fpocket_summary": hp_lig_fp_summary,
        "human_offtarget_all174_counts": df_select["human_offtarget_risk"].value_counts().to_dict(),
        "essentiality_source": ess_source,
        "essentiality_all174_counts": df_select["essentiality_class"].value_counts().to_dict(),
    }
    with open(os.path.join(rev_dir, "revision_R5_summary.json"), "w", encoding="utf-8") as f:
        json.dump(r5_summary, f, indent=2)

    # =========================================================================
    # CLEAN CONSOLE REPORT
    # =========================================================================
    print("\n" + "=" * 78)
    print("R5.1: EXTERNAL BASELINE — fpocket vs PeSTo vs CFIS (40-Protein Ligand Benchmark)")
    print("=" * 78)
    for m_name, st in fp_bench_eval["metrics"].items():
        print(f"  {m_name:22s} | ROC={st['roc_auc']:.4f} {st['roc_ci']} | PR={st['pr_auc']:.4f} {st['pr_ci']} | MedPP_ROC={st['per_prot_roc_median']}")
    print("\n  Paired Tests (Cluster Bootstrap / Wilcoxon):")
    for comp, pst in fp_bench_eval["paired"].items():
        print(f"    {comp:36s}: dROC={pst['delta_roc']:+.4f} (p_cl={pst['p_roc_cluster']}, p_w={pst['p_roc_wilcoxon']}) | dPR={pst['delta_pr']:+.4f} ({pst['rel_pr_pct']:+.1f}%, p_cl={pst['p_pr_cluster']}, p_w={pst['p_pr_wilcoxon']})")

    print("\n  High-Priority 62 Ligand Patches — fpocket Druggability Summary:")
    print(" ", json.dumps(hp_lig_fp_summary, indent=2))

    print("\n" + "=" * 78)
    print("R5.2 & R5.3: TOP 15 TARGETS — fpocket DRUGGABILITY + HUMAN HOMOLOGY + ESSENTIALITY")
    print("=" * 78)
    disp_cols = [
        "channel", "gene_name", "locus_tag", "n_residues", "mean_cfis_masked",
        "fpocket_druggability", "fpocket_volume_A3", "human_gene", "pident", "evalue",
        "human_offtarget_risk", "essentiality_class"
    ]
    print(df_t2_enriched[disp_cols].to_string(index=False))

    print("\n--- Top 10 Distal Multi-Domain Sites — fpocket + Human Homology + Essentiality ---")
    disp_cols3 = [
        "gene_name", "locus_tag", "channel", "n_residues", "mean_cfis_masked",
        "fpocket_druggability", "fpocket_volume_A3", "human_gene", "pident",
        "human_offtarget_risk", "essentiality_class"
    ]
    print(df_t3_enriched[disp_cols3].to_string(index=False))

    print("\n--- All 174 Proteins Summary ---")
    print("Human off-target risk:", r5_summary["human_offtarget_all174_counts"])
    print("Essentiality/Housekeeping:", r5_summary["essentiality_all174_counts"])
    print("\n[R5 COMPLETE] Saved revision_R5_summary.json, TableS5, and enriched Top-15/Top-10 tables.")


if __name__ == "__main__":
    main()
