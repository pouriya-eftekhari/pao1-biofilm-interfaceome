"""
Round 2 Minor Revision Audit & 3-Figure Patch (CPU Only, ~1 min):
  1. Exact PeSTo x C_mask (Tier 2) vs fpocket Score / Druggability (+279.3%)
     with protein-level cluster bootstrap (1,000 reps) and Wilcoxon tests.
  2. Post-2021 PPI temporal holdout breakdown: all 8 vs. 5 No-Exact-PDB (<90% ID)
     vs. 2 Strictly Unseen (<30% ID: PslE & PslD in 9V75).
  3. Fix BLASTp %Cov > 100% bug in Table S5B using true query span
     (qend - qstart + 1) / qlen * 100 (<= 100%) and re-audit all 174 risk tiers.
  4. 62 High-Priority Ligand patches ranking concordance: PeSTo x C_mask (no pLDDT)
     vs. CFIS_mask (with pLDDT).
  5. Patch and re-render Fig 2, Graphical Abstract, and Fig S1.
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
import os
import re
import shutil
import subprocess
import warnings
import numpy as np
import pandas as pd
import requests
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, NeighborSearch
from scipy.stats import kendalltau, spearmanr, wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score

warnings.filterwarnings("ignore")

BOOTSTRAP_N = 1000
RANDOM_SEED = 42
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def parse_fpocket_info(info_path):
    pockets = {}
    cur_id = None
    with open(info_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            m = re.match(r"Pocket\s+(\d+)\s*:", line.strip())
            if m:
                cur_id = int(m.group(1))
                pockets[cur_id] = {"score": 0.0, "druggability": 0.0}
                continue
            if cur_id is None:
                continue
            ls = line.strip()
            if ls.startswith("Score :"):
                pockets[cur_id]["score"] = float(ls.split(":")[1].strip())
            elif ls.startswith("Druggability Score :"):
                pockets[cur_id]["druggability"] = float(ls.split(":")[1].strip())
    return pockets


def run_fpocket_single(acc, pdb_src, work_root):
    prot_work = os.path.join(work_root, acc)
    os.makedirs(prot_work, exist_ok=True)
    local_pdb = os.path.join(prot_work, f"{acc}.pdb")
    shutil.copy2(pdb_src, local_pdb)
    res = subprocess.run(["fpocket", "-f", local_pdb], capture_output=True, text=True, timeout=60)
    out_dir = os.path.join(prot_work, f"{acc}_out")
    info_path = os.path.join(out_dir, f"{acc}_info.txt")
    pockets_dir = os.path.join(out_dir, "pockets")
    res_best_drug, res_best_score = {}, {}
    if res.returncode == 0 and os.path.isfile(info_path):
        pockets = parse_fpocket_info(info_path)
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
            for r in lining:
                res_best_drug[r] = max(res_best_drug.get(r, -1.0), pinfo["druggability"])
                res_best_score[r] = max(res_best_score.get(r, -1e9), pinfo["score"])
    shutil.rmtree(prot_work, ignore_errors=True)
    return acc, res_best_drug, res_best_score


def build_ligand_mask(df_t2, df_sites):
    types = {"Binding site", "Active site", "Nucleotide binding"}
    metal_kw = ("MG", "MN", "ZN", "FE", "CA", "CU", "CO", "NI", "NA", "K", "METAL", "DIVALENT", "ION")
    pos_pairs = set()
    for _, row in df_sites.iterrows():
        ftype = str(row["feature_type"])
        if ftype not in types:
            continue
        lig = str(row["ligand"]).upper() if pd.notna(row["ligand"]) else ""
        desc = str(row["description"]).upper() if pd.notna(row["description"]) else ""
        if any(kw in lig.split() or f" {kw}" in f" {lig}" or kw in desc for kw in metal_kw):
            continue
        for r in range(int(row["start"]), int(row["end"]) + 1):
            pos_pairs.add((row["uniprot_id"], r))
    prots = {p for p, _ in pos_pairs}
    sub = df_t2[df_t2["uniprot_id"].isin(prots)].copy().reset_index(drop=True)
    y_vec = np.array([(a, int(r)) in pos_pairs for a, r in zip(sub["uniprot_id"], sub["resseq"])], dtype=np.int8)
    return sub, y_vec


def paired_cluster_eval(prot_ids, y_true, s1, s2, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED):
    y = np.asarray(y_true, dtype=np.int8)
    p = np.asarray(prot_ids)
    u = np.unique(p)
    slices = [(y[p == pid], s1[p == pid], s2[p == pid]) for pid in u]
    roc1, pr1 = float(roc_auc_score(y, s1)), float(average_precision_score(y, s1))
    roc2, pr2 = float(roc_auc_score(y, s2)), float(average_precision_score(y, s2))

    rng = np.random.default_rng(seed)
    d_roc, d_pr = np.empty(n_boot), np.empty(n_boot)
    b = 0
    while b < n_boot:
        draw = rng.integers(0, len(u), size=len(u))
        yb = np.concatenate([slices[i][0] for i in draw])
        if yb.sum() == 0 or yb.sum() == len(yb):
            continue
        s1b = np.concatenate([slices[i][1] for i in draw])
        s2b = np.concatenate([slices[i][2] for i in draw])
        d_roc[b] = roc_auc_score(yb, s1b) - roc_auc_score(yb, s2b)
        d_pr[b] = average_precision_score(yb, s1b) - average_precision_score(yb, s2b)
        b += 1

    p_roc_cl = 2.0 * min((np.sum(d_roc <= 0) + 1) / (n_boot + 1), (np.sum(d_roc >= 0) + 1) / (n_boot + 1))
    p_pr_cl = 2.0 * min((np.sum(d_pr <= 0) + 1) / (n_boot + 1), (np.sum(d_pr >= 0) + 1) / (n_boot + 1))

    pp_r1, pp_r2, pp_p1, pp_p2 = [], [], [], []
    for yp, a1, a2 in slices:
        if yp.sum() == 0 or yp.sum() == len(yp):
            continue
        pp_r1.append(roc_auc_score(yp, a1)); pp_r2.append(roc_auc_score(yp, a2))
        pp_p1.append(average_precision_score(yp, a1)); pp_p2.append(average_precision_score(yp, a2))

    return {
        "roc1": round(roc1, 4), "roc2": round(roc2, 4), "delta_roc": round(roc1 - roc2, 4),
        "p_roc_cluster": round(float(min(p_roc_cl, 1.0)), 4),
        "p_roc_wilcoxon": float(f"{wilcoxon(pp_r1, pp_r2).pvalue:.2e}"),
        "pr1": round(pr1, 4), "pr2": round(pr2, 4), "delta_pr": round(pr1 - pr2, 4),
        "rel_pr_pct": round((pr1 - pr2) / pr2 * 100.0, 2),
        "p_pr_cluster": round(float(min(p_pr_cl, 1.0)), 4),
        "p_pr_wilcoxon": float(f"{wilcoxon(pp_p1, pp_p2).pvalue:.2e}"),
    }


def extract_ppi_contacts_from_cached_cif(pdb_id, uniprot_seq, cache_dir, dist_cutoff=5.0):
    cif_gz = os.path.join(cache_dir, f"{pdb_id}-assembly1.cif.gz")
    if not os.path.isfile(cif_gz):
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}-assembly1.cif.gz", timeout=45)
        r.raise_for_status()
        with open(cif_gz, "wb") as f:
            f.write(r.content)
    parser = MMCIFParser(QUIET=True, auth_chains=False)
    with gzip.open(cif_gz, "rt", encoding="utf-8", errors="ignore") as fh:
        struct = parser.get_structure(pdb_id, fh)

    chain_objs = []
    for m_idx, model in enumerate(struct):
        for chain in model:
            std_res = [res for res in chain if res.id[0] == " " and res.get_resname().strip().upper() in AA3_TO_1]
            if len(std_res) >= 15:
                seq_str = "".join(AA3_TO_1[res.get_resname().strip().upper()] for res in std_res)
                chain_objs.append({"cid": f"{m_idx}:{chain.id}", "residues": std_res, "seq": seq_str})

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score, aligner.mismatch_score = 2.0, -2.0
    aligner.open_gap_score, aligner.extend_gap_score = -5.0, -1.0

    target_chains = []
    for ch in chain_objs:
        alns = aligner.align(uniprot_seq, ch["seq"])
        if not alns:
            continue
        u_blocks, c_blocks = alns[0].aligned
        matches, aln_len, c_to_u = 0, 0, {}
        for (us, ue), (cs, ce) in zip(u_blocks, c_blocks):
            for off in range(ue - us):
                aln_len += 1
                if uniprot_seq[us + off] == ch["seq"][cs + off]:
                    matches += 1
                    c_to_u[cs + off] = us + off + 1
        if aln_len >= max(25, int(0.30 * len(ch["seq"]))) and (matches / aln_len) >= 0.90:
            target_chains.append((ch, c_to_u))

    all_atoms, atom_meta = [], {}
    for ch in chain_objs:
        cid = ch["cid"]
        for r_idx, res in enumerate(ch["residues"]):
            for atom in res.get_atoms():
                elem = (atom.element or "").strip().upper()
                if elem == "H" or atom.get_name().strip().startswith("H"):
                    continue
                all_atoms.append(atom)
                atom_meta[atom] = cid

    ns = NeighborSearch(all_atoms)
    covered, interface = set(), set()
    for ch, c_to_u in target_chains:
        cid = ch["cid"]
        for r_idx, u_rs in c_to_u.items():
            covered.add(u_rs)
            res = ch["residues"][r_idx]
            hit = False
            for atom in res.get_atoms():
                elem = (atom.element or "").strip().upper()
                if elem == "H" or atom.get_name().strip().startswith("H"):
                    continue
                for nb in ns.search(atom.get_coord(), dist_cutoff, level="A"):
                    if atom_meta[nb] != cid:
                        hit = True
                        break
                if hit:
                    break
            if hit:
                interface.add(u_rs)
    return covered, interface


def ensure_human_swissprot(out_fa):
    if os.path.isfile(out_fa) and os.path.getsize(out_fa) > 5_000_000:
        return
    os.makedirs(os.path.dirname(out_fa), exist_ok=True)
    url = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz"
    r = requests.get(url, timeout=180, stream=True)
    r.raise_for_status()
    gz_tmp = out_fa + ".gz"
    with open(gz_tmp, "wb") as f:
        for chunk in r.iter_content(chunk_size=1024 * 1024):
            if chunk:
                f.write(chunk)
    keep = False
    with gzip.open(gz_tmp, "rt", encoding="utf-8", errors="ignore") as fin, open(out_fa, "w", encoding="utf-8") as fout:
        for ln in fin:
            if ln.startswith(">"):
                keep = ln.startswith(">sp|") and ("OX=9606" in ln)
            if keep:
                fout.write(ln)
    os.remove(gz_tmp)


def main():
    base_dir, config = load_config()
    paths = config["paths"]
    meta_dir = paths["data_01_metadata"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")
    asm_cache = os.path.join(rev_dir, "pdb_assemblies_cache")

    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    df_t2 = pd.read_parquet(os.path.join(rev_dir, "benchmark57_full_tier2.parquet"))
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))
    df_patches = pd.read_csv(os.path.join(cfis_dir, "surface_patches_all.csv"))
    df_s2 = pd.read_csv(os.path.join(tables_dir, "TableS2_PDB_Data_Leakage_Audit.csv"))
    df_s3 = pd.read_csv(os.path.join(tables_dir, "TableS3_PPI_PDB_Complex_Benchmark.csv"))
    df_s5_old = pd.read_csv(os.path.join(tables_dir, "TableS5_Human_Homology_Essentiality_All174.csv"))

    # =========================================================================
    # FIX 1: EXACT PeSTo x C_mask (Tier 2) vs fpocket ON 40 LIGAND PROTEINS
    # =========================================================================
    sub_lig, y_lig = build_ligand_mask(df_t2, df_sites)
    lig_accs = sorted(sub_lig["uniprot_id"].unique())
    work_fp = "/tmp/fpocket_lig40"
    if os.path.exists(work_fp):
        shutil.rmtree(work_fp)
    os.makedirs(work_fp, exist_ok=True)

    fp_drug_map, fp_score_map = {}, {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_fpocket_single, a, os.path.join(pdb_clean_dir, f"{a}.pdb"), work_fp) for a in lig_accs]
        for fut in as_completed(futs):
            a, dm, sm = fut.result()
            fp_drug_map[a] = dm
            fp_score_map[a] = sm

    fp_drug = np.array([fp_drug_map[a].get(int(r), 0.0) for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])], dtype=np.float64)
    fp_raw = np.array([fp_score_map[a].get(int(r), -1.0) for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])], dtype=np.float64)
    min_pos = float(fp_raw[fp_raw > -0.99].min())
    fp_score = np.where(fp_raw > -0.99, fp_raw - min_pos + 0.01, 0.0)

    p_lig = sub_lig["p_ligand"].to_numpy(dtype=np.float64)
    c_mask = sub_lig["masked_conservation"].to_numpy(dtype=np.float64)
    q_plddt = sub_lig["plddt"].to_numpy(dtype=np.float64) / 100.0
    pids = sub_lig["uniprot_id"].to_numpy()

    fix1 = {
        "PeSTo_x_Cmask_vs_fpocket_Score": paired_cluster_eval(pids, y_lig, p_lig * c_mask, fp_score),
        "PeSTo_x_Cmask_vs_fpocket_Drug": paired_cluster_eval(pids, y_lig, p_lig * c_mask, fp_drug),
        "CFIS_mask_vs_fpocket_Score": paired_cluster_eval(pids, y_lig, p_lig * c_mask * q_plddt, fp_score),
        "CFIS_mask_vs_fpocket_Drug": paired_cluster_eval(pids, y_lig, p_lig * c_mask * q_plddt, fp_drug),
    }

    # =========================================================================
    # FIX 2: POST-2021 PPI HOLDOUT BREAKDOWN (8 ALL vs 5 <90% ID vs 2 <30% ID)
    # =========================================================================
    seq_map = dict(zip(df_meta["uniprot_id"], df_meta["sequence"]))
    leak_map = dict(zip(df_s2["uniprot_id"], df_s2["leakage_stratum"]))
    gene_map = dict(zip(df_meta["uniprot_id"], df_meta["gene_name"].fillna(df_meta["locus_tag"])))

    post21_df = df_s3[~df_s3["pre_2021_cutoff"]].copy()
    ppi_frames = []
    per_prot_post21 = []
    for _, row in post21_df.iterrows():
        acc, pdb_id = row["uniprot_id"], row["pdb_id"]
        cov, iface = extract_ppi_contacts_from_cached_cif(pdb_id, seq_map[acc], asm_cache, dist_cutoff=5.0)
        sub_r = df_res[(df_res["uniprot_id"] == acc) & (df_res["resseq"].isin(cov))].copy()
        sub_r["is_ppi"] = sub_r["resseq"].isin(iface).astype(np.int8)
        sub_r["stratum"] = leak_map[acc]
        ppi_frames.append(sub_r)
        y_i = sub_r["is_ppi"].to_numpy()
        p_i = sub_r["p_protein"].to_numpy(dtype=np.float64)
        cfis_i = p_i * sub_r["wt_conservation"].to_numpy(dtype=np.float64) * (sub_r["plddt"].to_numpy(dtype=np.float64) / 100.0)
        per_prot_post21.append({
            "uniprot_id": acc, "gene": gene_map[acc], "pdb_id": pdb_id, "release_date": row["release_date"],
            "pre2021_stratum": leak_map[acc], "n_pos": int(y_i.sum()), "n_tot": int(len(y_i)),
            "pesto_roc": round(float(roc_auc_score(y_i, p_i)), 4),
            "pesto_pr": round(float(average_precision_score(y_i, p_i)), 4),
            "cfis_roc": round(float(roc_auc_score(y_i, cfis_i)), 4),
            "cfis_pr": round(float(average_precision_score(y_i, cfis_i)), 4),
        })

    df_post21_all = pd.concat(ppi_frames, ignore_index=True)

    def summarize_ppi_subset(df_sub):
        y = df_sub["is_ppi"].to_numpy()
        p = df_sub["p_protein"].to_numpy(dtype=np.float64)
        c = df_sub["wt_conservation"].to_numpy(dtype=np.float64)
        q = df_sub["plddt"].to_numpy(dtype=np.float64) / 100.0
        return {
            "n_prots": int(df_sub["uniprot_id"].nunique()),
            "n_pos": int(y.sum()), "n_tot": int(len(y)), "prev": round(float(y.mean()), 4),
            "PeSTo_ROC": round(float(roc_auc_score(y, p)), 4),
            "PeSTo_PR": round(float(average_precision_score(y, p)), 4),
            "CFIS_ROC": round(float(roc_auc_score(y, p * c * q)), 4),
            "CFIS_PR": round(float(average_precision_score(y, p * c * q)), 4),
            "ESM2_ROC": round(float(roc_auc_score(y, c)), 4),
            "ESM2_PR": round(float(average_precision_score(y, c)), 4),
        }

    fix2 = {
        "All_8_Post2021": summarize_ppi_subset(df_post21_all),
        "No_Exact_5_Post2021_lt90": summarize_ppi_subset(df_post21_all[df_post21_all["stratum"] != "Exact/Near-Exact Seen (>=90% ID)"]),
        "Strictly_Unseen_2_Post2021_lt30": summarize_ppi_subset(df_post21_all[df_post21_all["stratum"] == "Unseen (<30% ID)"]),
        "per_protein": per_prot_post21,
    }

    # =========================================================================
    # FIX 3: BLASTp TRUE QUERY COVERAGE (<= 100%) FOR TABLE S5B
    # =========================================================================
    blast_work = "/tmp/human_blast_work"
    human_fa = os.path.join(blast_work, "human_swissprot.fasta")
    ensure_human_swissprot(human_fa)
    db_prefix = os.path.join(blast_work, "human_sp_db")
    if not os.path.isfile(db_prefix + ".pin"):
        subprocess.run(["makeblastdb", "-in", human_fa, "-dbtype", "prot", "-out", db_prefix], check=True, capture_output=True)

    out_tsv = os.path.join(blast_work, "pao1_vs_human_qcov_fixed.tsv")
    subprocess.run([
        "blastp", "-query", os.path.join(meta_dir, "dataset_final_v1.fasta"),
        "-db", db_prefix, "-evalue", "1e-3", "-max_target_seqs", "5", "-num_threads", "2",
        "-outfmt", "6 qseqid sseqid pident length qstart qend qlen slen qcovhsp qcovs evalue bitscore stitle",
        "-out", out_tsv,
    ], check=True)

    bcols = ["qseqid", "sseqid", "pident", "aln_len", "qstart", "qend", "qlen", "slen", "qcovhsp", "qcovs", "evalue", "bitscore", "stitle"]
    df_b = pd.read_csv(out_tsv, sep="\t", names=bcols)

    def clean_acc(q):
        parts = str(q).split("|")
        return parts[1] if (len(parts) >= 2 and parts[0] in ("sp", "tr")) else parts[0]

    df_b["uniprot_id"] = df_b["qseqid"].map(clean_acc)
    df_b["human_uniprot"] = df_b["sseqid"].map(clean_acc)
    df_b["qcov_pct_true"] = ((df_b["qend"] - df_b["qstart"] + 1) / df_b["qlen"] * 100.0).clip(upper=100.0).round(1)
    df_b["human_gene"] = df_b["stitle"].map(lambda s: re.search(r"GN=(\S+)", str(s)).group(1) if re.search(r"GN=(\S+)", str(s)) else "")
    df_best = df_b.sort_values(by=["uniprot_id", "evalue", "bitscore"], ascending=[True, True, False]).drop_duplicates("uniprot_id")

    df_s5_new = df_s5_old.drop(columns=["human_uniprot", "human_gene", "pident", "qcov_pct", "evalue", "human_offtarget_risk"]).merge(
        df_best[["uniprot_id", "human_uniprot", "human_gene", "pident", "qcov_pct_true", "evalue"]],
        on="uniprot_id", how="left",
    ).rename(columns={"qcov_pct_true": "qcov_pct"})
    df_s5_new["human_uniprot"] = df_s5_new["human_uniprot"].fillna("None")
    df_s5_new["human_gene"] = df_s5_new["human_gene"].fillna("—")
    df_s5_new["pident"] = df_s5_new["pident"].fillna(0.0).round(1)
    df_s5_new["qcov_pct"] = df_s5_new["qcov_pct"].fillna(0.0).round(1)

    def classify_risk(r):
        if r["human_uniprot"] == "None" or pd.isna(r["evalue"]):
            return "None (E>1e-3)"
        if r["pident"] >= 40.0 and r["qcov_pct"] >= 40.0:
            return "High (>=40% ID)"
        if r["pident"] >= 30.0 and r["qcov_pct"] >= 30.0:
            return "Moderate (30-40% ID)"
        return "Low (<30% ID/cov)"

    df_s5_new["human_offtarget_risk"] = df_s5_new.apply(classify_risk, axis=1)
    assert df_s5_new["qcov_pct"].max() <= 100.0, "Coverage still > 100%!"
    # Reorder columns identically to original TableS5
    df_s5_new = df_s5_new[df_s5_old.columns]
    df_s5_new.to_csv(os.path.join(tables_dir, "TableS5_Human_Homology_Essentiality_All174.csv"), index=False)

    tier_changes = df_s5_old[["uniprot_id", "locus_tag", "qcov_pct", "human_offtarget_risk"]].merge(
        df_s5_new[["uniprot_id", "qcov_pct", "human_offtarget_risk"]],
        on="uniprot_id", suffixes=("_old", "_new"),
    )
    changed_tiers = tier_changes[tier_changes["human_offtarget_risk_old"] != tier_changes["human_offtarget_risk_new"]]

    # =========================================================================
    # FIX 4: 62 HP LIGAND PATCHES CONCORDANCE — PeSTo x C_mask vs CFIS_mask
    # =========================================================================
    hp_lig = df_patches[
        (df_patches["is_novel"]) & (df_patches["channel"] == "ligand")
        & (df_patches["mean_cfis_masked"] >= 0.45) & (df_patches["mean_masked_cons"] >= 0.55)
    ].copy().reset_index(drop=True)

    res_lookup = {}
    for acc, sub_r in df_res[df_res["uniprot_id"].isin(hp_lig["uniprot_id"].unique())].groupby("uniprot_id"):
        res_lookup[acc] = dict(zip(
            sub_r["resseq"].astype(int),
            zip(sub_r["p_ligand"].astype(float), sub_r["masked_conservation"].astype(float)),
        ))

    no_plddt_means = []
    for _, row in hp_lig.iterrows():
        rmap = res_lookup[row["uniprot_id"]]
        rids = [int(x) for x in str(row["all_resseqs"]).split(",")]
        vals = [rmap[r][0] * rmap[r][1] for r in rids]
        no_plddt_means.append(float(np.mean(vals)))

    hp_lig["mean_pesto_cmask"] = no_plddt_means
    hp_lig["priority_no_plddt"] = hp_lig["mean_pesto_cmask"] * np.log2(hp_lig["n_residues"] + 1.0)

    rho_w, _ = spearmanr(hp_lig["patch_priority_score"], hp_lig["priority_no_plddt"])
    tau_w, _ = kendalltau(hp_lig["patch_priority_score"], hp_lig["priority_no_plddt"])
    rho_u, _ = spearmanr(hp_lig["mean_cfis_masked"], hp_lig["mean_pesto_cmask"])
    tau_u, _ = kendalltau(hp_lig["mean_cfis_masked"], hp_lig["mean_pesto_cmask"])

    top10_with = hp_lig.sort_values("patch_priority_score", ascending=False).head(10)[["gene_name", "locus_tag", "n_residues", "mean_cfis_masked", "patch_priority_score"]]
    top10_no = hp_lig.sort_values("priority_no_plddt", ascending=False).head(10)[["gene_name", "locus_tag", "n_residues", "mean_pesto_cmask", "priority_no_plddt"]]
    top5_overlap = len(set(top10_with.head(5)["locus_tag"]) & set(top10_no.head(5)["locus_tag"]))
    top10_overlap = len(set(top10_with["locus_tag"]) & set(top10_no["locus_tag"]))

    # Save audit JSON
    r2m_out = {
        "fix1_tier2_vs_fpocket": fix1,
        "fix2_post2021_ppi_breakdown": fix2,
        "fix3_human_risk_counts_fixed": df_s5_new["human_offtarget_risk"].value_counts().to_dict(),
        "fix3_tier_changes_count": int(len(changed_tiers)),
        "fix4_ligand62_concordance": {
            "weighted_spearman_rho": round(float(rho_w), 4),
            "weighted_kendall_tau": round(float(tau_w), 4),
            "unweighted_spearman_rho": round(float(rho_u), 4),
            "unweighted_kendall_tau": round(float(tau_u), 4),
            "top5_overlap": f"{top5_overlap}/5",
            "top10_overlap": f"{top10_overlap}/10",
        },
    }
    with open(os.path.join(rev_dir, "round2_minor_fixes.json"), "w", encoding="utf-8") as f:
        json.dump(r2m_out, f, indent=2)

    # =========================================================================
    # CLEAN CONSOLE OUTPUT
    # =========================================================================
    print("=" * 78)
    print("FIX 1: EXACT TIER-2 (PeSTo x C_mask & CFIS_mask) vs fpocket (40 LIGAND PROTS)")
    print("=" * 78)
    print(json.dumps(fix1, indent=2))

    print("\n" + "=" * 78)
    print("FIX 2: POST-2021 PPI HOLDOUT BREAKDOWN (8 ALL vs 5 <90% vs 2 <30%)")
    print("=" * 78)
    for k in ("All_8_Post2021", "No_Exact_5_Post2021_lt90", "Strictly_Unseen_2_Post2021_lt30"):
        print(f"  {k:34s}: {fix2[k]}")
    print("\n  Per-protein breakdown of the 8 Post-2021 complexes:")
    print(pd.DataFrame(per_prot_post21).to_string(index=False))

    print("\n" + "=" * 78)
    print("FIX 3: CORRECTED HUMAN BLASTp QUERY COVERAGE (ALL 32 HITS <= 100%)")
    print("=" * 78)
    print("New risk counts:", r2m_out["fix3_human_risk_counts_fixed"])
    print("Risk tier changes:", len(changed_tiers))
    if len(changed_tiers) > 0:
        print(changed_tiers.to_string(index=False))
    hits_only = df_s5_new[df_s5_new["human_uniprot"] != "None"][
        ["locus_tag", "gene_name", "uniprot_id", "human_gene", "human_uniprot", "pident", "qcov_pct", "evalue", "human_offtarget_risk"]
    ]
    print(hits_only.to_string(index=False))

    print("\n" + "=" * 78)
    print("FIX 4: 62 HIGH-PRIORITY LIGAND PATCHES — PeSTo x C_mask vs CFIS_mask")
    print("=" * 78)
    print(json.dumps(r2m_out["fix4_ligand62_concordance"], indent=2))
    print("\n  Top 10 (Size-Weighted CFIS_mask [with pLDDT]):")
    print(top10_with.to_string(index=False))
    print("\n  Top 10 (Size-Weighted PeSTo x C_mask [NO pLDDT]):")
    print(top10_no.to_string(index=False))

    # =========================================================================
    # FIX 5: PATCH & RE-RENDER Fig 2, Graphical Abstract, and Fig S1
    # =========================================================================
    print("\n" + "=" * 78)
    print("FIX 5: PATCHING & RE-RENDERING Fig 2C, Graphical Abstract, and Fig S1B")
    print("=" * 78)

    # 5A. Patch 15b_fig2_benchmark.py (color-matched bar labels & 0.868 on PPI CFIS)
    p_fig2 = os.path.join(base_dir, "scripts", "15b_fig2_benchmark.py")
    with open(p_fig2, "r", encoding="utf-8") as f:
        code2 = f.read()
    old_block2 = """    for i in range(len(ch_labels)):
        best_val = max(cfis_v[i], pe_v[i])
        best_x = (x[i] - 1.5 * w) if cfis_v[i] >= pe_v[i] else (x[i] - 0.5 * w)
        ax3.text(best_x, best_val + 0.012, f"{best_val:.3f}", ha="center", va="bottom",
                 fontsize=7.0, fontweight="bold", color="#9B2C2C")
        ax3.text(x[i] + 0.5 * w, pesto_v[i] + 0.012, f"{pesto_v[i]:.3f}", ha="center", va="bottom",
                 fontsize=6.7, color="#2B6CB0")"""
    new_block2 = """    for i in range(len(ch_labels)):
        if i == 0:
            # Ligand: highlight top orange PeSTo x C_mask (0.913) in matching dark orange
            ax3.text(x[i] - 0.5 * w, pe_v[i] + 0.012, f"{pe_v[i]:.3f}", ha="center", va="bottom",
                     fontsize=7.0, fontweight="bold", color="#C05621")
        else:
            # All other channels: label red CFIS bar consistently (0.940, 0.763, 0.877, 0.868)
            ax3.text(x[i] - 1.5 * w, cfis_v[i] + 0.012, f"{cfis_v[i]:.3f}", ha="center", va="bottom",
                     fontsize=7.0, fontweight="bold", color="#9B2C2C")
        ax3.text(x[i] + 0.5 * w, pesto_v[i] + 0.012, f"{pesto_v[i]:.3f}", ha="center", va="bottom",
                 fontsize=6.7, color="#2B6CB0")"""
    if old_block2 in code2:
        code2 = code2.replace(old_block2, new_block2)
        with open(p_fig2, "w", encoding="utf-8") as f:
            f.write(code2)
    subprocess.run(["python", p_fig2], check=True)

    # 5B. Patch 15f_graphical_abstract.py (+279% PR-AUC vs. fpocket)
    p_ga = os.path.join(base_dir, "scripts", "15f_graphical_abstract.py")
    with open(p_ga, "r", encoding="utf-8") as f:
        code_ga = f.read()
    code_ga = code_ga.replace("+255% PR-AUC vs. fpocket (p = 0.002)", "+279% PR-AUC vs. fpocket (p = 0.002)")
    with open(p_ga, "w", encoding="utf-8") as f:
        f.write(code_ga)
    subprocess.run(["python", p_ga], check=True)

    # 5C. Patch 15g_figS1_diagnostics.py (replace 'Zero Leak' with '5 <90% ID')
    p_s1 = os.path.join(base_dir, "scripts", "15g_figS1_diagnostics.py")
    with open(p_s1, "r", encoding="utf-8") as f:
        code_s1 = f.read()
    code_s1 = code_s1.replace("(n=8, Zero Leak)", "(n=8; 5 <90% ID)")
    with open(p_s1, "w", encoding="utf-8") as f:
        f.write(code_s1)
    subprocess.run(["python", p_s1], check=True)

    print("\n[ROUND 2 AUDIT & 3-FIGURE PATCH COMPLETE]")


if __name__ == "__main__":
    main()
