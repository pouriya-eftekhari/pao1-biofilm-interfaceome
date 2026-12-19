"""
Level-2 Comprehensive Reviewer Audit — FAST VECTORIZED VERSION (~2-4 min on Colab CPU)
Exact tie-safe vectorized cluster bootstrap (B=10,000, matches sklearn to ~1e-16)
+ unbuffered live progress + cached P2Rank reuse + parallel Foldseek queries.
"""

import gzip
import json
import os
import re
import shutil
import subprocess
import time
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
import requests
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, NeighborSearch, PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.stats import norm, wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import KFold

warnings.filterwarnings("ignore")

BOOTSTRAP_N = 10000
RANDOM_SEED = 42
P2RANK_BIN = "/content/p2rank_2.4.2/prank"

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

TIEN_MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


def log(msg):
    print(msg, flush=True)


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def pick_col(df, candidates, required=True):
    cols_lower = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand in df.columns:
            return cand
        if cand.lower() in cols_lower:
            return cols_lower[cand.lower()]
    if required:
        raise KeyError(f"None of {candidates} found in columns: {list(df.columns)}")
    return None


def bh_fdr(pvals):
    """Exact Benjamini-Hochberg FDR adjustment (handles NaNs cleanly)."""
    p = np.asarray(pvals, dtype=np.float64)
    q = np.full_like(p, np.nan)
    valid = np.isfinite(p)
    pv = p[valid]
    m = len(pv)
    if m == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m, dtype=np.float64)
    out[order] = adj
    q[valid] = out
    return q


def vectorized_weighted_bootstrap_model(prot_idx, y, scores, W, batch_size=200):
    """
    Exact tie-safe ROC-AUC and Average Precision (matching sklearn.metrics to ~1e-16)
    across all B bootstrap weight vectors simultaneously, sorting scores only ONCE.
    """
    order = np.argsort(-scores, kind="mergesort")
    s_sorted = scores[order]
    y_sorted = y[order]
    p_sorted = prot_idx[order]

    change = np.empty(len(s_sorted), dtype=bool)
    change[0] = True
    change[1:] = s_sorted[1:] != s_sorted[:-1]
    grp_starts = np.flatnonzero(change)
    has_ties = len(grp_starts) < len(s_sorted)
    B = W.shape[1]

    pos_mask = (y_sorted == 1)
    neg_mask = ~pos_mask

    rocs = np.empty(B, dtype=np.float64)
    prs = np.empty(B, dtype=np.float64)

    for start in range(0, B, batch_size):
        end = min(start + batch_size, B)
        Wb = W[:, start:end]
        w_res = Wb[p_sorted]  # (N, bb) int32

        w_pos = w_res.copy()
        w_pos[neg_mask] = 0
        w_neg = w_res
        w_neg[pos_mask] = 0

        if has_ties:
            g_pos = np.add.reduceat(w_pos, grp_starts, axis=0)
            g_neg = np.add.reduceat(w_neg, grp_starts, axis=0)
        else:
            g_pos = w_pos
            g_neg = w_neg

        cum_tp = np.cumsum(g_pos, axis=0, dtype=np.int32)
        cum_fp = np.cumsum(g_neg, axis=0, dtype=np.int32)

        tot_p = cum_tp[-1].astype(np.float64)
        tot_n = cum_fp[-1].astype(np.float64)

        if has_ties:
            pos_rows = g_pos.any(axis=1)
            gp_p = g_pos[pos_rows].astype(np.float64)
            tp_p = cum_tp[pos_rows].astype(np.float64)
            fp_p = cum_fp[pos_rows].astype(np.float64)
            pr_batch = np.sum(gp_p * (tp_p / np.maximum(tp_p + fp_p, 1.0)), axis=0) / tot_p

            neg_rows = g_neg.any(axis=1)
            gn_n = g_neg[neg_rows].astype(np.float64)
            tp_n = cum_tp[neg_rows].astype(np.float64)
            gp_n = g_pos[neg_rows].astype(np.float64)
            roc_batch = np.sum(gn_n * (tp_n - 0.5 * gp_n), axis=0) / (tot_p * tot_n)
        else:
            gp_p = g_pos[pos_mask].astype(np.float64)
            tp_p = cum_tp[pos_mask].astype(np.float64)
            fp_p = cum_fp[pos_mask].astype(np.float64)
            pr_batch = np.sum(gp_p * (tp_p / np.maximum(tp_p + fp_p, 1.0)), axis=0) / tot_p

            gn_n = g_neg[neg_mask].astype(np.float64)
            tp_n = cum_tp[neg_mask].astype(np.float64)
            roc_batch = np.sum(gn_n * tp_n, axis=0) / (tot_p * tot_n)

        rocs[start:end] = roc_batch
        prs[start:end] = pr_batch

    return rocs, prs


def multi_model_cluster_bootstrap(prot_ids, y_true, score_dict, ref_name, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED, label=""):
    """
    Shared-draw vectorized protein-level cluster bootstrap (B=10,000) across all models in a scope.
    """
    t0 = time.time()
    y = np.asarray(y_true, dtype=np.int8)
    p = np.asarray(prot_ids)
    u, prot_idx = np.unique(p, return_inverse=True)
    n_u = len(u)
    names = list(score_dict.keys())
    arrs = {k: np.asarray(v, dtype=np.float64) for k, v in score_dict.items()}

    # Point estimates
    pt_roc = {k: float(roc_auc_score(y, arrs[k])) for k in names}
    pt_pr = {k: float(average_precision_score(y, arrs[k])) for k in names}

    # Per-protein metrics for paired Wilcoxon
    pp_roc = {k: [] for k in names}
    pp_pr = {k: [] for k in names}
    for i in range(n_u):
        mask = (prot_idx == i)
        yi = y[mask]
        if yi.sum() == 0 or yi.sum() == len(yi):
            continue
        for k in names:
            pp_roc[k].append(roc_auc_score(yi, arrs[k][mask]))
            pp_pr[k].append(average_precision_score(yi, arrs[k][mask]))

    # Generate shared valid Multinomial(G, 1/G) protein weight matrix ONCE
    rng = np.random.default_rng(seed)
    pos_cnt = np.bincount(prot_idx, weights=y, minlength=n_u).astype(np.int64)
    tot_cnt = np.bincount(prot_idx, minlength=n_u).astype(np.int64)
    probs = np.full(n_u, 1.0 / n_u, dtype=np.float64)
    W = np.empty((n_u, n_boot), dtype=np.int32)
    b = 0
    while b < n_boot:
        need = n_boot - b
        Wc = rng.multinomial(n_u, probs, size=need).T.astype(np.int32)
        p_sum = pos_cnt @ Wc
        t_sum = tot_cnt @ Wc
        valid = (p_sum > 0) & (p_sum < t_sum)
        nv = int(valid.sum())
        if nv > 0:
            take = min(nv, need)
            W[:, b:b + take] = Wc[:, valid][:, :take]
            b += take

    boot_roc, boot_pr = {}, {}
    for k in names:
        boot_roc[k], boot_pr[k] = vectorized_weighted_bootstrap_model(prot_idx, y, arrs[k], W)

    rows = []
    for k in names:
        r_lo, r_hi = np.percentile(boot_roc[k], [2.5, 97.5])
        p_lo, p_hi = np.percentile(boot_pr[k], [2.5, 97.5])
        row = {
            "model": k,
            "n_prots": int(n_u),
            "n_pos": int(y.sum()),
            "n_tot": int(len(y)),
            "prev": round(float(y.mean()), 4),
            "roc": round(pt_roc[k], 4),
            "roc_ci_lo": round(float(r_lo), 4),
            "roc_ci_hi": round(float(r_hi), 4),
            "pr": round(pt_pr[k], 4),
            "pr_ci_lo": round(float(p_lo), 4),
            "pr_ci_hi": round(float(p_hi), 4),
        }
        if k == ref_name:
            row.update({
                "delta_roc_vs_ref": 0.0, "rel_pr_pct_vs_ref": 0.0,
                "p_roc_cluster": np.nan, "p_pr_cluster": np.nan,
                "p_roc_wilcoxon": np.nan, "p_pr_wilcoxon": np.nan,
            })
        else:
            d_roc = boot_roc[k] - boot_roc[ref_name]
            d_pr = boot_pr[k] - boot_pr[ref_name]
            p_roc_cl = 2.0 * min((np.sum(d_roc <= 0) + 1) / (n_boot + 1), (np.sum(d_roc >= 0) + 1) / (n_boot + 1))
            p_pr_cl = 2.0 * min((np.sum(d_pr <= 0) + 1) / (n_boot + 1), (np.sum(d_pr >= 0) + 1) / (n_boot + 1))
            try:
                w_roc = float(wilcoxon(pp_roc[k], pp_roc[ref_name]).pvalue)
            except Exception:
                w_roc = np.nan
            try:
                w_pr = float(wilcoxon(pp_pr[k], pp_pr[ref_name]).pvalue)
            except Exception:
                w_pr = np.nan
            row.update({
                "delta_roc_vs_ref": round(pt_roc[k] - pt_roc[ref_name], 4),
                "rel_pr_pct_vs_ref": round((pt_pr[k] - pt_pr[ref_name]) / pt_pr[ref_name] * 100.0, 2),
                "p_roc_cluster": float(min(p_roc_cl, 1.0)),
                "p_pr_cluster": float(min(p_pr_cl, 1.0)),
                "p_roc_wilcoxon": w_roc,
                "p_pr_wilcoxon": w_pr,
            })
        rows.append(row)
    if label:
        log(f"   ✓ {label}: {len(names)} models × B={n_boot:,} done in {time.time() - t0:.1f}s")
    return rows, boot_roc, boot_pr


def nested_cv_model_selection(prot_ids, y_true, candidate_scores, ref_score, n_splits=5, seed=RANDOM_SEED, label=""):
    y = np.asarray(y_true, dtype=np.int8)
    p = np.asarray(prot_ids)
    u = np.unique(p)
    kf = KFold(n_splits=min(n_splits, len(u)), shuffle=True, random_state=seed)
    oof_sel = np.zeros(len(y), dtype=np.float64)
    chosen_per_fold = []

    for tr_idx, te_idx in kf.split(u):
        tr_prots = set(u[tr_idx])
        te_prots = set(u[te_idx])
        tr_mask = np.isin(p, list(tr_prots))
        te_mask = np.isin(p, list(te_prots))
        best_name, best_tr_pr = None, -1.0
        for cname, cvals in candidate_scores.items():
            tr_pr = average_precision_score(y[tr_mask], cvals[tr_mask])
            if tr_pr > best_tr_pr:
                best_tr_pr = tr_pr
                best_name = cname
        chosen_per_fold.append(best_name)
        oof_sel[te_mask] = candidate_scores[best_name][te_mask]

    rows, _, _ = multi_model_cluster_bootstrap(
        p, y, {"NestedCV_Selected": oof_sel, "PeSTo_Only": ref_score},
        ref_name="PeSTo_Only", n_boot=BOOTSTRAP_N, seed=seed, label=label,
    )
    sel_row = [r for r in rows if r["model"] == "NestedCV_Selected"][0]
    sel_row["chosen_per_fold"] = chosen_per_fold
    return sel_row


def build_channel_masks(df_t2, df_sites):
    metal_kw = ("MG", "MN", "ZN", "FE", "CA", "CU", "CO", "NI", "NA", "K", "METAL", "DIVALENT", "ION")
    lig_pairs, ion_pairs, dna_pairs, all3_pairs = set(), set(), set(), set()

    for _, row in df_sites.iterrows():
        acc = row["uniprot_id"]
        ftype = str(row["feature_type"]).strip()
        lig = str(row["ligand"]).upper() if "ligand" in df_sites.columns and pd.notna(row["ligand"]) else ""
        desc = str(row["description"]).upper() if "description" in df_sites.columns and pd.notna(row["description"]) else ""
        is_metal = (ftype == "Metal binding") or any(kw in lig.split() or f" {kw}" in f" {lig}" or kw in desc for kw in metal_kw)

        for r in range(int(row["start"]), int(row["end"]) + 1):
            all3_pairs.add((acc, r))
            if ftype == "DNA binding":
                dna_pairs.add((acc, r))
            elif is_metal:
                ion_pairs.add((acc, r))
            elif ftype in {"Binding site", "Active site", "Nucleotide binding"}:
                lig_pairs.add((acc, r))

    def subset_from_pairs(pairs):
        prots = {a for a, _ in pairs}
        sub = df_t2[df_t2["uniprot_id"].isin(prots)].copy().reset_index(drop=True)
        yv = np.array([(a, int(r)) in pairs for a, r in zip(sub["uniprot_id"], sub["resseq"])], dtype=np.int8)
        return sub, yv

    return {
        "Global_3Ch": subset_from_pairs(all3_pairs),
        "Ligand": subset_from_pairs(lig_pairs),
        "Ion": subset_from_pairs(ion_pairs),
        "DNA": subset_from_pairs(dna_pairs),
    }


def fetch_uniprot_tm_pairs(uniprot_ids, cache_json):
    if os.path.isfile(cache_json):
        with open(cache_json, "r", encoding="utf-8") as f:
            raw = json.load(f)
        return {(x[0], int(x[1])) for x in raw}
    tm_pairs = set()
    for acc in uniprot_ids:
        try:
            r = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=20)
            if r.status_code != 200:
                continue
            for feat in r.json().get("features", []):
                if feat.get("type") in ("Transmembrane", "Intramembrane"):
                    s = feat.get("location", {}).get("start", {}).get("value")
                    e = feat.get("location", {}).get("end", {}).get("value")
                    if s is not None and e is not None:
                        for pos in range(int(s), int(e) + 1):
                            tm_pairs.add((acc, pos))
        except Exception:
            pass
    with open(cache_json, "w", encoding="utf-8") as f:
        json.dump(sorted(list(tm_pairs)), f)
    return tm_pairs


def extract_ppi_contacts_from_cached_cif(pdb_id, uniprot_seq, cache_dir, dist_cutoff=5.0):
    cif_gz = os.path.join(cache_dir, f"{pdb_id}-assembly1.cif.gz")
    if not os.path.isfile(cif_gz):
        os.makedirs(cache_dir, exist_ok=True)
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
        for res in ch["residues"]:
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


def run_fpocket_single(acc, pdb_src, work_root, fpocket_bin):
    prot_work = os.path.join(work_root, acc)
    os.makedirs(prot_work, exist_ok=True)
    local_pdb = os.path.join(prot_work, f"{acc}.pdb")
    shutil.copy2(pdb_src, local_pdb)
    res = subprocess.run([fpocket_bin, "-f", local_pdb], capture_output=True, text=True, timeout=60)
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
                    if ln.startswith("ATOM "):
                        try:
                            lining.add(int(ln[22:26].strip()))
                        except Exception:
                            pass
            for r in lining:
                res_best_drug[r] = max(res_best_drug.get(r, -1.0), pinfo["druggability"])
                res_best_score[r] = max(res_best_score.get(r, -1e9), pinfo["score"])
    shutil.rmtree(prot_work, ignore_errors=True)
    return acc, res_best_drug, res_best_score


def run_p2rank_batch(accs, pdb_clean_dir, work_dir):
    out_dir = os.path.join(work_dir, "p2rank_out")
    all_cached = all(os.path.isfile(os.path.join(out_dir, f"{a}.pdb_residues.csv")) for a in accs)
    if all_cached:
        log("   ↻ Reusing cached P2Rank v2.4.2 outputs from /tmp/p2rank_lig40")
    else:
        if os.path.exists(work_dir):
            shutil.rmtree(work_dir)
        os.makedirs(work_dir, exist_ok=True)
        ds_file = os.path.join(work_dir, "lig40.ds")
        with open(ds_file, "w", encoding="utf-8") as f:
            for a in accs:
                f.write(os.path.join(pdb_clean_dir, f"{a}.pdb") + "\n")
        cmd = [P2RANK_BIN, "predict", ds_file, "-o", out_dir, "-threads", "2", "-visualizations", "0"]
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if res.returncode != 0:
            raise RuntimeError(f"P2Rank failed:\nSTDOUT:{res.stdout[-500:]}\nSTDERR:{res.stderr[-500:]}")

    prob_map, score_map = {}, {}
    for a in accs:
        rcsv = os.path.join(out_dir, f"{a}.pdb_residues.csv")
        pm, sm = {}, {}
        if os.path.isfile(rcsv):
            dfr = pd.read_csv(rcsv, skipinitialspace=True)
            dfr.columns = [c.strip() for c in dfr.columns]
            for _, row in dfr.iterrows():
                m = re.match(r"-?\d+", str(row["residue_label"]).strip())
                if not m:
                    continue
                rnum = int(m.group(0))
                pm[rnum] = max(pm.get(rnum, 0.0), float(row["probability"]))
                sm[rnum] = max(sm.get(rnum, 0.0), float(row["score"]))
        prob_map[a] = pm
        score_map[a] = sm
    return prob_map, score_map


def ensure_rsa_and_aa(df_res, pdb_clean_dir):
    rsa_col = pick_col(df_res, ["rsa", "rsa_tien", "RSA"], required=False)
    aa_col = pick_col(df_res, ["aa", "resname_1", "amino_acid", "wt_aa", "residue"], required=False)
    if rsa_col is not None and aa_col is not None:
        return rsa_col, aa_col

    log("   Computing Shrake-Rupley RSA & AA labels across 174 PDBs...")
    parser = PDBParser(QUIET=True)
    sr = ShrakeRupley()
    rsa_lookup, aa_lookup = {}, {}
    for acc in df_res["uniprot_id"].unique():
        pdb_p = os.path.join(pdb_clean_dir, f"{acc}.pdb")
        if not os.path.isfile(pdb_p):
            continue
        struct = parser.get_structure(acc, pdb_p)
        sr.compute(struct, level="R")
        for res in struct.get_residues():
            if res.id[0] != " ":
                continue
            rnum = int(res.id[1])
            aa1 = AA3_TO_1.get(res.get_resname().strip().upper(), "X")
            sasa = float(getattr(res, "sasa", 0.0))
            max_asa = TIEN_MAX_ASA.get(aa1, 200.0)
            rsa_lookup[(acc, rnum)] = min(sasa / max_asa, 1.0)
            aa_lookup[(acc, rnum)] = aa1

    if rsa_col is None:
        df_res["rsa"] = [rsa_lookup.get((a, int(r)), np.nan) for a, r in zip(df_res["uniprot_id"], df_res["resseq"])]
        rsa_col = "rsa"
    if aa_col is None:
        df_res["aa"] = [aa_lookup.get((a, int(r)), "X") for a, r in zip(df_res["uniprot_id"], df_res["resseq"])]
        aa_col = "aa"
    return rsa_col, aa_col


def ols_cluster_se(y, X, clusters):
    y = np.asarray(y, dtype=np.float64)
    X = np.asarray(X, dtype=np.float64)
    cl = np.asarray(clusters)
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta

    uniq = np.unique(cl)
    G = len(uniq)
    meat = np.zeros((k, k), dtype=np.float64)
    for g in uniq:
        idx = (cl == g)
        u_g = X[idx].T @ resid[idx]
        meat += np.outer(u_g, u_g)

    dof_scale = (G / (G - 1.0)) * ((n - 1.0) / (n - k))
    V = dof_scale * (XtX_inv @ meat @ XtX_inv)
    se = np.sqrt(np.maximum(np.diag(V), 1e-30))
    z = beta / se
    p = 2.0 * norm.sf(np.abs(z))
    return beta, se, z, p


def query_foldseek_human(gname, acc, pdb_path, max_wait=45):
    try:
        with open(pdb_path, "rb") as fh:
            resp = requests.post(
                "https://search.foldseek.com/api/ticket",
                files={"q": (f"{acc}.pdb", fh)},
                data={"mode": "3diaa", "database[]": ["afdb-swissprot"]},
                timeout=30,
            )
        if resp.status_code != 200:
            return gname, acc, {"status": f"HTTP_{resp.status_code}", "hits": []}
        tid = resp.json().get("id")
        if not tid:
            return gname, acc, {"status": "NO_TICKET", "hits": []}

        t0 = time.time()
        while time.time() - t0 < max_wait:
            st = requests.get(f"https://search.foldseek.com/api/ticket/{tid}", timeout=15).json()
            status = st.get("status", "")
            if status == "COMPLETE":
                break
            if status in ("ERROR", "UNKNOWN"):
                return gname, acc, {"status": status, "hits": []}
            time.sleep(2.0)
        else:
            return gname, acc, {"status": "TIMEOUT", "hits": []}

        res = requests.get(f"https://search.foldseek.com/api/result/{tid}/0", timeout=25).json()
        human_hits = []
        for db_block in res.get("results", []):
            for aln_list in db_block.get("alignments", []):
                if not isinstance(aln_list, list):
                    continue
                for h in aln_list:
                    tax_id = h.get("taxId")
                    tax_name = str(h.get("taxName", ""))
                    target = str(h.get("target", ""))
                    if tax_id == 9606 or "Homo sapiens" in tax_name or "_HUMAN" in target.upper():
                        human_hits.append({
                            "target": target,
                            "eval": float(h.get("eval", 1.0)),
                            "prob": float(h.get("prob", 0.0)),
                            "seqId": round(float(h.get("seqId", 0.0)), 1),
                            "alnLength": int(h.get("alnLength", 0)),
                            "qStart": int(h.get("qStartPos", 0)),
                            "qEnd": int(h.get("qEndPos", 0)),
                        })
        human_hits.sort(key=lambda x: (x["eval"], -x["prob"]))
        return gname, acc, {"status": "OK", "hits": human_hits[:5]}
    except Exception as e:
        return gname, acc, {"status": f"ERR:{type(e).__name__}", "hits": []}


def main():
    t_start = time.time()
    fpocket_bin = shutil.which("fpocket") or "/content/fpocket_env/bin/fpocket"
    if not os.path.isfile(fpocket_bin):
        raise FileNotFoundError(f"fpocket not found at {fpocket_bin}")

    base_dir, config = load_config()
    paths = config["paths"]
    meta_dir = paths["data_01_metadata"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")
    asm_cache = os.path.join(rev_dir, "pdb_assemblies_cache")
    os.makedirs(rev_dir, exist_ok=True)

    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    df_t2 = pd.read_parquet(os.path.join(rev_dir, "benchmark57_full_tier2.parquet"))
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))
    df_patches = pd.read_csv(os.path.join(cfis_dir, "surface_patches_all.csv"))
    df_s3 = pd.read_csv(os.path.join(tables_dir, "TableS3_PPI_PDB_Complex_Benchmark.csv"))
    df_s5 = pd.read_csv(os.path.join(tables_dir, "TableS5_Human_Homology_Essentiality_All174.csv"))

    col_ppi = pick_col(df_res, ["p_protein", "p_ppi"])
    col_dna = pick_col(df_res, ["p_dna_rna", "p_dna", "p_nuc", "p_nucleic"])
    col_ion = pick_col(df_res, ["p_ion"])
    col_lig = pick_col(df_res, ["p_ligand"])
    col_lip = pick_col(df_res, ["p_lipid"])
    col_wt = pick_col(df_res, ["wt_conservation", "c_wt"])
    col_mask = pick_col(df_res, ["masked_conservation", "c_mask"])
    col_plddt = pick_col(df_res, ["plddt"])

    t2_dna = pick_col(df_t2, ["p_dna_rna", "p_dna", "p_nuc", "p_nucleic"])
    t2_ion = pick_col(df_t2, ["p_ion"])
    t2_lig = pick_col(df_t2, ["p_ligand"])
    t2_mask = pick_col(df_t2, ["masked_conservation", "c_mask"])
    t2_mi = pick_col(df_t2, ["masked_mi", "mi_mask", "mutational_intolerance_masked", "mi"], required=False)
    t2_plddt = pick_col(df_t2, ["plddt"])

    log(f"Loaded datasets cleanly. Master residues: {len(df_res):,} | Tier-2 bench: {len(df_t2):,}")

    # [1/5] P2Rank + fpocket
    t1 = time.time()
    log("\n[1/5] Running P2Rank v2.4.2 & fpocket on 40 Ligand/Active benchmark proteins...")
    ch_masks = build_channel_masks(df_t2, df_sites)
    sub_lig, y_lig = ch_masks["Ligand"]
    lig_accs = sorted(sub_lig["uniprot_id"].unique())

    p2_prob_map, p2_score_map = run_p2rank_batch(lig_accs, pdb_clean_dir, "/tmp/p2rank_lig40")
    p2_prob = np.array([p2_prob_map[a].get(int(r), 0.0) for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])], dtype=np.float64)
    p2_score = np.array([p2_score_map[a].get(int(r), 0.0) for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])], dtype=np.float64)

    work_fp = "/tmp/fpocket_lig40_l2"
    if os.path.exists(work_fp):
        shutil.rmtree(work_fp)
    os.makedirs(work_fp, exist_ok=True)
    fp_drug_map, fp_score_map = {}, {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_fpocket_single, a, os.path.join(pdb_clean_dir, f"{a}.pdb"), work_fp, fpocket_bin) for a in lig_accs]
        for fut in as_completed(futs):
            a, dm, sm = fut.result()
            fp_drug_map[a], fp_score_map[a] = dm, sm
    fp_drug = np.array([fp_drug_map[a].get(int(r), 0.0) for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])], dtype=np.float64)
    fp_raw = np.array([fp_score_map[a].get(int(r), -1.0) for a, r in zip(sub_lig["uniprot_id"], sub_lig["resseq"])], dtype=np.float64)
    min_pos = float(fp_raw[fp_raw > -0.99].min())
    fp_score = np.where(fp_raw > -0.99, fp_raw - min_pos + 0.01, 0.0)
    log(f"   ✓ Step [1/5] finished in {time.time() - t1:.1f}s")

    # [2/5] Vectorized B=10,000 + BH-FDR + Nested CV
    log(f"\n[2/5] Running VECTORIZED B={BOOTSTRAP_N:,} cluster bootstrap + BH-FDR + 5-fold Nested CV...")
    all_bench_rows = []
    nested_cv_summary = {}

    sub_g, y_g = ch_masks["Global_3Ch"]
    p3 = np.maximum.reduce([sub_g[t2_lig].to_numpy(float), sub_g[t2_ion].to_numpy(float), sub_g[t2_dna].to_numpy(float)])
    cm_g = sub_g[t2_mask].to_numpy(float)
    q_g = sub_g[t2_plddt].to_numpy(float) / 100.0
    rows_g, _, _ = multi_model_cluster_bootstrap(
        sub_g["uniprot_id"], y_g,
        {"CFIS_mask (Primary)": p3 * cm_g * q_g, "PeSTo_x_Cmask": p3 * cm_g, "PeSTo_Only": p3, "ESM2_Cmask": cm_g},
        ref_name="PeSTo_Only", label="Global_3Ch_Aligned",
    )
    for r in rows_g:
        r["scope"] = "Global_3Ch_Aligned"
        r["is_primary_prespecified"] = (r["model"] == "CFIS_mask (Primary)")
        all_bench_rows.append(r)

    pl = sub_lig[t2_lig].to_numpy(float)
    cml = sub_lig[t2_mask].to_numpy(float)
    ql = sub_lig[t2_plddt].to_numpy(float) / 100.0
    lig_scores = {
        "CFIS_mask (Primary)": pl * cml * ql,
        "PeSTo_x_Cmask": pl * cml,
        "PeSTo_Only": pl,
        "ESM2_Cmask": cml,
        "P2Rank_Prob": p2_prob,
        "P2Rank_Score": p2_score,
        "P2Rank_Prob_x_Cmask": p2_prob * cml,
        "fpocket_Score": fp_score,
        "fpocket_Druggability": fp_drug,
    }
    if t2_mi is not None:
        mil = np.maximum(sub_lig[t2_mi].to_numpy(float), 0.0)
        lig_scores["PeSTo_x_MImask_pos"] = pl * mil

    rows_l, boot_roc_l, boot_pr_l = multi_model_cluster_bootstrap(
        sub_lig["uniprot_id"], y_lig, lig_scores, ref_name="PeSTo_Only", label="Ligand_Active"
    )
    for r in rows_l:
        r["scope"] = "Ligand_Active"
        r["is_primary_prespecified"] = (r["model"] == "CFIS_mask (Primary)")
        all_bench_rows.append(r)

    p2_direct_tests = {}
    for mname in ("CFIS_mask (Primary)", "PeSTo_x_Cmask", "PeSTo_Only"):
        d_r = boot_roc_l[mname] - boot_roc_l["P2Rank_Prob"]
        d_p = boot_pr_l[mname] - boot_pr_l["P2Rank_Prob"]
        pr_cl = 2.0 * min((np.sum(d_r <= 0) + 1) / (BOOTSTRAP_N + 1), (np.sum(d_r >= 0) + 1) / (BOOTSTRAP_N + 1))
        pp_cl = 2.0 * min((np.sum(d_p <= 0) + 1) / (BOOTSTRAP_N + 1), (np.sum(d_p >= 0) + 1) / (BOOTSTRAP_N + 1))
        p2_direct_tests[f"{mname}_vs_P2Rank_Prob"] = {
            "delta_roc": round(float(roc_auc_score(y_lig, lig_scores[mname]) - roc_auc_score(y_lig, p2_prob)), 4),
            "p_roc_cluster": round(float(min(pr_cl, 1.0)), 5),
            "delta_pr": round(float(average_precision_score(y_lig, lig_scores[mname]) - average_precision_score(y_lig, p2_prob)), 4),
            "rel_pr_pct": round(float((average_precision_score(y_lig, lig_scores[mname]) - average_precision_score(y_lig, p2_prob)) / average_precision_score(y_lig, p2_prob) * 100.0), 2),
            "p_pr_cluster": round(float(min(pp_cl, 1.0)), 5),
        }

    ncv_cands_l = {"CFIS_mask": pl * cml * ql, "PeSTo_x_Cmask": pl * cml}
    if t2_mi is not None:
        ncv_cands_l["PeSTo_x_MImask+"] = pl * mil
    nested_cv_summary["Ligand_Active"] = nested_cv_model_selection(
        sub_lig["uniprot_id"], y_lig, ncv_cands_l, pl, label="NestedCV_Ligand"
    )

    sub_i, y_i = ch_masks["Ion"]
    pi = sub_i[t2_ion].to_numpy(float)
    cmi = sub_i[t2_mask].to_numpy(float)
    qi = sub_i[t2_plddt].to_numpy(float) / 100.0
    rows_i, _, _ = multi_model_cluster_bootstrap(
        sub_i["uniprot_id"], y_i,
        {"CFIS_mask (Primary)": pi * cmi * qi, "PeSTo_x_Cmask": pi * cmi, "PeSTo_Only": pi, "ESM2_Cmask": cmi},
        ref_name="PeSTo_Only", label="Metal_Ion",
    )
    for r in rows_i:
        r["scope"] = "Metal_Ion"
        r["is_primary_prespecified"] = (r["model"] == "CFIS_mask (Primary)")
        all_bench_rows.append(r)
    nested_cv_summary["Metal_Ion"] = nested_cv_model_selection(
        sub_i["uniprot_id"], y_i, {"CFIS_mask": pi * cmi * qi, "PeSTo_x_Cmask": pi * cmi}, pi, label="NestedCV_Ion"
    )

    sub_d, y_d = ch_masks["DNA"]
    pdna = sub_d[t2_dna].to_numpy(float)
    cmd = sub_d[t2_mask].to_numpy(float)
    qd = sub_d[t2_plddt].to_numpy(float) / 100.0
    rows_d, _, _ = multi_model_cluster_bootstrap(
        sub_d["uniprot_id"], y_d,
        {"CFIS_mask (Primary)": pdna * cmd * qd, "PeSTo_x_Cmask": pdna * cmd, "PeSTo_Only": pdna, "ESM2_Cmask": cmd},
        ref_name="PeSTo_Only", label="DNA_Binding",
    )
    for r in rows_d:
        r["scope"] = "DNA_Binding"
        r["is_primary_prespecified"] = (r["model"] == "CFIS_mask (Primary)")
        all_bench_rows.append(r)
    nested_cv_summary["DNA_Binding"] = nested_cv_model_selection(
        sub_d["uniprot_id"], y_d, {"CFIS_mask": pdna * cmd * qd, "PeSTo_x_Cmask": pdna * cmd}, pdna, label="NestedCV_DNA"
    )

    tm_cache = os.path.join(rev_dir, "uniprot_tm_pairs_cache.json")
    tm_pairs = fetch_uniprot_tm_pairs(sorted(df_meta["uniprot_id"].unique()), tm_cache)
    tm_prots = {a for a, _ in tm_pairs}
    sub_lip = df_res[df_res["uniprot_id"].isin(tm_prots)].copy().reset_index(drop=True)
    y_lip = np.array([(a, int(r)) in tm_pairs for a, r in zip(sub_lip["uniprot_id"], sub_lip["resseq"])], dtype=np.int8)
    plip = sub_lip[col_lip].to_numpy(float)
    cwt_lip = sub_lip[col_wt].to_numpy(float)
    qlip = sub_lip[col_plddt].to_numpy(float) / 100.0
    rows_lip, _, _ = multi_model_cluster_bootstrap(
        sub_lip["uniprot_id"], y_lip,
        {"CFIS_WT (Primary)": plip * cwt_lip * qlip, "PeSTo_x_CWT": plip * cwt_lip, "PeSTo_Only": plip, "ESM2_CWT": cwt_lip},
        ref_name="PeSTo_Only", label="Lipid_TM",
    )
    for r in rows_lip:
        r["scope"] = "Lipid_TM"
        r["is_primary_prespecified"] = (r["model"] == "CFIS_WT (Primary)")
        all_bench_rows.append(r)

    seq_map = dict(zip(df_meta["uniprot_id"], df_meta["sequence"]))
    ppi_frames = []
    for _, row in df_s3.iterrows():
        acc, pdb_id = row["uniprot_id"], row["pdb_id"]
        cov, iface = extract_ppi_contacts_from_cached_cif(pdb_id, seq_map[acc], asm_cache, dist_cutoff=5.0)
        sr_df = df_res[(df_res["uniprot_id"] == acc) & (df_res["resseq"].isin(cov))].copy()
        sr_df["is_ppi"] = sr_df["resseq"].isin(iface).astype(np.int8)
        ppi_frames.append(sr_df)
    sub_ppi = pd.concat(ppi_frames, ignore_index=True)
    y_ppi = sub_ppi["is_ppi"].to_numpy(dtype=np.int8)
    pppi = sub_ppi[col_ppi].to_numpy(float)
    cwt_ppi = sub_ppi[col_wt].to_numpy(float)
    qppi = sub_ppi[col_plddt].to_numpy(float) / 100.0
    rows_ppi, _, _ = multi_model_cluster_bootstrap(
        sub_ppi["uniprot_id"], y_ppi,
        {"CFIS_WT (Primary)": pppi * cwt_ppi * qppi, "PeSTo_x_CWT": pppi * cwt_ppi, "PeSTo_Only": pppi, "ESM2_CWT": cwt_ppi},
        ref_name="PeSTo_Only", label="PPI_PDB",
    )
    for r in rows_ppi:
        r["scope"] = "PPI_PDB"
        r["is_primary_prespecified"] = (r["model"] == "CFIS_WT (Primary)")
        all_bench_rows.append(r)

    df_bench = pd.DataFrame(all_bench_rows)
    prim_5ch_mask = df_bench["is_primary_prespecified"] & (df_bench["scope"] != "Global_3Ch_Aligned")
    df_bench["q_roc_primary5ch"] = np.nan
    df_bench["q_pr_primary5ch"] = np.nan
    df_bench.loc[prim_5ch_mask, "q_roc_primary5ch"] = bh_fdr(df_bench.loc[prim_5ch_mask, "p_roc_cluster"])
    df_bench.loc[prim_5ch_mask, "q_pr_primary5ch"] = bh_fdr(df_bench.loc[prim_5ch_mask, "p_pr_cluster"])
    df_bench["q_roc_all"] = bh_fdr(df_bench["p_roc_cluster"])
    df_bench["q_pr_all"] = bh_fdr(df_bench["p_pr_cluster"])
    df_bench.to_csv(os.path.join(tables_dir, "TableS6_Level2_B10000_FDR_P2Rank.csv"), index=False)
    log("   ✓ Saved TableS6_Level2_B10000_FDR_P2Rank.csv")

    # [3/5] SASA protein-level + confounder-adjusted OLS
    t3 = time.time()
    log("\n[3/5] Running protein-level SASA conservation audit + AA/pLDDT/RSA confounder control...")
    rsa_col, aa_col = ensure_rsa_and_aa(df_res, pdb_clean_dir)
    p_all_ch = df_res[[col_ppi, col_dna, col_ion, col_lig, col_lip]].to_numpy(float)
    p_max_all = p_all_ch.max(axis=1)
    df_res["p_max_calc"] = p_max_all

    exposed_bg = df_res[(df_res["p_max_calc"] < 0.5) & (df_res[rsa_col] >= 0.20)]
    bg_prot_med = exposed_bg.groupby("uniprot_id")[col_wt].median()

    ch_map = {"PPI": col_ppi, "DNA_RNA": col_dna, "Ion": col_ion, "Ligand": col_lig, "Lipid": col_lip, "Pooled_Hotspots": "p_max_calc"}
    sasa_rows = []
    rng_sasa = np.random.default_rng(RANDOM_SEED)
    aa_levels = sorted(TIEN_MAX_ASA.keys())[1:]

    for cname, ccol in ch_map.items():
        hot = df_res[df_res[ccol] >= 0.7]
        hot_prot_med = hot.groupby("uniprot_id")[col_wt].median()
        common_prots = sorted(set(bg_prot_med.index) & set(hot_prot_med.index))
        h_vals = hot_prot_med.loc[common_prots].to_numpy(float)
        b_vals = bg_prot_med.loc[common_prots].to_numpy(float)
        diffs = h_vals - b_vals

        _, w_p = wilcoxon(h_vals, b_vals)
        boot_med_d = np.median(rng_sasa.choice(diffs, size=(BOOTSTRAP_N, len(diffs)), replace=True), axis=1)
        ci_lo, ci_hi = np.percentile(boot_med_d, [2.5, 97.5])
        pct_pos = float(np.mean(diffs > 0) * 100.0)

        sub_reg = pd.concat([hot.assign(is_iface=1.0), exposed_bg.assign(is_iface=0.0)], ignore_index=True)
        sub_reg = sub_reg.dropna(subset=[col_wt, col_plddt, rsa_col, aa_col])
        X_cols = [
            np.ones(len(sub_reg)),
            sub_reg["is_iface"].to_numpy(float),
            sub_reg[col_plddt].to_numpy(float) / 100.0,
            sub_reg[rsa_col].to_numpy(float),
        ]
        aa_arr = sub_reg[aa_col].astype(str).to_numpy()
        for aa in aa_levels:
            X_cols.append((aa_arr == aa).astype(float))
        X_mat = np.column_stack(X_cols)
        beta, se, zval, pval = ols_cluster_se(sub_reg[col_wt].to_numpy(float), X_mat, sub_reg["uniprot_id"].to_numpy())

        sasa_rows.append({
            "channel": cname,
            "n_paired_prots": len(common_prots),
            "median_prot_iface": round(float(np.median(h_vals)), 4),
            "median_prot_exposed_bg": round(float(np.median(b_vals)), 4),
            "median_paired_delta": round(float(np.median(diffs)), 4),
            "boot_ci_lo": round(float(ci_lo), 4),
            "boot_ci_hi": round(float(ci_hi), 4),
            "pct_prots_higher": round(pct_pos, 1),
            "wilcoxon_p_prot": float(w_p),
            "adj_beta_iface": round(float(beta[1]), 4),
            "adj_se_clustered": round(float(se[1]), 4),
            "adj_z_clustered": round(float(zval[1]), 2),
            "adj_p_clustered": float(pval[1]),
        })

    df_sasa = pd.DataFrame(sasa_rows)
    df_sasa["wilcoxon_q_fdr"] = bh_fdr(df_sasa["wilcoxon_p_prot"])
    df_sasa["adj_q_fdr"] = bh_fdr(df_sasa["adj_p_clustered"])
    df_sasa.to_csv(os.path.join(tables_dir, "TableS_SASA_ProteinLevel_ConfounderAudit.csv"), index=False)
    log(f"   ✓ Step [3/5] finished in {time.time() - t3:.1f}s")

    # [4/5] Parallel Foldseek Web API (4 workers, max_wait=45s)
    t4 = time.time()
    log("\n[4/5] Querying Foldseek Web API in parallel (4 workers, afdb-swissprot -> human)...")
    priority_targets = [
        ("pqsH", "Q9I0Q0"), ("phzE1", "Q7DC81"), ("gacS", "G3XD98"), ("pelA", "Q9HZE4"),
        ("algA", "P07874"), ("mucR", "Q9I310"), ("csrA", "O69078"), ("cpdA", "Q9HUJ6"),
        ("stp1", "Q9I355"), ("pslK", "Q9I1M8"), ("pslH", "Q9I1N1"), ("hcpA", "Q9HI36"),
        ("tssC1", "Q9I748"), ("PA1658", "Q9I367"), ("pmrA", "Q9HV32"), ("gacA", "Q51373"),
        ("kdpE", "Q9I388"), ("PA2479", "Q9I103"), ("np20", "Q9HT74"),
    ]
    fs_rows = []
    valid_targets = [(g, a, os.path.join(pdb_clean_dir, f"{a}.pdb")) for g, a in priority_targets if os.path.isfile(os.path.join(pdb_clean_dir, f"{a}.pdb"))]
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(query_foldseek_human, g, a, p) for g, a, p in valid_targets]
        for done_i, fut in enumerate(as_completed(futs), 1):
            gname, acc, out = fut.result()
            top = out["hits"][0] if out["hits"] else None
            log(f"   Foldseek {done_i}/{len(valid_targets)} {gname}: {out['status']}" + (f" -> {top['target']} (E={top['eval']:.1e})" if top else ""))
            fs_rows.append({
                "gene": gname,
                "uniprot_id": acc,
                "api_status": out["status"],
                "n_human_hits": len(out["hits"]),
                "top_human_target": top["target"] if top else "None",
                "foldseek_prob": round(top["prob"], 3) if top else 0.0,
                "foldseek_eval": f"{top['eval']:.2e}" if top else "—",
                "foldseek_seqId_pct": top["seqId"] if top else 0.0,
                "aln_len": top["alnLength"] if top else 0,
                "q_span": f"{top['qStart']}-{top['qEnd']}" if top else "—",
            })
    df_fs = pd.DataFrame(fs_rows)
    df_fs.to_csv(os.path.join(tables_dir, "TableS5C_Foldseek_Human_Structural_Selectivity.csv"), index=False)
    log(f"   ✓ Step [4/5] finished in {time.time() - t4:.1f}s")

    # [5/5] Targeted audits
    log("\n[5/5] Running targeted diagnostic audits (M1, thresholds, fadD1, overlaps, WspR/PelD, LasR)...")
    ch_counts = {k: int((df_res[c] >= 0.7).sum()) for k, c in [("PPI", col_ppi), ("DNA/RNA", col_dna), ("Ion", col_ion), ("Ligand", col_lig), ("Lipid", col_lip)]}
    hotspot_audit = {
        "per_channel_counts": ch_counts,
        "sum_across_channels": int(sum(ch_counts.values())),
        "unique_residues_pmax_ge_07": int((p_max_all >= 0.7).sum()),
        "multi_channel_hotspot_residues": int((np.sum(p_all_ch >= 0.7, axis=1) >= 2).sum()),
    }

    res_cfis_lookup = {}
    for acc, g in df_res.groupby("uniprot_id"):
        res_cfis_lookup[acc] = g.set_index("resseq")[[col_ppi, col_dna, col_ion, col_lig, col_lip, col_mask, col_plddt]].to_dict("index")

    ch_col_map_lower = {"ppi": col_ppi, "protein": col_ppi, "dna_rna": col_dna, "dna/rna": col_dna, "dna": col_dna, "ion": col_ion, "ligand": col_lig, "lipid": col_lip}
    m1_affected_all, m1_affected_hp, m1_details = 0, 0, []
    for _, row in df_patches.iterrows():
        rids = [int(x) for x in str(row["all_resseqs"]).split(",")]
        if 1 in rids:
            m1_affected_all += 1
            is_hp = bool(row["is_novel"]) and (row["mean_cfis_masked"] >= 0.45) and (row["mean_masked_cons"] >= 0.55)
            if is_hp:
                m1_affected_hp += 1
            rids_nom1 = [r for r in rids if r != 1]
            ccol = ch_col_map_lower[str(row["channel"]).lower()]
            rmap = res_cfis_lookup[row["uniprot_id"]]
            vals = [rmap[r][ccol] * rmap[r][col_mask] * (rmap[r][col_plddt] / 100.0) for r in rids_nom1 if r in rmap]
            new_cfis = float(np.mean(vals)) if vals else 0.0
            m1_details.append({
                "gene": row["gene_name"], "uniprot_id": row["uniprot_id"], "channel": row["channel"],
                "is_hp": is_hp, "n_res_orig": len(rids), "cfis_orig": round(float(row["mean_cfis_masked"]), 4),
                "cfis_no_M1": round(new_cfis, 4), "delta_cfis": round(new_cfis - float(row["mean_cfis_masked"]), 4),
            })

    novel_p = df_patches[df_patches["is_novel"]].copy()
    thresh_rows = []
    for c_thr in (0.40, 0.45, 0.50, 0.55, 0.60, 0.65):
        for m_thr in (0.50, 0.55, 0.60, 0.65, 0.70):
            sub = novel_p[(novel_p["mean_cfis_masked"] >= c_thr) & (novel_p["mean_masked_cons"] >= m_thr)]
            thresh_rows.append({
                "cfis_min": c_thr, "cmask_min": m_thr,
                "n_patches": int(len(sub)),
                "n_proteins": int(sub["uniprot_id"].nunique()),
                "pct_proteome": round(sub["uniprot_id"].nunique() / 174.0 * 100.0, 1),
            })
    df_thresh = pd.DataFrame(thresh_rows)
    df_thresh.to_csv(os.path.join(tables_dir, "TableS7C_Threshold_M1_Sensitivity.csv"), index=False)

    fadd1_row = df_s5[df_s5["locus_tag"].astype(str).str.contains("PA3299", na=False)].to_dict(orient="records")
    wsp_pel_exact = df_patches[df_patches["locus_tag"].isin(["PA3702", "PA3061"])][
        ["locus_tag", "gene_name", "channel", "n_residues", "mean_cfis_masked", "mean_masked_cons", "patch_priority_score", "is_novel"]
    ].sort_values("patch_priority_score", ascending=False).head(6).to_dict(orient="records")
    lasr_patches = df_patches[df_patches["locus_tag"] == "PA1430"][
        ["locus_tag", "gene_name", "channel", "n_residues", "mean_cfis_masked", "mean_masked_cons", "patch_priority_score", "is_novel"]
    ].to_dict(orient="records")

    master_out = {
        "runtime_sec": round(time.time() - t_start, 1),
        "bootstrap_B": BOOTSTRAP_N,
        "p2rank_direct_tests": p2_direct_tests,
        "nested_cv_summary": nested_cv_summary,
        "hotspot_overlap_audit": hotspot_audit,
        "m1_masking_audit": {
            "affected_of_712_patches": m1_affected_all,
            "affected_of_253_hp_patches": m1_affected_hp,
            "details": m1_details,
        },
        "fadd1_tableS5_record": fadd1_row,
        "wspR_pelD_exact": wsp_pel_exact,
        "lasR_all_patches": lasr_patches,
    }
    with open(os.path.join(rev_dir, "level2_reviewer_audit.json"), "w", encoding="utf-8") as f:
        json.dump(master_out, f, indent=2, default=str)

    # Console summary
    log("\n" + "=" * 88)
    log(f"TASK 1 & 3: B={BOOTSTRAP_N:,} CLUSTER BOOTSTRAP + BH-FDR + P2RANK BENCHMARK")
    log("=" * 88)
    disp_cols = ["scope", "model", "roc", "roc_ci_lo", "roc_ci_hi", "pr", "pr_ci_lo", "pr_ci_hi",
                 "rel_pr_pct_vs_ref", "p_roc_cluster", "p_pr_cluster", "q_roc_primary5ch", "q_pr_primary5ch", "q_pr_all"]
    log(df_bench[disp_cols].to_string(index=False))
    log("\nDirect vs P2Rank_Prob (B=10,000):\n" + json.dumps(p2_direct_tests, indent=2))
    log("\n5-Fold Protein-Grouped Nested CV:\n" + json.dumps(nested_cv_summary, indent=2))

    log("\n" + "=" * 88)
    log("TASK 2: PROTEIN-LEVEL SASA CONSERVATION + CONFOUNDER-ADJUSTED OLS (pLDDT + RSA + AA)")
    log("=" * 88)
    log(df_sasa.to_string(index=False))

    log("\n" + "=" * 88)
    log("TASK 4: FOLDSEEK STRUCTURAL SELECTIVITY vs HUMAN ALPHAFOLD SWISS-PROT (taxId 9606)")
    log("=" * 88)
    log(df_fs.to_string(index=False))

    log("\n" + "=" * 88)
    log("TASK 5: TARGETED AUDITS (HOTSPOTS, M1, THRESHOLDS, FADD1, WSPR/PELD, LASR)")
    log("=" * 88)
    log(f"Hotspot overlap: {hotspot_audit}")
    log(f"M1 affected patches: {m1_affected_all}/712 total | {m1_affected_hp}/253 high-priority")
    log(pd.DataFrame(m1_details).to_string(index=False) if m1_details else "No M1 patches.")
    log("\nThreshold sensitivity subset (cmask_min == 0.55 or 0.65):")
    log(df_thresh[df_thresh["cmask_min"].isin([0.55, 0.65])].to_string(index=False))
    log(f"\nfadD1 (PA3299) record: {fadd1_row}")
    log(f"\nWspR & PelD exact values: {wsp_pel_exact}")
    log(f"\nLasR all patches: {lasr_patches}")
    log(f"\n[LEVEL-2 REVIEWER AUDIT COMPLETE in {time.time() - t_start:.1f}s]")


if __name__ == "__main__":
    main()
