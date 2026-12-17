"""
Revision Step R2 (Q1 Major Revision Package — CPU Only):
  1. Data Leakage Audit via RCSB Search API (MMseqs2 sequence search against
     all experimental PDB structures released before PeSTo cutoff 2021-09-07)
     at >=90% and >=30% sequence identity thresholds, stratified across the
     57-protein benchmark.
  2. Lipid Channel Validation using UniProtKB Transmembrane & Intramembrane
     annotations across all 174 PAO1 proteins.
  3. PPI Channel Validation using experimental multimeric Biological Assembly 1
     structures from RCSB PDB (heavy-atom inter-chain distance < 5.0 A).
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import io
import json
import os
import time
import warnings
import numpy as np
import pandas as pd
import requests
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, NeighborSearch
from scipy.stats import wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score

warnings.filterwarnings("ignore")

PESTO_CUTOFF_DATE = "2021-09-07"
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


def http_get_json(url, timeout=30, retries=3):
    for attempt in range(retries):
        try:
            r = requests.get(url, timeout=timeout)
            if r.status_code == 200:
                return r.json()
            if r.status_code in (404, 204):
                return None
        except Exception:
            pass
        time.sleep(0.6 * (attempt + 1))
    return None


def rcsb_seq_search_pre_cutoff(seq, identity_cutoff, cutoff_date=PESTO_CUTOFF_DATE):
    """Query RCSB Search API v2 (MMseqs2) for experimental PDBs released before cutoff_date."""
    url = "https://search.rcsb.org/rcsbsearch/v2/query"
    payload = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "sequence",
                    "parameters": {
                        "evalue_cutoff": 0.1,
                        "identity_cutoff": float(identity_cutoff),
                        "sequence_type": "protein",
                        "value": seq,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_accession_info.initial_release_date",
                        "operator": "less",
                        "value": cutoff_date,
                    },
                },
            ],
        },
        "return_type": "polymer_entity",
        "request_options": {
            "paginate": {"start": 0, "rows": 5},
            "results_content_type": ["experimental"],
        },
    }
    for attempt in range(3):
        try:
            r = requests.post(url, json=payload, timeout=30)
            if r.status_code == 204:
                return []
            if r.status_code == 200:
                data = r.json()
                return [item["identifier"] for item in data.get("result_set", [])]
        except Exception:
            pass
        time.sleep(0.8 * (attempt + 1))
    return []


def audit_single_protein_leakage(row_dict):
    """Check pre-2021-09-07 PDB sequence similarity at 30% and 90% identity."""
    acc = row_dict["uniprot_id"]
    seq = row_dict["sequence"]
    hits_30 = rcsb_seq_search_pre_cutoff(seq, identity_cutoff=0.30)
    if not hits_30:
        return {
            "uniprot_id": acc,
            "gene_name": row_dict.get("gene_name", ""),
            "locus_tag": row_dict.get("locus_tag", ""),
            "pre2021_pdb_ge30": False,
            "pre2021_pdb_ge90": False,
            "leakage_stratum": "Unseen (<30% ID)",
            "top_pre2021_hit_30": "",
            "top_pre2021_hit_90": "",
        }
    hits_90 = rcsb_seq_search_pre_cutoff(seq, identity_cutoff=0.90)
    stratum = "Exact/Near-Exact Seen (>=90% ID)" if hits_90 else "Homolog Seen (30-90% ID)"
    return {
        "uniprot_id": acc,
        "gene_name": row_dict.get("gene_name", ""),
        "locus_tag": row_dict.get("locus_tag", ""),
        "pre2021_pdb_ge30": True,
        "pre2021_pdb_ge90": bool(hits_90),
        "leakage_stratum": stratum,
        "top_pre2021_hit_30": hits_30[0],
        "top_pre2021_hit_90": hits_90[0] if hits_90 else "",
    }


def fetch_uniprot_tm_and_pdb_xrefs(accessions):
    """Batch-fetch UniProtKB JSON to extract Transmembrane/Intramembrane features and PDB xrefs."""
    tm_records = []
    pdb_xrefs = {}

    batch_size = 40
    for i in range(0, len(accessions), batch_size):
        chunk = accessions[i : i + batch_size]
        url = f"https://rest.uniprot.org/uniprotkb/accessions?accessions={','.join(chunk)}&format=json"
        data = http_get_json(url, timeout=45)
        if not data or "results" not in data:
            continue

        for entry in data["results"]:
            acc = entry.get("primaryAccession", "")
            # 1. Extract Transmembrane & Intramembrane features
            for feat in entry.get("features", []):
                ftype = feat.get("type", "")
                if ftype in ("Transmembrane", "Intramembrane"):
                    loc = feat.get("location", {})
                    st = loc.get("start", {}).get("value")
                    en = loc.get("end", {}).get("value")
                    if st is not None and en is not None:
                        tm_records.append({
                            "uniprot_id": acc,
                            "feature_type": ftype,
                            "start": int(st),
                            "end": int(en),
                            "description": feat.get("description", ""),
                        })

            # 2. Extract PDB cross-references
            xref_list = []
            for xref in entry.get("uniProtKBCrossReferences", []):
                if xref.get("database") != "PDB":
                    continue
                pdb_id = xref.get("id", "").upper()
                props = {p.get("key"): p.get("value") for p in xref.get("properties", [])}
                method = props.get("Method", "")
                res_str = props.get("Resolution", "")
                try:
                    res_val = float(res_str.split()[0])
                except Exception:
                    res_val = 99.0
                xref_list.append({
                    "pdb_id": pdb_id,
                    "method": method,
                    "resolution": res_val,
                    "chains": props.get("Chains", ""),
                })
            if xref_list:
                pdb_xrefs[acc] = xref_list

    return pd.DataFrame(tm_records), pdb_xrefs


def pick_best_multimeric_pdb(acc, xref_list):
    """Find the highest-resolution experimental multimeric Biological Assembly 1 for a PAO1 protein."""
    # Prefer X-ray/EM <= 3.5 A (or NMR)
    cands = [
        x for x in xref_list
        if (x["method"] in ("X-ray", "EM") and x["resolution"] <= 3.5) or x["method"] == "NMR"
    ]
    cands.sort(key=lambda x: (0 if x["method"] == "X-ray" else 1, x["resolution"]))

    for cand in cands[:12]:
        pdb_id = cand["pdb_id"]
        asm = http_get_json(f"https://data.rcsb.org/rest/v1/core/assembly/{pdb_id}/1", timeout=20)
        if not asm:
            continue
        asm_info = asm.get("rcsb_assembly_info", {})
        n_prot_inst = int(asm_info.get("polymer_entity_instance_count_protein", 0) or 0)
        if n_prot_inst < 2:
            continue
        ent = http_get_json(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=20)
        rel_date = ""
        if ent:
            rel_date = str(ent.get("rcsb_accession_info", {}).get("initial_release_date", ""))[:10]
        n_distinct_entities = int(asm_info.get("polymer_entity_count_protein", 1) or 1)
        return {
            "uniprot_id": acc,
            "pdb_id": pdb_id,
            "method": cand["method"],
            "resolution": cand["resolution"],
            "release_date": rel_date,
            "pre_2021_cutoff": bool(rel_date and rel_date < PESTO_CUTOFF_DATE),
            "n_protein_chains_asm1": n_prot_inst,
            "complex_type": "Hetero-complex" if n_distinct_entities >= 2 else "Homo-oligomer",
        }
    return None


def extract_ppi_interface_from_assembly(pdb_id, uniprot_seq, cache_dir, dist_cutoff=5.0):
    """
    Download RCSB Biological Assembly 1 (.cif.gz), identify chains matching uniprot_seq
    (>=90% identity), compute inter-chain heavy-atom contacts < 5.0 A to other protein chains,
    and map both covered residues and interface residues to 1-based UniProt resseq.
    """
    cif_gz_path = os.path.join(cache_dir, f"{pdb_id}-assembly1.cif.gz")
    if not os.path.isfile(cif_gz_path):
        url = f"https://files.rcsb.org/download/{pdb_id}-assembly1.cif.gz"
        r = requests.get(url, timeout=45)
        if r.status_code != 200:
            return None
        with open(cif_gz_path, "wb") as f:
            f.write(r.content)

    parser = MMCIFParser(QUIET=True, auth_chains=False)
    with gzip.open(cif_gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        struct = parser.get_structure(pdb_id, fh)

    # Handle both standard single-model multi-chain and multi-model symmetry copies
    chain_objs = []
    for m_idx, model in enumerate(struct):
        for chain in model:
            std_res = [
                res for res in chain
                if res.id[0] == " " and res.get_resname().strip().upper() in AA3_TO_1
            ]
            if len(std_res) >= 15:
                seq_str = "".join(AA3_TO_1[res.get_resname().strip().upper()] for res in std_res)
                chain_objs.append({
                    "cid": f"{m_idx}:{chain.id}",
                    "residues": std_res,
                    "seq": seq_str,
                })

    if len(chain_objs) < 2:
        return None

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0

    # Match chains belonging to our PAO1 target protein
    target_chains = []
    for ch in chain_objs:
        alns = aligner.align(uniprot_seq, ch["seq"])
        if not alns:
            continue
        aln = alns[0]
        u_blocks, c_blocks = aln.aligned
        matches = 0
        aligned_len = 0
        c_to_u = {}
        for (us, ue), (cs, ce) in zip(u_blocks, c_blocks):
            for offset in range(ue - us):
                u_i = us + offset
                c_i = cs + offset
                aligned_len += 1
                if uniprot_seq[u_i] == ch["seq"][c_i]:
                    matches += 1
                    c_to_u[c_i] = u_i + 1  # 1-based UniProt resseq
        if aligned_len >= max(25, int(0.30 * len(ch["seq"]))) and (matches / aligned_len) >= 0.90:
            target_chains.append((ch, c_to_u))

    if not target_chains:
        return None

    # Gather all heavy atoms tagged with their chain ID & residue index
    all_atoms = []
    atom_meta = {}
    for ch in chain_objs:
        cid = ch["cid"]
        for r_idx, res in enumerate(ch["residues"]):
            for atom in res.get_atoms():
                elem = (atom.element or "").strip().upper()
                if elem == "H" or atom.get_name().strip().startswith("H"):
                    continue
                all_atoms.append(atom)
                atom_meta[atom] = (cid, r_idx)

    ns = NeighborSearch(all_atoms)
    covered_resseqs = set()
    interface_resseqs = set()

    for ch, c_to_u in target_chains:
        cid = ch["cid"]
        for r_idx, u_resseq in c_to_u.items():
            covered_resseqs.add(u_resseq)
            res = ch["residues"][r_idx]
            is_contact = False
            for atom in res.get_atoms():
                elem = (atom.element or "").strip().upper()
                if elem == "H" or atom.get_name().strip().startswith("H"):
                    continue
                neighbors = ns.search(atom.get_coord(), dist_cutoff, level="A")
                for nb in neighbors:
                    nb_cid, _ = atom_meta[nb]
                    if nb_cid != cid:
                        is_contact = True
                        break
                if is_contact:
                    break
            if is_contact:
                interface_resseqs.add(u_resseq)

    if not interface_resseqs:
        return None
    return {
        "n_chains_total": len(chain_objs),
        "n_target_copies": len(target_chains),
        "covered_resseqs": covered_resseqs,
        "interface_resseqs": interface_resseqs,
    }


def evaluate_scores_cluster(prot_ids, y_true, scores_dict, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED):
    """Evaluate pooled metrics, protein-level cluster bootstrap 95% CIs, and paired Wilcoxon."""
    y = np.asarray(y_true, dtype=np.int8)
    prot_arr = np.asarray(prot_ids)
    uniq_prots = np.unique(prot_arr)
    n_prots = len(uniq_prots)

    if n_prots < 2 or y.sum() == 0 or y.sum() == len(y):
        return None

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

    rng = np.random.default_rng(seed)
    boot_roc = {k: np.empty(n_boot, dtype=np.float64) for k in scores_dict}
    boot_pr = {k: np.empty(n_boot, dtype=np.float64) for k in scores_dict}

    b = 0
    attempts = 0
    while b < n_boot and attempts < n_boot * 5:
        attempts += 1
        draw = rng.integers(0, n_prots, size=n_prots)
        y_b = np.concatenate([prot_slices[i][0] for i in draw])
        if y_b.sum() == 0 or y_b.sum() == len(y_b):
            continue
        for k in scores_dict:
            s_b = np.concatenate([prot_slices[i][1][k] for i in draw])
            boot_roc[k][b] = roc_auc_score(y_b, s_b)
            boot_pr[k][b] = average_precision_score(y_b, s_b)
        b += 1

    # Per-protein metrics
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
            "roc_ci": [round(float(np.percentile(boot_roc[k][:b], 2.5)), 4), round(float(np.percentile(boot_roc[k][:b], 97.5)), 4)],
            "pr_auc": round(point[k]["pr_auc"], 4),
            "pr_ci": [round(float(np.percentile(boot_pr[k][:b], 2.5)), 4), round(float(np.percentile(boot_pr[k][:b], 97.5)), 4)],
            "per_prot_roc_median": round(float(np.median(pp_roc[k])), 4) if pp_roc[k] else np.nan,
            "per_prot_pr_median": round(float(np.median(pp_pr[k])), 4) if pp_pr[k] else np.nan,
        }

    paired = {}
    for k1, k2 in [
        ("CFIS", "PeSTo Only"),
        ("PeSTo x ESM-2", "PeSTo Only"),
        ("CFIS", "ESM-2 Only"),
        ("CFIS", "PeSTo x ESM-2"),
    ]:
        if k1 in boot_roc and k2 in boot_roc:
            d_roc = boot_roc[k1][:b] - boot_roc[k2][:b]
            d_pr = boot_pr[k1][:b] - boot_pr[k2][:b]
            p_roc = 2.0 * min((np.sum(d_roc <= 0) + 1) / (b + 1), (np.sum(d_roc >= 0) + 1) / (b + 1))
            p_pr = 2.0 * min((np.sum(d_pr <= 0) + 1) / (b + 1), (np.sum(d_pr >= 0) + 1) / (b + 1))
            w_roc = float(wilcoxon(pp_roc[k1], pp_roc[k2]).pvalue) if len(pp_roc[k1]) >= 5 and not np.allclose(pp_roc[k1], pp_roc[k2]) else np.nan
            w_pr = float(wilcoxon(pp_pr[k1], pp_pr[k2]).pvalue) if len(pp_pr[k1]) >= 5 and not np.allclose(pp_pr[k1], pp_pr[k2]) else np.nan
            paired[f"{k1} vs {k2}"] = {
                "delta_roc": round(point[k1]["roc_auc"] - point[k2]["roc_auc"], 4),
                "p_roc_cluster": round(float(min(p_roc, 1.0)), 4),
                "p_roc_wilcoxon": round(w_roc, 5) if not np.isnan(w_roc) else None,
                "delta_pr": round(point[k1]["pr_auc"] - point[k2]["pr_auc"], 4),
                "rel_pr_pct": round((point[k1]["pr_auc"] - point[k2]["pr_auc"]) / point[k2]["pr_auc"] * 100.0, 2),
                "p_pr_cluster": round(float(min(p_pr, 1.0)), 4),
                "p_pr_wilcoxon": round(w_pr, 5) if not np.isnan(w_pr) else None,
            }

    return {
        "n_proteins": int(n_prots),
        "n_valid_per_prot": int(len(pp_roc[next(iter(scores_dict))])),
        "n_pos": int(y.sum()),
        "n_total": int(len(y)),
        "prevalence": round(float(np.mean(y)), 4),
        "metrics": metrics,
        "paired": paired,
    }


def make_5_scores(p_arr, c_arr, q_arr):
    return {
        "CFIS": p_arr * c_arr * q_arr,
        "PeSTo x ESM-2": p_arr * c_arr,
        "PeSTo Only": p_arr,
        "ESM-2 Only": c_arr,
        "pLDDT Only": q_arr,
    }


def main():
    base_dir, config = load_config()
    paths = config["paths"]
    meta_dir = paths["data_01_metadata"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")
    pdb_asm_cache = os.path.join(rev_dir, "pdb_assemblies_cache")
    os.makedirs(pdb_asm_cache, exist_ok=True)

    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    seq_map = dict(zip(df_meta["uniprot_id"], df_meta["sequence"]))
    bench_accs = set(df_res.loc[df_res["protein_has_known_sites"], "uniprot_id"].unique())

    # =========================================================================
    # PART 1: PRE-2021-09-07 PDB DATA LEAKAGE AUDIT (MMseqs2 via RCSB API)
    # =========================================================================
    leakage_csv = os.path.join(tables_dir, "TableS2_PDB_Data_Leakage_Audit.csv")
    print(f"[R2.1] Auditing pre-{PESTO_CUTOFF_DATE} PDB homology via RCSB MMseqs2 for all {len(df_meta)} proteins...")
    records_in = df_meta[["uniprot_id", "gene_name", "locus_tag", "sequence"]].to_dict("records")
    leak_rows = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(audit_single_protein_leakage, rec) for rec in records_in]
        for fut in as_completed(futs):
            leak_rows.append(fut.result())

    df_leak = pd.DataFrame(leak_rows)
    df_leak["in_57_benchmark"] = df_leak["uniprot_id"].isin(bench_accs)
    df_leak = df_leak.sort_values(by=["in_57_benchmark", "leakage_stratum", "uniprot_id"], ascending=[False, True, True]).reset_index(drop=True)
    df_leak.to_csv(leakage_csv, index=False)

    # Stratify the 57-protein Global_3ch_Aligned benchmark by leakage status
    df_bench = df_res[df_res["protein_has_known_sites"]].merge(
        df_leak[["uniprot_id", "pre2021_pdb_ge30", "pre2021_pdb_ge90", "leakage_stratum"]],
        on="uniprot_id",
        how="left",
    )
    p_3ch_all = np.maximum.reduce([df_bench["p_ligand"], df_bench["p_ion"], df_bench["p_dna_rna"]])
    df_bench["p_3ch"] = p_3ch_all

    leakage_strata_eval = {}
    strata_defs = [
        ("Exact_Seen_ge90", df_bench["pre2021_pdb_ge90"] == True),
        ("No_Exact_PDB_lt90", df_bench["pre2021_pdb_ge90"] == False),
        ("Homolog_Seen_30_90", (df_bench["pre2021_pdb_ge30"] == True) & (df_bench["pre2021_pdb_ge90"] == False)),
        ("Strictly_Unseen_lt30", df_bench["pre2021_pdb_ge30"] == False),
    ]
    for s_name, mask in strata_defs:
        sub = df_bench[mask]
        if sub["uniprot_id"].nunique() >= 2 and sub["is_known_site"].sum() > 0:
            s_dict = make_5_scores(
                sub["p_3ch"].to_numpy(dtype=np.float64),
                sub["wt_conservation"].to_numpy(dtype=np.float64),
                sub["plddt"].to_numpy(dtype=np.float64) / 100.0,
            )
            leakage_strata_eval[s_name] = evaluate_scores_cluster(
                sub["uniprot_id"].to_numpy(),
                sub["is_known_site"].astype(int).to_numpy(),
                s_dict,
            )

    # =========================================================================
    # PART 2: LIPID CHANNEL VALIDATION (UniProtKB Transmembrane / Intramembrane)
    # =========================================================================
    print("[R2.2] Fetching UniProtKB Transmembrane/Intramembrane annotations & PDB cross-references...")
    df_tm, pdb_xrefs = fetch_uniprot_tm_and_pdb_xrefs(df_meta["uniprot_id"].tolist())
    df_tm.to_csv(os.path.join(rev_dir, "uniprot_tm_annotations.csv"), index=False)

    tm_pos_pairs = set()
    for _, r in df_tm.iterrows():
        for pos in range(int(r["start"]), int(r["end"]) + 1):
            tm_pos_pairs.add((r["uniprot_id"], pos))
    tm_prots = sorted({p for p, _ in tm_pos_pairs})

    df_lipid_bench = df_res[df_res["uniprot_id"].isin(tm_prots)].copy().reset_index(drop=True)
    y_lipid = np.array(
        [(a, int(r)) in tm_pos_pairs for a, r in zip(df_lipid_bench["uniprot_id"], df_lipid_bench["resseq"])],
        dtype=np.int8,
    )
    lipid_scores = make_5_scores(
        df_lipid_bench["p_lipid"].to_numpy(dtype=np.float64),
        df_lipid_bench["wt_conservation"].to_numpy(dtype=np.float64),
        df_lipid_bench["plddt"].to_numpy(dtype=np.float64) / 100.0,
    )
    lipid_eval = evaluate_scores_cluster(df_lipid_bench["uniprot_id"].to_numpy(), y_lipid, lipid_scores)

    # Also evaluate Lipid across ALL 174 proteins (membrane vs soluble protein discrimination)
    y_lipid_all174 = np.array(
        [(a, int(r)) in tm_pos_pairs for a, r in zip(df_res["uniprot_id"], df_res["resseq"])],
        dtype=np.int8,
    )
    lipid_all174_eval = evaluate_scores_cluster(
        df_res["uniprot_id"].to_numpy(),
        y_lipid_all174,
        make_5_scores(
            df_res["p_lipid"].to_numpy(dtype=np.float64),
            df_res["wt_conservation"].to_numpy(dtype=np.float64),
            df_res["plddt"].to_numpy(dtype=np.float64) / 100.0,
        ),
    )

    # =========================================================================
    # PART 3: PPI CHANNEL VALIDATION (Experimental Multimeric PDB Complexes)
    # =========================================================================
    print(f"[R2.3] Scanning {len(pdb_xrefs)} PAO1 proteins with PDB xrefs for multimeric Biological Assemblies...")
    multimer_meta = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(pick_best_multimeric_pdb, acc, xlist) for acc, xlist in pdb_xrefs.items()]
        for fut in as_completed(futs):
            res_m = fut.result()
            if res_m is not None:
                multimer_meta.append(res_m)

    multimer_meta.sort(key=lambda x: x["uniprot_id"])
    print(f"[R2.3] Found {len(multimer_meta)} PAO1 proteins with multimeric PDB Assembly 1. Computing <5.0 A contacts...")

    ppi_bench_frames = []
    ppi_prot_audit = []
    for m in multimer_meta:
        acc = m["uniprot_id"]
        pdb_id = m["pdb_id"]
        try:
            contact_info = extract_ppi_interface_from_assembly(pdb_id, seq_map[acc], pdb_asm_cache, dist_cutoff=5.0)
        except Exception as e:
            print(f"  [Skip] {acc} ({pdb_id}): {e}")
            continue
        if contact_info is None:
            continue

        sub_r = df_res[(df_res["uniprot_id"] == acc) & (df_res["resseq"].isin(contact_info["covered_resseqs"]))].copy()
        if len(sub_r) < 30:
            continue
        sub_r["is_ppi_contact"] = sub_r["resseq"].isin(contact_info["interface_resseqs"]).astype(np.int8)
        n_pos = int(sub_r["is_ppi_contact"].sum())
        if n_pos < 3 or n_pos == len(sub_r):
            continue

        ppi_bench_frames.append(sub_r)
        ppi_prot_audit.append({
            **m,
            "n_covered_res": int(len(sub_r)),
            "n_ppi_interface_res": n_pos,
            "interface_frac_pct": round(n_pos / len(sub_r) * 100.0, 1),
        })

    df_ppi_audit = pd.DataFrame(ppi_prot_audit)
    df_ppi_audit.to_csv(os.path.join(tables_dir, "TableS3_PPI_PDB_Complex_Benchmark.csv"), index=False)

    ppi_eval = None
    ppi_eval_post2021 = None
    if ppi_bench_frames:
        df_ppi_bench = pd.concat(ppi_bench_frames, ignore_index=True)
        ppi_scores = make_5_scores(
            df_ppi_bench["p_protein"].to_numpy(dtype=np.float64),
            df_ppi_bench["wt_conservation"].to_numpy(dtype=np.float64),
            df_ppi_bench["plddt"].to_numpy(dtype=np.float64) / 100.0,
        )
        ppi_eval = evaluate_scores_cluster(
            df_ppi_bench["uniprot_id"].to_numpy(),
            df_ppi_bench["is_ppi_contact"].to_numpy(),
            ppi_scores,
        )

        # Also check PPI complexes released AFTER 2021-09-07 (zero leakage subset)
        post21_accs = set(df_ppi_audit.loc[~df_ppi_audit["pre_2021_cutoff"], "uniprot_id"])
        sub_post = df_ppi_bench[df_ppi_bench["uniprot_id"].isin(post21_accs)]
        if sub_post["uniprot_id"].nunique() >= 2 and sub_post["is_ppi_contact"].sum() > 0:
            ppi_eval_post2021 = evaluate_scores_cluster(
                sub_post["uniprot_id"].to_numpy(),
                sub_post["is_ppi_contact"].to_numpy(),
                make_5_scores(
                    sub_post["p_protein"].to_numpy(dtype=np.float64),
                    sub_post["wt_conservation"].to_numpy(dtype=np.float64),
                    sub_post["plddt"].to_numpy(dtype=np.float64) / 100.0,
                ),
            )

    r2_summary = {
        "pesto_cutoff_date": PESTO_CUTOFF_DATE,
        "leakage_counts_all174": df_leak["leakage_stratum"].value_counts().to_dict(),
        "leakage_counts_bench57": df_leak[df_leak["in_57_benchmark"]]["leakage_stratum"].value_counts().to_dict(),
        "leakage_stratified_3ch_benchmark": leakage_strata_eval,
        "lipid_validation_tm_proteins": lipid_eval,
        "lipid_validation_all174": lipid_all174_eval,
        "ppi_validation_all_complexes": ppi_eval,
        "ppi_validation_post2021_only": ppi_eval_post2021,
    }
    with open(os.path.join(rev_dir, "revision_R2_summary.json"), "w", encoding="utf-8") as f:
        json.dump(r2_summary, f, indent=2)

    # =========================================================================
    # CLEAN CONSOLE REPORT
    # =========================================================================
    print("\n" + "=" * 78)
    print(f"R2.1: PRE-{PESTO_CUTOFF_DATE} PDB DATA LEAKAGE AUDIT (MMseqs2)")
    print("=" * 78)
    print("All 174 proteins   :", r2_summary["leakage_counts_all174"])
    print("57 Benchmark prots :", r2_summary["leakage_counts_bench57"])
    for s_name, res_s in leakage_strata_eval.items():
        if not res_s:
            continue
        print(f"\n--- Stratum: {s_name} (n_prots={res_s['n_proteins']}, n_pos={res_s['n_pos']}/{res_s['n_total']}, prev={res_s['prevalence']:.3f}) ---")
        for m_name, st in res_s["metrics"].items():
            print(f"  {m_name:16s} | ROC={st['roc_auc']:.4f} {st['roc_ci']} | PR={st['pr_auc']:.4f} {st['pr_ci']} | MedPP_ROC={st['per_prot_roc_median']}")
        for comp, pst in res_s["paired"].items():
            if comp in ("CFIS vs PeSTo Only", "PeSTo x ESM-2 vs PeSTo Only"):
                print(f"  >> {comp}: dROC={pst['delta_roc']:+.4f} (p_cl={pst['p_roc_cluster']}), dPR={pst['delta_pr']:+.4f} ({pst['rel_pr_pct']:+.1f}%, p_cl={pst['p_pr_cluster']})")

    print("\n" + "=" * 78)
    print("R2.2: LIPID CHANNEL VALIDATION (UniProtKB Transmembrane / Intramembrane)")
    print("=" * 78)
    for lbl, ev in [("TM Proteins Only", lipid_eval), ("All 174 Proteins", lipid_all174_eval)]:
        if not ev:
            continue
        print(f"\n--- Lipid ({lbl}: n_prots={ev['n_proteins']}, n_pos={ev['n_pos']}/{ev['n_total']}, prev={ev['prevalence']:.3f}) ---")
        for m_name, st in ev["metrics"].items():
            print(f"  {m_name:16s} | ROC={st['roc_auc']:.4f} {st['roc_ci']} | PR={st['pr_auc']:.4f} {st['pr_ci']} | MedPP_ROC={st['per_prot_roc_median']}")
        for comp, pst in ev["paired"].items():
            print(f"  >> {comp}: dROC={pst['delta_roc']:+.4f} (p_cl={pst['p_roc_cluster']}, p_w={pst['p_roc_wilcoxon']}), dPR={pst['delta_pr']:+.4f} ({pst['rel_pr_pct']:+.1f}%, p_cl={pst['p_pr_cluster']})")

    print("\n" + "=" * 78)
    print("R2.3: PPI CHANNEL VALIDATION (Experimental Multimeric PDB Assembly 1, <5.0 A)")
    print("=" * 78)
    if ppi_eval:
        print(f"Total validated PPI complexes: {ppi_eval['n_proteins']} proteins ({ppi_eval['n_pos']}/{ppi_eval['n_total']} contact residues, prev={ppi_eval['prevalence']:.3f})")
        print(df_ppi_audit[["uniprot_id", "pdb_id", "method", "resolution", "release_date", "complex_type", "n_protein_chains_asm1", "n_ppi_interface_res", "interface_frac_pct"]].to_string(index=False))
        print("\n--- PPI Metrics (All Multimeric Complexes) ---")
        for m_name, st in ppi_eval["metrics"].items():
            print(f"  {m_name:16s} | ROC={st['roc_auc']:.4f} {st['roc_ci']} | PR={st['pr_auc']:.4f} {st['pr_ci']} | MedPP_ROC={st['per_prot_roc_median']}")
        for comp, pst in ppi_eval["paired"].items():
            print(f"  >> {comp}: dROC={pst['delta_roc']:+.4f} (p_cl={pst['p_roc_cluster']}, p_w={pst['p_roc_wilcoxon']}), dPR={pst['delta_pr']:+.4f} ({pst['rel_pr_pct']:+.1f}%, p_cl={pst['p_pr_cluster']})")
    if ppi_eval_post2021:
        print(f"\n--- PPI Post-2021 Complexes Only (n_prots={ppi_eval_post2021['n_proteins']}, n_pos={ppi_eval_post2021['n_pos']}/{ppi_eval_post2021['n_total']}) ---")
        for m_name, st in ppi_eval_post2021["metrics"].items():
            print(f"  {m_name:16s} | ROC={st['roc_auc']:.4f} | PR={st['pr_auc']:.4f}")

    print("\n[R2 COMPLETE] Saved revision_R2_summary.json, TableS2, and TableS3.")


if __name__ == "__main__":
    main()
