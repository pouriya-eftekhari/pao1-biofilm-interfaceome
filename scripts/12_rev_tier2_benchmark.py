"""
Revision Step R3 (Q1 Major Revision Package — T4 GPU Required):
  Complete exact single-site masked-marginal ESM-2 (650M) scoring across ALL
  21,100 residues of the 57 UniProt-curated benchmark proteins (reusing already
  computed hotspot scores from Step 3 and checkpointing per protein), then
  benchmark CFIS_mask, PeSTo x C_mask, MI_mask, and CFIS_WT with protein-level
  cluster bootstrap (1,000 replicates) and per-protein Wilcoxon tests.
"""

import json
import math
import os
import time
import warnings
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from scipy.stats import spearmanr, wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score
from tqdm import tqdm
from transformers import AutoModelForMaskedLM, AutoTokenizer

warnings.filterwarnings("ignore")

AA20 = list("ACDEFGHIKLMNPQRSTVWY")
AA20_TO_IDX = {aa: idx for idx, aa in enumerate(AA20)}
LOG_20 = math.log(20.0)
BOOTSTRAP_N = 1000
RANDOM_SEED = 42


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def compute_20aa_metrics(logits_20, wt_aa_list):
    """Exact 20-AA normalized Shannon entropy, conservation (1 - H), and MI matching Step 3."""
    log_probs = F.log_softmax(logits_20.float(), dim=-1)
    probs = log_probs.exp()
    entropy = -(probs * log_probs).sum(dim=-1) / LOG_20
    entropy = torch.clamp(entropy, min=0.0, max=1.0)
    conservation = (1.0 - entropy).cpu().numpy().astype(np.float32)

    lp_np = log_probs.cpu().numpy()
    mut_intol = np.full(len(wt_aa_list), np.nan, dtype=np.float32)
    for i, aa in enumerate(wt_aa_list):
        idx = AA20_TO_IDX.get(aa)
        if idx is None:
            continue
        lp_wt = lp_np[i, idx]
        sum_other = lp_np[i].sum() - lp_wt
        mut_intol[i] = -((sum_other / 19.0) - lp_wt)
    return conservation, mut_intol


def select_batch_size(seq_len):
    if seq_len <= 250:
        return 32
    if seq_len <= 450:
        return 16
    if seq_len <= 700:
        return 8
    return 4


def build_feature_specific_masks(df_bench, df_sites):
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

        prots = {p for p, _ in pos_pairs}
        sub = df_bench[df_bench["uniprot_id"].isin(prots)].copy().reset_index(drop=True)
        y_vec = np.array(
            [(acc, r) in pos_pairs for acc, r in zip(sub["uniprot_id"], sub["resseq"])],
            dtype=np.int8,
        )
        masks[label] = {"df": sub, "y": y_vec, "channel": cfg["channel"]}
    return masks


def eval_tier2_scope(prot_ids, y_true, scores_dict, n_boot=BOOTSTRAP_N, seed=RANDOM_SEED):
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
        ("CFIS_mask", "CFIS_WT"),
        ("CFIS_mask", "PeSTo Only"),
        ("PeSTo x C_mask", "PeSTo Only"),
        ("PeSTo x C_mask", "PeSTo x C_WT"),
        ("PeSTo x MI_mask+", "PeSTo Only"),
        ("C_mask Only", "C_WT Only"),
        ("MI_mask Only", "C_mask Only"),
    ]
    paired = {}
    for k1, k2 in pairs:
        d_roc = boot_roc[k1] - boot_roc[k2]
        d_pr = boot_pr[k1] - boot_pr[k2]
        p_roc = 2.0 * min((np.sum(d_roc <= 0) + 1) / (n_boot + 1), (np.sum(d_roc >= 0) + 1) / (n_boot + 1))
        p_pr = 2.0 * min((np.sum(d_pr <= 0) + 1) / (n_boot + 1), (np.sum(d_pr >= 0) + 1) / (n_boot + 1))
        w_roc = float(wilcoxon(pp_roc[k1], pp_roc[k2]).pvalue) if not np.allclose(pp_roc[k1], pp_roc[k2]) else 1.0
        w_pr = float(wilcoxon(pp_pr[k1], pp_pr[k2]).pvalue) if not np.allclose(pp_pr[k1], pp_pr[k2]) else 1.0
        paired[f"{k1} vs {k2}"] = {
            "delta_roc": round(point[k1]["roc_auc"] - point[k2]["roc_auc"], 4),
            "p_roc_cluster": round(float(min(p_roc, 1.0)), 4),
            "p_roc_wilcoxon": round(w_roc, 5),
            "delta_pr": round(point[k1]["pr_auc"] - point[k2]["pr_auc"], 4),
            "rel_pr_pct": round((point[k1]["pr_auc"] - point[k2]["pr_auc"]) / point[k2]["pr_auc"] * 100.0, 2),
            "p_pr_cluster": round(float(min(p_pr, 1.0)), 4),
            "p_pr_wilcoxon": round(w_pr, 5),
        }

    return {
        "n_proteins": int(n_prots),
        "n_pos": int(y.sum()),
        "n_total": int(len(y)),
        "metrics": metrics,
        "paired": paired,
    }


def make_tier2_score_dict(p_arr, c_wt, c_mask, mi_mask, q_arr):
    mi_pos = np.clip(mi_mask, 0.0, None)
    return {
        "CFIS_mask": p_arr * c_mask * q_arr,
        "PeSTo x C_mask": p_arr * c_mask,
        "CFIS_WT": p_arr * c_wt * q_arr,
        "PeSTo x C_WT": p_arr * c_wt,
        "PeSTo x MI_mask+": p_arr * mi_pos,
        "PeSTo Only": p_arr,
        "C_mask Only": c_mask,
        "MI_mask Only": mi_mask,
        "C_WT Only": c_wt,
    }


def main():
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA GPU is required for Step R3. Switch Colab runtime to T4 GPU.")

    base_dir, config = load_config()
    paths = config["paths"]
    meta_dir = paths["data_01_metadata"]
    cfis_dir = paths["outputs_03_cfis"]
    tables_dir = paths["results_tables"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")
    cache_dir = os.path.join(rev_dir, "tier2_bench_cache")
    os.makedirs(cache_dir, exist_ok=True)

    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))
    seq_map = dict(zip(df_meta["uniprot_id"], df_meta["sequence"]))

    df_bench = df_res[df_res["protein_has_known_sites"]].copy().reset_index(drop=True)
    bench_prots = sorted(df_bench["uniprot_id"].unique())

    already_masked = int(df_bench["masked_conservation"].notna().sum())
    to_compute_total = int(df_bench["masked_conservation"].isna().sum())
    print(f"[R3] 57 Benchmark Proteins: {len(df_bench):,} total residues ({already_masked:,} already masked in Step 3; {to_compute_total:,} remaining).")

    # Load ESM-2 (650M) identically to Step 3
    model_id = config.get("esm2", {}).get("model_name", "facebook/esm2_t33_650M_UR50D")
    device = torch.device("cuda")
    print(f"[R3] Loading {model_id} in fp16 on {torch.cuda.get_device_name(0)}...")
    tokenizer = AutoTokenizer.from_pretrained(model_id)
    model = AutoModelForMaskedLM.from_pretrained(model_id, torch_dtype=torch.float16).to(device)
    model.eval()

    aa20_token_ids = torch.tensor(
        [tokenizer.convert_tokens_to_ids(aa) for aa in AA20],
        dtype=torch.long,
        device=device,
    )
    mask_token_id = tokenizer.mask_token_id

    # Quick parity check against Step 3 on 5 already-masked residues
    first_acc = bench_prots[0]
    sub0 = df_bench[(df_bench["uniprot_id"] == first_acc) & (df_bench["masked_conservation"].notna())].head(5)
    if len(sub0) > 0:
        seq0 = seq_map[first_acc]
        enc0 = tokenizer(seq0, return_tensors="pt", add_special_tokens=True)
        base_ids0 = enc0["input_ids"][0]
        resseqs0 = sub0["resseq"].astype(int).tolist()
        batch_ids0 = base_ids0.unsqueeze(0).repeat(len(resseqs0), 1)
        for bi, rs in enumerate(resseqs0):
            batch_ids0[bi, rs] = mask_token_id
        with torch.no_grad():
            out0 = model(input_ids=batch_ids0.to(device)).logits
        idx_r = torch.arange(len(resseqs0), device=device)
        idx_p = torch.tensor(resseqs0, dtype=torch.long, device=device)
        logits_20_0 = out0[idx_r, idx_p][:, aa20_token_ids]
        c_chk, mi_chk = compute_20aa_metrics(logits_20_0, sub0["wt_aa"].tolist())
        max_c_diff = float(np.max(np.abs(c_chk - sub0["masked_conservation"].to_numpy())))
        max_mi_diff = float(np.max(np.abs(mi_chk - sub0["masked_mut_intolerance"].to_numpy())))
        print(f"[R3 Parity Check vs Step 3] max |dC_mask| = {max_c_diff:.6f} | max |dMI_mask| = {max_mi_diff:.6f}")

    # Run single-site masking per protein with resume checkpointing
    t0 = time.time()
    all_prot_frames = []
    for acc in tqdm(bench_prots, desc="R3 Tier-2 Full 57-Protein Masking"):
        ckpt_path = os.path.join(cache_dir, f"{acc}_tier2.parquet")
        if os.path.isfile(ckpt_path):
            all_prot_frames.append(pd.read_parquet(ckpt_path))
            continue

        sub = df_bench[df_bench["uniprot_id"] == acc].copy().reset_index(drop=True)
        need_mask = sub["masked_conservation"].isna()
        if need_mask.any():
            seq = seq_map[acc]
            enc = tokenizer(seq, return_tensors="pt", add_special_tokens=True)
            base_ids = enc["input_ids"][0]
            bs = select_batch_size(len(seq))

            need_indices = np.where(need_mask.to_numpy())[0]
            resseqs_need = sub.loc[need_indices, "resseq"].astype(int).tolist()
            wt_aas_need = sub.loc[need_indices, "wt_aa"].tolist()

            c_vals = np.empty(len(need_indices), dtype=np.float32)
            mi_vals = np.empty(len(need_indices), dtype=np.float32)

            for start_i in range(0, len(need_indices), bs):
                end_i = min(start_i + bs, len(need_indices))
                chunk_rs = resseqs_need[start_i:end_i]
                chunk_aa = wt_aas_need[start_i:end_i]
                cur_b = len(chunk_rs)

                batch_ids = base_ids.unsqueeze(0).repeat(cur_b, 1)
                for bi, rs in enumerate(chunk_rs):
                    batch_ids[bi, rs] = mask_token_id

                with torch.no_grad():
                    logits = model(input_ids=batch_ids.to(device)).logits
                row_idx = torch.arange(cur_b, device=device)
                pos_idx = torch.tensor(chunk_rs, dtype=torch.long, device=device)
                logits_20 = logits[row_idx, pos_idx][:, aa20_token_ids]
                c_b, mi_b = compute_20aa_metrics(logits_20, chunk_aa)
                c_vals[start_i:end_i] = c_b
                mi_vals[start_i:end_i] = mi_b

            sub.loc[need_indices, "masked_conservation"] = c_vals
            sub.loc[need_indices, "masked_mut_intolerance"] = mi_vals

        sub_out = sub[["uniprot_id", "resseq", "wt_aa", "masked_conservation", "masked_mut_intolerance"]].copy()
        sub_out.to_parquet(ckpt_path, index=False)
        all_prot_frames.append(sub_out)

    elapsed = time.time() - t0
    df_t2_all = pd.concat(all_prot_frames, ignore_index=True)

    # Merge full Tier-2 scores back onto df_bench cleanly
    df_full = df_bench.drop(columns=["masked_conservation", "masked_mut_intolerance"]).merge(
        df_t2_all[["uniprot_id", "resseq", "masked_conservation", "masked_mut_intolerance"]],
        on=["uniprot_id", "resseq"],
        how="inner",
    )
    assert len(df_full) == len(df_bench), "Merge count mismatch!"
    assert df_full["masked_conservation"].isna().sum() == 0, "NaNs remain in masked_conservation!"
    assert df_full["masked_mut_intolerance"].isna().sum() == 0, "NaNs remain in masked_mut_intolerance!"

    df_full.to_parquet(os.path.join(rev_dir, "benchmark57_full_tier2.parquet"), index=False)

    # Global WT vs Masked correlation across ALL 21,100 benchmark residues
    rho_wt_mask, _ = spearmanr(df_full["wt_conservation"], df_full["masked_conservation"])
    rho_c_mi, _ = spearmanr(df_full["masked_conservation"], df_full["masked_mut_intolerance"])

    # Evaluate across all 5 benchmark scopes
    p_3ch = np.maximum.reduce([
        df_full["p_ligand"].to_numpy(dtype=np.float64),
        df_full["p_ion"].to_numpy(dtype=np.float64),
        df_full["p_dna_rna"].to_numpy(dtype=np.float64),
    ])
    p_5ch = df_full["p_max"].to_numpy(dtype=np.float64)
    c_wt = df_full["wt_conservation"].to_numpy(dtype=np.float64)
    c_mask = df_full["masked_conservation"].to_numpy(dtype=np.float64)
    mi_mask = df_full["masked_mut_intolerance"].to_numpy(dtype=np.float64)
    q_plddt = df_full["plddt"].to_numpy(dtype=np.float64) / 100.0
    y_glob = df_full["is_known_site"].astype(int).to_numpy()
    pids_glob = df_full["uniprot_id"].to_numpy()

    scopes = [
        ("Global_3ch_Aligned", pids_glob, y_glob, make_tier2_score_dict(p_3ch, c_wt, c_mask, mi_mask, q_plddt)),
        ("Global_5ch_Original", pids_glob, y_glob, make_tier2_score_dict(p_5ch, c_wt, c_mask, mi_mask, q_plddt)),
    ]
    feat_masks = build_feature_specific_masks(df_full, df_sites)
    for label, info in feat_masks.items():
        ch = info["channel"]
        sub = info["df"]
        scopes.append((
            label,
            sub["uniprot_id"].to_numpy(),
            info["y"],
            make_tier2_score_dict(
                sub[f"p_{ch}"].to_numpy(dtype=np.float64),
                sub["wt_conservation"].to_numpy(dtype=np.float64),
                sub["masked_conservation"].to_numpy(dtype=np.float64),
                sub["masked_mut_intolerance"].to_numpy(dtype=np.float64),
                sub["plddt"].to_numpy(dtype=np.float64) / 100.0,
            ),
        ))

    r3_results = {}
    csv_rows = []
    for s_name, pids, y_v, s_dict in scopes:
        res_s = eval_tier2_scope(pids, y_v, s_dict)
        r3_results[s_name] = res_s
        for m_name, st in res_s["metrics"].items():
            csv_rows.append({
                "scope": s_name,
                "predictor": m_name,
                "roc_auc": st["roc_auc"],
                "roc_ci_low": st["roc_ci"][0],
                "roc_ci_high": st["roc_ci"][1],
                "pr_auc": st["pr_auc"],
                "pr_ci_low": st["pr_ci"][0],
                "pr_ci_high": st["pr_ci"][1],
                "per_prot_roc_median": st["per_prot_roc_median"],
                "per_prot_pr_median": st["per_prot_pr_median"],
            })

    pd.DataFrame(csv_rows).to_csv(os.path.join(tables_dir, "TableR3_Tier2_Benchmark.csv"), index=False)

    r3_summary = {
        "runtime_sec": round(elapsed, 2),
        "total_benchmark_residues_masked": int(len(df_full)),
        "spearman_wt_vs_masked_21100": round(float(rho_wt_mask), 4),
        "spearman_cmask_vs_mimask_21100": round(float(rho_c_mi), 4),
        "benchmarks": r3_results,
    }
    with open(os.path.join(rev_dir, "revision_R3_summary.json"), "w", encoding="utf-8") as f:
        json.dump(r3_summary, f, indent=2)

    # Clean console summary
    print("\n" + "=" * 78)
    print(f"R3: FULL TIER-2 (CFIS_mask & MI_mask) BENCHMARK ON ALL 57 PROTEINS ({elapsed/60:.1f} min)")
    print("=" * 78)
    print(f"Spearman(C_WT, C_mask) across 21,100 residues  : rho = {rho_wt_mask:.4f}")
    print(f"Spearman(C_mask, MI_mask) across 21,100 residues: rho = {rho_c_mi:.4f}")

    for s_name, res_s in r3_results.items():
        print(f"\n--- {s_name} (n_prots={res_s['n_proteins']}, n_pos={res_s['n_pos']}/{res_s['n_total']}) ---")
        for m_name, st in res_s["metrics"].items():
            print(f"  {m_name:18s} | ROC={st['roc_auc']:.4f} {st['roc_ci']} | PR={st['pr_auc']:.4f} {st['pr_ci']} | MedPP_PR={st['per_prot_pr_median']:.4f}")
        print("  Paired Tests (Cluster Bootstrap / Wilcoxon):")
        for comp, pst in res_s["paired"].items():
            print(f"    {comp:32s}: dROC={pst['delta_roc']:+.4f} (p_cl={pst['p_roc_cluster']}, p_w={pst['p_roc_wilcoxon']}) | dPR={pst['delta_pr']:+.4f} ({pst['rel_pr_pct']:+.1f}%, p_cl={pst['p_pr_cluster']}, p_w={pst['p_pr_wilcoxon']})")

    print("\n[R3 COMPLETE] Saved benchmark57_full_tier2.parquet, revision_R3_summary.json, TableR3_Tier2_Benchmark.csv.")


if __name__ == "__main__":
    main()
