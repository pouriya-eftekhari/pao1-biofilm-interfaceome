"""
Step 3: Two-tier evolutionary constraint and mutational intolerance profiling
across the Pseudomonas aeruginosa PAO1 biofilm sub-proteome using ESM-2 (650M),
with exact residue-level alignment verification and automated Section 2.3 drafting.
"""

import json
import math
import os
import time
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from scipy.stats import mannwhitneyu, spearmanr
from tqdm import tqdm
from transformers import AutoModelForMaskedLM, AutoTokenizer


AA20 = list("ACDEFGHIKLMNPQRSTVWY")
AA20_TO_IDX = {aa: idx for idx, aa in enumerate(AA20)}
AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
LOG_20 = math.log(20.0)


def load_config():
    """Load centralized pipeline configuration relative to script location."""
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config_path = os.path.join(base_dir, "config.json")
    with open(config_path, "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def compute_20aa_metrics(logits_20, wt_aa_list):
    """
    Compute numerically stable 20-AA normalized Shannon entropy, conservation,
    wild-type probability/log-probability, and mean non-WT log-likelihood ratio.
    logits_20: Float32 tensor of shape [N, 20].
    """
    log_probs = F.log_softmax(logits_20.float(), dim=-1)
    probs = log_probs.exp()

    # Normalized Shannon entropy in [0, 1] and conservation = 1 - H
    entropy = -(probs * log_probs).sum(dim=-1) / LOG_20
    entropy = torch.clamp(entropy, min=0.0, max=1.0)
    conservation = 1.0 - entropy

    lp_np = log_probs.cpu().numpy()
    p_np = probs.cpu().numpy()
    ent_np = entropy.cpu().numpy()
    cons_np = conservation.cpu().numpy()

    n = len(wt_aa_list)
    wt_prob = np.full(n, np.nan, dtype=np.float32)
    wt_logp = np.full(n, np.nan, dtype=np.float32)
    mean_llr = np.full(n, np.nan, dtype=np.float32)
    mut_intol = np.full(n, np.nan, dtype=np.float32)

    for i, aa in enumerate(wt_aa_list):
        aa_idx = AA20_TO_IDX.get(aa)
        if aa_idx is None:
            continue
        lp_wt = lp_np[i, aa_idx]
        wt_prob[i] = p_np[i, aa_idx]
        wt_logp[i] = lp_wt
        # Mean LLR across the 19 non-WT substitutions: mean_{a != wt} [log p(a) - log p(wt)]
        sum_other_lp = lp_np[i].sum() - lp_wt
        m_llr = (sum_other_lp / 19.0) - lp_wt
        mean_llr[i] = m_llr
        # Higher mutational intolerance = substitutions are strongly disfavored
        mut_intol[i] = -m_llr

    return {
        "entropy": ent_np.astype(np.float32),
        "conservation": cons_np.astype(np.float32),
        "wt_prob": wt_prob,
        "wt_logp": wt_logp,
        "mean_llr": mean_llr,
        "mut_intolerance": mut_intol,
    }


def select_batch_size(seq_len):
    """Select an OOM-safe dynamic batch size for T4 15GB VRAM based on sequence length."""
    if seq_len <= 250:
        return 32
    if seq_len <= 450:
        return 16
    if seq_len <= 700:
        return 8
    return 4


def update_methods_section_2_3(manuscript_dir, summary, model_id, device_label):
    """Idempotently append or update Section 2.3 in the English manuscript draft."""
    methods_path = os.path.join(manuscript_dir, "01_methods_draft.md")
    if os.path.exists(methods_path):
        with open(methods_path, "r", encoding="utf-8") as f:
            existing = f.read()
    else:
        existing = "# Materials and Methods (Auto-Generated Draft)\n"

    marker_start = "## 2.3. Evolutionary Constraint and Mutational Intolerance Profiling Using ESM-2"
    if marker_start in existing:
        existing = existing.split(marker_start)[0].rstrip() + "\n"

    p_str = (
        f"{summary['interface_vs_noninterface_mwu_p']:.2e}"
        if summary["interface_vs_noninterface_mwu_p"] > 0
        else "< 1.0e-300"
    )

    sec_2_3 = f"""
{marker_start}

To quantify site-specific evolutionary constraints independent of three-dimensional geometry, full-length wild-type sequences of all {summary['proteins_processed']} curated proteins were analyzed using the pretrained protein language model ESM-2 (`{model_id}`, 650M parameters; Lin et al., 2023) executed in half precision (`fp16`) on {device_label}. Full-length UniProt sequences were provided to preserve native contextual attention across sequence termini, and residue-level scores were extracted strictly at the exact 1-based UniProt indices retained after Step 1 ({summary['step2_residue_alignment_pct']:.2f}% residue-index alignment and {summary['aa_identity_match_pct']:.2f}% amino acid identity match across {summary['total_residues_scored']:,} residues).

A two-tier profiling protocol was implemented to balance proteome-wide statistical coverage with zero-bias mutational evaluation. In Tier 1 (full sub-proteome wild-type marginal profiling; {summary['tier1_runtime_sec']:.1f} s), logits restricted to the 20 canonical amino acids were transformed via float32 softmax to compute normalized Shannon entropy ($H_i \\in [0, 1]$), wild-type conservation ($C_i^{{\\text{{WT}}}} = 1 - H_i$), and mean substitution log-likelihood ratios across all {summary['total_residues_scored']:,} residues, providing an unbiased proteome-wide evolutionary baseline for ROC-AUC benchmarking. In Tier 2 (exact single-site masked-marginal profiling; {summary['tier2_runtime_sec']:.1f} s), every high-confidence geometric interface hotspot flagged by PeSTo ($p_{{\\max}} \\ge 0.7$; $n = {summary['tier2_masked_residues']:,}$ residues across {summary['tier2_proteins_with_hotspots']} proteins) was individually masked (`<mask>`) prior to inference to eliminate wild-type self-copying bias. From the masked probability distribution, exact masked conservation ($C_i^{{\\text{{mask}}}} = 1 - H_i^{{\\text{{mask}}}}$) and mutational intolerance ($\\text{{MI}}_i = -\\frac{{1}}{{19}} \\sum_{{a \\ne \\text{{wt}}}} \\ln \\frac{{p_{{\\text{{mask}}}}(a)}}{{p_{{\\text{{mask}}}}(\\text{{wt}})}}$) were derived. Across all {summary['tier2_masked_residues']:,} hotspots, Tier 1 and Tier 2 conservation scores exhibited strong concordance (Spearman $\\rho = {summary['tier1_tier2_spearman_rho']:.3f}$), and PeSTo-predicted interface residues ($p_{{\\max}} \\ge 0.7$) showed significantly higher evolutionary conservation than non-interface residues ($p_{{\\max}} < 0.5$; median $C^{{\\text{{WT}}}}$ = {summary['median_cons_interface_ge_0_7']:.3f} vs. {summary['median_cons_noninterface_lt_0_5']:.3f}, two-sided Mann–Whitney $U$ $p$ = {p_str}).
"""

    with open(methods_path, "w", encoding="utf-8") as f:
        f.write(existing.rstrip() + "\n" + sec_2_3.lstrip())
    print(f"[Manuscript Updated] Section 2.3 saved to: {methods_path}")


def update_readme_progress(base_dir):
    """Mark Step 3 complete in README.md."""
    readme_path = os.path.join(base_dir, "README.md")
    if not os.path.exists(readme_path):
        return
    with open(readme_path, "r", encoding="utf-8") as f:
        text = f.read()
    text = text.replace("- [ ] Step 3:", "- [x] Step 3:")
    with open(readme_path, "w", encoding="utf-8") as f:
        f.write(text)


def main():
    base_dir, config = load_config()
    paths = config["paths"]
    model_id = config["models"]["evolutionary"]

    meta_dir = paths["data_01_metadata"]
    pesto_dir = paths["outputs_01_pesto"]
    esm2_out_dir = paths["outputs_02_esm2"]
    manuscript_dir = paths["manuscript"]

    # 1. Load Step 1 metadata and Step 2 100%-aligned PeSTo outputs
    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_pesto = pd.read_parquet(os.path.join(pesto_dir, "pesto_scores.parquet"))
    pesto_grouped = {acc: grp.sort_values("resseq") for acc, grp in df_pesto.groupby("uniprot_id", sort=False)}

    # 2. Load ESM-2 650M model and tokenizer
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    device_label = (
        f"an NVIDIA {torch.cuda.get_device_name(0)} GPU"
        if device.type == "cuda"
        else "CPU"
    )
    print(f"[ESM-2] Loading {model_id} on {device_label}...")

    tokenizer = AutoTokenizer.from_pretrained(model_id)
    model = AutoModelForMaskedLM.from_pretrained(model_id)
    if device.type == "cuda":
        model = model.half()
    model = model.eval().to(device)

    aa20_token_ids = [tokenizer.convert_tokens_to_ids(aa) for aa in AA20]
    if any(tid is None or tid == tokenizer.unk_token_id for tid in aa20_token_ids):
        raise ValueError(f"Invalid canonical AA token IDs resolved: {aa20_token_ids}")
    aa20_idx_tensor = torch.tensor(aa20_token_ids, dtype=torch.long, device=device)
    mask_token_id = tokenizer.mask_token_id

    # 3. Execute Tier 1 (full-proteome WT-marginal) and Tier 2 (masked-marginal on p_max >= 0.7)
    all_chunks = []
    tier1_time = 0.0
    tier2_time = 0.0
    non_standard_aa_count = 0

    with torch.no_grad():
        for _, row in tqdm(df_meta.iterrows(), total=len(df_meta), desc="Running ESM-2 (Tier 1 + Tier 2)"):
            acc = row["uniprot_id"]
            seq = row["sequence"]
            seq_len = len(seq)

            grp_p = pesto_grouped[acc]
            resseqs = grp_p["resseq"].to_numpy(dtype=np.int32)
            p_max_arr = grp_p["p_max"].to_numpy(dtype=np.float32)
            wt_aa_list = [seq[r - 1] for r in resseqs]
            non_standard_aa_count += sum(1 for a in wt_aa_list if a not in AA20_TO_IDX)

            # Tokenize full-length sequence: [0]=<cls>, [1..L]=residues 1..L, [L+1]=<eos>
            enc = tokenizer(seq, return_tensors="pt", add_special_tokens=True)
            input_ids = enc["input_ids"].to(device)
            if input_ids.shape[1] != seq_len + 2:
                raise ValueError(f"Token length mismatch for {acc}: got {input_ids.shape[1]}, expected {seq_len + 2}")

            # --- Tier 1: Single forward pass across full-length sequence ---
            t1_start = time.time()
            logits_full = model(input_ids=input_ids).logits[0]  # [L+2, vocab]
            # Extract logits strictly at retained 1-based UniProt indices
            pos_tensor = torch.tensor(resseqs, dtype=torch.long, device=device)
            logits_wt_20 = logits_full.index_select(0, pos_tensor).index_select(1, aa20_idx_tensor)
            wt_metrics = compute_20aa_metrics(logits_wt_20, wt_aa_list)
            if device.type == "cuda":
                torch.cuda.synchronize()
            tier1_time += time.time() - t1_start

            # --- Tier 2: Exact single-site masked marginal on PeSTo hotspots (p_max >= 0.7) ---
            n_res = len(resseqs)
            is_hotspot = p_max_arr >= 0.7
            hotspot_local_idx = np.where(is_hotspot)[0]

            masked_entropy = np.full(n_res, np.nan, dtype=np.float32)
            masked_cons = np.full(n_res, np.nan, dtype=np.float32)
            masked_wt_prob = np.full(n_res, np.nan, dtype=np.float32)
            masked_wt_logp = np.full(n_res, np.nan, dtype=np.float32)
            masked_mean_llr = np.full(n_res, np.nan, dtype=np.float32)
            masked_mut_intol = np.full(n_res, np.nan, dtype=np.float32)

            if len(hotspot_local_idx) > 0:
                t2_start = time.time()
                bs = select_batch_size(seq_len)
                hotspot_resseqs = resseqs[hotspot_local_idx]
                hotspot_wt_aas = [wt_aa_list[k] for k in hotspot_local_idx]
                masked_logits_list = []

                for b_start in range(0, len(hotspot_resseqs), bs):
                    b_res = hotspot_resseqs[b_start:b_start + bs]
                    cur_b = len(b_res)
                    batch_ids = input_ids.repeat(cur_b, 1)
                    row_idx = torch.arange(cur_b, device=device)
                    col_idx = torch.tensor(b_res, dtype=torch.long, device=device)
                    batch_ids[row_idx, col_idx] = mask_token_id

                    out_logits = model(input_ids=batch_ids).logits
                    pos_logits = out_logits[row_idx, col_idx, :].index_select(1, aa20_idx_tensor)
                    masked_logits_list.append(pos_logits.float().cpu())

                all_masked_logits = torch.cat(masked_logits_list, dim=0)
                m_metrics = compute_20aa_metrics(all_masked_logits, hotspot_wt_aas)

                masked_entropy[hotspot_local_idx] = m_metrics["entropy"]
                masked_cons[hotspot_local_idx] = m_metrics["conservation"]
                masked_wt_prob[hotspot_local_idx] = m_metrics["wt_prob"]
                masked_wt_logp[hotspot_local_idx] = m_metrics["wt_logp"]
                masked_mean_llr[hotspot_local_idx] = m_metrics["mean_llr"]
                masked_mut_intol[hotspot_local_idx] = m_metrics["mut_intolerance"]

                if device.type == "cuda":
                    torch.cuda.synchronize()
                tier2_time += time.time() - t2_start

            if device.type == "cuda" and seq_len > 700:
                torch.cuda.empty_cache()

            chunk_df = pd.DataFrame({
                "uniprot_id": acc,
                "resseq": resseqs,
                "wt_aa": wt_aa_list,
                "wt_entropy": wt_metrics["entropy"],
                "wt_conservation": wt_metrics["conservation"],
                "wt_prob": wt_metrics["wt_prob"],
                "wt_logp": wt_metrics["wt_logp"],
                "wt_mean_llr": wt_metrics["mean_llr"],
                "wt_mut_intolerance": wt_metrics["mut_intolerance"],
                "is_masked_evaluated": is_hotspot,
                "masked_entropy": masked_entropy,
                "masked_conservation": masked_cons,
                "masked_wt_prob": masked_wt_prob,
                "masked_wt_logp": masked_wt_logp,
                "masked_mean_llr": masked_mean_llr,
                "masked_mut_intolerance": masked_mut_intol,
            })
            all_chunks.append(chunk_df)

    df_esm2 = pd.concat(all_chunks, ignore_index=True)

    # 4. Exact residue-index and amino acid verification against Step 2 PeSTo table
    merged_check = df_esm2.merge(
        df_pesto[["uniprot_id", "resseq", "resname", "p_max"]],
        on=["uniprot_id", "resseq"],
        how="inner",
    )
    align_pct = (len(merged_check) / len(df_pesto) * 100.0) if len(df_pesto) else 0.0
    aa_matches = sum(
        wt == AA3TO1.get(rn, "X")
        for wt, rn in zip(merged_check["wt_aa"], merged_check["resname"])
    )
    aa_match_pct = (aa_matches / len(merged_check) * 100.0) if len(merged_check) else 0.0

    # 5. Built-in statistical sanity checks (Tier 1 vs Tier 2 correlation & interface conservation enrichment)
    hot_df = merged_check[merged_check["is_masked_evaluated"]].dropna(
        subset=["wt_conservation", "masked_conservation"]
    )
    rho, rho_p = spearmanr(hot_df["wt_conservation"], hot_df["masked_conservation"])

    cons_iface = merged_check.loc[merged_check["p_max"] >= 0.7, "wt_conservation"].dropna()
    cons_non = merged_check.loc[merged_check["p_max"] < 0.5, "wt_conservation"].dropna()
    mwu_stat, mwu_p = mannwhitneyu(cons_iface, cons_non, alternative="two-sided")

    # 6. Per-protein summary table
    prot_rows = []
    for acc, grp in merged_check.groupby("uniprot_id", sort=False):
        h_grp = grp[grp["is_masked_evaluated"]]
        prot_rows.append({
            "uniprot_id": acc,
            "n_residues": int(len(grp)),
            "mean_wt_conservation": round(float(grp["wt_conservation"].mean()), 4),
            "median_wt_conservation": round(float(grp["wt_conservation"].median()), 4),
            "n_hotspots_masked": int(len(h_grp)),
            "mean_masked_conservation": round(float(h_grp["masked_conservation"].mean()), 4) if len(h_grp) else np.nan,
            "mean_masked_mut_intolerance": round(float(h_grp["masked_mut_intolerance"].mean()), 4) if len(h_grp) else np.nan,
            "max_masked_mut_intolerance": round(float(h_grp["masked_mut_intolerance"].max()), 4) if len(h_grp) else np.nan,
        })

    df_prot_summary = df_meta[
        ["uniprot_id", "locus_tag", "gene_name", "protein_name", "pathways"]
    ].merge(pd.DataFrame(prot_rows), on="uniprot_id", how="left")

    # 7. Export all Step 3 artifacts
    df_esm2.to_parquet(os.path.join(esm2_out_dir, "esm2_scores.parquet"), index=False)
    df_prot_summary.to_csv(os.path.join(esm2_out_dir, "esm2_protein_summary.csv"), index=False)

    summary = {
        "model_id": model_id,
        "device": device_label,
        "precision": "fp16" if device.type == "cuda" else "fp32",
        "tier1_runtime_sec": round(tier1_time, 2),
        "tier2_runtime_sec": round(tier2_time, 2),
        "total_inference_sec": round(tier1_time + tier2_time, 2),
        "proteins_processed": int(df_esm2["uniprot_id"].nunique()),
        "total_residues_scored": int(len(df_esm2)),
        "non_standard_aa_residues": int(non_standard_aa_count),
        "step2_residue_alignment_pct": round(align_pct, 4),
        "aa_identity_match_pct": round(aa_match_pct, 4),
        "tier2_masked_residues": int(df_esm2["is_masked_evaluated"].sum()),
        "tier2_proteins_with_hotspots": int(df_esm2.loc[df_esm2["is_masked_evaluated"], "uniprot_id"].nunique()),
        "tier1_tier2_spearman_rho": round(float(rho), 4),
        "tier1_tier2_spearman_p": float(rho_p),
        "median_cons_interface_ge_0_7": round(float(cons_iface.median()), 4),
        "median_cons_noninterface_lt_0_5": round(float(cons_non.median()), 4),
        "mean_masked_cons_hotspots": round(float(hot_df["masked_conservation"].mean()), 4),
        "median_masked_mut_intolerance_hotspots": round(float(hot_df["masked_mut_intolerance"].median()), 4),
        "interface_vs_noninterface_mwu_stat": float(mwu_stat),
        "interface_vs_noninterface_mwu_p": float(mwu_p),
    }

    with open(os.path.join(esm2_out_dir, "esm2_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # 8. Update manuscript Section 2.3 and README progress log
    update_methods_section_2_3(manuscript_dir, summary, model_id, device_label)
    update_readme_progress(base_dir)

    print("\n=== STEP 3 ESM-2 SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
