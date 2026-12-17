"""
Step 2: Five-channel geometric binding interface prediction across the curated
Pseudomonas aeruginosa PAO1 biofilm sub-proteome using the pretrained PeSTo
(i_v4_1) geometric transformer, residue-index verification against Step 1, and
automated Section 2.2 manuscript drafting.
"""

import inspect
import json
import os
import re
import sys
import time
import traceback
import warnings
import numpy as np
import pandas as pd
import torch as pt
from tqdm import tqdm

warnings.filterwarnings("ignore", category=FutureWarning)

PESTO_REPO = "/content/PeSTo"
PESTO_MODEL_SUBDIR = "model/save/i_v4_1_2021-09-07_11-21"


def load_config():
    """Load centralized pipeline configuration relative to script location."""
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config_path = os.path.join(base_dir, "config.json")
    with open(config_path, "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def resolve_channel_names(r_types):
    """
    Dynamically identify the exact biological meaning of each PeSTo output channel
    from config_data['r_types'] to prevent any channel-order mismatch.
    """
    channel_names = []
    mapping_log = []

    for idx, group in enumerate(r_types):
        tokens = {str(x).upper() for x in group}
        if {"ALA", "GLY", "VAL"} & tokens:
            name = "p_protein"
        elif {"DA", "DT", "DG", "DC", "A", "U", "G", "C"} & tokens:
            name = "p_dna_rna"
        elif {"MG", "CA", "ZN", "FE", "NA", "K", "MN", "CL"} & tokens:
            name = "p_ion"
        elif {"POPC", "PLM", "CLR", "PEF", "CDL", "MYR", "OLA", "STE"} & tokens:
            name = "p_lipid"
        else:
            name = "p_ligand"

        channel_names.append(name)
        mapping_log.append({
            "channel_index": idx,
            "column_name": name,
            "n_r_types": len(tokens),
            "sample_tokens": sorted(list(tokens))[:8],
        })

    if len(set(channel_names)) != len(channel_names):
        raise ValueError(f"Ambiguous PeSTo channel mapping detected: {mapping_log}")

    return channel_names, mapping_log


def parse_pdb_ca_residues(pdb_path):
    """Extract ordered (resseq, resname) from CA atoms as an alignment safeguard."""
    residues = []
    seen = set()
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                resseq = int(line[22:26].strip())
                resname = line[17:20].strip()
                if resseq not in seen:
                    residues.append((resseq, resname))
                    seen.add(resseq)
    return residues


def extract_residue_ids_from_structure(structure, M_tensor, pdb_path):
    """
    Map each residue column of PeSTo's atom-to-residue matrix M back to its exact
    UniProt residue index (resseq) and 3-letter residue name.
    """
    M_np = M_tensor.detach().cpu().numpy()
    n_residues = M_np.shape[1]

    resid_key = None
    for candidate in ("resid", "resseq", "resnum"):
        if candidate in structure:
            resid_key = candidate
            break

    resname_key = "resname" if "resname" in structure else None

    if resid_key is not None:
        resseqs = []
        resnames = []
        for j in range(n_residues):
            atom_idx = int(np.argmax(M_np[:, j]))
            raw_id = structure[resid_key][atom_idx]
            if isinstance(raw_id, bytes):
                raw_id = raw_id.decode("utf-8")
            resseq_int = int(re.sub(r"[^0-9\-]", "", str(raw_id)))
            resseqs.append(resseq_int)

            if resname_key is not None:
                rn = structure[resname_key][atom_idx]
                if isinstance(rn, bytes):
                    rn = rn.decode("utf-8")
                resnames.append(str(rn).strip())
            else:
                resnames.append("UNK")
        return resseqs, resnames

    ca_res = parse_pdb_ca_residues(pdb_path)
    if len(ca_res) != n_residues:
        raise ValueError(
            f"Residue count mismatch for {pdb_path}: M has {n_residues}, PDB CA has {len(ca_res)}"
        )
    return [r[0] for r in ca_res], [r[1] for r in ca_res]


def update_methods_section_2_2(manuscript_dir, summary, device_label):
    """Idempotently append or update Section 2.2 in the English manuscript draft."""
    methods_path = os.path.join(manuscript_dir, "01_methods_draft.md")
    if os.path.exists(methods_path):
        with open(methods_path, "r", encoding="utf-8") as f:
            existing = f.read()
    else:
        existing = "# Materials and Methods (Auto-Generated Draft)\n"

    marker_start = "## 2.2. Geometric Binding Interface Profiling Using PeSTo"
    if marker_start in existing:
        existing = existing.split(marker_start)[0].rstrip() + "\n"

    ch = summary["channel_stats_ge_0_5"]
    ch7 = summary["channel_stats_ge_0_7"]

    sec_2_2 = f"""
{marker_start}

Five-channel binding interface propensities were predicted across all {summary['proteins_processed']} quality-controlled structures ({summary['total_residues_scored']:,} residues) using the pretrained parameter-free geometric transformer PeSTo (`i_v4_1` checkpoint; Krapp et al., 2023). PeSTo operates directly on atomic coordinates and elemental identities via geometric attention over the 64 nearest atomic neighbors without explicit physicochemical surface parameterization, outputting calibrated per-residue binding probabilities (0–1) simultaneously for five molecular partner classes: protein–protein (`PPI`), nucleic acids (`DNA/RNA`), metal ions (`Ion`), small-molecule ligands (`Ligand`), and membrane lipids (`Lipid`).

Inference was executed locally in PyTorch on {device_label} across all terminal-trimmed structures while retaining original UniProt residue indices, achieving {summary['step1_residue_alignment_pct']:.2f}% exact residue-level alignment with the Step 1 quality-control table in {summary['inference_runtime_sec']:.1f} seconds. Residues exceeding the standard decision boundary ($p \\ge 0.5$) were quantified to characterize the global biofilm interfaceome landscape (PPI: {ch['p_protein']:,}; DNA/RNA: {ch['p_dna_rna']:,}; Ion: {ch['p_ion']:,}; Ligand: {ch['p_ligand']:,}; Lipid: {ch['p_lipid']:,} residues), whereas high-confidence interface hotspots ($p \\ge 0.7$; PPI: {ch7['p_protein']:,}; DNA/RNA: {ch7['p_dna_rna']:,}; Ion: {ch7['p_ion']:,}; Ligand: {ch7['p_ligand']:,}; Lipid: {ch7['p_lipid']:,} residues) were flagged for targeted masked-marginal evolutionary interrogation in Step 3.
"""

    with open(methods_path, "w", encoding="utf-8") as f:
        f.write(existing.rstrip() + "\n" + sec_2_2.lstrip())
    print(f"[Manuscript Updated] Section 2.2 saved to: {methods_path}")


def update_readme_progress(base_dir):
    """Mark Step 1 and Step 2 complete in README.md."""
    readme_path = os.path.join(base_dir, "README.md")
    if not os.path.exists(readme_path):
        return
    with open(readme_path, "r", encoding="utf-8") as f:
        text = f.read()
    text = text.replace("- [ ] Step 1:", "- [x] Step 1:")
    text = text.replace("- [ ] Step 2:", "- [x] Step 2:")
    with open(readme_path, "w", encoding="utf-8") as f:
        f.write(text)


def main():
    base_dir, config = load_config()
    paths = config["paths"]

    meta_dir = paths["data_01_metadata"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    pesto_out_dir = paths["outputs_01_pesto"]
    manuscript_dir = paths["manuscript"]

    save_path = os.path.join(PESTO_REPO, PESTO_MODEL_SUBDIR)
    if not os.path.isdir(save_path):
        raise FileNotFoundError(f"PeSTo pretrained model directory not found: {save_path}")

    ckpt_path = os.path.join(save_path, "model_ckpt.pt")
    if not os.path.isfile(ckpt_path):
        ckpt_path = os.path.join(save_path, "model.pt")
    if not os.path.isfile(ckpt_path):
        raise FileNotFoundError(f"No model checkpoint found in: {save_path}")

    # Import core PeSTo utilities from root repo first (matches official profiling.py)
    if PESTO_REPO not in sys.path:
        sys.path.insert(0, PESTO_REPO)

    from src.dataset import StructuresDataset, collate_batch_features
    from src.data_encoding import encode_structure, encode_features, extract_topology
    from src.structure import concatenate_chains

    # Then load checkpoint-specific config and Model definition
    if save_path not in sys.path:
        sys.path.insert(0, save_path)

    from config import config_model, config_data
    from model import Model

    # 1. Verify exact 5-channel ordering
    channel_names, mapping_log = resolve_channel_names(config_data["r_types"])
    print("[PeSTo] Verified 5-channel mapping from config_data['r_types']:")
    for item in mapping_log:
        print(f"  ch[{item['channel_index']}] -> {item['column_name']} (samples: {item['sample_tokens'][:5]})")

    # 2. Initialize model on GPU (or CPU fallback)
    device = pt.device("cuda" if pt.cuda.is_available() else "cpu")
    device_label = (
        f"an NVIDIA {pt.cuda.get_device_name(0)} GPU"
        if device.type == "cuda"
        else "CPU"
    )
    print(f"[PeSTo] Running inference on: {device_label}")

    model = Model(config_model)
    try:
        state_dict = pt.load(ckpt_path, map_location=pt.device("cpu"), weights_only=False)
    except TypeError:
        state_dict = pt.load(ckpt_path, map_location=pt.device("cpu"))
    model.load_state_dict(state_dict)
    model = model.eval().to(device)

    # Check whether encode_structure accepts device argument
    enc_has_device = "device" in inspect.signature(encode_structure).parameters
    feat_has_device = "device" in inspect.signature(encode_features).parameters

    # 3. Load Step 1 metadata and PDB list
    df_meta = pd.read_csv(os.path.join(meta_dir, "dataset_final_v1.csv"))
    df_plddt = pd.read_parquet(os.path.join(meta_dir, "residue_plddt.parquet"))

    pdb_filepaths = [
        os.path.join(pdb_clean_dir, f"{acc}.pdb")
        for acc in df_meta["uniprot_id"].tolist()
    ]
    missing_pdbs = [p for p in pdb_filepaths if not os.path.isfile(p)]
    if missing_pdbs:
        raise FileNotFoundError(f"Missing cleaned PDB files: {missing_pdbs[:5]}")

    sig = inspect.signature(StructuresDataset.__init__)
    if "with_preprocessing" in sig.parameters:
        dataset = StructuresDataset(pdb_filepaths, with_preprocessing=True)
    else:
        dataset = StructuresDataset(pdb_filepaths)

    # 4. Run inference with fail-fast safeguard
    all_rows = []
    failed_proteins = []
    t0 = time.time()

    with pt.no_grad():
        for i in tqdm(range(len(dataset)), desc="Running PeSTo 5-channel inference"):
            pdb_path = pdb_filepaths[i]
            acc = os.path.splitext(os.path.basename(pdb_path))[0]

            try:
                item = dataset[i]
                subunits = item[0] if isinstance(item, tuple) else item
                structure = (
                    concatenate_chains(subunits)
                    if isinstance(subunits, dict) and "xyz" not in subunits
                    else subunits
                )

                X, M = (
                    encode_structure(structure, device=device)
                    if enc_has_device
                    else encode_structure(structure)
                )
                q = (
                    encode_features(structure, device=device)[0]
                    if feat_has_device
                    else encode_features(structure)[0]
                )
                ids_topk, _, _, _, _ = extract_topology(X, 64)

                n_residues = M.shape[1]
                resseqs, resnames = extract_residue_ids_from_structure(structure, M, pdb_path)

                X_b, ids_b, q_b, M_b = collate_batch_features([[X, ids_topk, q, M]])
                z = model(
                    X_b.to(device),
                    ids_b.to(device),
                    q_b.to(device),
                    M_b.float().to(device),
                )
                probs = pt.sigmoid(z).detach().cpu().numpy()

                probs = probs[:n_residues, :]
                if probs.shape != (n_residues, len(channel_names)):
                    raise ValueError(f"Unexpected output shape {probs.shape} for {acc}")

                p_max = probs.max(axis=1)
                dom_idx = probs.argmax(axis=1)

                for r_idx in range(n_residues):
                    row_dict = {
                        "uniprot_id": acc,
                        "resseq": int(resseqs[r_idx]),
                        "resname": resnames[r_idx],
                    }
                    for c_idx, cname in enumerate(channel_names):
                        row_dict[cname] = float(probs[r_idx, c_idx])
                    row_dict["p_max"] = float(p_max[r_idx])
                    row_dict["dominant_channel"] = channel_names[int(dom_idx[r_idx])].replace("p_", "")
                    all_rows.append(row_dict)

            except Exception as exc:
                failed_proteins.append({"uniprot_id": acc, "error": f"{type(exc).__name__}: {exc}"})
                if len(failed_proteins) <= 3:
                    print(f"\n[ERROR on {acc}] {type(exc).__name__}: {exc}")
                    traceback.print_exc()
                # Abort early if the first 3 consecutive proteins fail
                if len(failed_proteins) >= 3 and len(all_rows) == 0:
                    raise RuntimeError("Aborting: first 3 structures failed consecutively. See traceback above.")

    runtime_sec = time.time() - t0
    df_pesto = pd.DataFrame(all_rows)

    if df_pesto.empty:
        raise RuntimeError("PeSTo produced zero scored residues. Check error log above.")

    # 5. Cross-check exact residue-level alignment against Step 1
    merged_check = df_pesto.merge(
        df_plddt[["uniprot_id", "resseq", "plddt"]],
        on=["uniprot_id", "resseq"],
        how="inner",
    )
    alignment_pct = (len(merged_check) / len(df_plddt) * 100.0) if len(df_plddt) else 0.0

    # 6. Build per-protein summary merged with metadata
    prot_agg_rows = []
    for acc, grp in df_pesto.groupby("uniprot_id"):
        rec = {
            "uniprot_id": acc,
            "n_residues": int(len(grp)),
            "max_p_any": round(float(grp["p_max"].max()), 4),
            "n_any_ge_0_5": int((grp["p_max"] >= 0.5).sum()),
            "n_any_ge_0_7": int((grp["p_max"] >= 0.7).sum()),
            "n_multi_channel_ge_0_5": int(((grp[channel_names] >= 0.5).sum(axis=1) >= 2).sum()),
        }
        for cname in channel_names:
            short = cname.replace("p_", "")
            rec[f"max_{short}"] = round(float(grp[cname].max()), 4)
            rec[f"n_{short}_ge_0_5"] = int((grp[cname] >= 0.5).sum())
            rec[f"n_{short}_ge_0_7"] = int((grp[cname] >= 0.7).sum())
        prot_agg_rows.append(rec)

    df_prot_summary = df_meta[
        ["uniprot_id", "locus_tag", "gene_name", "protein_name", "pathways", "mean_plddt"]
    ].merge(pd.DataFrame(prot_agg_rows), on="uniprot_id", how="left")

    # 7. Save outputs
    df_pesto.to_parquet(os.path.join(pesto_out_dir, "pesto_scores.parquet"), index=False)
    df_prot_summary.to_csv(os.path.join(pesto_out_dir, "pesto_protein_summary.csv"), index=False)

    summary = {
        "model_checkpoint": PESTO_MODEL_SUBDIR,
        "device": device_label,
        "inference_runtime_sec": round(runtime_sec, 2),
        "proteins_processed": int(df_pesto["uniprot_id"].nunique()),
        "proteins_failed": len(failed_proteins),
        "failed_details": failed_proteins,
        "total_residues_scored": int(len(df_pesto)),
        "step1_total_residues": int(len(df_plddt)),
        "step1_residue_alignment_pct": round(alignment_pct, 4),
        "channel_mapping": mapping_log,
        "channel_stats_ge_0_5": {c: int((df_pesto[c] >= 0.5).sum()) for c in channel_names},
        "channel_stats_ge_0_7": {c: int((df_pesto[c] >= 0.7).sum()) for c in channel_names},
        "proteins_with_channel_ge_0_7": {
            c: int(df_pesto.loc[df_pesto[c] >= 0.7, "uniprot_id"].nunique())
            for c in channel_names
        },
        "multichannel_overlap_residues_ge_0_5": int(((df_pesto[channel_names] >= 0.5).sum(axis=1) >= 2).sum()),
        "high_conf_any_residues_ge_0_7": int((df_pesto["p_max"] >= 0.7).sum()),
    }

    with open(os.path.join(pesto_out_dir, "pesto_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # 8. Update manuscript Section 2.2 and README progress log
    update_methods_section_2_2(manuscript_dir, summary, device_label)
    update_readme_progress(base_dir)

    print("\n=== STEP 2 PESTO SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
