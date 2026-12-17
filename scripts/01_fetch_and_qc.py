"""
Step 1: Automated retrieval of the Pseudomonas aeruginosa PAO1 biofilm
and quorum-sensing sub-proteome, AlphaFold DB structural download,
pLDDT-based quality control, and automated Section 2.1 manuscript drafting.
"""

import json
import os
import time
import numpy as np
import pandas as pd
import requests
from tqdm import tqdm


def load_config():
    """Load centralized pipeline configuration relative to script location."""
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config_path = os.path.join(base_dir, "config.json")
    with open(config_path, "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def parse_ca_plddt(pdb_text):
    """Extract (residue_number, pLDDT) pairs from CA atoms in a PDB string."""
    residues = []
    seen = set()
    for line in pdb_text.splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            resseq = int(line[22:26].strip())
            if resseq not in seen:
                plddt = float(line[60:66].strip())
                residues.append((resseq, plddt))
                seen.add(resseq)
    residues.sort(key=lambda x: x[0])
    return residues


def trim_terminal_disorder(pdb_text, residues, min_plddt=50.0):
    """
    Trim disordered N- and C-terminal tails (pLDDT < min_plddt) while retaining
    internal loops for chain continuity and preserving original UniProt residue indices.
    """
    valid_res = [r for r, score in residues if score >= min_plddt]
    if not valid_res:
        return None, 0, 0, 0
    start_res, end_res = min(valid_res), max(valid_res)

    clean_lines = []
    for line in pdb_text.splitlines():
        if line.startswith("ATOM  "):
            resseq = int(line[22:26].strip())
            if start_res <= resseq <= end_res:
                clean_lines.append(line)
        elif line.startswith(("TER", "END")):
            clean_lines.append(line)

    trimmed_len = sum(1 for r, _ in residues if start_res <= r <= end_res)
    return "\n".join(clean_lines) + "\n", start_res, end_res, trimmed_len


def extract_protein_name(entry):
    """Safely extract recommended or submitted protein name from UniProt JSON."""
    desc = entry.get("proteinDescription", {})
    if "recommendedName" in desc:
        return desc["recommendedName"].get("fullName", {}).get("value", "Uncharacterized protein")
    if "submissionNames" in desc and desc["submissionNames"]:
        return desc["submissionNames"][0].get("fullName", {}).get("value", "Uncharacterized protein")
    return "Uncharacterized protein"


def write_methods_section_2_1(manuscript_dir, config, summary):
    """Auto-populate Section 2.1 of the English manuscript draft with exact QC counts."""
    qc = config["qc_thresholds"]
    pathways_str = " and ".join(config["kegg_pathways"])
    methods_text = f"""# Materials and Methods (Auto-Generated Draft)

## 2.1. Biofilm Sub-Proteome Curation and Structural Quality Control

To focus on core molecular machinery governing biofilm formation and cell-to-cell signaling in *{config['organism']}*, gene lists corresponding to the Biofilm Formation (`KEGG: pae02025`) and Quorum Sensing (`KEGG: pae02024`) pathways were programmatically retrieved via the KEGG REST API and cross-mapped to UniProtKB accessions. Across both pathways ({pathways_str}), {summary['kegg_unique_genes']} unique loci were identified, resolving to {summary['uniprot_unique_mapped']} non-redundant protein entries after deduplication prioritizing reviewed Swiss-Prot records and higher annotation scores.

To ensure native full-sequence processing without truncation within the contextual window of the ESM-2 protein language model, sequences outside the {qc['min_length']}–{qc['max_length']} amino acid range were excluded ({summary['excluded_by_length']} proteins removed; {summary['after_length_filter']} retained). Predicted three-dimensional structures were programmatically fetched from the AlphaFold Protein Structure Database (AFDB). Structures unavailable in AFDB ({summary['afdb_missing_or_error']} entries) or exhibiting low global structural confidence (mean pLDDT < {qc['min_mean_plddt']:.0f}; {summary['excluded_low_plddt']} entries) were discarded to minimize false-positive geometric interface predictions. For all passing models, disordered N- and C-terminal tails with per-residue pLDDT < {qc['terminal_trim_plddt']:.0f} were trimmed while preserving internal loops and original UniProt residue numbering to guarantee exact residue-level alignment between geometric and evolutionary features ({summary['excluded_short_after_trim']} entries excluded for falling below {qc['min_length']} residues post-trimming).

The final curated dataset comprised {summary['final_passed_proteins']} high-confidence structures spanning {summary['final_total_residues']:,} residues (mean pLDDT = {summary['mean_plddt_final_set']:.2f}). Curated functional annotations (active sites, binding sites, and DNA/metal/nucleotide-binding regions) were concurrently extracted from UniProtKB for {summary['proteins_with_known_sites']} proteins ({summary['total_known_site_records']} annotation records) to serve as an internal positive-control benchmark and novelty filter in downstream analyses.
"""
    out_path = os.path.join(manuscript_dir, "01_methods_draft.md")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(methods_text)
    print(f"[Manuscript Updated] Saved Section 2.1 draft to: {out_path}")


def main():
    base_dir, config = load_config()
    paths = config["paths"]
    qc_cfg = config["qc_thresholds"]

    meta_dir = paths["data_01_metadata"]
    pdb_raw_dir = paths["data_02_pdb_raw"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    manuscript_dir = paths["manuscript"]

    session = requests.Session()

    # 1. Fetch KEGG pathway gene lists
    pathway_genes = {}
    for pw in config["kegg_pathways"]:
        url = f"https://rest.kegg.jp/link/pae/{pw}"
        r = session.get(url, timeout=30)
        r.raise_for_status()
        for line in r.text.strip().splitlines():
            _, gene_id = line.split("\t")
            locus = gene_id.replace("pae:", "")
            pathway_genes.setdefault(locus, set()).add(pw)

    print(f"[KEGG] Unique PAO1 loci retrieved: {len(pathway_genes)}")

    # 2. Map KEGG PAO1 loci to UniProt accessions
    conv_r = session.get("https://rest.kegg.jp/conv/uniprot/pae", timeout=60)
    conv_r.raise_for_status()
    locus_to_uniprot = {}
    for line in conv_r.text.strip().splitlines():
        kegg_id, up_id = line.split("\t")
        locus = kegg_id.replace("pae:", "")
        acc = up_id.replace("up:", "")
        if locus in pathway_genes:
            locus_to_uniprot.setdefault(locus, []).append(acc)

    all_accs = sorted({acc for accs in locus_to_uniprot.values() for acc in accs})
    print(f"[Mapping] Initial UniProt accessions mapped: {len(all_accs)}")

    # 3. Query UniProt REST API for sequences, metadata, and curated functional sites
    target_features = {
        "Active site", "Binding site", "Site",
        "DNA binding", "Metal binding", "Nucleotide binding",
    }

    entries_raw = []
    known_sites_rows = []
    batch_size = 50

    for i in tqdm(range(0, len(all_accs), batch_size), desc="Fetching UniProt metadata"):
        batch = all_accs[i:i + batch_size]
        query = " OR ".join([f"accession:{a}" for a in batch])
        url = "https://rest.uniprot.org/uniprotkb/search"
        params = {"query": f"({query})", "format": "json", "size": 500}
        r = session.get(url, params=params, timeout=45)
        r.raise_for_status()

        for entry in r.json().get("results", []):
            acc = entry.get("primaryAccession")
            reviewed = entry.get("entryType", "").startswith("UniProtKB reviewed")
            score = entry.get("annotationScore", 0)
            seq = entry.get("sequence", {}).get("value", "")

            gene_name = ""
            locus_tag = ""
            for g in entry.get("genes", []):
                if not gene_name and "geneName" in g:
                    gene_name = g["geneName"].get("value", "")
                for ol in g.get("orderedLocusNames", []):
                    val = ol.get("value", "")
                    if val in pathway_genes:
                        locus_tag = val

            if not locus_tag:
                for loc, accs in locus_to_uniprot.items():
                    if acc in accs:
                        locus_tag = loc
                        break

            entries_raw.append({
                "uniprot_id": acc,
                "locus_tag": locus_tag,
                "gene_name": gene_name,
                "protein_name": extract_protein_name(entry),
                "pathways": ";".join(sorted(pathway_genes.get(locus_tag, set()))),
                "reviewed": reviewed,
                "annotation_score": score,
                "length": len(seq),
                "sequence": seq,
            })

            for feat in entry.get("features", []):
                ftype = feat.get("type", "")
                if ftype in target_features:
                    loc = feat.get("location", {})
                    start = loc.get("start", {}).get("value")
                    end = loc.get("end", {}).get("value")
                    if start is not None and end is not None:
                        known_sites_rows.append({
                            "uniprot_id": acc,
                            "feature_type": ftype,
                            "start": int(start),
                            "end": int(end),
                            "ligand": feat.get("ligand", {}).get("name", ""),
                            "description": feat.get("description", ""),
                        })
        time.sleep(0.2)

    # 4. Deduplicate per locus (Swiss-Prot priority) and apply sequence length bounds
    df_all = pd.DataFrame(entries_raw)
    df_all = (
        df_all.sort_values(
            by=["locus_tag", "reviewed", "annotation_score", "length"],
            ascending=[True, False, False, False],
        )
        .drop_duplicates(subset=["locus_tag"], keep="first")
        .reset_index(drop=True)
    )

    df_len_ok = df_all[
        (df_all["length"] >= qc_cfg["min_length"])
        & (df_all["length"] <= qc_cfg["max_length"])
    ].reset_index(drop=True)

    df_sites = pd.DataFrame(known_sites_rows)
    if not df_sites.empty:
        df_sites = df_sites[df_sites["uniprot_id"].isin(df_len_ok["uniprot_id"])].reset_index(drop=True)

    df_all.to_csv(os.path.join(meta_dir, "kegg_uniprot_all.csv"), index=False)
    df_len_ok.to_csv(os.path.join(meta_dir, "candidates_length_filtered.csv"), index=False)

    # 5. Download AlphaFold DB structures and perform pLDDT QC + terminal trimming
    qc_rows = []
    residue_plddt_rows = []

    for _, row in tqdm(df_len_ok.iterrows(), total=len(df_len_ok), desc="Fetching & QC AlphaFold DB"):
        acc = row["uniprot_id"]
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"

        try:
            r = session.get(api_url, timeout=20)
            if r.status_code != 200 or not r.json():
                qc_rows.append({**row.to_dict(), "afdb_found": False, "qc_pass": False, "reject_reason": "no_afdb"})
                continue

            af_meta = r.json()[0]
            pdb_url = af_meta["pdbUrl"]
            af_version = af_meta.get("latestVersion", "unknown")

            pdb_resp = session.get(pdb_url, timeout=30)
            pdb_resp.raise_for_status()
            pdb_text = pdb_resp.text

            # Save untouched raw PDB structure
            with open(os.path.join(pdb_raw_dir, f"{acc}.pdb"), "w", encoding="utf-8") as f:
                f.write(pdb_text)

            residues = parse_ca_plddt(pdb_text)
            mean_plddt = float(np.mean([s for _, s in residues]))

            if mean_plddt < qc_cfg["min_mean_plddt"]:
                qc_rows.append({
                    **row.to_dict(),
                    "afdb_found": True,
                    "af_version": af_version,
                    "mean_plddt": round(mean_plddt, 2),
                    "qc_pass": False,
                    "reject_reason": "low_plddt",
                })
                continue

            clean_pdb, start_res, end_res, trimmed_len = trim_terminal_disorder(
                pdb_text, residues, min_plddt=qc_cfg["terminal_trim_plddt"]
            )

            if clean_pdb is None or trimmed_len < qc_cfg["min_length"]:
                qc_rows.append({
                    **row.to_dict(),
                    "afdb_found": True,
                    "af_version": af_version,
                    "mean_plddt": round(mean_plddt, 2),
                    "qc_pass": False,
                    "reject_reason": "too_short_after_trim",
                })
                continue

            # Save trimmed PDB for PeSTo input
            with open(os.path.join(pdb_clean_dir, f"{acc}.pdb"), "w", encoding="utf-8") as f:
                f.write(clean_pdb)

            for resseq, score in residues:
                if start_res <= resseq <= end_res:
                    residue_plddt_rows.append({
                        "uniprot_id": acc,
                        "resseq": resseq,
                        "plddt": score,
                    })

            qc_rows.append({
                **row.to_dict(),
                "afdb_found": True,
                "af_version": af_version,
                "mean_plddt": round(mean_plddt, 2),
                "trim_start": start_res,
                "trim_end": end_res,
                "trimmed_length": trimmed_len,
                "qc_pass": True,
                "reject_reason": "pass",
            })

        except Exception as exc:
            qc_rows.append({
                **row.to_dict(),
                "afdb_found": False,
                "qc_pass": False,
                "reject_reason": f"error:{type(exc).__name__}",
            })

    # 6. Export final curated metadata, FASTA, residue pLDDT table, and QC summary
    df_qc = pd.DataFrame(qc_rows)
    df_pass = df_qc[df_qc["qc_pass"]].reset_index(drop=True)
    df_res_plddt = pd.DataFrame(residue_plddt_rows)

    df_qc.to_csv(os.path.join(meta_dir, "dataset_qc_full.csv"), index=False)
    df_pass.to_csv(os.path.join(meta_dir, "dataset_final_v1.csv"), index=False)
    df_res_plddt.to_parquet(os.path.join(meta_dir, "residue_plddt.parquet"), index=False)

    with open(os.path.join(meta_dir, "dataset_final_v1.fasta"), "w", encoding="utf-8") as f:
        for _, r in df_pass.iterrows():
            f.write(f">{r['uniprot_id']}|{r['locus_tag']}|{r['gene_name']}\n{r['sequence']}\n")

    if not df_sites.empty:
        df_sites_final = df_sites[df_sites["uniprot_id"].isin(df_pass["uniprot_id"])].reset_index(drop=True)
    else:
        df_sites_final = pd.DataFrame(columns=["uniprot_id", "feature_type", "start", "end", "ligand", "description"])
    df_sites_final.to_csv(os.path.join(meta_dir, "known_sites_final.csv"), index=False)

    summary = {
        "kegg_unique_genes": int(len(pathway_genes)),
        "uniprot_unique_mapped": int(len(df_all)),
        "after_length_filter": int(len(df_len_ok)),
        "excluded_by_length": int(len(df_all) - len(df_len_ok)),
        "afdb_missing_or_error": int((~df_qc["afdb_found"]).sum()),
        "excluded_low_plddt": int((df_qc["reject_reason"] == "low_plddt").sum()),
        "excluded_short_after_trim": int((df_qc["reject_reason"] == "too_short_after_trim").sum()),
        "final_passed_proteins": int(len(df_pass)),
        "final_total_residues": int(len(df_res_plddt)),
        "mean_plddt_final_set": round(float(df_pass["mean_plddt"].mean()), 2) if len(df_pass) else 0.0,
        "proteins_with_known_sites": int(df_sites_final["uniprot_id"].nunique()) if not df_sites_final.empty else 0,
        "total_known_site_records": int(len(df_sites_final)),
        "pathway_breakdown": df_pass["pathways"].value_counts().to_dict(),
    }

    with open(os.path.join(meta_dir, "dataset_qc_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # 7. Auto-populate Section 2.1 of the English manuscript
    write_methods_section_2_1(manuscript_dir, config, summary)

    print("\n=== STEP 1 QC SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
