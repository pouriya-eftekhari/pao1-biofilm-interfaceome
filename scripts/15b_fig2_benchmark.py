"""
Step R6 — Standalone Figure 2 (Aligned 3-Ch Tier-2 Global ROC/PR + Full 5-Channel Validation):
  Applies Reviewer Major Comments 1, 3, 4, 6 & Minor Comment 1 (y-ticks strictly <= 1.0).
"""

import json
import os
import warnings
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import precision_recall_curve, roc_curve

warnings.filterwarnings("ignore")


def load_json(p):
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    paths = load_json(os.path.join(base_dir, "config.json"))["paths"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")

    df_t2 = pd.read_parquet(os.path.join(rev_dir, "benchmark57_full_tier2.parquet"))
    r1 = load_json(os.path.join(rev_dir, "revision_R1_summary.json"))
    r2 = load_json(os.path.join(rev_dir, "revision_R2_summary.json"))
    r3 = load_json(os.path.join(rev_dir, "revision_R3_summary.json"))
    r5 = load_json(os.path.join(rev_dir, "revision_R5_summary.json"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    y_true = df_t2["is_known_site"].astype(int).to_numpy()
    p_3ch = np.maximum.reduce([df_t2["p_ligand"], df_t2["p_ion"], df_t2["p_dna_rna"]]).astype(np.float64)
    c_mask = df_t2["masked_conservation"].to_numpy(dtype=np.float64)
    q_plddt = df_t2["plddt"].to_numpy(dtype=np.float64) / 100.0

    g3_m = r3["benchmarks"]["Global_3ch_Aligned"]["metrics"]
    plddt_m = r1["benchmarks"]["Global_3ch_Aligned"]["cluster_bootstrap_metrics"]["AlphaFold pLDDT Only"]

    curves = [
        ("CFIS_mask", "CFIS_mask (3-ch × C_mask × pLDDT)", p_3ch * c_mask * q_plddt, "#C53030", "-", 2.3),
        ("PeSTo x C_mask", "PeSTo × C_mask (no pLDDT)", p_3ch * c_mask, "#ED8936", "--", 1.8),
        ("PeSTo Only", "PeSTo Only (3-ch aligned)", p_3ch, "#2B6CB0", "--", 1.8),
        ("C_mask Only", "ESM-2 Only (C_mask)", c_mask, "#2F855A", "-.", 1.7),
        ("pLDDT", "AlphaFold Only (pLDDT)", q_plddt, "#718096", ":", 1.5),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.1), gridspec_kw={"width_ratios": [1.0, 1.0, 1.32]})

    # Panel A: Aligned 3-Channel Global ROC (Protein-level cluster 95% CIs)
    ax = axes[0]
    for key, disp, sc, col, ls, lw in curves:
        fpr, tpr, _ = roc_curve(y_true, sc)
        if key in g3_m:
            st = g3_m[key]
            lbl = f"{disp}\nAUC={st['roc_auc']:.3f} [{st['roc_ci'][0]:.3f}–{st['roc_ci'][1]:.3f}]"
        else:
            lbl = f"{disp}\nAUC={plddt_m['roc_auc']:.3f} [{plddt_m['roc_ci_low']:.3f}–{plddt_m['roc_ci_high']:.3f}]"
        ax.plot(fpr, tpr, color=col, linestyle=ls, linewidth=lw, label=lbl)

    ax.plot([0, 1], [0, 1], color="#CBD5E0", linestyle="--", linewidth=1.0)
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title("A. Aligned 3-Ch Global ROC (Cluster 95% CI)")
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.legend(frameon=False, loc="lower right", fontsize=6.9)

    # Panel B: Aligned 3-Channel Global PR
    ax2 = axes[1]
    prev = float(np.mean(y_true))
    for key, disp, sc, col, ls, lw in curves:
        prec, rec, _ = precision_recall_curve(y_true, sc)
        short = disp.split(" (")[0]
        if key in g3_m:
            st = g3_m[key]
            lbl = f"{short}: AP={st['pr_auc']:.3f} [{st['pr_ci'][0]:.3f}–{st['pr_ci'][1]:.3f}]"
        else:
            lbl = f"{short}: AP={plddt_m['pr_auc']:.3f} [{plddt_m['pr_ci_low']:.3f}–{plddt_m['pr_ci_high']:.3f}]"
        ax2.plot(rec, prec, color=col, linestyle=ls, linewidth=lw, label=lbl)

    ax2.axhline(prev, color="#CBD5E0", linestyle="--", linewidth=1.1, label=f"Random Baseline ({prev:.3f})")
    ax2.set_xlabel("Recall")
    ax2.set_ylabel("Precision")
    ax2.set_title("B. Aligned 3-Ch Precision–Recall (945 Sites)")
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.legend(frameon=False, loc="upper right", fontsize=7.2)

    # Panel C: Complete 5-Channel Validation + fpocket External Baseline (ticks strictly <= 1.0)
    ax3 = axes[2]
    b_lig = r3["benchmarks"]["Ligand_Active_Sites"]["metrics"]
    b_ion = r3["benchmarks"]["Metal_Ion_Sites"]["metrics"]
    b_dna = r3["benchmarks"]["DNA_Binding_Sites"]["metrics"]
    b_lip = r2["lipid_validation_tm_proteins"]["metrics"]
    b_ppi = r2["ppi_validation_all_complexes"]["metrics"]
    fp_roc = r5["fpocket_40prot_ligand_benchmark"]["metrics"]["fpocket Score"]["roc_auc"]

    ch_labels = ["Ligand\n(n=40)", "Ion\n(n=21)", "DNA\n(n=13)", "Lipid TM\n(n=38)", "PPI PDB\n(n=35)"]
    cfis_v = [b_lig["CFIS_mask"]["roc_auc"], b_ion["CFIS_mask"]["roc_auc"], b_dna["CFIS_mask"]["roc_auc"], b_lip["CFIS"]["roc_auc"], b_ppi["CFIS"]["roc_auc"]]
    pe_v = [b_lig["PeSTo x C_mask"]["roc_auc"], b_ion["PeSTo x C_mask"]["roc_auc"], b_dna["PeSTo x C_mask"]["roc_auc"], b_lip["PeSTo x ESM-2"]["roc_auc"], b_ppi["PeSTo x ESM-2"]["roc_auc"]]
    pesto_v = [b_lig["PeSTo Only"]["roc_auc"], b_ion["PeSTo Only"]["roc_auc"], b_dna["PeSTo Only"]["roc_auc"], b_lip["PeSTo Only"]["roc_auc"], b_ppi["PeSTo Only"]["roc_auc"]]
    esm_v = [b_lig["C_mask Only"]["roc_auc"], b_ion["C_mask Only"]["roc_auc"], b_dna["C_mask Only"]["roc_auc"], b_lip["ESM-2 Only"]["roc_auc"], b_ppi["ESM-2 Only"]["roc_auc"]]

    x = np.arange(len(ch_labels))
    w = 0.20
    ax3.bar(x - 1.5 * w, cfis_v, width=w, color="#C53030", edgecolor="white", label="CFIS")
    ax3.bar(x - 0.5 * w, pe_v, width=w, color="#ED8936", edgecolor="white", label="PeSTo × ESM-2")
    ax3.bar(x + 0.5 * w, pesto_v, width=w, color="#2B6CB0", edgecolor="white", label="PeSTo Only")
    ax3.bar(x + 1.5 * w, esm_v, width=w, color="#2F855A", edgecolor="white", label="ESM-2 Only")

    for i in range(len(ch_labels)):
        if i == 0:
            # Ligand: highlight top orange PeSTo x C_mask (0.913) in matching dark orange
            ax3.text(x[i] - 0.5 * w, pe_v[i] + 0.012, f"{pe_v[i]:.3f}", ha="center", va="bottom",
                     fontsize=7.0, fontweight="bold", color="#C05621")
        else:
            # All other channels: label red CFIS bar consistently (0.940, 0.763, 0.877, 0.868)
            ax3.text(x[i] - 1.5 * w, cfis_v[i] + 0.012, f"{cfis_v[i]:.3f}", ha="center", va="bottom",
                     fontsize=7.0, fontweight="bold", color="#9B2C2C")
        ax3.text(x[i] + 0.5 * w, pesto_v[i] + 0.012, f"{pesto_v[i]:.3f}", ha="center", va="bottom",
                 fontsize=6.7, color="#2B6CB0")

    ax3.scatter(
        [x[0]], [fp_roc], marker="D", s=48, color="#1A202C", edgecolor="white", linewidth=0.9,
        zorder=6, label=f"fpocket Score ({fp_roc:.3f})",
    )
    ax3.axhline(0.5, color="#CBD5E0", linestyle=":", linewidth=0.9, zorder=0)
    ax3.set_xticks(x)
    ax3.set_xticklabels(ch_labels, fontsize=8.2)
    ax3.set_ylim(0.42, 1.15)
    ax3.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax3.set_ylabel("ROC-AUC")
    ax3.set_title("C. Complete Five-Channel Validation")
    ax3.legend(frameon=False, loc="upper center", ncol=3, fontsize=7.0, columnspacing=0.65, handletextpad=0.35)

    fig.tight_layout(w_pad=1.8)
    out_png = os.path.join(paths["results_figures"], "Fig2_Benchmark_ROC_PR.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_png.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Fig 2 COMPLETE] Saved {out_png}")


if __name__ == "__main__":
    main()
