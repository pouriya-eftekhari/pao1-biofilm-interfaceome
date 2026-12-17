"""
Step R6 — Standalone Supplementary Figure S1 (Visual Bugfix):
  Fixes Panel C red-line/bar-label collisions (places tall-bar labels cleanly
  inside bar base) and Panel D pqsH/legend collision (lifts legend into top
  headroom matching Panel B + consistent half-up rounding for PhzE1 D=0.84).
"""

import json
import os
import warnings
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def load_json(p):
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def fmt_2dec(val):
    return f"{val + 1e-9:.2f}"


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    paths = load_json(os.path.join(base_dir, "config.json"))["paths"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")

    r1 = load_json(os.path.join(rev_dir, "revision_R1_summary.json"))
    r2 = load_json(os.path.join(rev_dir, "revision_R2_summary.json"))
    r3 = load_json(os.path.join(rev_dir, "revision_R3_summary.json"))
    r4 = load_json(os.path.join(rev_dir, "revision_R4_summary.json"))
    r5 = load_json(os.path.join(rev_dir, "revision_R5_summary.json"))

    df_pfp = pd.read_csv(os.path.join(rev_dir, "surface_patches_with_fpocket.csv"))
    df_sel = pd.read_csv(os.path.join(paths["results_tables"], "TableS5_Human_Homology_Essentiality_All174.csv"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.4))

    # =========================================================================
    # PANEL A: Full Ablation + Tier 2 + fpocket on Ligand/Active Sites (PR-AUC)
    # =========================================================================
    ax = axes[0, 0]
    m3 = r3["benchmarks"]["Ligand_Active_Sites"]["metrics"]
    m1 = r1["benchmarks"]["Ligand_Active_Sites"]["cluster_bootstrap_metrics"]
    m5 = r5["fpocket_40prot_ligand_benchmark"]["metrics"]

    items_a = [
        ("PeSTo × C_mask (no pLDDT)", m3["PeSTo x C_mask"]["pr_auc"], m3["PeSTo x C_mask"]["pr_ci"], "#C53030"),
        ("PeSTo × MI_mask+", m3["PeSTo x MI_mask+"]["pr_auc"], m3["PeSTo x MI_mask+"]["pr_ci"], "#DD6B20"),
        ("PeSTo × C_WT (no pLDDT)", m3["PeSTo x C_WT"]["pr_auc"], m3["PeSTo x C_WT"]["pr_ci"], "#ED8936"),
        ("CFIS_mask (× pLDDT)", m3["CFIS_mask"]["pr_auc"], m3["CFIS_mask"]["pr_ci"], "#E53E3E"),
        ("CFIS_WT (× pLDDT)", m3["CFIS_WT"]["pr_auc"], m3["CFIS_WT"]["pr_ci"], "#F56565"),
        ("PeSTo Only", m3["PeSTo Only"]["pr_auc"], m3["PeSTo Only"]["pr_ci"], "#2B6CB0"),
        ("PeSTo × pLDDT", m1["PeSTo x pLDDT"]["pr_auc"], [m1["PeSTo x pLDDT"]["pr_ci_low"], m1["PeSTo x pLDDT"]["pr_ci_high"]], "#63B3ED"),
        ("ESM-2 Only (C_mask)", m3["C_mask Only"]["pr_auc"], m3["C_mask Only"]["pr_ci"], "#2F855A"),
        ("fpocket Score", m5["fpocket Score"]["pr_auc"], m5["fpocket Score"]["pr_ci"], "#4A5568"),
        ("fpocket Druggability", m5["fpocket Druggability"]["pr_auc"], m5["fpocket Druggability"]["pr_ci"], "#A0AEC0"),
    ][::-1]

    yp = np.arange(len(items_a))
    vals = [x[1] for x in items_a]
    err_lo = [max(0.0, x[1] - x[2][0]) for x in items_a]
    err_hi = [max(0.0, x[2][1] - x[1]) for x in items_a]
    cols = [x[3] for x in items_a]

    ax.barh(yp, vals, color=cols, alpha=0.88, edgecolor="white", height=0.70)
    ax.errorbar(vals, yp, xerr=[err_lo, err_hi], fmt="none", ecolor="#1A202C", elinewidth=1.0, capsize=2.5, zorder=4)
    for i, (lbl, v, ci, _) in enumerate(items_a):
        ax.text(ci[1] + 0.010, i, f"{v:.3f}", va="center", fontsize=7.8,
                fontweight="bold" if i >= 8 else "normal", color="#1A202C")

    ax.axvline(0.0215, color="#CBD5E0", linestyle="--", linewidth=1.0, zorder=0)
    ax.set_yticks(yp)
    ax.set_yticklabels([x[0] for x in items_a], fontsize=8.0)
    ax.set_xlabel("PR-AUC (Protein-Level Cluster 95% CI)")
    ax.set_title("A. Ligand Ablation, Tier-2 Masking & fpocket Baseline (n = 40)")
    ax.set_xlim(0.0, 0.56)

    # =========================================================================
    # PANEL B: Pre-2021 PDB Data Leakage Audit & Post-2021 PPI Generalization
    # =========================================================================
    ax2 = axes[0, 1]
    l_seen = r2["leakage_stratified_3ch_benchmark"]["Exact_Seen_ge90"]["metrics"]
    l_unseen = r2["leakage_stratified_3ch_benchmark"]["No_Exact_PDB_lt90"]["metrics"]
    l_post21 = r2["ppi_validation_post2021_only"]["metrics"]

    strata = [
        "3-Ch Bench:\nExact PDB ≥90%\n(n=29)",
        "3-Ch Bench:\nNo Exact PDB <90%\n(n=28)",
        "Post-2021 PPI:\n2022–2026 PDBs\n(n=8; 5 <90% ID)",
    ]
    cfis_roc = [l_seen["CFIS"]["roc_auc"], l_unseen["CFIS"]["roc_auc"], l_post21["CFIS"]["roc_auc"]]
    pe_roc = [l_seen["PeSTo x ESM-2"]["roc_auc"], l_unseen["PeSTo x ESM-2"]["roc_auc"], l_post21["PeSTo x ESM-2"]["roc_auc"]]
    pesto_roc = [l_seen["PeSTo Only"]["roc_auc"], l_unseen["PeSTo Only"]["roc_auc"], l_post21["PeSTo Only"]["roc_auc"]]
    esm_roc = [l_seen["ESM-2 Only"]["roc_auc"], l_unseen["ESM-2 Only"]["roc_auc"], l_post21["ESM-2 Only"]["roc_auc"]]

    xb = np.arange(len(strata))
    w = 0.20
    ax2.bar(xb - 1.5*w, cfis_roc, width=w, color="#C53030", edgecolor="white", label="CFIS")
    ax2.bar(xb - 0.5*w, pe_roc, width=w, color="#ED8936", edgecolor="white", label="PeSTo × ESM-2")
    ax2.bar(xb + 0.5*w, pesto_roc, width=w, color="#2B6CB0", edgecolor="white", label="PeSTo Only")
    ax2.bar(xb + 1.5*w, esm_roc, width=w, color="#2F855A", edgecolor="white", label="ESM-2 Only")

    for i in range(len(strata)):
        ax2.text(xb[i] - 1.5*w, cfis_roc[i] + 0.012, f"{cfis_roc[i]:.3f}", ha="center", va="bottom",
                 fontsize=7.3, fontweight="bold", color="#9B2C2C")
        ax2.text(xb[i] + 0.5*w, pesto_roc[i] + 0.012, f"{pesto_roc[i]:.3f}", ha="center", va="bottom",
                 fontsize=7.1, color="#2B6CB0")

    ax2.text(
        1.0, 0.445, "No-Exact-PDB PR Gain:\nPeSTo×ESM-2: +12.1% vs. PeSTo\n(vs. +1.2% on Exact-PDB Seen)",
        ha="center", va="bottom", fontsize=7.2, color="#2D3748",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFFBEB", "edgecolor": "#F6AD55", "alpha": 0.95},
    )
    ax2.axhline(0.5, color="#CBD5E0", linestyle=":", linewidth=1.0)
    ax2.set_xticks(xb)
    ax2.set_xticklabels(strata, fontsize=8.0)
    ax2.set_ylim(0.40, 1.09)
    ax2.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax2.spines["left"].set_bounds(0.40, 1.0)
    ax2.set_ylabel("ROC-AUC")
    ax2.set_title("B. Pre-2021 PDB Leakage & Post-2021 Temporal Audit")
    ax2.legend(frameon=False, loc="upper right", ncol=2, fontsize=7.4)

    # =========================================================================
    # PANEL C: Clustering Sensitivity (FIXED — ZERO LINE/TEXT COLLISIONS!)
    # =========================================================================
    ax3 = axes[1, 0]
    reg_list = [r for r in r4["clustering_sensitivity"] if r["regime"] != "DBSCAN_8A_min3_p0.7"]
    short_names = {
        "Baseline_CC_8A_p0.7": "CC 8Å\n(p≥0.7)",
        "AvgLinkage_10A_p0.7": "AvgLink\n10Å",
        "AvgLinkage_12A_p0.7": "AvgLink\n12Å",
        "CC_6A_p0.7": "CC 6Å\n(p≥0.7)",
        "CC_10A_p0.7": "CC 10Å\n(p≥0.7)",
        "CC_8A_p0.6": "CC 8Å\n(p≥0.6)",
        "CC_8A_p0.8": "CC 8Å\n(p≥0.8)",
    }
    xc = np.arange(len(reg_list))
    max_sz = [r["max_size"] for r in reg_list]
    gt50 = [r["patches_gt_50aa"] for r in reg_list]
    rhos = [r["spearman_vs_baseline"] for r in reg_list]

    bar_cols_c = ["#2F855A" if "AvgLink" in r["regime"] else "#4299E1" for r in reg_list]
    ax3.bar(xc, max_sz, width=0.58, color=bar_cols_c, alpha=0.88, edgecolor="white", label="Max Patch Size (aa)", zorder=2)

    for i, (ms, g50) in enumerate(zip(max_sz, gt50)):
        if ms >= 100:
            # Place tall CC bar labels cleanly inside lower base (well below red line)
            ax3.text(i, 22, f"{ms} aa\n({g50} >50)", ha="center", va="bottom",
                     fontsize=7.2, fontweight="bold", color="white", zorder=3)
        else:
            # Short AvgLink bars sit far below red line (~y=145)
            ax3.text(i, ms + 8, f"{ms} aa\n(0 >50)", ha="center", va="bottom",
                     fontsize=7.3, fontweight="bold", color="#22543D", zorder=3)

    ax3.set_xticks(xc)
    ax3.set_xticklabels([short_names[r["regime"]] for r in reg_list], fontsize=7.8)
    ax3.set_ylabel("Max 3D Patch Size (residues)", color="#2B6CB0")
    ax3.set_ylim(0, 340)
    ax3.set_yticks([0, 50, 100, 150, 200, 250, 300])
    ax3.spines["left"].set_bounds(0, 300)
    ax3.set_title("C. Clustering Sensitivity: Anti-Chaining vs. Rank Stability")

    ax3_r = ax3.twinx()
    ax3_r.spines["top"].set_visible(False)
    ax3_r.plot(xc, rhos, color="#C53030", marker="o", linewidth=2.1, markersize=6.2,
               markeredgecolor="white", markeredgewidth=0.8, label="Protein Rank ρ vs. Base", zorder=5)
    for i, rho_v in enumerate(rhos):
        dy = 0.020 if i not in (1, 2, 5) else -0.032
        ax3_r.text(i, rho_v + dy, f"{rho_v:.2f}", ha="center", va="center",
                   fontsize=7.1, fontweight="bold", color="#9B2C2C",
                   bbox={"boxstyle": "round,pad=0.12", "facecolor": "white", "edgecolor": "none", "alpha": 0.78}, zorder=6)

    ax3_r.set_ylabel("Protein-Level Rank Spearman ρ", color="#C53030")
    ax3_r.set_ylim(0.55, 1.12)
    ax3_r.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0])
    ax3_r.spines["right"].set_bounds(0.55, 1.0)
    ax3_r.tick_params(axis="y", colors="#C53030")

    h1, l1 = ax3.get_legend_handles_labels()
    h2, l2 = ax3_r.get_legend_handles_labels()
    ax3.legend(h1 + h2, l1 + l2, frameon=False, loc="upper center", bbox_to_anchor=(0.50, 1.01), ncol=2, fontsize=7.6)

    # =========================================================================
    # PANEL D: Druggability (fpocket) vs CFIS_mask (FIXED — ZERO LEGEND CLASH!)
    # =========================================================================
    ax4 = axes[1, 1]
    hp_lig = df_pfp[
        (df_pfp["is_novel"])
        & (df_pfp["channel"] == "ligand")
        & (df_pfp["mean_cfis_masked"] >= 0.45)
        & (df_pfp["mean_masked_cons"] >= 0.55)
    ].merge(df_sel[["uniprot_id", "human_offtarget_risk", "essentiality_class"]], on="uniprot_id", how="left")

    risk_colors = {
        "None (E>1e-3)": "#2F855A",
        "Low (<30% ID/cov)": "#D69E2E",
        "Moderate (30-40% ID)": "#C53030",
    }
    ax4.axhspan(0.50, 1.01, color="#EDF7ED", alpha=0.55, zorder=0)
    ax4.axhline(0.50, color="#2F855A", linestyle="--", linewidth=1.0, zorder=1)
    ax4.text(0.450, 0.52, "Druggable Cavity Threshold (fpocket D ≥ 0.50; n = 20/62)",
             fontsize=7.3, style="italic", color="#22543D", zorder=4)

    for risk_lbl, r_col in risk_colors.items():
        sub = hp_lig[hp_lig["human_offtarget_risk"] == risk_lbl]
        if sub.empty:
            continue
        is_hk = sub["essentiality_class"] != "Non-essential / Anti-virulence"
        sub_av = sub[~is_hk]
        sub_hk = sub[is_hk]
        if not sub_av.empty:
            ax4.scatter(
                sub_av["mean_cfis_masked"], sub_av["fpocket_druggability"],
                s=np.clip(sub_av["fpocket_volume_A3"].fillna(200)/10.0 + 20, 24, 210),
                c=r_col, marker="o", alpha=0.78, edgecolors="#1A202C", linewidths=0.6, zorder=3,
            )
        if not sub_hk.empty:
            ax4.scatter(
                sub_hk["mean_cfis_masked"], sub_hk["fpocket_druggability"],
                s=np.clip(sub_hk["fpocket_volume_A3"].fillna(200)/10.0 + 20, 24, 210),
                c=r_col, marker="s", alpha=0.82, edgecolors="#1A202C", linewidths=0.8, zorder=4,
            )

    lig_annots = [
        ("pqsH",  (0.715, 0.955), "left"),
        ("fadD1", (0.525, 0.955), "right"),
        ("phzE1", (0.720, 0.830), "left"),
        ("gacS",  (0.550, 0.680), "right"),
        ("pelA",  (0.745, 0.370), "left"),
        ("algA",  (0.740, 0.080), "left"),
    ]
    for gname, txt_xy, ha in lig_annots:
        m = hp_lig[hp_lig["gene_name"] == gname].sort_values("fpocket_druggability", ascending=False).head(1)
        if m.empty:
            continue
        r = m.iloc[0]
        tag = f"{gname}‡" if r["essentiality_class"] != "Non-essential / Anti-virulence" else gname
        ax4.annotate(
            f"{tag} (D={fmt_2dec(r['fpocket_druggability'])})",
            xy=(r["mean_cfis_masked"], r["fpocket_druggability"]),
            xytext=txt_xy, ha=ha, va="center", fontsize=7.6, fontweight="bold", color="#1A202C",
            bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "#A0AEC0", "alpha": 0.94, "lw": 0.8},
            arrowprops={"arrowstyle": "->", "color": "#4A5568", "lw": 0.85, "shrinkB": 4},
            zorder=6,
        )

    leg_handles = [
        Line2D([0], [0], marker="o", color="w", label="No Human Hit (E>1e-3)", markerfacecolor="#2F855A", markeredgecolor="#1A202C", markersize=6.8),
        Line2D([0], [0], marker="o", color="w", label="Low Risk (<30% ID)", markerfacecolor="#D69E2E", markeredgecolor="#1A202C", markersize=6.8),
        Line2D([0], [0], marker="o", color="w", label="Mod. Risk (30–40%)", markerfacecolor="#C53030", markeredgecolor="#1A202C", markersize=6.8),
        Line2D([0], [0], marker="s", color="w", label="Housekeeping (‡)", markerfacecolor="#CBD5E0", markeredgecolor="#1A202C", markersize=6.5),
    ]
    # Clean 2x2 legend in top headroom above y=1.0 (zero overlap with pqsH or any point!)
    ax4.legend(
        handles=leg_handles, frameon=False, loc="upper center",
        bbox_to_anchor=(0.50, 1.02), ncol=2, fontsize=7.4, columnspacing=1.2, handletextpad=0.35,
    )
    ax4.set_xlabel("Patch Mean Masked CFIS")
    ax4.set_ylabel("fpocket Druggability Score")
    ax4.set_title("D. Druggability & Human Off-Target Risk (62 HP Ligand Patches)")
    ax4.set_xlim(0.44, 0.88)
    ax4.set_ylim(-0.04, 1.18)
    ax4.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax4.spines["left"].set_bounds(0.0, 1.0)

    fig.tight_layout(h_pad=2.4, w_pad=2.4)
    out_png = os.path.join(paths["results_figures"], "FigS1_Revision_Diagnostics.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_png.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Fig S1 FIXED] Saved {out_png}")


if __name__ == "__main__":
    main()
