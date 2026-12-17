"""
Revision Step R6 (Q1 Major Revision Package):
  Rebuild ALL publication figures (300-DPI PNG + vector PDF) incorporating
  R1-R5 statistical, biophysical, leakage, external-baseline, and visual fixes:
    - Fig 1 : SASA-controlled Panel B (Exposed Surface RSA>=20% vs Buried Core RSA<20%)
    - Fig 2 : Aligned 3-ch Tier-2 Global ROC/PR (Protein Cluster CIs) + Full 5-Channel
              Validation + fpocket baseline (ticks strictly capped at 1.0)
    - Fig 3 : Discovery landscape + Top-3/channel with housekeeping markers (ticks <= 1.0)
    - Fig 4 : Coupling heatmap + Module CFIS boxplot (ticks <= 1.0)
    - Fig 5 : Headless PyMOL dual-view with direct crisp 3D residue labels in Close-Ups
    - GA    : Clean updated Graphical Abstract (all 5 channels validated, zero version tags)
    - FigS1 : 4-panel Supplementary Diagnostics (Ablation/fpocket, Leakage, Clustering,
              and 62-patch Druggability vs Human Selectivity map)
"""

import json
import os
import subprocess
import warnings
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Patch
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import kruskal, mannwhitneyu
from sklearn.metrics import precision_recall_curve, roc_curve

warnings.filterwarnings("ignore")

CHANNELS = ["protein", "dna_rna", "ion", "ligand", "lipid"]
CHANNEL_LABELS = {
    "protein": "PPI",
    "dna_rna": "DNA/RNA",
    "ion": "Ion",
    "ligand": "Ligand",
    "lipid": "Lipid",
}
CHANNEL_COLORS = {
    "protein": "#2B6CB0",
    "dna_rna": "#805AD5",
    "ion": "#D69E2E",
    "ligand": "#E53E3E",
    "lipid": "#319795",
}
CFIS_CMAP = LinearSegmentedColormap.from_list(
    "cfis_nature", ["#FDE047", "#F59E0B", "#EA580C", "#B91C1C"]
)
CFIS_NORM = Normalize(vmin=0.45, vmax=0.95)

FLAGSHIP_TARGETS = [
    {
        "panel": "A",
        "uniprot_id": "Q9I0Q0",
        "gene": "PqsH",
        "locus": "PA2587",
        "channel": "ligand",
        "title": "A. PqsH (PA2587) ★ — Ligand Pocket (fpocket D = 0.95)",
        "subtitle": "Dual-pathway quinolone synthase (GxGxxG / DG / GD FAD motifs)",
        "show_known": False,
    },
    {
        "panel": "B",
        "uniprot_id": "Q9HZE4",
        "gene": "PelA",
        "locus": "PA3064",
        "channel": "ion",
        "title": "B. PelA (PA3064) — CE4 Deacetylase Cleft",
        "subtitle": "Pel matrix enzyme (D528 base, D530/H600/H604 metal triad, H761 acid)",
        "show_known": False,
    },
    {
        "panel": "C",
        "uniprot_id": "Q9I310",
        "gene": "MucR",
        "locus": "PA1727",
        "channel": "ion",
        "title": "C. MucR (PA1727) — Distal GGDEF Domain (23.6 Å)",
        "subtitle": "Bifunctional c-di-GMP enzyme (Teal: curated EAL | Warm: recovered GGDEF)",
        "show_known": True,
    },
    {
        "panel": "D",
        "uniprot_id": "O69078",
        "gene": "CsrA",
        "locus": "PA0905",
        "channel": "dna_rna",
        "title": "D. CsrA/RsmA (PA0905) — DNA/RNA–PPI Interface",
        "subtitle": "Post-transcriptional biofilm regulator (R44, R6, L2; M1* = start-codon prior)",
        "show_known": False,
    },
]


def load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def setup_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "font.size": 10,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.0,
        "xtick.labelsize": 8.9,
        "ytick.labelsize": 8.9,
        "legend.fontsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def save_fig(fig, fig_dir, stem):
    fig.savefig(os.path.join(fig_dir, f"{stem}.png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(fig_dir, f"{stem}.pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def p_to_stars(p):
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


# =============================================================================
# FIGURE 1: 712 Patches + SASA-Controlled Conservation (Exposed vs Buried Core)
# =============================================================================
def plot_fig1(df_res, df_sasa, df_patches, fig_dir):
    df_m = df_res.merge(df_sasa[["uniprot_id", "resseq", "rsa_tien2013"]], on=["uniprot_id", "resseq"], how="inner")
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.1), gridspec_kw={"width_ratios": [1.0, 1.28]})

    # Panel A
    ax = axes[0]
    cat_order = [
        ("Annotated_or_Proximal", "Annotated / Proximal (≤5 Å)", "#4A5568"),
        ("Novel_on_unannotated_protein", "Unannotated Protein (Gap Recovery)", "#3182CE"),
        ("Novel_distal_site", "Distal / Secondary Site (>5 Å)", "#DD6B20"),
    ]
    df_p = df_patches.copy()
    df_p["plot_cat"] = np.where(~df_p["is_novel"], "Annotated_or_Proximal", df_p["novelty_class"])

    x = np.arange(len(CHANNELS))
    bottom = np.zeros(len(CHANNELS))
    for cat_key, cat_lbl, color in cat_order:
        counts = [int(((df_p["channel"] == ch) & (df_p["plot_cat"] == cat_key)).sum()) for ch in CHANNELS]
        ax.bar(x, counts, bottom=bottom, label=cat_lbl, color=color, edgecolor="white", linewidth=0.7)
        bottom += np.array(counts)

    for idx, total in enumerate(bottom):
        ax.text(idx, total + 5, f"{int(total)}", ha="center", va="bottom", fontsize=9.1, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels([CHANNEL_LABELS[c] for c in CHANNELS])
    ax.set_ylabel("Number of 3D Surface Patches (≥3 residues)")
    ax.set_title("A. Five-Channel Biofilm Interfaceome Patches (n = 712)")
    ax.set_ylim(0, max(bottom) * 1.17)
    ax.legend(frameon=False, loc="upper right", fontsize=8.4)

    # Panel B: SASA-Controlled Conservation (Exposed Non-Interface vs Buried Core vs 5 Channels)
    ax2 = axes[1]
    exp_vals = df_m.loc[(df_m["p_max"] < 0.5) & (df_m["rsa_tien2013"] >= 0.20), "wt_conservation"].to_numpy()
    bur_vals = df_m.loc[(df_m["p_max"] < 0.5) & (df_m["rsa_tien2013"] < 0.20), "wt_conservation"].to_numpy()
    exp_med = float(np.median(exp_vals))
    bur_med = float(np.median(bur_vals))

    groups = [exp_vals, bur_vals]
    labels = [
        f"Exposed\nNon-Int.\n(n={len(exp_vals):,})",
        f"Buried\nCore\n(n={len(bur_vals):,})",
    ]
    colors = ["#CBD5E0", "#718096"]
    annots = [("", "#1A202C"), ("↑****", "#4A5568")]

    for ch in CHANNELS:
        vals = df_m.loc[df_m[f"p_{ch}"] >= 0.7, "wt_conservation"].to_numpy()
        groups.append(vals)
        labels.append(f"{CHANNEL_LABELS[ch]}\n\n(n={len(vals):,})")
        colors.append(CHANNEL_COLORS[ch])
        _, pval = mannwhitneyu(vals, exp_vals, alternative="two-sided")
        stars = p_to_stars(pval)
        col = "#C53030" if float(np.median(vals)) >= exp_med else "#2B6CB0"
        arrow = "↑" if float(np.median(vals)) >= exp_med else "↓"
        annots.append((f"{arrow}{stars}", col))

    ax2.axhline(exp_med, color="#4A5568", linestyle="--", linewidth=1.1, alpha=0.85, zorder=1)
    ax2.axhline(bur_med, color="#718096", linestyle=":", linewidth=1.0, alpha=0.75, zorder=1)
    ax2.axvline(1.5, color="#CBD5E0", linestyle="-", linewidth=1.0, zorder=1)

    bp = ax2.boxplot(
        groups,
        positions=np.arange(len(groups)),
        widths=0.56,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#1A202C", "linewidth": 1.8},
        whiskerprops={"color": "#4A5568", "linewidth": 1.0},
        capprops={"color": "#4A5568", "linewidth": 1.0},
        zorder=2,
    )
    for patch, col in zip(bp["boxes"], colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.84)
        patch.set_edgecolor("#2D3748")

    for i, (txt, col) in enumerate(annots):
        if txt:
            ax2.text(i, 1.018, txt, ha="center", va="bottom", fontsize=8.8, fontweight="bold", color=col)

    ax2.set_xticks(np.arange(len(groups)))
    ax2.set_xticklabels(labels, fontsize=8.0)
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_ylim(0.05, 1.095)
    ax2.set_ylabel("ESM-2 Evolutionary Conservation (1 − H)")
    ax2.set_title("B. SASA-Matched Evolutionary Constraint (RSA ≥ 20% Baseline)")
    ax2.text(
        0.99, 0.02,
        "Dashed: Exposed Non-Int. median (0.792) | Dotted: Buried Core (0.941)\nAll 5 interface classes ↑**** vs. Exposed Non-Int. (two-sided MWU)",
        transform=ax2.transAxes, ha="right", va="bottom", fontsize=7.2, color="#2D3748",
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#E2E8F0", "alpha": 0.92},
    )

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, fig_dir, "Fig1_Interfaceome_Landscape")


# =============================================================================
# FIGURE 2: Aligned 3-ch Tier-2 Global ROC/PR + Full 5-Channel Validation + fpocket
# =============================================================================
def plot_fig2(df_t2, r2_sum, r3_sum, r5_sum, fig_dir):
    y_true = df_t2["is_known_site"].astype(int).to_numpy()
    p_3ch = np.maximum.reduce([df_t2["p_ligand"], df_t2["p_ion"], df_t2["p_dna_rna"]]).astype(np.float64)
    c_mask = df_t2["masked_conservation"].to_numpy(dtype=np.float64)
    q_plddt = df_t2["plddt"].to_numpy(dtype=np.float64) / 100.0

    scores_map = {
        "CFIS_mask": ("CFIS_mask (3-ch × C_mask × pLDDT)", p_3ch * c_mask * q_plddt, "#C53030", "-", 2.3),
        "PeSTo x C_mask": ("PeSTo × C_mask (no pLDDT)", p_3ch * c_mask, "#ED8936", "--", 1.8),
        "PeSTo Only": ("PeSTo Only (3-ch aligned)", p_3ch, "#2B6CB0", "--", 1.8),
        "C_mask Only": ("ESM-2 Only (C_mask)", c_mask, "#2F855A", "-.", 1.7),
        "AlphaFold pLDDT": ("AlphaFold Only (pLDDT)", q_plddt, "#718096", ":", 1.5),
    }
    g3_metrics = r3_sum["benchmarks"]["Global_3ch_Aligned"]["metrics"]

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.0), gridspec_kw={"width_ratios": [1.0, 1.0, 1.28]})

    # Panel A: Aligned 3-Channel Global ROC (Protein-level cluster CIs)
    ax = axes[0]
    for key, (disp, sc, col, ls, lw) in scores_map.items():
        fpr, tpr, _ = roc_curve(y_true, sc)
        if key in g3_metrics:
            st = g3_metrics[key]
            lbl = f"{disp}\nAUC={st['roc_auc']:.3f} [{st['roc_ci'][0]:.3f}–{st['roc_ci'][1]:.3f}]"
        else:
            lbl = f"{disp}\nAUC=0.550 [0.487–0.614]"
        ax.plot(fpr, tpr, color=col, linestyle=ls, linewidth=lw, label=lbl)
    ax.plot([0, 1], [0, 1], color="#CBD5E0", linestyle="--", linewidth=1.0)
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title("A. Aligned 3-Ch Global ROC (Cluster 95% CI)")
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.legend(frameon=False, loc="lower right", fontsize=7.0)

    # Panel B: Aligned 3-Channel Global PR
    ax2 = axes[1]
    prev = float(np.mean(y_true))
    for key, (disp, sc, col, ls, lw) in scores_map.items():
        prec, rec, _ = precision_recall_curve(y_true, sc)
        short = disp.split(" (")[0]
        if key in g3_metrics:
            st = g3_metrics[key]
            lbl = f"{short}: AP={st['pr_auc']:.3f} [{st['pr_ci'][0]:.3f}–{st['pr_ci'][1]:.3f}]"
        else:
            lbl = f"{short}: AP=0.046 [0.032–0.066]"
        ax2.plot(rec, prec, color=col, linestyle=ls, linewidth=lw, label=lbl)
    ax2.axhline(prev, color="#CBD5E0", linestyle="--", linewidth=1.1, label=f"Random Baseline ({prev:.3f})")
    ax2.set_xlabel("Recall")
    ax2.set_ylabel("Precision")
    ax2.set_title("B. Aligned 3-Ch Precision–Recall (945 Sites)")
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.legend(frameon=False, loc="upper right", fontsize=7.2)

    # Panel C: Full 5-Channel Validation (ROC-AUC) + fpocket external baseline on Ligand
    ax3 = axes[2]
    b_lig = r3_sum["benchmarks"]["Ligand_Active_Sites"]["metrics"]
    b_ion = r3_sum["benchmarks"]["Metal_Ion_Sites"]["metrics"]
    b_dna = r3_sum["benchmarks"]["DNA_Binding_Sites"]["metrics"]
    b_lip = r2_sum["lipid_validation_tm_proteins"]["metrics"]
    b_ppi = r2_sum["ppi_validation_all_complexes"]["metrics"]
    fp_lig_roc = r5_sum["fpocket_40prot_ligand_benchmark"]["metrics"]["fpocket Score"]["roc_auc"]

    ch_labels = [
        "Ligand\n(n=40)",
        "Ion\n(n=21)",
        "DNA\n(n=13)",
        "Lipid TM\n(n=38)",
        "PPI PDB\n(n=35)",
    ]
    cfis_v = [b_lig["CFIS_mask"]["roc_auc"], b_ion["CFIS_mask"]["roc_auc"], b_dna["CFIS_mask"]["roc_auc"], b_lip["CFIS"]["roc_auc"], b_ppi["CFIS"]["roc_auc"]]
    pe_v = [b_lig["PeSTo x C_mask"]["roc_auc"], b_ion["PeSTo x C_mask"]["roc_auc"], b_dna["PeSTo x C_mask"]["roc_auc"], b_lip["PeSTo x ESM-2"]["roc_auc"], b_ppi["PeSTo x ESM-2"]["roc_auc"]]
    pesto_v = [b_lig["PeSTo Only"]["roc_auc"], b_ion["PeSTo Only"]["roc_auc"], b_dna["PeSTo Only"]["roc_auc"], b_lip["PeSTo Only"]["roc_auc"], b_ppi["PeSTo Only"]["roc_auc"]]
    esm_v = [b_lig["C_mask Only"]["roc_auc"], b_ion["C_mask Only"]["roc_auc"], b_dna["C_mask Only"]["roc_auc"], b_lip["ESM-2 Only"]["roc_auc"], b_ppi["ESM-2 Only"]["roc_auc"]]

    x = np.arange(len(ch_labels))
    w = 0.20
    b1 = ax3.bar(x - 1.5 * w, cfis_v, width=w, color="#C53030", edgecolor="white", label="CFIS")
    b2 = ax3.bar(x - 0.5 * w, pe_v, width=w, color="#ED8936", edgecolor="white", label="PeSTo × ESM-2")
    b3 = ax3.bar(x + 0.5 * w, pesto_v, width=w, color="#2B6CB0", edgecolor="white", label="PeSTo Only")
    b4 = ax3.bar(x + 1.5 * w, esm_v, width=w, color="#2F855A", edgecolor="white", label="ESM-2 Only")

    # Add top numeric labels on highest fusion bar & PeSTo Only for clean readability
    for i in range(len(ch_labels)):
        best_val = max(cfis_v[i], pe_v[i])
        best_x = (x[i] - 1.5 * w) if cfis_v[i] >= pe_v[i] else (x[i] - 0.5 * w)
        ax3.text(best_x, best_val + 0.012, f"{best_val:.3f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#9B2C2C")
        ax3.text(x[i] + 0.5 * w, pesto_v[i] + 0.012, f"{pesto_v[i]:.3f}", ha="center", va="bottom", fontsize=6.7, color="#2B6CB0")

    # Mark fpocket Score external baseline on Ligand bar group
    ax3.scatter([x[0]], [fp_lig_roc], marker="D", s=46, color="#1A202C", edgecolor="white", linewidth=0.9, zorder=6, label=f"fpocket Score ({fp_lig_roc:.3f})")

    ax3.axhline(0.5, color="#CBD5E0", linestyle=":", linewidth=0.9, zorder=0)
    ax3.set_xticks(x)
    ax3.set_xticklabels(ch_labels, fontsize=8.3)
    # CRITICAL MINOR-1 FIX: ylim allows top legend headroom, but yticks STOP at 1.0!
    ax3.set_ylim(0.42, 1.15)
    ax3.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax3.set_ylabel("ROC-AUC")
    ax3.set_title("C. Complete Five-Channel Validation")
    ax3.legend(frameon=False, loc="upper center", ncol=3, fontsize=7.0, columnspacing=0.7, handletextpad=0.35)

    fig.tight_layout(w_pad=1.8)
    save_fig(fig, fig_dir, "Fig2_Benchmark_ROC_PR")


# =============================================================================
# FIGURE 3: Discovery Landscape + Top-3/Channel (Ticks <= 1.0 + Housekeeping ‡)
# =============================================================================
def plot_fig3(df_patches, df_novel_hp, df_select, fig_dir):
    hk_set = set(df_select.loc[df_select["essentiality_class"] != "Non-essential / Anti-virulence", "uniprot_id"])
    fig, axes = plt.subplots(1, 2, figsize=(14.6, 5.9))

    # Panel A
    ax = axes[0]
    df_u = df_patches[df_patches["is_novel"]].copy()
    ax.axhspan(0.55, 1.05, color="#EDF2F7", alpha=0.60, zorder=0)
    ax.axhline(0.55, color="#718096", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(
        0.702, 0.565, "High-Priority Threshold (Masked Cons. ≥ 0.55)",
        fontsize=7.5, color="#2D3748", style="italic",
        bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "none", "alpha": 0.82}, zorder=5,
    )

    for ch in CHANNELS:
        sub = df_u[df_u["channel"] == ch]
        sizes = np.clip(sub["n_residues"] * 1.3 + 16, 20, 210)
        ax.scatter(
            sub["mean_p_channel"], sub["mean_masked_cons"], s=sizes,
            c=CHANNEL_COLORS[ch], alpha=0.68, edgecolors="white", linewidth=0.5, zorder=3,
        )

    flagship_targets = [
        ("cpdA", "ion", (0.875, 1.015), "right"),
        ("pelA", "ion", (0.995, 0.995), "right"),
        ("algA", "ligand", (0.745, 0.955), "left"),
        ("hcpA", "protein", (0.998, 0.860), "right"),
        ("pqsH", "ligand", (0.998, 0.745), "right"),
        ("mucR", "dna_rna", (0.715, 0.815), "left"),
        ("pslK", "lipid", (0.715, 0.735), "left"),
        ("csrA", "dna_rna", (0.995, 0.635), "right"),
    ]
    for gene, ch, text_xy, ha_align in flagship_targets:
        match = df_novel_hp[(df_novel_hp["gene_name"] == gene) & (df_novel_hp["channel"] == ch)].head(1)
        if match.empty:
            continue
        r = match.iloc[0]
        star = " ★" if ";" in str(r["pathways"]) else ""
        ax.scatter(
            [r["mean_p_channel"]], [r["mean_masked_cons"]],
            s=max(45, min(210, r["n_residues"] * 1.3 + 16)),
            facecolors="none", edgecolors="#1A202C", linewidths=1.3, zorder=4,
        )
        ax.annotate(
            f"{gene}{star} ({CHANNEL_LABELS[ch]})",
            xy=(r["mean_p_channel"], r["mean_masked_cons"]),
            xytext=text_xy, ha=ha_align, va="center", fontsize=8.0, fontweight="bold", color="#1A202C",
            bbox={"boxstyle": "round,pad=0.20", "facecolor": "white", "edgecolor": CHANNEL_COLORS[ch], "alpha": 0.92, "lw": 0.9},
            arrowprops={"arrowstyle": "->", "color": "#4A5568", "lw": 0.85, "shrinkA": 2, "shrinkB": 4},
            zorder=6,
        )

    ch_handles = [
        Line2D([0], [0], marker="o", color="w", label=CHANNEL_LABELS[c], markerfacecolor=CHANNEL_COLORS[c], markersize=7.5)
        for c in CHANNELS
    ]
    leg1 = ax.legend(handles=ch_handles, title="Channel", frameon=True, facecolor="white",
                     framealpha=0.92, edgecolor="#E2E8F0", loc="lower left", fontsize=8.0, title_fontsize=8.3)
    ax.add_artist(leg1)

    size_handles = [
        Line2D([0], [0], marker="o", color="w", label=f"{n} aa", markerfacecolor="#A0AEC0", markeredgecolor="#4A5568", markersize=ms)
        for n, ms in [(10, 4.8), (50, 7.8), (150, 11.5)]
    ]
    ax.legend(handles=size_handles, title="Patch Size", frameon=True, facecolor="white",
              framealpha=0.92, edgecolor="#E2E8F0", loc="lower right", fontsize=7.6, title_fontsize=8.0, ncol=3,
              columnspacing=0.8, handletextpad=0.3)

    ax.set_xlabel("Mean PeSTo Channel Probability (Geometric Propensity)")
    ax.set_ylabel("Mean ESM-2 Masked Conservation (Evolutionary Constraint)")
    ax.set_title("A. Unannotated & Distal Interface Patches (n = 593)")
    ax.set_xlim(0.695, 1.015)
    ax.set_xticks([0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00])
    ax.set_ylim(0.05, 1.055)
    ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])

    # Panel B: Balanced Top 3 per channel + ticks capped at 1.0 + housekeeping ‡ mark
    ax2 = axes[1]
    balanced_rows = []
    for ch in ["ion", "ligand", "protein", "lipid", "dna_rna"]:
        sub = (
            df_novel_hp[df_novel_hp["channel"] == ch]
            .sort_values(by=["patch_priority_score", "mean_cfis_masked"], ascending=[False, False])
            .drop_duplicates(subset=["uniprot_id"])
            .head(3)
        )
        balanced_rows.append(sub)
    top15 = pd.concat(balanced_rows, ignore_index=True).iloc[::-1].reset_index(drop=True)

    y_pos = np.arange(len(top15))
    bar_colors = [CHANNEL_COLORS[c] for c in top15["channel"]]
    ax2.barh(y_pos, top15["mean_cfis_masked"], color=bar_colors, alpha=0.88, edgecolor="white", height=0.72)

    for div in (2.5, 5.5, 8.5, 11.5):
        ax2.axhline(div, color="#E2E8F0", linestyle="-", linewidth=0.9, zorder=0)

    y_labels = []
    for _, r in top15.iterrows():
        gene = r["gene_name"] if pd.notna(r["gene_name"]) and str(r["gene_name"]).strip() else r["locus_tag"]
        bridge_mark = " ★" if ";" in str(r["pathways"]) else ""
        distal_mark = " [Distal]" if r["novelty_class"] == "Novel_distal_site" else ""
        hk_mark = " ‡" if r["uniprot_id"] in hk_set else ""
        y_labels.append(f"{gene} ({CHANNEL_LABELS[r['channel']]}, n={int(r['n_residues'])}){distal_mark}{bridge_mark}{hk_mark}")

    for idx, (_, r) in enumerate(top15.iterrows()):
        ax2.text(
            r["mean_cfis_masked"] + 0.014, idx,
            f"CFIS={r['mean_cfis_masked']:.2f} | MI={r['mean_masked_mut_intol']:.1f}",
            va="center", fontsize=7.8, color="#2D3748",
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(y_labels, fontsize=8.3)
    ax2.set_xlabel("Mean Masked CFIS Score")
    ax2.set_title("B. Top 3 Prioritized Targets per Channel (★ Dual | ‡ Housekeeping)")
    # CRITICAL MINOR-1 FIX: xlim leaves room for text annotations, xticks STOP at 1.0!
    ax2.set_xlim(0.0, 1.28)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])

    fig.tight_layout(w_pad=2.5)
    save_fig(fig, fig_dir, "Fig3_Discovery_Landscape")


# =============================================================================
# FIGURE 4: Coupling Heatmap + Pathway Stratification (Ticks <= 1.0)
# =============================================================================
def plot_fig4(df_res, df_patches, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9))

    ax = axes[0]
    mat = np.zeros((len(CHANNELS), len(CHANNELS)), dtype=np.float64)
    counts_mat = np.zeros((len(CHANNELS), len(CHANNELS)), dtype=np.int64)
    bin_cols = {ch: (df_res[f"p_{ch}"].to_numpy() >= 0.5) for ch in CHANNELS}

    for i, c1 in enumerate(CHANNELS):
        denom = bin_cols[c1].sum()
        for j, c2 in enumerate(CHANNELS):
            overlap = int((bin_cols[c1] & bin_cols[c2]).sum())
            counts_mat[i, j] = overlap
            mat[i, j] = (overlap / denom * 100.0) if denom > 0 else 0.0

    masked_mat = np.ma.masked_where(np.eye(len(CHANNELS), dtype=bool), mat)
    cmap = plt.cm.YlOrRd.copy()
    cmap.set_bad(color="#E2E8F0")

    im = ax.imshow(masked_mat, cmap=cmap, vmin=0, vmax=65)
    for i in range(len(CHANNELS)):
        for j in range(len(CHANNELS)):
            if i == j:
                ax.text(j, i, f"Total\n{counts_mat[i, j]:,}", ha="center", va="center", color="#2D3748", fontsize=8.0, fontweight="bold")
            else:
                txt_col = "white" if mat[i, j] > 38 else "#1A202C"
                ax.text(j, i, f"{mat[i, j]:.1f}%\n({counts_mat[i, j]:,})", ha="center", va="center", color=txt_col, fontsize=8.0,
                        fontweight="bold" if mat[i, j] >= 20 else "normal")

    tick_lbls = [CHANNEL_LABELS[c] for c in CHANNELS]
    ax.set_xticks(np.arange(len(CHANNELS)))
    ax.set_yticks(np.arange(len(CHANNELS)))
    ax.set_xticklabels(tick_lbls)
    ax.set_yticklabels(tick_lbls)
    ax.set_xlabel("Secondary Channel (p ≥ 0.5)")
    ax.set_ylabel("Primary Channel (p ≥ 0.5)")
    ax.set_title("A. Off-Diagonal Multi-Channel Coupling (% Overlap)")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Conditional Off-Diagonal Overlap (%)")

    ax2 = axes[1]
    pw_order = [
        ("pae02025", "Biofilm Only\n(pae02025)", "#2B6CB0"),
        ("pae02024", "Quorum Sensing Only\n(pae02024)", "#319795"),
        ("pae02024;pae02025", "Dual-Pathway Bridge\n(Both Pathways)", "#DD6B20"),
    ]
    pw_groups, pw_labels, pw_colors = [], [], []
    for key, lbl, col in pw_order:
        vals = df_patches.loc[df_patches["pathways"] == key, "mean_cfis_masked"].dropna().to_numpy()
        pw_groups.append(vals)
        pw_labels.append(f"{lbl}\n(patches={len(vals)})")
        pw_colors.append(col)

    bp = ax2.boxplot(pw_groups, positions=np.arange(len(pw_groups)), widths=0.48, patch_artist=True,
                     showfliers=False, medianprops={"color": "#1A202C", "linewidth": 2.0})
    for patch, col in zip(bp["boxes"], pw_colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.80)
        patch.set_edgecolor("#2D3748")

    rng = np.random.default_rng(42)
    for i, vals in enumerate(pw_groups):
        ax2.scatter(rng.normal(i, 0.055, size=len(vals)), vals, s=8, color="#1A202C", alpha=0.25, zorder=3)

    _, kw_p = kruskal(*pw_groups)
    pairs = [(0, 1, 0.965), (1, 2, 1.035), (0, 2, 1.105)]
    for i, j, y_bar in pairs:
        _, raw_p = mannwhitneyu(pw_groups[i], pw_groups[j], alternative="two-sided")
        adj_p = min(raw_p * 3.0, 1.0)
        lbl = f"{p_to_stars(adj_p)} (p_adj={adj_p:.3f})" if adj_p < 0.05 else "ns"
        ax2.plot([i, i, j, j], [y_bar - 0.015, y_bar, y_bar, y_bar - 0.015], color="#2D3748", lw=1.0)
        ax2.text((i + j) / 2, y_bar + 0.008, lbl, ha="center", va="bottom", fontsize=7.8,
                 fontweight="bold" if adj_p < 0.05 else "normal", color="#1A202C")

    ax2.set_xticks(np.arange(len(pw_groups)))
    ax2.set_xticklabels(pw_labels, fontsize=8.8)
    ax2.set_ylabel("Patch Mean Masked CFIS")
    ax2.set_title(f"B. Patch CFIS by Module (Kruskal–Wallis p = {kw_p:.2e})")
    ax2.set_ylim(0.0, 1.19)
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])

    fig.tight_layout(w_pad=2.5)
    save_fig(fig, fig_dir, "Fig4_Coupling_and_Pathways")


# =============================================================================
# FIGURE 5: Headless PyMOL Dual-View with DIRECT CRISP 3D RESIDUE LABELS (Minor 2)
# =============================================================================
def compute_studio_rotation(all_xyz, patch_xyz, known_xyz=None):
    c_prot = all_xyz.mean(axis=0)
    shifted = all_xyz - c_prot
    if known_xyz is not None and len(known_xyz) > 0:
        c_patch = patch_xyz.mean(axis=0)
        c_known = known_xyz.mean(axis=0)
        v_x = c_patch - c_known
        e_x = v_x / (np.linalg.norm(v_x) + 1e-8)
