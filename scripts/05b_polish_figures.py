"""
Step 5b: Publication-grade visual and statistical polish of Figures 1-4
addressing reviewer-level checks:
  - Fig 1A: Accurate terminology ('Distal / Secondary Site')
  - Fig 1B: Directional significance markers (up/down vs Non-Interface median) + full whiskers
  - Fig 2C: Non-overlapping top legend + 3-decimal ROC-AUC precision
  - Fig 3A: Uniform legend markers, bubble-size legend, and collision-free label repulsion
  - Fig 3B: Balanced Top-3-per-channel (5x3=15) matching Table 1 & Results (includes pqsH ★)
  - Fig 4A: Neutral diagonal + 0-65% off-diagonal colormap scaling for crisp coupling contrast
  - Fig 4B: Bonferroni-corrected pairwise post-hoc brackets explaining Kruskal-Wallis p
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


def setup_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.2,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "legend.fontsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def save_fig(fig, fig_dir, stem):
    fig.savefig(os.path.join(fig_dir, f"{stem}.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(fig_dir, f"{stem}.pdf"), bbox_inches="tight")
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


def plot_fig1(df_res, df_patches, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))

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
        ax.text(idx, total + 5, f"{int(total)}", ha="center", va="bottom", fontsize=9.2, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels([CHANNEL_LABELS[c] for c in CHANNELS])
    ax.set_ylabel("Number of 3D Surface Patches (≥3 residues)")
    ax.set_title("A. Five-Channel Biofilm Interfaceome Patches (n = 712)")
    ax.set_ylim(0, max(bottom) * 1.16)
    ax.legend(frameon=False, loc="upper right")

    # Panel B: Directional significance + full whiskers + baseline median line
    ax2 = axes[1]
    non_vals = df_res.loc[df_res["p_max"] < 0.5, "wt_conservation"].dropna().to_numpy()
    non_med = float(np.median(non_vals))
    groups = [non_vals]
    labels = ["Non-Interface\n(p_max < 0.5)"]
    colors = ["#A0AEC0"]
    annots = [("", "#1A202C")]

    for ch in CHANNELS:
        vals = df_res.loc[df_res[f"p_{ch}"] >= 0.7, "wt_conservation"].dropna().to_numpy()
        groups.append(vals)
        labels.append(f"{CHANNEL_LABELS[ch]}\n(n={len(vals):,})")
        colors.append(CHANNEL_COLORS[ch])
        _, pval = mannwhitneyu(vals, non_vals, alternative="two-sided")
        stars = p_to_stars(pval)
        if stars == "ns":
            annots.append(("ns", "#718096"))
        elif float(np.median(vals)) >= non_med:
            annots.append((f"↑{stars}", "#C53030"))
        else:
            annots.append((f"↓{stars}", "#2B6CB0"))

    ax2.axhline(non_med, color="#718096", linestyle="--", linewidth=1.0, alpha=0.8, zorder=1)
    bp = ax2.boxplot(
        groups,
        positions=np.arange(len(groups)),
        widths=0.54,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#1A202C", "linewidth": 1.8},
        whiskerprops={"color": "#4A5568", "linewidth": 1.0},
        capprops={"color": "#4A5568", "linewidth": 1.0},
        zorder=2,
    )
    for patch, col in zip(bp["boxes"], colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.80)
        patch.set_edgecolor("#2D3748")

    for i, (txt, col) in enumerate(annots):
        if txt:
            ax2.text(i, 1.018, txt, ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=col)

    ax2.set_xticks(np.arange(len(groups)))
    ax2.set_xticklabels(labels, fontsize=8.5)
    ax2.set_ylabel("ESM-2 WT Evolutionary Conservation (1 - H)")
    ax2.set_title("B. Evolutionary Constraint vs. Non-Interface Median (p ≥ 0.7)")
    ax2.set_ylim(0.10, 1.09)
    ax2.text(
        0.99, 0.02,
        "↑ higher / ↓ lower median vs. Non-Interface (two-sided MWU)",
        transform=ax2.transAxes, ha="right", va="bottom", fontsize=7.5, color="#4A5568",
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "none", "alpha": 0.85}
    )

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, fig_dir, "Fig1_Interfaceome_Landscape")


def plot_fig2(df_res, val_summary, fig_dir):
    df_bench = df_res[df_res["protein_has_known_sites"]].copy()
    y_true = df_bench["is_known_site"].astype(int).to_numpy()
    scores_dict = {
        "CFIS_WT (PeSTo × ESM-2 × pLDDT)": df_bench["cfis_wt_max"].to_numpy(),
        "PeSTo Only (p_max)": df_bench["p_max"].to_numpy(),
        "ESM-2 Only (WT Conservation)": df_bench["wt_conservation"].to_numpy(),
        "AlphaFold Only (pLDDT)": (df_bench["plddt"].to_numpy() / 100.0),
    }
    bench_stats = val_summary["global_benchmark"]
    channel_bench = val_summary["channel_specific_benchmark"]

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8))
    style_map = {
        "CFIS_WT (PeSTo × ESM-2 × pLDDT)": ("#E53E3E", "-", 2.3),
        "PeSTo Only (p_max)": ("#2B6CB0", "--", 1.8),
        "ESM-2 Only (WT Conservation)": ("#38A169", "-.", 1.8),
        "AlphaFold Only (pLDDT)": ("#718096", ":", 1.6),
    }

    # Panel A: ROC
    ax = axes[0]
    for name, scores in scores_dict.items():
        fpr, tpr, _ = roc_curve(y_true, scores)
        st = bench_stats[name]
        col, ls, lw = style_map[name]
        lbl = f"{name}\nAUC={st['roc_auc']:.3f} [{st['roc_ci_low']:.3f}–{st['roc_ci_high']:.3f}]"
        ax.plot(fpr, tpr, color=col, linestyle=ls, linewidth=lw, label=lbl)
    ax.plot([0, 1], [0, 1], color="#CBD5E0", linestyle="--", linewidth=1.0)
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title("A. Global ROC Benchmark (57 Curated Proteins)")
    ax.legend(frameon=False, loc="lower right", fontsize=7.6)

    # Panel B: PR
    ax2 = axes[1]
    prevalence = float(np.mean(y_true))
    for name, scores in scores_dict.items():
        prec, rec, _ = precision_recall_curve(y_true, scores)
        st = bench_stats[name]
        col, ls, lw = style_map[name]
        lbl = f"{name.split(' (')[0]}: AP={st['pr_auc']:.3f} [{st['pr_ci_low']:.3f}–{st['pr_ci_high']:.3f}]"
        ax2.plot(rec, prec, color=col, linestyle=ls, linewidth=lw, label=lbl)
    ax2.axhline(prevalence, color="#CBD5E0", linestyle="--", linewidth=1.1, label=f"Random Baseline ({prevalence:.3f})")
    ax2.set_xlabel("Recall")
    ax2.set_ylabel("Precision")
    ax2.set_title("B. Precision–Recall Benchmark (945 Known Sites)")
    ax2.legend(frameon=False, loc="upper right", fontsize=7.8)

    # Panel C: Channel-specific ROC-AUC with clean top legend & 3-decimal labels
    ax3 = axes[2]
    ch_names = list(channel_bench.keys())
    nice_names = [n.replace("_", "\n") for n in ch_names]
    x = np.arange(len(ch_names))
    w = 0.26

    cfis_vals = [channel_bench[n]["metrics"]["CFIS_WT"]["roc_auc"] for n in ch_names]
    pesto_vals = [channel_bench[n]["metrics"]["PeSTo"]["roc_auc"] for n in ch_names]
    esm_vals = [channel_bench[n]["metrics"]["ESM2"]["roc_auc"] for n in ch_names]

    b1 = ax3.bar(x - w, cfis_vals, width=w, color="#E53E3E", edgecolor="white", label="Channel CFIS_WT")
    b2 = ax3.bar(x, pesto_vals, width=w, color="#2B6CB0", edgecolor="white", label="Channel PeSTo")
    b3 = ax3.bar(x + w, esm_vals, width=w, color="#38A169", edgecolor="white", label="ESM-2 Only")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax3.text(bar.get_x() + bar.get_width() / 2, h + 0.010, f"{h:.3f}", ha="center", va="bottom", fontsize=7.2)

    ax3.set_xticks(x)
    ax3.set_xticklabels(nice_names, fontsize=8.6)
    ax3.set_ylim(0.50, 1.13)
    ax3.set_ylabel("ROC-AUC")
    ax3.set_title("C. Channel-Specific Feature Validation")
    ax3.legend(frameon=False, loc="upper center", ncol=3, fontsize=7.6, columnspacing=0.9, handletextpad=0.4)

    fig.tight_layout(w_pad=2.0)
    save_fig(fig, fig_dir, "Fig2_Benchmark_ROC_PR")


def plot_fig3(df_patches, df_novel_hp, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.8))

    # Panel A: Clean scatter + uniform legend + bubble-size legend + non-overlapping callouts
    ax = axes[0]
    df_u = df_patches[df_patches["is_novel"]].copy()

    ax.axhspan(0.55, 1.05, color="#EDF2F7", alpha=0.60, zorder=0)
    ax.axhline(0.55, color="#718096", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(0.702, 0.565, "High-Priority Threshold (Masked Cons. ≥ 0.55)", fontsize=7.5, color="#2D3748", style="italic", bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "none", "alpha": 0.82}, zorder=5)

    for ch in CHANNELS:
        sub = df_u[df_u["channel"] == ch]
        sizes = np.clip(sub["n_residues"] * 1.3 + 16, 20, 210)
        ax.scatter(
            sub["mean_p_channel"],
            sub["mean_masked_cons"],
            s=sizes,
            c=CHANNEL_COLORS[ch],
            alpha=0.68,
            edgecolors="white",
            linewidth=0.5,
            zorder=3,
        )

    # Curated flagship callouts (exact coordinates placed in clean whitespace with leader arrows)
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
        match = df_novel_hp[
            (df_novel_hp["gene_name"] == gene) & (df_novel_hp["channel"] == ch)
        ].head(1)
        if match.empty:
            continue
        r = match.iloc[0]
        star = " ★" if ";" in str(r["pathways"]) else ""
        ax.scatter(
            [r["mean_p_channel"]], [r["mean_masked_cons"]],
            s=max(45, min(210, r["n_residues"] * 1.3 + 16)),
            facecolors="none", edgecolors="#1A202C", linewidths=1.3, zorder=4
        )
        ax.annotate(
            f"{gene}{star} ({CHANNEL_LABELS[ch]})",
            xy=(r["mean_p_channel"], r["mean_masked_cons"]),
            xytext=text_xy,
            ha=ha_align,
            va="center",
            fontsize=8.0,
            fontweight="bold",
            color="#1A202C",
            bbox={"boxstyle": "round,pad=0.20", "facecolor": "white", "edgecolor": CHANNEL_COLORS[ch], "alpha": 0.92, "lw": 0.9},
            arrowprops={"arrowstyle": "->", "color": "#4A5568", "lw": 0.85, "shrinkA": 2, "shrinkB": 4},
            zorder=6,
        )

    # Uniform-sized channel legend + compact bubble-size legend
    ch_handles = [
        Line2D([0], [0], marker="o", color="w", label=CHANNEL_LABELS[c],
               markerfacecolor=CHANNEL_COLORS[c], markersize=7.5)
        for c in CHANNELS
    ]
    leg1 = ax.legend(handles=ch_handles, title="Channel", frameon=True, facecolor="white",
                     framealpha=0.92, edgecolor="#E2E8F0", loc="lower left", fontsize=8.0, title_fontsize=8.3)
    ax.add_artist(leg1)

    size_handles = [
        Line2D([0], [0], marker="o", color="w", label=f"{n} aa",
               markerfacecolor="#A0AEC0", markeredgecolor="#4A5568", markersize=ms)
        for n, ms in [(10, 4.8), (50, 7.8), (150, 11.5)]
    ]
    ax.legend(handles=size_handles, title="Patch Size", frameon=True, facecolor="white",
              framealpha=0.92, edgecolor="#E2E8F0", loc="lower right", fontsize=7.6, title_fontsize=8.0, ncol=3,
              columnspacing=0.8, handletextpad=0.3)

    ax.set_xlabel("Mean PeSTo Channel Probability (Geometric Propensity)")
    ax.set_ylabel("Mean ESM-2 Masked Conservation (Evolutionary Constraint)")
    ax.set_title("A. Unannotated & Distal Interface Patches (n = 593)")
    ax.set_xlim(0.695, 1.015)
    ax.set_ylim(0.05, 1.055)

    # Panel B: Balanced Top 3 per channel (5 x 3 = 15) ranked by patch_priority_score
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

    # Subtle group dividers between the 5 channels (every 3 bars)
    for div in (2.5, 5.5, 8.5, 11.5):
        ax2.axhline(div, color="#E2E8F0", linestyle="-", linewidth=0.9, zorder=0)

    y_labels = []
    for _, r in top15.iterrows():
        gene = r["gene_name"] if pd.notna(r["gene_name"]) and str(r["gene_name"]).strip() else r["locus_tag"]
        bridge_mark = " ★" if ";" in str(r["pathways"]) else ""
        distal_mark = " [Distal]" if r["novelty_class"] == "Novel_distal_site" else ""
        y_labels.append(f"{gene} ({CHANNEL_LABELS[r['channel']]}, n={int(r['n_residues'])}){distal_mark}{bridge_mark}")

    for idx, (_, r) in enumerate(top15.iterrows()):
        ax2.text(
            r["mean_cfis_masked"] + 0.012,
            idx,
            f"CFIS={r['mean_cfis_masked']:.2f} | MI={r['mean_masked_mut_intol']:.1f}",
            va="center",
            fontsize=7.8,
            color="#2D3748",
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(y_labels, fontsize=8.4)
    ax2.set_xlabel("Mean Masked CFIS Score")
    ax2.set_title("B. Top 3 Prioritized Targets per Channel (★ = Dual-Pathway)")
    ax2.set_xlim(0, 1.26)

    fig.tight_layout(w_pad=2.6)
    save_fig(fig, fig_dir, "Fig3_Discovery_Landscape")


def plot_fig4(df_res, df_patches, fig_dir):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9))

    # Panel A: Neutral gray diagonal + 0-65% off-diagonal scale for sharp visual contrast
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
                ax.text(
                    j, i,
                    f"Total\n{counts_mat[i, j]:,}",
                    ha="center", va="center", color="#2D3748", fontsize=8.0, fontweight="bold"
                )
            else:
                txt_col = "white" if mat[i, j] > 38 else "#1A202C"
                ax.text(
                    j, i,
                    f"{mat[i, j]:.1f}%\n({counts_mat[i, j]:,})",
                    ha="center", va="center", color=txt_col, fontsize=8.0,
                    fontweight="bold" if mat[i, j] >= 20 else "normal"
                )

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

    # Panel B: Pathway breakdown + Bonferroni-adjusted pairwise post-hoc brackets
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

    bp = ax2.boxplot(
        pw_groups,
        positions=np.arange(len(pw_groups)),
        widths=0.48,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#1A202C", "linewidth": 2.0},
    )
    for patch, col in zip(bp["boxes"], pw_colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.80)
        patch.set_edgecolor("#2D3748")

    rng = np.random.default_rng(42)
    for i, vals in enumerate(pw_groups):
        ax2.scatter(rng.normal(i, 0.055, size=len(vals)), vals, s=8, color="#1A202C", alpha=0.25, zorder=3)

    _, kw_p = kruskal(*pw_groups)

    # Pairwise two-sided Mann-Whitney U with Bonferroni correction (m = 3)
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

    fig.tight_layout(w_pad=2.5)
    save_fig(fig, fig_dir, "Fig4_Coupling_and_Pathways")


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        paths = json.load(f)["paths"]

    cfis_dir = paths["outputs_03_cfis"]
    fig_dir = paths["results_figures"]

    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    df_patches = pd.read_csv(os.path.join(cfis_dir, "surface_patches_all.csv"))
    df_novel_hp = pd.read_csv(os.path.join(cfis_dir, "novel_hotspots_prioritized.csv"))
    with open(os.path.join(cfis_dir, "validation_summary.json"), "r", encoding="utf-8") as f:
        val_summary = json.load(f)

    setup_style()
    plot_fig1(df_res, df_patches, fig_dir)
    plot_fig2(df_res, val_summary, fig_dir)
    plot_fig3(df_patches, df_novel_hp, fig_dir)
    plot_fig4(df_res, df_patches, fig_dir)
    print("[Step 5b Complete] All 4 figures polished and saved (300 DPI PNG + PDF) in:", fig_dir)


if __name__ == "__main__":
    main()
