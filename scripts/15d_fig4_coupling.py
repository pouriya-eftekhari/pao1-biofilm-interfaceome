"""
Step R6 — Standalone Figure 4 (Off-Diagonal Multi-Channel Coupling & Pathway Modules):
  Applies strict y-tick cap at 1.0 with clean Bonferroni bracket headroom.
"""

import json
import os
import warnings
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu

warnings.filterwarnings("ignore")

CHANNELS = ["protein", "dna_rna", "ion", "ligand", "lipid"]
CHANNEL_LABELS = {"protein": "PPI", "dna_rna": "DNA/RNA", "ion": "Ion", "ligand": "Ligand", "lipid": "Lipid"}


def p_to_stars(p):
    if p < 1e-4: return "****"
    if p < 1e-3: return "***"
    if p < 1e-2: return "**"
    if p < 0.05: return "*"
    return "ns"


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        paths = json.load(f)["paths"]

    df_res = pd.read_parquet(os.path.join(paths["outputs_03_cfis"], "cfis_residue_master.parquet"))
    df_patches = pd.read_csv(os.path.join(paths["outputs_03_cfis"], "surface_patches_all.csv"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))

    # Panel A: Conditional Off-Diagonal Coupling Heatmap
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
                ax.text(j, i, f"Total\n{counts_mat[i, j]:,}", ha="center", va="center",
                        color="#2D3748", fontsize=8.0, fontweight="bold")
            else:
                txt_col = "white" if mat[i, j] > 38 else "#1A202C"
                ax.text(j, i, f"{mat[i, j]:.1f}%\n({counts_mat[i, j]:,})", ha="center", va="center",
                        color=txt_col, fontsize=8.0, fontweight="bold" if mat[i, j] >= 20 else "normal")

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

    # Panel B: Patch Mean Masked CFIS by Pathway Module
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
        pw_groups, positions=np.arange(len(pw_groups)), widths=0.48, patch_artist=True,
        showfliers=False, medianprops={"color": "#1A202C", "linewidth": 2.0},
    )
    for patch, col in zip(bp["boxes"], pw_colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.80)
        patch.set_edgecolor("#2D3748")

    rng = np.random.default_rng(42)
    for i, vals in enumerate(pw_groups):
        ax2.scatter(rng.normal(i, 0.055, size=len(vals)), vals, s=8, color="#1A202C", alpha=0.25, zorder=3)

    _, kw_p = kruskal(*pw_groups)
    pairs = [(0, 1, 0.965), (1, 2, 1.045), (0, 2, 1.125)]
    for i, j, y_bar in pairs:
        _, raw_p = mannwhitneyu(pw_groups[i], pw_groups[j], alternative="two-sided")
        adj_p = min(raw_p * 3.0, 1.0)
        lbl = f"{p_to_stars(adj_p)} (p_adj={adj_p:.3f})" if adj_p < 0.05 else "ns"
        ax2.plot([i, i, j, j], [y_bar - 0.015, y_bar, y_bar, y_bar - 0.015], color="#2D3748", lw=1.0)
        ax2.text((i + j) / 2, y_bar + 0.008, lbl, ha="center", va="bottom", fontsize=7.9,
                 fontweight="bold" if adj_p < 0.05 else "normal", color="#1A202C")

    ax2.set_xticks(np.arange(len(pw_groups)))
    ax2.set_xticklabels(pw_labels, fontsize=8.8)
    ax2.set_ylabel("Patch Mean Masked CFIS")
    ax2.set_title(f"B. Patch CFIS by Module (Kruskal–Wallis p = {kw_p:.2e})")
    ax2.set_ylim(0.0, 1.21)
    ax2.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.spines["left"].set_bounds(0.0, 1.0)

    fig.tight_layout(w_pad=2.5)
    out_png = os.path.join(paths["results_figures"], "Fig4_Coupling_and_Pathways.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_png.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Fig 4 COMPLETE] Saved {out_png}")


if __name__ == "__main__":
    main()
