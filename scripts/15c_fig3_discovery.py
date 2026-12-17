"""
Step R6 — Standalone Figure 3 (Discovery Landscape & Top 3 Targets per Channel):
  Applies Reviewer Minor Comment 1 (x-ticks strictly capped at 1.0 in Panel B)
  and Major Comment 6 (marks housekeeping/export targets with ‡ alongside ★ dual-pathway).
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

CHANNELS = ["protein", "dna_rna", "ion", "ligand", "lipid"]
CHANNEL_LABELS = {"protein": "PPI", "dna_rna": "DNA/RNA", "ion": "Ion", "ligand": "Ligand", "lipid": "Lipid"}
CHANNEL_COLORS = {
    "protein": "#2B6CB0",
    "dna_rna": "#805AD5",
    "ion": "#D69E2E",
    "ligand": "#E53E3E",
    "lipid": "#319795",
}


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        paths = json.load(f)["paths"]

    df_patches = pd.read_csv(os.path.join(paths["outputs_03_cfis"], "surface_patches_all.csv"))
    df_novel_hp = pd.read_csv(os.path.join(paths["outputs_03_cfis"], "novel_hotspots_prioritized.csv"))
    df_select = pd.read_csv(os.path.join(paths["results_tables"], "TableS5_Human_Homology_Essentiality_All174.csv"))

    hk_set = set(df_select.loc[df_select["essentiality_class"] != "Non-essential / Anti-virulence", "uniprot_id"])

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 2, figsize=(14.8, 5.9))

    # Panel A: Unannotated & Distal Interface Patches (n = 593)
    ax = axes[0]
    df_u = df_patches[df_patches["is_novel"]].copy()
    ax.axhspan(0.55, 1.05, color="#EDF2F7", alpha=0.60, zorder=0)
    ax.axhline(0.55, color="#718096", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(
        0.702, 0.566, "High-Priority Threshold (Masked Cons. ≥ 0.55)",
        fontsize=7.6, color="#2D3748", style="italic",
        bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "none", "alpha": 0.85},
        zorder=5,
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
        ("pelA", "ion", (0.996, 0.995), "right"),
        ("algA", "ligand", (0.745, 0.955), "left"),
        ("hcpA", "protein", (0.998, 0.860), "right"),
        ("pqsH", "ligand", (0.998, 0.745), "right"),
        ("mucR", "dna_rna", (0.715, 0.815), "left"),
        ("pslK", "lipid", (0.715, 0.735), "left"),
        ("csrA", "dna_rna", (0.996, 0.635), "right"),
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
            facecolors="none", edgecolors="#1A202C", linewidths=1.35, zorder=4,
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
    leg1 = ax.legend(
        handles=ch_handles, title="Channel", frameon=True, facecolor="white",
        framealpha=0.92, edgecolor="#E2E8F0", loc="lower left", fontsize=8.0, title_fontsize=8.3,
    )
    ax.add_artist(leg1)

    size_handles = [
        Line2D([0], [0], marker="o", color="w", label=f"{n} aa", markerfacecolor="#A0AEC0", markeredgecolor="#4A5568", markersize=ms)
        for n, ms in [(10, 4.8), (50, 7.8), (150, 11.5)]
    ]
    ax.legend(
        handles=size_handles, title="Patch Size", frameon=True, facecolor="white",
        framealpha=0.92, edgecolor="#E2E8F0", loc="lower right", fontsize=7.6, title_fontsize=8.0,
        ncol=3, columnspacing=0.8, handletextpad=0.3,
    )

    ax.set_xlabel("Mean PeSTo Channel Probability (Geometric Propensity)")
    ax.set_ylabel("Mean ESM-2 Masked Conservation (Evolutionary Constraint)")
    ax.set_title("A. Unannotated & Distal Interface Patches (n = 593)")
    ax.set_xlim(0.695, 1.015)
    ax.set_xticks([0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00])
    ax.set_ylim(0.05, 1.055)
    ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])

    # Panel B: Top 3 Prioritized Targets per Channel (x-ticks strictly <= 1.0!)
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
            r["mean_cfis_masked"] + 0.015, idx,
            f"CFIS={r['mean_cfis_masked']:.2f} | MI={r['mean_masked_mut_intol']:.1f}",
            va="center", fontsize=7.8, color="#2D3748",
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(y_labels, fontsize=8.3)
    ax2.set_xlabel("Mean Masked CFIS Score")
    ax2.set_title("B. Top 3 Prioritized Targets per Channel (★ Dual | ‡ Housekeeping)")
    ax2.set_xlim(0.0, 1.30)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    # Stop bottom spine visually at 1.0 while keeping text label headroom clean
    ax2.spines["bottom"].set_bounds(0.0, 1.0)

    fig.tight_layout(w_pad=2.5)
    out_png = os.path.join(paths["results_figures"], "Fig3_Discovery_Landscape.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_png.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Fig 3 COMPLETE] Saved {out_png}")


if __name__ == "__main__":
    main()
