"""
Step R6 — Standalone Graphical Abstract (Visual Bugfix):
  Fixes Column 3 title/legend collision, formats C_mask properly as math
  subscript, and uses evenly spaced y-ticks [0.5..1.0] in the 5-channel chart.
"""

import json
import os
import warnings
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch
import numpy as np

warnings.filterwarnings("ignore")

CHANNEL_COLORS = {
    "protein": "#2B6CB0",
    "dna_rna": "#805AD5",
    "ion": "#D69E2E",
    "ligand": "#E53E3E",
    "lipid": "#319795",
}


def load_json(p):
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def add_box(ax, x, y, w, h, facecolor="#FFFFFF", edgecolor="#CBD5E0", lw=1.2, radius=0.012, zorder=2, alpha=1.0):
    patch = FancyBboxPatch(
        (x, y), w, h, boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, alpha=alpha, zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def add_arrow(ax, x1, y1, x2, y2, color="#4A5568", lw=2.0, rad=0.0, zorder=5):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle="-|>,head_length=6.5,head_width=4.2",
        connectionstyle=f"arc3,rad={rad}", color=color, linewidth=lw, zorder=zorder,
    ))


def draw_stylized_protein(fig, rect):
    axp = fig.add_axes(rect)
    axp.set_xlim(-1.25, 1.25); axp.set_ylim(-1.25, 1.25); axp.set_aspect("equal"); axp.axis("off")
    axp.add_patch(Circle((0, 0), 1.05, facecolor="#EDF2F7", edgecolor="none", zorder=1))
    axp.add_patch(Ellipse((-0.18, 0.14), 1.35, 1.15, angle=25, facecolor="#CBD5E0", edgecolor="#718096", lw=1.1, zorder=2))
    axp.add_patch(Ellipse((0.28, -0.18), 1.15, 0.95, angle=-20, facecolor="#E2E8F0", edgecolor="#718096", lw=1.1, zorder=3))
    axp.add_patch(Circle((0.02, 0.02), 0.52, facecolor="#F7FAFC", edgecolor="none", alpha=0.65, zorder=4))
    for px, py, r, col, lbl in [
        (-0.62, 0.52, 0.27, CHANNEL_COLORS["protein"], "PPI"),
        (0.60, 0.32, 0.23, CHANNEL_COLORS["ligand"], "Lig"),
        (0.10, 0.72, 0.17, CHANNEL_COLORS["ion"], "Ion"),
        (-0.55, -0.52, 0.22, CHANNEL_COLORS["lipid"], "Lip"),
        (0.55, -0.55, 0.21, CHANNEL_COLORS["dna_rna"], "DNA"),
    ]:
        axp.add_patch(Circle((px, py), r, facecolor=col, edgecolor="white", lw=1.5, alpha=0.94, zorder=6))
        axp.text(px, py, lbl, ha="center", va="center", fontsize=6.6, fontweight="bold", color="white", zorder=7)
    axp.text(0, -1.16, "5-Channel Surface Map", ha="center", va="center", fontsize=7.0, fontweight="bold", color="#2D3748")


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    paths = load_json(os.path.join(base_dir, "config.json"))["paths"]
    rev_dir = os.path.join(base_dir, "outputs", "04_revision")

    r2 = load_json(os.path.join(rev_dir, "revision_R2_summary.json"))
    r3 = load_json(os.path.join(rev_dir, "revision_R3_summary.json"))

    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
    fig = plt.figure(figsize=(15.4, 7.3), facecolor="white")
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, 1.0); ax.set_ylim(0.0, 1.0); ax.axis("off")

    # TOP BANNER
    add_box(ax, 0.012, 0.868, 0.976, 0.116, facecolor="#1A365D", edgecolor="#1A365D", radius=0.014, zorder=2)
    ax.text(
        0.50, 0.944,
        r"Integrative Geometric–Evolutionary Mapping of the $\it{Pseudomonas\ aeruginosa}$ PAO1 Biofilm Interfaceome",
        ha="center", va="center", fontsize=14.0, fontweight="bold", color="white", zorder=3,
    )
    ax.text(
        0.50, 0.896,
        "PeSTo (5-Channel Geometric Transformer)  ×  ESM-2 (650M Protein Language Model)   |   Parameter-Free CFIS Framework",
        ha="center", va="center", fontsize=9.8, color="#BEE3F8", zorder=3,
    )

    # COL 1: SUB-PROTEOME & QC
    add_box(ax, 0.012, 0.088, 0.202, 0.758, facecolor="#F8FAFC", edgecolor="#CBD5E0", lw=1.3, radius=0.014, zorder=1)
    add_box(ax, 0.022, 0.782, 0.182, 0.052, facecolor="#2D3748", edgecolor="#2D3748", radius=0.010, zorder=3)
    ax.text(0.113, 0.808, "1. Sub-Proteome & QC", ha="center", va="center", fontsize=10.2, fontweight="bold", color="white", zorder=4)

    add_box(ax, 0.024, 0.652, 0.178, 0.114, facecolor="white", edgecolor="#CBD5E0", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.113, 0.742, r"$\it{P.\ aeruginosa}$ PAO1 (KEGG)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1A202C", zorder=4)
    ax.text(0.113, 0.706, "pae02025 (Biofilm) + pae02024 (QS)", ha="center", va="center", fontsize=7.7, color="#4A5568", zorder=4)
    ax.text(0.113, 0.672, "192 Unique Loci → 182 UniProt IDs", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#2B6CB0", zorder=4)

    add_arrow(ax, 0.113, 0.652, 0.113, 0.616, color="#718096", lw=1.6)
    add_box(ax, 0.024, 0.494, 0.178, 0.120, facecolor="white", edgecolor="#CBD5E0", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.113, 0.592, "AlphaFold DB v6 QC", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1A202C", zorder=4)
    ax.text(0.113, 0.556, "• Length bound: 50–1,022 aa", ha="center", va="center", fontsize=7.6, color="#4A5568", zorder=4)
    ax.text(0.113, 0.532, "• Mean pLDDT ≥ 70 | Trim < 50", ha="center", va="center", fontsize=7.6, color="#4A5568", zorder=4)
    ax.text(0.113, 0.508, "• 100% Index & AA Audit", ha="center", va="center", fontsize=7.6, color="#2B6CB0", fontweight="bold", zorder=4)

    add_arrow(ax, 0.113, 0.494, 0.113, 0.458, color="#718096", lw=1.6)
    add_box(ax, 0.024, 0.285, 0.178, 0.171, facecolor="#EBF8FF", edgecolor="#63B3ED", lw=1.2, radius=0.010, zorder=3)
    ax.text(0.113, 0.431, "174 Curated Structures", ha="center", va="center", fontsize=9.8, fontweight="bold", color="#1A365D", zorder=4)
    ax.text(0.113, 0.394, "64,997 Quality Residues", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#2B6CB0", zorder=4)
    ax.text(0.113, 0.360, "Mean pLDDT = 89.6 (100% AFDB)", ha="center", va="center", fontsize=7.8, color="#2D3748", zorder=4)
    ax.text(0.113, 0.320, "57 Site-Curated | 38 TM | 35 PDB PPI\n(Complete 5-Channel Benchmark)", ha="center", va="center", fontsize=7.1, color="#4A5568", zorder=4)

    ax.text(0.113, 0.252, "Functional Module Split (n = 174)", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#2D3748", zorder=4)
    bar_x, bar_y, bar_w, bar_h = 0.026, 0.188, 0.174, 0.044
    cx = bar_x
    for frac, col, num in [(80/174, "#2B6CB0", "80"), (72/174, "#319795", "72"), (22/174, "#DD6B20", "22")]:
        sw = bar_w * frac
        ax.add_patch(plt.Rectangle((cx, bar_y), sw, bar_h, facecolor=col, edgecolor="white", lw=1.0, zorder=4))
        ax.text(cx + sw/2, bar_y + bar_h/2, num, ha="center", va="center", fontsize=8.2, fontweight="bold", color="white", zorder=5)
        cx += sw
    for lx, ly, col, txt in [
        (0.026, 0.145, "#2B6CB0", "Biofilm (80)"),
        (0.125, 0.145, "#319795", "QS (72)"),
        (0.026, 0.112, "#DD6B20", "Dual-Pathway Bridge ★ (22)"),
    ]:
        ax.add_patch(plt.Rectangle((lx, ly - 0.008), 0.011, 0.016, facecolor=col, edgecolor="none", zorder=4))
        ax.text(lx + 0.016, ly, txt, ha="left", va="center", fontsize=7.5, fontweight="bold", color="#2D3748", zorder=4)

    # COL 2A: PeSTo
    add_box(ax, 0.242, 0.486, 0.264, 0.360, facecolor="#F8FBFF", edgecolor="#63B3ED", lw=1.3, radius=0.014, zorder=1)
    add_box(ax, 0.252, 0.782, 0.244, 0.052, facecolor="#2B6CB0", edgecolor="#2B6CB0", radius=0.010, zorder=3)
    ax.text(0.374, 0.808, "2A. 3D Geometry: PeSTo (i_v4_1)", ha="center", va="center", fontsize=9.8, fontweight="bold", color="white", zorder=4)
    ax.text(0.374, 0.758, "Parameter-Free Atomic Transformer (64-NN, 3D Coords Only)", ha="center", va="center", fontsize=7.4, style="italic", color="#2C5282", zorder=4)

    draw_stylized_protein(fig, [0.247, 0.548, 0.112, 0.195])

    ax_p = fig.add_axes([0.398, 0.562, 0.098, 0.165])
    ax_p.set_facecolor("none")
    p_vals = [313, 128, 114, 100, 57][::-1]
    p_lbls = ["PPI", "Ligand", "Lipid", "Ion", "DNA/RNA"][::-1]
    p_cols = [CHANNEL_COLORS[k] for k in ["protein", "ligand", "lipid", "ion", "dna_rna"]][::-1]
    ax_p.barh(np.arange(5), p_vals, color=p_cols, height=0.65, edgecolor="white")
    for idx_v, v in enumerate(p_vals):
        ax_p.text(v + 8, idx_v, str(v), va="center", fontsize=7.2, fontweight="bold", color="#2D3748")
    ax_p.set_yticks(np.arange(5)); ax_p.set_yticklabels(p_lbls, fontsize=7.3, fontweight="bold", color="#2D3748")
    ax_p.set_xlim(0, 395); ax_p.set_xticks([])
    for sp in ("top", "right", "bottom"):
        ax_p.spines[sp].set_visible(False)
    ax_p.set_title("3D Surface Patches (≥3 aa)", fontsize=7.6, fontweight="bold", color="#1A365D", pad=3)

    add_box(ax, 0.254, 0.500, 0.240, 0.044, facecolor="#EBF8FF", edgecolor="#90CDF4", lw=0.9, radius=0.008, zorder=3)
    ax.text(0.374, 0.522, "15,139 hotspots (p ≥ 0.7)  |  99-protein N-term shift fixed", ha="center", va="center", fontsize=7.3, fontweight="bold", color="#1A365D", zorder=4)

    add_box(ax, 0.312, 0.450, 0.124, 0.028, facecolor="#EDF2F7", edgecolor="#A0AEC0", lw=0.9, radius=0.010, zorder=5)
    ax.text(0.374, 0.464, "Orthogonal AI Modalities", ha="center", va="center", fontsize=7.2, fontweight="bold", color="#2D3748", zorder=6)

    # COL 2B: ESM-2 + SASA
    add_box(ax, 0.242, 0.088, 0.264, 0.354, facecolor="#F5FBF7", edgecolor="#68D391", lw=1.3, radius=0.014, zorder=1)
    add_box(ax, 0.252, 0.378, 0.244, 0.052, facecolor="#2F855A", edgecolor="#2F855A", radius=0.010, zorder=3)
    ax.text(0.374, 0.404, "2B. Evolution: ESM-2 (650M)", ha="center", va="center", fontsize=9.8, fontweight="bold", color="white", zorder=4)
    ax.text(0.374, 0.355, "Two-Tier Protein Language Model Profiling (Sequence Only)", ha="center", va="center", fontsize=7.4, style="italic", color="#22543D", zorder=4)

    add_box(ax, 0.254, 0.214, 0.114, 0.126, facecolor="white", edgecolor="#9AE6B4", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.311, 0.320, "Tier 1: WT Marginal", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#22543D", zorder=4)
    ax.text(0.311, 0.280, "64,997 residues\n(Full sub-proteome)", ha="center", va="center", fontsize=7.2, color="#2D3748", zorder=4)
    ax.text(0.311, 0.232, "Fast baseline (11.7 s)", ha="center", va="center", fontsize=6.9, style="italic", color="#2F855A", zorder=4)

    add_box(ax, 0.380, 0.214, 0.114, 0.126, facecolor="white", edgecolor="#9AE6B4", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.437, 0.320, "Tier 2: Masked Site", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#22543D", zorder=4)
    ax.text(0.437, 0.280, "15,139 hotspots +\n21,100 bench residues", ha="center", va="center", fontsize=7.0, color="#2D3748", zorder=4)
    ax.text(0.437, 0.232, "Zero self-copying bias", ha="center", va="center", fontsize=6.9, style="italic", color="#2F855A", zorder=4)

    add_box(ax, 0.254, 0.104, 0.240, 0.096, facecolor="#EDF7ED", edgecolor="#68D391", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.374, 0.180, "SASA-Matched Conservation (RSA ≥ 20%)", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#22543D", zorder=4)
    ax.text(0.374, 0.150, r"All 5 channels $\uparrow$**** vs. Exposed Non-Int. ($p \leq 1.5\times10^{-67}$)", ha="center", va="center", fontsize=7.0, color="#1A202C", zorder=4)
    ax.text(0.374, 0.122, r"Tier 1–2 Concordance: $\rho = 0.863$  |  $C_{\mathrm{mask}}$ vs. MI: $\rho = 0.904$", ha="center", va="center", fontsize=7.1, fontweight="bold", color="#276749", zorder=4)

    # COL 3: CFIS FUSION & 5-CHANNEL BENCHMARK (FIXED LAYOUT — ZERO OVERLAP!)
    add_box(ax, 0.534, 0.088, 0.220, 0.758, facecolor="#FFFDFD", edgecolor="#FEB2B2", lw=1.3, radius=0.014, zorder=1)
    add_box(ax, 0.544, 0.782, 0.200, 0.052, facecolor="#C53030", edgecolor="#C53030", radius=0.010, zorder=3)
    ax.text(0.644, 0.808, "3. CFIS Fusion & Benchmark", ha="center", va="center", fontsize=9.8, fontweight="bold", color="white", zorder=4)

    add_box(ax, 0.546, 0.652, 0.196, 0.114, facecolor="white", edgecolor="#FC8181", lw=1.1, radius=0.010, zorder=3)
    ax.text(0.644, 0.744, "Weight-Free Fusion & Ablation", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#9B2C2C", zorder=4)
    ax.text(0.644, 0.706, r"$\mathrm{CFIS}_c = p_c \times C_{\mathrm{ESM2}} \times (\mathrm{pLDDT}/100)$", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#1A202C", zorder=4)
    ax.text(0.644, 0.671, r"Ligand optimal: PeSTo $\times\ C_{\mathrm{mask}}$ (no pLDDT)", ha="center", va="center", fontsize=7.2, style="italic", color="#4A5568", zorder=4)

    add_box(ax, 0.546, 0.536, 0.196, 0.102, facecolor="#C53030", edgecolor="#9B2C2C", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.644, 0.614, "+38.9% Ligand PR-AUC vs. PeSTo", ha="center", va="center", fontsize=8.2, fontweight="bold", color="white", zorder=4)
    ax.text(0.644, 0.583, "ROC = 0.913 | PR = 0.363 (Cluster p = 0.034)", ha="center", va="center", fontsize=7.2, color="#FFF5F5", zorder=4)
    ax.text(0.644, 0.555, "+279% PR-AUC vs. fpocket (p = 0.002)", ha="center", va="center", fontsize=7.2, fontweight="bold", color="#FED7D7", zorder=4)

    # Explicit canvas title (y = 0.511) cleanly separated from legend below (y ~ 0.476)
    ax.text(0.644, 0.511, "5-Channel Validation (Cluster Boot)", ha="center", va="center",
            fontsize=8.0, fontweight="bold", color="#1A202C", zorder=4)

    # Mini 5-Channel ROC-AUC Chart with clean headroom and evenly spaced y-ticks
    ax_b = fig.add_axes([0.566, 0.178, 0.176, 0.270])
    ax_b.set_facecolor("none")
    b_ion = r3["benchmarks"]["Metal_Ion_Sites"]["metrics"]
    b_lig = r3["benchmarks"]["Ligand_Active_Sites"]["metrics"]
    b_dna = r3["benchmarks"]["DNA_Binding_Sites"]["metrics"]
    b_lip = r2["lipid_validation_tm_proteins"]["metrics"]
    b_ppi = r2["ppi_validation_all_complexes"]["metrics"]

    cats = ["Ion", "Lig", "Lip", "PPI", "DNA"]
    best_fus = [b_ion["CFIS_mask"]["roc_auc"], b_lig["PeSTo x C_mask"]["roc_auc"], b_lip["CFIS"]["roc_auc"], b_ppi["CFIS"]["roc_auc"], b_dna["CFIS_mask"]["roc_auc"]]
    pesto_v = [b_ion["PeSTo Only"]["roc_auc"], b_lig["PeSTo Only"]["roc_auc"], b_lip["PeSTo Only"]["roc_auc"], b_ppi["PeSTo Only"]["roc_auc"], b_dna["PeSTo Only"]["roc_auc"]]
    esm_v = [b_ion["C_mask Only"]["roc_auc"], b_lig["C_mask Only"]["roc_auc"], b_lip["ESM-2 Only"]["roc_auc"], b_ppi["ESM-2 Only"]["roc_auc"], b_dna["C_mask Only"]["roc_auc"]]

    xb = np.arange(len(cats))
    bw = 0.26
    ax_b.bar(xb - bw, best_fus, width=bw, color="#E53E3E", edgecolor="white", label="CFIS/Fus.")
    ax_b.bar(xb, pesto_v, width=bw, color="#2B6CB0", edgecolor="white", label="PeSTo")
    ax_b.bar(xb + bw, esm_v, width=bw, color="#2F855A", edgecolor="white", label="ESM-2")
    for idx_v, val in enumerate(best_fus):
        ax_b.text(xb[idx_v] - bw, val + 0.016, f"{val:.2f}", ha="center", va="bottom",
                  fontsize=6.4, fontweight="bold", color="#9B2C2C")

    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(cats, fontsize=7.2, fontweight="bold", color="#2D3748")
    ax_b.set_ylim(0.45, 1.05)
    ax_b.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax_b.tick_params(axis="y", labelsize=6.4, pad=2)
    ax_b.set_ylabel("ROC-AUC", fontsize=7.3, fontweight="bold", color="#2D3748", labelpad=2)
    ax_b.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.03),
        ncol=3, fontsize=6.5, handlelength=1.0, columnspacing=0.65, handletextpad=0.3,
    )
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.spines["left"].set_bounds(0.45, 1.0)

    ax.text(
        0.644, 0.114,
        "Pre-2021 PDB Leakage Audit + Post-2021 PPI\n3-Ch Aligned Global ROC = 0.789 (p = 0.02)",
        ha="center", va="center", fontsize=6.9, color="#742A2A", zorder=4,
    )

    # COL 4: PRIORITIZED TARGETS & SELECTIVITY
    add_box(ax, 0.782, 0.088, 0.206, 0.758, facecolor="#F7FAFC", edgecolor="#81E6D9", lw=1.3, radius=0.014, zorder=1)
    add_box(ax, 0.792, 0.782, 0.186, 0.052, facecolor="#2C7A7B", edgecolor="#2C7A7B", radius=0.010, zorder=3)
    ax.text(0.885, 0.808, "4. Anti-Biofilm Targets", ha="center", va="center", fontsize=10.0, fontweight="bold", color="white", zorder=4)

    add_box(ax, 0.794, 0.652, 0.182, 0.114, facecolor="#E6FFFA", edgecolor="#4FD1C5", lw=1.1, radius=0.010, zorder=3)
    ax.text(0.885, 0.742, "253 High-Priority Patches", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#234E52", zorder=4)
    ax.text(0.885, 0.706, "Across 121 Biofilm/QS Proteins", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#2C7A7B", zorder=4)
    ax.text(0.885, 0.672, "55.3% Coupled | Avg-Linkage Audited", ha="center", va="center", fontsize=7.2, color="#2D3748", zorder=4)

    cards = [
        ("Ligand (62)", "PqsH ★, AlgA, PhzE1", "fpocket D=0.95 (PqsH) / 0.84 (PhzE1)", CHANNEL_COLORS["ligand"]),
        ("Ion (49)", "PelA, CpdA, PmrA, GacA", "Metalloenzymes & TCS Mg²⁺ cores", CHANNEL_COLORS["ion"]),
        ("DNA/RNA (19)", "CsrA, MucR, PslH", "mRNA & c-di-GMP GGDEF switches", CHANNEL_COLORS["dna_rna"]),
        ("PPI (89)", "HcpA, TssC1, PA1658", "T6SS & oligomer assembly hubs", CHANNEL_COLORS["protein"]),
        ("Lipid (34)", "PslK, SecY‡, YidC‡", "Matrix flippase & membrane anchors", CHANNEL_COLORS["lipid"]),
    ]
    cy = 0.562
    for ch_t, genes, role, col in cards:
        add_box(ax, 0.794, cy, 0.182, 0.078, facecolor="white", edgecolor="#CBD5E0", lw=0.9, radius=0.008, zorder=3)
        ax.add_patch(FancyBboxPatch((0.794, cy), 0.010, 0.078, boxstyle="round,pad=0.0,rounding_size=0.004",
                                    facecolor=col, edgecolor="none", zorder=4))
        ax.text(0.812, cy + 0.056, ch_t, ha="left", va="center", fontsize=7.9, fontweight="bold", color=col, zorder=5)
        ax.text(0.968, cy + 0.056, genes, ha="right", va="center", fontsize=7.3, fontweight="bold", color="#1A202C", zorder=5)
        ax.text(0.812, cy + 0.022, role, ha="left", va="center", fontsize=6.7, style="italic", color="#4A5568", zorder=5)
        cy -= 0.088

    add_box(ax, 0.794, 0.104, 0.182, 0.092, facecolor="#FEFCBF", edgecolor="#D69E2E", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.885, 0.168, "81.6% Zero Human Homology", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#744210", zorder=4)
    ax.text(0.885, 0.130, "142/174 clean vs. Human Swiss-Prot\n93.7% non-essential anti-virulence",
            ha="center", va="center", fontsize=6.8, color="#744210", zorder=4)

    # CONNECTING ARROWS
    add_arrow(ax, 0.214, 0.54, 0.241, 0.65, color="#2B6CB0", lw=2.3, rad=-0.10)
    add_arrow(ax, 0.214, 0.36, 0.241, 0.26, color="#2F855A", lw=2.3, rad=0.10)
    add_arrow(ax, 0.506, 0.65, 0.533, 0.54, color="#2B6CB0", lw=2.3, rad=-0.12)
    add_arrow(ax, 0.506, 0.26, 0.533, 0.38, color="#2F855A", lw=2.3, rad=0.12)
    add_arrow(ax, 0.754, 0.47, 0.781, 0.47, color="#C53030", lw=2.5, rad=0.0)

    # BOTTOM FOOTER
    add_box(ax, 0.012, 0.016, 0.976, 0.054, facecolor="#EDF2F7", edgecolor="#CBD5E0", lw=1.0, radius=0.010, zorder=2)
    ax.text(
        0.50, 0.043,
        "★ Dual-Pathway Bridge   |   ‡ Housekeeping / Export Pathway   |   Full 5-Channel & fpocket Validation   |   Protein-Level Cluster Bootstrap",
        ha="center", va="center", fontsize=8.5, fontweight="bold", color="#2D3748", zorder=3,
    )

    out_png = os.path.join(paths["results_figures"], "Graphical_Abstract.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_png.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Graphical Abstract FIXED] Saved {out_png}")


if __name__ == "__main__":
    main()
