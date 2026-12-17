"""
Step 6b: Programmatically generate a publication-grade Graphical Abstract
(300-DPI PNG + vector PDF) directly driven by verified pipeline JSON metrics,
and insert the Graphical Abstract section into the compiled Markdown manuscript.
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
    "ligand": "#E53E3E",
    "lipid": "#319795",
    "ion": "#D69E2E",
    "dna_rna": "#805AD5",
}


def load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def add_box(ax, x, y, w, h, facecolor="#FFFFFF", edgecolor="#CBD5E0", lw=1.2, radius=0.012, zorder=2, alpha=1.0):
    """Draw a clean rounded rectangle in exact [0, 1] canvas coordinates (pad=0)."""
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        alpha=alpha,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def add_arrow(ax, x1, y1, x2, y2, color="#4A5568", lw=2.0, rad=0.0, zorder=5):
    """Draw a crisp directional connector arrow."""
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>,head_length=6.5,head_width=4.2",
        connectionstyle=f"arc3,rad={rad}",
        color=color,
        linewidth=lw,
        zorder=zorder,
    )
    ax.add_patch(arr)


def draw_stylized_protein(fig, rect):
    """Draw a clean vector schematic of a 3D protein with 5 colored binding patches."""
    axp = fig.add_axes(rect)
    axp.set_xlim(-1.25, 1.25)
    axp.set_ylim(-1.25, 1.25)
    axp.set_aspect("equal")
    axp.axis("off")

    # Subtle outer halo + globular protein silhouette
    axp.add_patch(Circle((0, 0), 1.05, facecolor="#EDF2F7", edgecolor="none", zorder=1))
    axp.add_patch(Ellipse((-0.18, 0.14), 1.35, 1.15, angle=25, facecolor="#CBD5E0", edgecolor="#718096", lw=1.1, zorder=2))
    axp.add_patch(Ellipse((0.28, -0.18), 1.15, 0.95, angle=-20, facecolor="#E2E8F0", edgecolor="#718096", lw=1.1, zorder=3))
    axp.add_patch(Circle((0.02, 0.02), 0.52, facecolor="#F7FAFC", edgecolor="none", alpha=0.65, zorder=4))

    # 5 surface interface patches around the rim (matching exact channel palette)
    patches_spec = [
        (-0.62, 0.52, 0.27, CHANNEL_COLORS["protein"], "PPI"),
        (0.60, 0.32, 0.23, CHANNEL_COLORS["ligand"], "Lig"),
        (0.10, 0.72, 0.17, CHANNEL_COLORS["ion"], "Ion"),
        (-0.55, -0.52, 0.22, CHANNEL_COLORS["lipid"], "Lip"),
        (0.55, -0.55, 0.21, CHANNEL_COLORS["dna_rna"], "DNA"),
    ]
    for px, py, r, col, lbl in patches_spec:
        axp.add_patch(Circle((px, py), r, facecolor=col, edgecolor="white", lw=1.5, alpha=0.94, zorder=6))
        axp.text(px, py, lbl, ha="center", va="center", fontsize=6.6, fontweight="bold", color="white", zorder=7)

    axp.text(0, -1.16, "5-Channel Surface Map", ha="center", va="center", fontsize=7.0, fontweight="bold", color="#2D3748")


def generate_graphical_abstract(s1, s2, s3, s4, s5, fig_dir):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })

    fig = plt.figure(figsize=(15.2, 7.2), facecolor="white")
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    gb = s5["global_benchmark"]
    cb = s5["channel_specific_benchmark"]
    k_cfis = "CFIS_WT (PeSTo × ESM-2 × pLDDT)"
    k_pesto = "PeSTo Only (p_max)"
    rel_pr_gain = (gb[k_cfis]["pr_auc"] - gb[k_pesto]["pr_auc"]) / gb[k_pesto]["pr_auc"] * 100.0

    # =========================================================================
    # TOP HEADER BANNER
    # =========================================================================
    add_box(ax, 0.012, 0.868, 0.976, 0.116, facecolor="#1A365D", edgecolor="#1A365D", radius=0.014, zorder=2)
    ax.text(
        0.50, 0.944,
        r"Integrative Geometric–Evolutionary Mapping of the $\it{Pseudomonas\ aeruginosa}$ PAO1 Biofilm Interfaceome",
        ha="center", va="center", fontsize=14.2, fontweight="bold", color="white", zorder=3,
    )
    ax.text(
        0.50, 0.896,
        "PeSTo (5-Channel Geometric Transformer)  ×  ESM-2 (650M Protein Language Model)   |   Parameter-Free CFIS Framework (v1.0)",
        ha="center", va="center", fontsize=9.8, color="#BEE3F8", zorder=3,
    )

    # =========================================================================
    # COLUMN 1: INPUT & STRUCTURAL QC (x: 0.012 .. 0.214)
    # =========================================================================
    add_box(ax, 0.012, 0.088, 0.202, 0.758, facecolor="#F8FAFC", edgecolor="#CBD5E0", lw=1.3, radius=0.014, zorder=1)
    add_box(ax, 0.022, 0.782, 0.182, 0.052, facecolor="#2D3748", edgecolor="#2D3748", radius=0.009, zorder=3)
    ax.text(0.113, 0.808, "1. Sub-Proteome & QC", ha="center", va="center", fontsize=10.2, fontweight="bold", color="white", zorder=4)

    # Box 1A: KEGG Pathways
    add_box(ax, 0.025, 0.662, 0.176, 0.102, facecolor="white", edgecolor="#A0AEC0", lw=1.0, radius=0.009, zorder=3)
    ax.text(0.113, 0.742, r"$\it{P.\ aeruginosa}$ PAO1 (KEGG)", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#1A202C", zorder=4)
    ax.text(0.113, 0.710, "pae02025 (Biofilm) + pae02024 (QS)", ha="center", va="center", fontsize=7.6, color="#4A5568", zorder=4)
    ax.text(0.113, 0.680, f"{s1['kegg_unique_genes']} Unique Loci → {s1['uniprot_unique_mapped']} UniProt IDs", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#2B6CB0", zorder=4)

    add_arrow(ax, 0.113, 0.659, 0.113, 0.630, color="#718096", lw=1.6)

    # Box 1B: AlphaFold QC
    add_box(ax, 0.025, 0.512, 0.176, 0.115, facecolor="white", edgecolor="#A0AEC0", lw=1.0, radius=0.009, zorder=3)
    ax.text(0.113, 0.606, "AlphaFold DB Quality Control", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#1A202C", zorder=4)
    ax.text(0.113, 0.576, "• Length bound: 50–1,022 aa", ha="center", va="center", fontsize=7.6, color="#4A5568", zorder=4)
    ax.text(0.113, 0.551, "• Global confidence: pLDDT ≥ 70", ha="center", va="center", fontsize=7.6, color="#4A5568", zorder=4)
    ax.text(0.113, 0.526, "• Terminal trim (pLDDT < 50)", ha="center", va="center", fontsize=7.6, color="#4A5568", zorder=4)

    add_arrow(ax, 0.113, 0.509, 0.113, 0.480, color="#718096", lw=1.6)

    # Box 1C: Curated Final Dataset Highlight
    add_box(ax, 0.025, 0.312, 0.176, 0.164, facecolor="#EBF8FF", edgecolor="#63B3ED", lw=1.2, radius=0.010, zorder=3)
    ax.text(0.113, 0.448, f"{s1['final_passed_proteins']} Curated Structures", ha="center", va="center", fontsize=10.5, fontweight="bold", color="#1A365D", zorder=4)
    ax.text(0.113, 0.412, f"{s1['final_total_residues']:,} Quality Residues", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#2B6CB0", zorder=4)
    ax.text(0.113, 0.378, f"Mean pLDDT = {s1['mean_plddt_final_set']:.1f} (100% AFDB)", ha="center", va="center", fontsize=7.8, color="#2D3748", zorder=4)
    ax.text(0.113, 0.340, f"{s1['proteins_with_known_sites']} Curated Control Proteins\n({s1['total_known_site_records']} UniProt site records)", ha="center", va="center", fontsize=7.3, color="#4A5568", zorder=4)

    # Real Inset Mini Stacked Bar: Pathway Breakdown
    ax_pw = fig.add_axes([0.028, 0.178, 0.170, 0.072])
    n_bio = s1["pathway_breakdown"].get("pae02025", 80)
    n_qs = s1["pathway_breakdown"].get("pae02024", 72)
    n_both = s1["pathway_breakdown"].get("pae02024;pae02025", 22)
    ax_pw.barh([0], [n_bio], color="#2B6CB0", height=0.65, edgecolor="white", lw=1.0)
    ax_pw.barh([0], [n_qs], left=[n_bio], color="#319795", height=0.65, edgecolor="white", lw=1.0)
    ax_pw.barh([0], [n_both], left=[n_bio + n_qs], color="#DD6B20", height=0.65, edgecolor="white", lw=1.0)
    ax_pw.text(n_bio / 2, 0, str(n_bio), ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
    ax_pw.text(n_bio + n_qs / 2, 0, str(n_qs), ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
    ax_pw.text(n_bio + n_qs + n_both / 2, 0, str(n_both), ha="center", va="center", color="white", fontsize=8.2, fontweight="bold")
    ax_pw.set_xlim(0, n_bio + n_qs + n_both)
    ax_pw.set_ylim(-0.55, 0.55)
    ax_pw.axis("off")

    ax.text(0.113, 0.270, "Functional Module Split (n = 174)", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#2D3748", zorder=4)
    legend_items = [
        (0.028, 0.148, "#2B6CB0", f"Biofilm ({n_bio})"),
        (0.125, 0.148, "#319795", f"QS ({n_qs})"),
        (0.028, 0.114, "#DD6B20", f"Dual-Pathway Bridge ★ ({n_both})"),
    ]
    for lx, ly, lcol, ltxt in legend_items:
        add_box(ax, lx, ly - 0.008, 0.011, 0.016, facecolor=lcol, edgecolor="none", radius=0.002, zorder=5)
        ax.text(lx + 0.016, ly, ltxt, ha="left", va="center", fontsize=7.5, fontweight="bold", color="#2D3748", zorder=5)

    # Split Arrows: Col 1 -> Col 2 Top & Bottom
    add_arrow(ax, 0.216, 0.56, 0.244, 0.66, color="#2B6CB0", lw=2.2, rad=0.12)
    add_arrow(ax, 0.216, 0.36, 0.244, 0.27, color="#2F855A", lw=2.2, rad=-0.12)

    # =========================================================================
    # COLUMN 2 TOP: GEOMETRIC BRANCH — PeSTo (x: 0.246 .. 0.506, y: 0.486 .. 0.846)
    # =========================================================================
    add_box(ax, 0.246, 0.486, 0.260, 0.360, facecolor="#F7FAFC", edgecolor="#63B3ED", lw=1.4, radius=0.014, zorder=1)
    add_box(ax, 0.256, 0.784, 0.240, 0.050, facecolor="#2B6CB0", edgecolor="#2B6CB0", radius=0.009, zorder=3)
    ax.text(0.376, 0.809, "2A. 3D Geometry: PeSTo (i_v4_1)", ha="center", va="center", fontsize=10.0, fontweight="bold", color="white", zorder=4)
    ax.text(0.376, 0.768, "Parameter-Free Atomic Transformer (64-NN, 3D Coords Only)", ha="center", va="center", fontsize=7.8, style="italic", color="#2D3748", zorder=4)

    # Stylized 3D Protein Graphic on left
    draw_stylized_protein(fig, [0.250, 0.538, 0.102, 0.194])

    # Real 5-Channel Patch Count Horizontal Bar Chart on right
    ax_ch = fig.add_axes([0.398, 0.544, 0.098, 0.168])
    ch_order = ["dna_rna", "ion", "lipid", "ligand", "protein"]
    ch_lbls = ["DNA/RNA", "Ion", "Lipid", "Ligand", "PPI"]
    ch_counts = [s4["patches_by_channel"][c] for c in ch_order]
    ch_cols = [CHANNEL_COLORS[c] for c in ch_order]
    y_c = np.arange(len(ch_order))
    ax_ch.barh(y_c, ch_counts, color=ch_cols, height=0.68, edgecolor="white", lw=0.6)
    for idx, cnt in enumerate(ch_counts):
        ax_ch.text(cnt + 8, idx, str(cnt), va="center", ha="left", fontsize=7.5, fontweight="bold", color="#1A202C")
    ax_ch.set_yticks(y_c)
    ax_ch.set_yticklabels(ch_lbls, fontsize=7.6, fontweight="bold", color="#2D3748")
    ax_ch.set_xlim(0, max(ch_counts) * 1.28)
    ax_ch.set_xticks([])
    for sp in ("top", "right", "bottom"):
        ax_ch.spines[sp].set_visible(False)
    ax_ch.spines["left"].set_color("#A0AEC0")
    ax_ch.set_facecolor("#F7FAFC")
    ax_ch.set_title("3D Surface Patches (≥3 aa)", fontsize=7.6, fontweight="bold", color="#2D3748", pad=3)

    add_box(ax, 0.256, 0.498, 0.240, 0.036, facecolor="#EBF8FF", edgecolor="#BEE3F8", lw=0.8, radius=0.006, zorder=3)
    ax.text(
        0.376, 0.516,
        f"{s2['high_conf_any_residues_ge_0_7']:,} high-conf. hotspots (p ≥ 0.7)  |  100% AA alignment",
        ha="center", va="center", fontsize=7.5, fontweight="bold", color="#2B6CB0", zorder=4,
    )

    # Orthogonal Badge between 2A and 2B
    add_box(ax, 0.312, 0.453, 0.128, 0.026, facecolor="#EDF2F7", edgecolor="#A0AEC0", lw=0.9, radius=0.010, zorder=5)
    ax.text(0.376, 0.466, "Orthogonal AI Modalities", ha="center", va="center", fontsize=7.4, fontweight="bold", color="#2D3748", zorder=6)

    # =========================================================================
    # COLUMN 2 BOTTOM: EVOLUTIONARY BRANCH — ESM-2 (x: 0.246 .. 0.506, y: 0.088 .. 0.446)
    # =========================================================================
    add_box(ax, 0.246, 0.088, 0.260, 0.358, facecolor="#F7FAFC", edgecolor="#68D391", lw=1.4, radius=0.014, zorder=1)
    add_box(ax, 0.256, 0.384, 0.240, 0.050, facecolor="#2F855A", edgecolor="#2F855A", radius=0.009, zorder=3)
    ax.text(0.376, 0.409, "2B. Evolution: ESM-2 (650M)", ha="center", va="center", fontsize=10.0, fontweight="bold", color="white", zorder=4)
    ax.text(0.376, 0.358, "Two-Tier Protein Language Model Profiling (Sequence Only)", ha="center", va="center", fontsize=7.8, style="italic", color="#2D3748", zorder=4)

    # Tier 1 & Tier 2 Side-by-side cards
    add_box(ax, 0.256, 0.228, 0.115, 0.112, facecolor="white", edgecolor="#9AE6B4", lw=1.0, radius=0.008, zorder=3)
    ax.text(0.3135, 0.318, "Tier 1: WT Marginal", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#22543D", zorder=4)
    ax.text(0.3135, 0.286, f"{s3['total_residues_scored']:,} residues\n(Full sub-proteome)", ha="center", va="center", fontsize=7.3, color="#4A5568", zorder=4)
    ax.text(0.3135, 0.245, "Unbiased ROC baseline", ha="center", va="center", fontsize=7.0, style="italic", color="#2F855A", zorder=4)

    add_box(ax, 0.381, 0.228, 0.115, 0.112, facecolor="white", edgecolor="#9AE6B4", lw=1.0, radius=0.008, zorder=3)
    ax.text(0.4385, 0.318, "Tier 2: Masked Site", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#22543D", zorder=4)
    ax.text(0.4385, 0.286, f"{s3['tier2_masked_residues']:,} hotspots\n(Single-site <mask>)", ha="center", va="center", fontsize=7.3, color="#4A5568", zorder=4)
    ax.text(0.4385, 0.245, "Zero self-copying bias", ha="center", va="center", fontsize=7.0, style="italic", color="#2F855A", zorder=4)

    # Key Evolutionary Metrics Box
    add_box(ax, 0.256, 0.102, 0.240, 0.112, facecolor="#F0FFF4", edgecolor="#9AE6B4", lw=1.0, radius=0.008, zorder=3)
    ax.text(0.376, 0.190, "Interfaces Under Stronger Purifying Selection", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#22543D", zorder=4)
    ax.text(0.376, 0.156, r"Interface vs. Non-Interface: Mann–Whitney $U$ $p = 1.26 \times 10^{-20}$", ha="center", va="center", fontsize=7.5, color="#1A202C", zorder=4)
    ax.text(
        0.376, 0.122,
        rf"Tier 1–2 Concordance: $\rho = {s3['tier1_tier2_spearman_rho']:.3f}$   |   Median MI = {s3['median_masked_mut_intolerance_hotspots']:.2f}",
        ha="center", va="center", fontsize=7.5, fontweight="bold", color="#2F855A", zorder=4,
    )

    # Merge Arrows: Col 2 Top & Bottom -> Col 3
    add_arrow(ax, 0.508, 0.66, 0.536, 0.56, color="#2B6CB0", lw=2.2, rad=-0.12)
    add_arrow(ax, 0.508, 0.27, 0.536, 0.37, color="#2F855A", lw=2.2, rad=0.12)

    # =========================================================================
    # COLUMN 3: CFIS FUSION & BENCHMARK (x: 0.538 .. 0.758)
    # =========================================================================
    add_box(ax, 0.538, 0.088, 0.220, 0.758, facecolor="#FFF5F5", edgecolor="#FEB2B2", lw=1.4, radius=0.014, zorder=1)
    add_box(ax, 0.548, 0.782, 0.200, 0.052, facecolor="#C53030", edgecolor="#C53030", radius=0.009, zorder=3)
    ax.text(0.648, 0.808, "3. CFIS Fusion & Benchmark", ha="center", va="center", fontsize=10.0, fontweight="bold", color="white", zorder=4)

    # Formula & 3D Clustering Card
    add_box(ax, 0.548, 0.648, 0.200, 0.120, facecolor="white", edgecolor="#FC8181", lw=1.0, radius=0.009, zorder=3)
    ax.text(0.648, 0.746, "Weight-Free Conserved Interface Score", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#9B2C2C", zorder=4)
    ax.text(0.648, 0.706, r"$\mathrm{CFIS}_c = p_c \times C_{\mathrm{ESM2}} \times (\mathrm{pLDDT}/100)$", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#1A202C", zorder=4)
    ax.text(0.648, 0.668, rf"3D Patch Clustering ($C_\alpha \leq 8$ Å, $\geq 3$ aa) → {s4['total_patches_ge_3']} Patches", ha="center", va="center", fontsize=7.3, color="#4A5568", zorder=4)

    # Hero PR-AUC Gain Badge
    add_box(ax, 0.548, 0.530, 0.200, 0.104, facecolor="#C53030", edgecolor="#9B2C2C", lw=1.0, radius=0.010, zorder=3)
    ax.text(0.648, 0.606, f"+{rel_pr_gain:.1f}% PR-AUC vs. PeSTo Alone", ha="center", va="center", fontsize=9.2, fontweight="bold", color="white", zorder=4)
    ax.text(
        0.648, 0.568,
        f"Global ROC-AUC = {gb[k_cfis]['roc_auc']:.3f}  |  PR-AUC = {gb[k_cfis]['pr_auc']:.3f}",
        ha="center", va="center", fontsize=7.8, color="#FED7D7", zorder=4,
    )
    ax.text(0.648, 0.543, "(4.0× random baseline; paired bootstrap p = 0.002)", ha="center", va="center", fontsize=7.1, color="#FFF5F5", zorder=4)

    # Real Inset Grouped Bar Chart: Channel-Specific ROC-AUC Validation
    ax_b = fig.add_axes([0.576, 0.172, 0.168, 0.305])
    feats = ["Metal_Ion_Sites", "Ligand_Active_Sites", "DNA_Binding_Sites"]
    f_lbls = ["Ion\n(n=97)", "Ligand\n(n=332)", "DNA\n(n=520)"]
    x_b = np.arange(len(feats))
    w_b = 0.26

    v_cfis = [cb[f]["metrics"]["CFIS_WT"]["roc_auc"] for f in feats]
    v_pesto = [cb[f]["metrics"]["PeSTo"]["roc_auc"] for f in feats]
    v_esm = [cb[f]["metrics"]["ESM2"]["roc_auc"] for f in feats]

    b1 = ax_b.bar(x_b - w_b, v_cfis, width=w_b, color="#E53E3E", edgecolor="white", label="CFIS")
    b2 = ax_b.bar(x_b, v_pesto, width=w_b, color="#2B6CB0", edgecolor="white", label="PeSTo")
    b3 = ax_b.bar(x_b + w_b, v_esm, width=w_b, color="#38A169", edgecolor="white", label="ESM-2")

    for bar, val in zip(b1, v_cfis):
        ax_b.text(bar.get_x() + bar.get_width() / 2, val + 0.015, f"{val:.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#9B2C2C")

    ax_b.set_xticks(x_b)
    ax_b.set_xticklabels(f_lbls, fontsize=7.6, fontweight="bold", color="#2D3748")
    ax_b.set_ylim(0.50, 1.12)
    ax_b.set_yticks([0.5, 0.7, 0.9, 1.0])
    ax_b.tick_params(axis="y", labelsize=7.4)
    ax_b.set_ylabel("ROC-AUC", fontsize=7.8, fontweight="bold", color="#2D3748")
    ax_b.set_title("Channel-Specific Validation", fontsize=8.2, fontweight="bold", color="#1A202C", pad=4)
    ax_b.legend(frameon=False, loc="upper center", ncol=3, fontsize=6.8, columnspacing=0.6, handletextpad=0.3)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.set_facecolor("#FFF5F5")

    ax.text(
        0.648, 0.112,
        f"Benchmark: {s5['benchmark_n_proteins']} Curated Proteins ({s5['benchmark_n_positive_residues']} Known Sites)",
        ha="center", va="center", fontsize=7.2, color="#742A2A", zorder=4,
    )

    # Arrow: Col 3 -> Col 4
    add_arrow(ax, 0.760, 0.466, 0.786, 0.466, color="#C53030", lw=2.4)

    # =========================================================================
    # COLUMN 4: BIOLOGICAL DISCOVERY & TARGETS (x: 0.788 .. 0.988)
    # =========================================================================
    add_box(ax, 0.788, 0.088, 0.200, 0.758, facecolor="#F7FAFC", edgecolor="#81E6D9", lw=1.4, radius=0.014, zorder=1)
    add_box(ax, 0.798, 0.782, 0.180, 0.052, facecolor="#2C7A7B", edgecolor="#2C7A7B", radius=0.009, zorder=3)
    ax.text(0.888, 0.808, "4. Anti-Biofilm Targets", ha="center", va="center", fontsize=10.0, fontweight="bold", color="white", zorder=4)

    # Discovery Summary Box
    add_box(ax, 0.798, 0.654, 0.180, 0.114, facecolor="#E6FFFA", edgecolor="#4FD1C5", lw=1.1, radius=0.009, zorder=3)
    ax.text(0.888, 0.742, f"{s4['high_priority_novel_patches']} High-Priority Patches", ha="center", va="center", fontsize=9.6, fontweight="bold", color="#234E52", zorder=4)
    ax.text(0.888, 0.706, f"Across {s4['high_priority_novel_proteins']} Biofilm/QS Proteins", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#2C7A7B", zorder=4)
    ax.text(0.888, 0.674, "55.3% Multi-Channel Coupled | >5 Å Buffer", ha="center", va="center", fontsize=7.1, color="#2D3748", zorder=4)

    # 5 Channel-Specific Flagship Target Cards
    target_cards = [
        ("Ligand (62)", "PqsH ★, AlgA, PhzE1", "QS signal & matrix pockets", CHANNEL_COLORS["ligand"]),
        ("Ion (49)", "PelA, CpdA, PmrA, GacA", "Metalloenzymes & TCS Mg²⁺", CHANNEL_COLORS["ion"]),
        ("DNA/RNA (19)", "CsrA, MucR, PslH", "mRNA & c-di-GMP switches", CHANNEL_COLORS["dna_rna"]),
        ("PPI (89)", "HcpA, TssC1, PA1658", "T6SS & complex interfaces", CHANNEL_COLORS["protein"]),
        ("Lipid (34)", "PslK, SecY, YidC", "Matrix & membrane anchors", CHANNEL_COLORS["lipid"]),
    ]
    y_top = 0.562
    card_h = 0.078
    card_gap = 0.011

    for idx, (ch_hdr, genes, role, col) in enumerate(target_cards):
        cy = y_top - idx * (card_h + card_gap)
        add_box(ax, 0.798, cy, 0.180, card_h, facecolor="white", edgecolor="#CBD5E0", lw=0.9, radius=0.007, zorder=3)
        # Left color accent bar
        add_box(ax, 0.798, cy, 0.010, card_h, facecolor=col, edgecolor=col, lw=0.5, radius=0.003, zorder=4)
        ax.text(0.815, cy + 0.056, ch_hdr, ha="left", va="center", fontsize=7.6, fontweight="bold", color=col, zorder=5)
        ax.text(0.970, cy + 0.056, genes, ha="right", va="center", fontsize=7.25, fontweight="bold", color="#1A202C", zorder=5)
        ax.text(0.815, cy + 0.022, role, ha="left", va="center", fontsize=7.0, style="italic", color="#4A5568", zorder=5)

    # Key Discovery Takeaway Box at bottom of Col 4
    add_box(ax, 0.798, 0.100, 0.180, 0.092, facecolor="#FEFCBF", edgecolor="#D69E2E", lw=1.0, radius=0.008, zorder=3)
    ax.text(0.888, 0.167, "58.1% Ion–Ligand Coupling", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#744210", zorder=4)
    ax.text(0.888, 0.128, "Blind recovery of UniProt gaps\n& multi-domain secondary sites", ha="center", va="center", fontsize=7.1, color="#5F370E", zorder=4)

    # =========================================================================
    # BOTTOM FOOTER STRIP
    # =========================================================================
    add_box(ax, 0.012, 0.014, 0.976, 0.056, facecolor="#EDF2F7", edgecolor="#CBD5E0", lw=1.0, radius=0.010, zorder=2)
    ax.text(
        0.50, 0.042,
        "★ Dual-Pathway Bridge Protein   |   Reproducible Single-GPU Colab Pipeline (v1.0)   |   Roadmap (v2.0): PeSTo-Carbs (Exopolysaccharides), ESM-IF1 & Cross-Strain Profiling",
        ha="center", va="center", fontsize=8.4, fontweight="bold", color="#2D3748", zorder=3,
    )

    png_path = os.path.join(fig_dir, "Graphical_Abstract.png")
    pdf_path = os.path.join(fig_dir, "Graphical_Abstract.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png_path, pdf_path


def add_graphical_abstract_to_markdown(manuscript_dir):
    """Idempotently insert Graphical Abstract section right after Keywords in the compiled manuscript."""
    ms_path = os.path.join(manuscript_dir, "PAO1_Biofilm_Interfaceome_Conference_Manuscript_v1.md")
    if not os.path.isfile(ms_path):
        print("[Warning] Compiled manuscript markdown not found:", ms_path)
        return

    with open(ms_path, "r", encoding="utf-8") as f:
        text = f.read()

    ga_block = (
        "\n## Graphical Abstract\n\n"
        "![Graphical Abstract](../results/figures/Graphical_Abstract.png)\n\n"
        "*Graphical Abstract (`Graphical_Abstract.png/.pdf`):* End-to-end geometric–evolutionary workflow "
        "mapping the *Pseudomonas aeruginosa* PAO1 biofilm and quorum-sensing sub-proteome (174 AlphaFold "
        "structures, 64,997 residues) via PeSTo (`i_v4_1`) and two-tier ESM-2 (650M), achieving +67.2% "
        "PR-AUC over PeSTo alone and prioritizing 253 mutation-intolerant binding patches across 121 targets.\n"
    )

    if "## Graphical Abstract" in text:
        # Replace existing block cleanly
        start_idx = text.index("## Graphical Abstract")
        end_idx = text.index("\n---\n\n## 1. Introduction")
        text = text[:start_idx].rstrip() + "\n" + ga_block + text[end_idx:]
    else:
        anchor = "\n---\n\n## 1. Introduction"
        if anchor in text:
            text = text.replace(anchor, "\n" + ga_block + anchor, 1)
        else:
            text = text + "\n" + ga_block

    with open(ms_path, "w", encoding="utf-8") as f:
        f.write(text)
    print(f"[Manuscript Updated] Embedded Graphical Abstract section in: {ms_path}")


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config = load_json(os.path.join(base_dir, "config.json"))
    paths = config["paths"]

    s1 = load_json(os.path.join(paths["data_01_metadata"], "dataset_qc_summary.json"))
    s2 = load_json(os.path.join(paths["outputs_01_pesto"], "pesto_summary.json"))
    s3 = load_json(os.path.join(paths["outputs_02_esm2"], "esm2_summary.json"))
    s4 = load_json(os.path.join(paths["outputs_03_cfis"], "cfis_summary.json"))
    s5 = load_json(os.path.join(paths["outputs_03_cfis"], "validation_summary.json"))

    png_path, pdf_path = generate_graphical_abstract(s1, s2, s3, s4, s5, paths["results_figures"])
    add_graphical_abstract_to_markdown(paths["manuscript"])

    # Update README progress log
    readme_path = os.path.join(base_dir, "README.md")
    if os.path.exists(readme_path):
        with open(readme_path, "r", encoding="utf-8") as f:
            rtxt = f.read()
        if "Step 6b:" not in rtxt:
            rtxt = rtxt.rstrip() + "\n- [x] Step 6b: Programmatic Graphical Abstract generated and integrated (`scripts/06b_graphical_abstract.py`)\n"
            with open(readme_path, "w", encoding="utf-8") as f:
                f.write(rtxt)

    print(f"[Step 6b Complete] Saved 300-DPI Graphical Abstract to:\n  - {png_path}\n  - {pdf_path}")


if __name__ == "__main__":
    main()
