"""
Step 8 (Nature-Style Dual-View Edition): Publication-grade headless PyMOL
3D rendering of four flagship PAO1 biofilm targets (PqsH, PelA, MucR, CsrA).
Each panel pairs:
  - Left: Global opaque ambient-occlusion molecular surface (PeSTo/Nature style,
          zero transparency artifacts or black cartoon ink outlines)
  - Right: Tightly zoomed pocket view (crisp cartoon + CPK-colored side-chain
           sticks of the top 6 highest-CFIS residues)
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
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

warnings.filterwarnings("ignore")

# Exact shared colormap used identically in PyMOL per-residue RGB and Matplotlib colorbar
CFIS_CMAP = LinearSegmentedColormap.from_list(
    "cfis_nature",
    ["#FDE047", "#F59E0B", "#EA580C", "#B91C1C"],
)
CFIS_NORM = Normalize(vmin=0.45, vmax=0.95)

FLAGSHIP_TARGETS = [
    {
        "panel": "A",
        "uniprot_id": "Q9I0Q0",
        "gene": "PqsH",
        "locus": "PA2587",
        "channel": "ligand",
        "title": "A. PqsH (PA2587) ★ — Ligand Pocket",
        "subtitle": "Dual-pathway quinolone synthase (PQS biosynthesis)",
        "show_known": False,
    },
    {
        "panel": "B",
        "uniprot_id": "Q9HZE4",
        "gene": "PelA",
        "locus": "PA3064",
        "channel": "ion",
        "title": "B. PelA (PA3064) — Ion/Ligand Cleft",
        "subtitle": "Pel exopolysaccharide matrix hydrolase/deacetylase",
        "show_known": False,
    },
    {
        "panel": "C",
        "uniprot_id": "Q9I310",
        "gene": "MucR",
        "locus": "PA1727",
        "channel": "ion",
        "title": "C. MucR (PA1727) — Distal Domain (23.6 Å)",
        "subtitle": "Bifunctional c-di-GMP enzyme (Teal: UniProt site | Warm: Distal patch)",
        "show_known": True,
    },
    {
        "panel": "D",
        "uniprot_id": "O69078",
        "gene": "CsrA",
        "locus": "PA0905",
        "channel": "dna_rna",
        "title": "D. CsrA/RsmA (PA0905) — DNA/RNA–PPI",
        "subtitle": "Global post-transcriptional biofilm regulator",
        "show_known": False,
    },
]


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def compute_studio_rotation(all_xyz, patch_xyz, known_xyz=None):
    """Orient protein so the hotspot faces +Z (and known->patch spans X for MucR)."""
    c_prot = all_xyz.mean(axis=0)
    shifted = all_xyz - c_prot

    if known_xyz is not None and len(known_xyz) > 0:
        c_patch = patch_xyz.mean(axis=0)
        c_known = known_xyz.mean(axis=0)
        v_x = c_patch - c_known
        e_x = v_x / (np.linalg.norm(v_x) + 1e-8)

        mid = 0.5 * (c_patch + c_known)
        # Use local neighborhood centroid (within 26 A of midpoint) so distant lobes do not skew viewing angle
        dists_mid = np.linalg.norm(all_xyz - mid, axis=1)
        local_xyz = all_xyz[dists_mid <= 26.0]
        c_local = local_xyz.mean(axis=0) if len(local_xyz) >= 10 else c_prot

        v_z = mid - c_local
        v_z = v_z - np.dot(v_z, e_x) * e_x
        if np.linalg.norm(v_z) < 1e-3:
            proj = (local_xyz - c_local) - np.outer((local_xyz - c_local) @ e_x, e_x)
            _, _, vt = np.linalg.svd(proj, full_matrices=False)
            v_z = vt[-1]
        e_z = v_z / (np.linalg.norm(v_z) + 1e-8)
        # Flip camera axis if sites sit behind local neighborhood median
        sites_z = np.concatenate([patch_xyz, known_xyz], axis=0) @ e_z
        if np.mean(sites_z) < np.median(local_xyz @ e_z):
            e_z = -e_z
        e_y = np.cross(e_z, e_x)
        e_y = e_y / (np.linalg.norm(e_y) + 1e-8)
    else:
        v_z = patch_xyz.mean(axis=0) - c_prot
        e_z = np.array([0.0, 0.0, 1.0]) if np.linalg.norm(v_z) < 1e-3 else v_z / np.linalg.norm(v_z)
        proj = shifted - np.outer(shifted @ e_z, e_z)
        _, _, vt = np.linalg.svd(proj, full_matrices=False)
        e_x = vt[0]
        e_x = e_x - np.dot(e_x, e_z) * e_z
        e_x = e_x / (np.linalg.norm(e_x) + 1e-8)
        e_y = np.cross(e_z, e_x)
        e_y = e_y / (np.linalg.norm(e_y) + 1e-8)

    R = np.vstack([e_x, e_y, e_z])
    if np.linalg.det(R) < 0:
        R[1] *= -1.0
    return c_prot, R


def write_oriented_pdb(in_pdb, out_pdb, patch_resseqs, known_resseqs=None):
    """Rotate structure to optimal camera frame and identify closest known-patch CA pair."""
    ca_coords = {}
    raw_lines = []
    with open(in_pdb, "r", encoding="utf-8") as f:
        for line in f:
            raw_lines.append(line)
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                resseq = int(line[22:26].strip())
                ca_coords[resseq] = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                    dtype=np.float64,
                )

    all_xyz = np.array(list(ca_coords.values()), dtype=np.float64)
    patch_valid = [r for r in patch_resseqs if r in ca_coords]
    patch_xyz = np.array([ca_coords[r] for r in patch_valid], dtype=np.float64)

    known_valid = [r for r in (known_resseqs or []) if r in ca_coords]
    known_xyz = np.array([ca_coords[r] for r in known_valid], dtype=np.float64) if known_valid else None

    closest_pair = None
    if known_xyz is not None and len(patch_xyz) > 0:
        dmat = cdist(known_xyz, patch_xyz)
        ki, pi = np.unravel_index(np.argmin(dmat), dmat.shape)
        closest_pair = (known_valid[ki], patch_valid[pi], float(dmat[ki, pi]))

    c_prot, R = compute_studio_rotation(all_xyz, patch_xyz, known_xyz)

    out_lines = []
    for line in raw_lines:
        if line.startswith("ATOM  "):
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            rot = (xyz - c_prot) @ R.T
            out_lines.append(
                f"{line[:30]}{rot[0]:8.3f}{rot[1]:8.3f}{rot[2]:8.3f}{line[54:]}"
            )
        else:
            out_lines.append(line)

    with open(out_pdb, "w", encoding="utf-8") as f:
        f.writelines(out_lines)

    return closest_pair


def build_exact_color_commands(patch_resseqs, score_map, obj_name="prot"):
    """Assign exact Matplotlib-matched RGB colors per patch residue in PyMOL."""
    cmds = []
    for r in patch_resseqs:
        val = float(score_map.get(r, 0.45))
        rgba = CFIS_CMAP(CFIS_NORM(val))
        cname = f"cfis_r{r}"
        cmds.append(f"set_color {cname}, [{rgba[0]:.4f}, {rgba[1]:.4f}, {rgba[2]:.4f}]")
        cmds.append(f"color {cname}, {obj_name} and resi {r}")
    return cmds


def run_pymol_script(pml_path, expected_png):
    """Execute headless PyMOL and fail loudly on any error."""
    res = subprocess.run(["pymol", "-cq", pml_path], capture_output=True, text=True, timeout=180)
    if res.returncode != 0 or not os.path.isfile(expected_png):
        raise RuntimeError(
            f"PyMOL failed (exit={res.returncode}) for {pml_path}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )


def render_global_surface_view(pdb_path, png_path, pml_path, patch_resseqs, score_map, known_resseqs=None, closest_pair=None):
    """Render clean matte opaque clay-lit molecular surface (PeSTo / Nature style)."""
    lines = [
        "reinitialize",
        "bg_color white",
        "set orthoscopic, on",
        "set ray_opaque_background, on",
        "set antialias, 2",
        "set ray_trace_mode, 0",
        "set ray_shadows, 0",
        "set ambient_occlusion_mode, 1",
        "set ambient_occlusion_scale, 14",
        "set ambient_occlusion_smooth, 10",
        "set ambient, 0.42",
        "set direct, 0.52",
        "set spec_reflect, 0.12",
        "set spec_power, 65",
        "set depth_cue, 0",
        "set surface_quality, 1",
        "",
        "set_color clay_bg, [0.91, 0.93, 0.96]",
        "set_color known_teal, [0.05, 0.58, 0.53]",
        "set_color navy_dash, [0.10, 0.21, 0.36]",
        "",
        f"load {pdb_path}, prot",
        "hide everything, prot",
        "set cartoon_fancy_helices, 1",
        "set cartoon_smooth_loops, 1",
    ]

    if known_resseqs:
        # Multi-domain contrast mode (MucR): crisp cartoon fold + bold solid surfaces on both pockets
        known_sel = "+".join(str(r) for r in known_resseqs)
        patch_sel = "+".join(str(r) for r in patch_resseqs)
        lines.extend([
            "set_color mucr_cart, [0.80, 0.84, 0.90]",
            "show cartoon, prot",
            "color mucr_cart, prot",
            f"create known_obj, prot and resi {known_sel}",
            f"create patch_obj, prot and resi {patch_sel}",
            "hide everything, known_obj or patch_obj",
            "show surface, known_obj or patch_obj",
            "color known_teal, known_obj",
        ])
        lines.extend(build_exact_color_commands(patch_resseqs, score_map, obj_name="patch_obj"))
    else:
        lines.extend([
            "show surface, prot",
            "color clay_bg, prot",
        ])
        lines.extend(build_exact_color_commands(patch_resseqs, score_map, obj_name="prot"))

    if closest_pair is not None:
        k_res, p_res, _ = closest_pair
        lines.extend([
            f"distance gap_line, (prot and resi {k_res} and name CA), (prot and resi {p_res} and name CA)",
            "hide labels, gap_line",
            "color navy_dash, gap_line",
            "set dash_width, 4.5",
            "set dash_gap, 0.40",
            "set dash_length, 0.70",
        ])

    lines.extend([
        "reset",
        ("zoom (known_obj or patch_obj), 19.0, complete=1" if known_resseqs else "zoom prot, 1.5, complete=1"),
        "ray 1100, 1000",
        f"png {png_path}, dpi=300",
        "quit",
    ])

    with open(pml_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    run_pymol_script(pml_path, png_path)


def render_zoomed_pocket_view(pdb_path, png_path, pml_path, patch_resseqs, top_stick_resseqs, score_map, zoom_buf=5.0):
    """Render tightly zoomed pocket closeup: clean opaque cartoon + CPK side-chain sticks."""
    patch_sel = "+".join(str(r) for r in patch_resseqs)
    stick_sel = "+".join(str(r) for r in top_stick_resseqs)

    lines = [
        "reinitialize",
        "bg_color white",
        "set orthoscopic, on",
        "set ray_opaque_background, on",
        "set antialias, 2",
        "set ray_trace_mode, 0",
        "set ray_shadows, 0",
        "set ambient, 0.45",
        "set direct, 0.55",
        "set spec_reflect, 0.18",
        "set spec_power, 80",
        "set depth_cue, 0",
        "set cartoon_fancy_helices, 1",
        "set cartoon_smooth_loops, 1",
        "set cartoon_oval_width, 0.24",
        "set cartoon_oval_length, 1.25",
        "set stick_radius, 0.21",
        "set valence, 0",
        "",
        "set_color cart_bg, [0.80, 0.84, 0.89]",
        "set_color cpk_o, [0.86, 0.15, 0.15]",
        "set_color cpk_n, [0.15, 0.39, 0.92]",
        "set_color cpk_s, [0.92, 0.70, 0.03]",
        "",
        f"load {pdb_path}, prot",
        "hide everything, prot",
        "show cartoon, prot",
        "color cart_bg, prot",
    ]

    lines.extend(build_exact_color_commands(patch_resseqs, score_map, obj_name="prot"))

    lines.extend([
        f"select patch_sel, prot and resi {patch_sel}",
        f"select top_sticks, prot and resi {stick_sel} and not name C+N+O",
        "show sticks, top_sticks",
        # CPK heteroatom coloring on top of CFIS-colored carbon skeletons
        "color cpk_o, top_sticks and elem O",
        "color cpk_n, top_sticks and elem N",
        "color cpk_s, top_sticks and elem S",
        "reset",
        f"zoom patch_sel, {zoom_buf:.1f}, complete=1",
        "ray 900, 900",
        f"png {png_path}, dpi=300",
        "quit",
    ])

    with open(pml_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    run_pymol_script(pml_path, png_path)


def tight_crop_rgb(img, target_aspect=1.10, pad_frac=0.06):
    """Tightly crop white margins on global surface render to uniform aspect ratio."""
    rgb = img[:, :, :3].astype(np.float32)
    mask = np.any(rgb < 0.985, axis=2)
    if not mask.any():
        return rgb

    ys, xs = np.where(mask)
    crop = rgb[int(ys.min()) : int(ys.max()) + 1, int(xs.min()) : int(xs.max()) + 1, :]
    h, w, _ = crop.shape
    pad = int(round(pad_frac * max(h, w)))
    nh, nw = h + 2 * pad, w + 2 * pad

    if nw / float(nh) < target_aspect:
        tw = int(round(nh * target_aspect))
        ex = tw - nw
        pl, pr = pad + ex // 2, pad + (ex - ex // 2)
        pt, pb = pad, pad
        fh, fw = nh, tw
    else:
        th = int(round(nw / target_aspect))
        ey = th - nh
        pt, pb = pad + ey // 2, pad + (ey - ey // 2)
        pl, pr = pad, pad
        fh, fw = th, nw

    canvas = np.ones((fh, fw, 3), dtype=np.float32)
    canvas[pt : pt + h, pl : pl + w, :] = crop
    return canvas


def compose_figure5(panel_items, fig_dir):
    """Build 2x2 Nature-style Figure 5 with Global Surface (left) + Zoomed Pocket (right) per target."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })

    fig = plt.figure(figsize=(14.2, 11.4), facecolor="white")

    # Clean spacious suptitle well separated from top panels
    fig.text(
        0.50, 0.972,
        r"Three-Dimensional Mapping of Prioritized Biofilm Hotspots ($\mathrm{CFIS}_{\mathrm{mask}}$)",
        ha="center", va="top", fontsize=14.2, fontweight="bold", color="#1A202C",
    )
    fig.text(
        0.50, 0.943,
        "Each panel pairs a global ambient-occlusion molecular surface (left) with a zoomed cartoon + stick pocket view of top-CFIS residues (right)",
        ha="center", va="top", fontsize=9.3, style="italic", color="#4A5568",
    )

    # Outer 2x2 grid for the 4 flagship targets
    outer_gs = fig.add_gridspec(2, 2, left=0.028, right=0.972, top=0.885, bottom=0.108, wspace=0.075, hspace=0.26)

    for idx, item in enumerate(panel_items):
        r, c = divmod(idx, 2)
        cell_box = outer_gs[r, c].get_position(fig)

        # Panel card outer border (clean light-gray card framing both sub-views + footer)
        card_ax = fig.add_axes([cell_box.x0, cell_box.y0, cell_box.width, cell_box.height], zorder=0)
        card_ax.set_facecolor("#FFFFFF")
        card_ax.set_xticks([])
        card_ax.set_yticks([])
        for sp in card_ax.spines.values():
            sp.set_edgecolor("#CBD5E0")
            sp.set_linewidth(1.15)

        # Two-line panel header cleanly above the card
        card_ax.text(
            0.0, 1.072, item["title"], transform=card_ax.transAxes,
            fontsize=11.0, fontweight="bold", color="#1A365D", ha="left", va="bottom",
        )
        card_ax.text(
            0.0, 1.018, item["subtitle"], transform=card_ax.transAxes,
            fontsize=8.3, style="italic", color="#4A5568", ha="left", va="bottom",
        )

        # Inner sub-axes inside the card: Global Surface (left 54%) + Zoomed Pocket (right 42%)
        pad_x = 0.015 * cell_box.width
        footer_h = 0.145 * cell_box.height
        img_y0 = cell_box.y0 + footer_h
        img_h = cell_box.height - footer_h - 0.03 * cell_box.height

        left_w = 0.545 * cell_box.width
        right_w = 0.405 * cell_box.width
        gap_w = cell_box.width - left_w - right_w - 2 * pad_x

        # Left sub-axis: Global Opaque Surface
        ax_g = fig.add_axes([cell_box.x0 + pad_x, img_y0, left_w, img_h], zorder=2)
        g_img = tight_crop_rgb(plt.imread(item["global_png"]), target_aspect=1.18, pad_frac=0.05)
        ax_g.imshow(g_img)
        ax_g.set_xticks([])
        ax_g.set_yticks([])
        for sp in ax_g.spines.values():
            sp.set_visible(False)
        left_lbl = "Domain Architecture" if item["show_known"] else "Global Surface"
        ax_g.text(
            0.02, 0.97, left_lbl, transform=ax_g.transAxes,
            fontsize=7.6, fontweight="bold", color="#2D3748", ha="left", va="top",
            bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F1F5F9", "edgecolor": "#CBD5E0", "lw": 0.7},
        )
        if item["show_known"]:
            handles = [
                Patch(facecolor="#0D9488", edgecolor="#1E293B", lw=0.5, label="Known Site"),
                Patch(facecolor="#EA580C", edgecolor="#1E293B", lw=0.5, label="Distal (23.6 Å)"),
            ]
            ax_g.legend(
                handles=handles, loc="lower left", frameon=True, facecolor="white",
                framealpha=0.94, edgecolor="#CBD5E0", fontsize=7.0, handlelength=1.0, borderpad=0.28,
            )

        # Right sub-axis: Zoomed Pocket View (cartoon + CPK sticks)
        ax_z = fig.add_axes([cell_box.x0 + pad_x + left_w + gap_w, img_y0 + 0.02 * img_h, right_w, img_h * 0.96], zorder=2)
        z_img = plt.imread(item["zoom_png"])[:, :, :3]
        ax_z.imshow(z_img)
        ax_z.set_xticks([])
        ax_z.set_yticks([])
        for sp in ax_z.spines.values():
            sp.set_edgecolor("#94A3B8")
            sp.set_linewidth(0.95)
            sp.set_linestyle("--")
        ax_z.text(
            0.04, 0.96, "Pocket Close-Up", transform=ax_z.transAxes,
            fontsize=7.5, fontweight="bold", color="#9A3412", ha="left", va="top",
            bbox={"boxstyle": "round,pad=0.22", "facecolor": "#FFF7ED", "edgecolor": "#FDBA74", "lw": 0.7},
        )

        # Clean two-line footer strip inside bottom of panel card
        card_ax.axhline(0.145, color="#E2E8F0", lw=0.9, zorder=1)
        metric_line = (
            rf"Patch: {item['n_res']} aa   |   "
            rf"$\mathrm{{CFIS}}_{{\mathrm{{mask}}}} = {item['cfis']:.3f}$   |   "
            rf"$C_{{\mathrm{{mask}}}} = {item['cons']:.2f}$   |   "
            rf"$\mathrm{{MI}} = {item['mi']:.1f}$"
        )
        card_ax.text(
            0.50, 0.095, metric_line, transform=card_ax.transAxes,
            fontsize=8.2, fontweight="bold", color="#1A202C", ha="center", va="center",
        )
        card_ax.text(
            0.50, 0.036, f"Top hotspot residues (sticks): {item['top_res_label']}",
            transform=card_ax.transAxes,
            fontsize=7.5, color="#475569", ha="center", va="center",
        )

    # Shared bottom horizontal colorbar matching PyMOL RGB exactly
    cax = fig.add_axes([0.23, 0.048, 0.54, 0.020])
    sm = ScalarMappable(cmap=CFIS_CMAP, norm=CFIS_NORM)
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.set_label(
        r"Residue-Level Masked CFIS ($\mathrm{CFIS}_{\mathrm{mask}}$)  |  Light Slate: Non-Patch Fold  |  Teal (Panel C): Curated UniProt Site",
        fontsize=8.6, fontweight="bold", color="#2D3748", labelpad=5,
    )
    cbar.set_ticks([0.45, 0.55, 0.65, 0.75, 0.85, 0.95])
    cbar.ax.tick_params(labelsize=8.2)

    png_out = os.path.join(fig_dir, "Fig5_3D_Target_Hotspots.png")
    pdf_out = os.path.join(fig_dir, "Fig5_3D_Target_Hotspots.pdf")
    fig.savefig(png_out, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_out, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png_out, pdf_out


def sync_manuscript_and_docx(base_dir, manuscript_dir):
    """Ensure Figure 5 caption describes the dual-view Nature-style layout and 07_export_docx embeds Fig 5."""
    ms_path = os.path.join(manuscript_dir, "PAO1_Biofilm_Interfaceome_Conference_Manuscript_v1.md")
    if os.path.isfile(ms_path):
        with open(ms_path, "r", encoding="utf-8") as f:
            txt = f.read()

        new_fig5_cap = (
            "- **Figure 5 (`Fig5_3D_Target_Hotspots.png/.pdf`):** Three-dimensional PyMOL structural mapping of four flagship *P. aeruginosa* PAO1 anti-biofilm targets colored by residue-level $\\text{CFIS}^{\\text{mask}}$ (gold–orange–crimson gradient; non-patch fold in light slate). Each panel pairs a global ambient-occlusion molecular surface (left) with a tightly zoomed cartoon and CPK-colored stick close-up of the top six hotspot residues (right). **(A)** Dual-pathway quinolone synthase **PqsH** (`PA2587`, 39-residue ligand pocket). **(B)** Pel exopolysaccharide enzyme **PelA** (`PA3064`, 13-residue metal-ion/ligand cleft). **(C)** Bifunctional c-di-GMP regulator **MucR** (`PA1727`), contrasting the curated UniProt functional site (teal) against the spatially distinct secondary ion/cofactor domain recovered at 23.6 Å distance (dashed navy line). **(D)** Master post-transcriptional biofilm switch **CsrA/RsmA** (`PA0905`, 39-residue nucleic-acid/PPI interface).\n"
        )

        # Replace existing Figure 5 caption if present, otherwise insert before Table 1
        lines = txt.splitlines(keepends=True)
        replaced = False
        for i, ln in enumerate(lines):
            if ln.startswith("- **Figure 5 (`Fig5_3D_Target_Hotspots"):
                lines[i] = new_fig5_cap
                replaced = True
                break
        if replaced:
            txt = "".join(lines)
        else:
            anchor = "- **Table 1 (`Table1_top_novel_patches_by_channel.csv`):**"
            if anchor in txt:
                txt = txt.replace(anchor, new_fig5_cap + anchor, 1)

        if "are illustrated in **Figure 5**" not in txt:
            old_end = "($p_{\\text{adj}} = 0.045$)."
            if old_end in txt:
                txt = txt.replace(
                    old_end,
                    old_end + " Representative three-dimensional structural mappings of four flagship targets (**PqsH**, **PelA**, **MucR**, and **CsrA**) are illustrated in **Figure 5**.",
                    1,
                )

        with open(ms_path, "w", encoding="utf-8") as f:
            f.write(txt)

    docx_script = os.path.join(base_dir, "scripts", "07_export_docx.py")
    if os.path.isfile(docx_script):
        with open(docx_script, "r", encoding="utf-8") as f:
            dcode = f.read()
        if "Fig5_3D_Target_Hotspots.png" not in dcode:
            dcode = dcode.replace(
                '(4, "Fig4_Coupling_and_Pathways.png"),',
                '(4, "Fig4_Coupling_and_Pathways.png"),\n        (5, "Fig5_3D_Target_Hotspots.png"),',
            )
            dcode = dcode.replace("Graphical Abstract + 4 Figures", "Graphical Abstract + 5 Figures")
            with open(docx_script, "w", encoding="utf-8") as f:
                f.write(dcode)


def main():
    base_dir, config = load_config()
    paths = config["paths"]

    meta_dir = paths["data_01_metadata"]
    pdb_clean_dir = paths["data_03_pdb_clean"]
    cfis_dir = paths["outputs_03_cfis"]
    pymol_dir = paths["results_pymol_structures"]
    fig_dir = paths["results_figures"]
    manuscript_dir = paths["manuscript"]

    df_res = pd.read_parquet(os.path.join(cfis_dir, "cfis_residue_master.parquet"))
    df_patches = pd.read_csv(os.path.join(cfis_dir, "surface_patches_all.csv"))
    df_sites = pd.read_csv(os.path.join(meta_dir, "known_sites_final.csv"))

    panel_items = []
    for cfg in FLAGSHIP_TARGETS:
        acc = cfg["uniprot_id"]
        ch = cfg["channel"]
        sub_p = (
            df_patches[(df_patches["uniprot_id"] == acc) & (df_patches["channel"] == ch) & (df_patches["is_novel"])]
            .sort_values(by=["patch_priority_score", "mean_cfis_masked"], ascending=[False, False])
            .head(1)
        )
        row = sub_p.iloc[0]
        patch_resseqs = [int(x) for x in str(row["all_resseqs"]).split(",")]

        known_resseqs = []
        if cfg["show_known"]:
            ks = df_sites[df_sites["uniprot_id"] == acc]
            for _, kr in ks.iterrows():
                known_resseqs.extend(range(int(kr["start"]), int(kr["end"]) + 1))
            known_resseqs = sorted(set(known_resseqs))

        sub_res = df_res[df_res["uniprot_id"] == acc]
        score_map = {
            int(r): (float(v) if pd.notna(v) else 0.0)
            for r, v in zip(sub_res["resseq"], sub_res[f"cfis_masked_{ch}"])
        }
        aa_map = {int(r): str(aa) for r, aa in zip(sub_res["resseq"], sub_res["wt_aa"])}

        # Top 6 residues by CFIS_masked for zoomed stick visualization + clean footer label
        top6 = sorted(patch_resseqs, key=lambda r: score_map.get(r, 0.0), reverse=True)[:6]
        top_res_label = ", ".join(f"{aa_map.get(r, '')}{r}" for r in top6)

        in_pdb = os.path.join(pdb_clean_dir, f"{acc}.pdb")
        rot_pdb = os.path.join(pymol_dir, f"Fig5v2_{cfg['panel']}_{cfg['gene']}_{ch}.pdb")
        global_png = os.path.join(pymol_dir, f"Fig5v2_{cfg['panel']}_{cfg['gene']}_global.png")
        global_pml = os.path.join(pymol_dir, f"Fig5v2_{cfg['panel']}_{cfg['gene']}_global.pml")
        zoom_png = os.path.join(pymol_dir, f"Fig5v2_{cfg['panel']}_{cfg['gene']}_zoom.png")
        zoom_pml = os.path.join(pymol_dir, f"Fig5v2_{cfg['panel']}_{cfg['gene']}_zoom.pml")

        print(f"[PyMOL Dual-View] Panel {cfg['panel']}: {cfg['gene']} ({acc}, {ch}) | Top sticks: {top_res_label}")
        closest_pair = write_oriented_pdb(in_pdb, rot_pdb, patch_resseqs, known_resseqs)
        render_global_surface_view(rot_pdb, global_png, global_pml, patch_resseqs, score_map, known_resseqs, closest_pair)
        zoom_buf = 0.8 if len(sub_res) < 100 else 5.0
        render_zoomed_pocket_view(rot_pdb, zoom_png, zoom_pml, patch_resseqs, top6, score_map, zoom_buf=zoom_buf)

        panel_items.append({
            **cfg,
            "global_png": global_png,
            "zoom_png": zoom_png,
            "top_res_label": top_res_label,
            "n_res": int(row["n_residues"]),
            "cfis": float(row["mean_cfis_masked"]),
            "cons": float(row["mean_masked_cons"]),
            "mi": float(row["mean_masked_mut_intol"]),
        })

    png_out, pdf_out = compose_figure5(panel_items, fig_dir)
    sync_manuscript_and_docx(base_dir, manuscript_dir)
    print(f"\n[Step 8 Dual-View Complete] Fresh Figure 5 saved to:\n  - {png_out}\n  - {pdf_out}")


if __name__ == "__main__":
    main()
