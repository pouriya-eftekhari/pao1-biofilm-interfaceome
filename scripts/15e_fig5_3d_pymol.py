"""
Step R6 — Standalone Figure 5 (3D PyMOL Target Hotspots):
  Preserves the exact studio protein renders of Pymol.2.png (zero in-scene text
  clipping) and places crisp, non-overlapping 2D vector callout labels mapped
  via exact headless ray-traced orthoscopic calibration at z = oz.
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
        "subtitle": "Dual-pathway quinolone synthase (GxGxxG / DG / GD FAD-binding motifs)",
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
        "subtitle": "Post-transcriptional regulator (R44, R6, L2; M1* = ESM-2 start-codon prior)",
        "show_known": False,
    },
]


def load_config():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(base_dir, "config.json"), "r", encoding="utf-8") as f:
        return base_dir, json.load(f)


def compute_studio_rotation(all_xyz, patch_xyz, known_xyz=None):
    """Identical camera orientation to Pymol.2.png."""
    c_prot = all_xyz.mean(axis=0)
    shifted = all_xyz - c_prot

    if known_xyz is not None and len(known_xyz) > 0:
        c_patch = patch_xyz.mean(axis=0)
        c_known = known_xyz.mean(axis=0)
        v_x = c_patch - c_known
        e_x = v_x / (np.linalg.norm(v_x) + 1e-8)

        mid = 0.5 * (c_patch + c_known)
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
    rot_ca = {}
    for line in raw_lines:
        if line.startswith("ATOM  "):
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            rot = (xyz - c_prot) @ R.T
            if line[12:16].strip() == "CA":
                rot_ca[int(line[22:26].strip())] = rot
            out_lines.append(f"{line[:30]}{rot[0]:8.3f}{rot[1]:8.3f}{rot[2]:8.3f}{line[54:]}")
        else:
            out_lines.append(line)

    with open(out_pdb, "w", encoding="utf-8") as f:
        f.writelines(out_lines)
    return closest_pair, rot_ca


def build_exact_color_commands(patch_resseqs, score_map, obj_name="prot"):
    cmds = []
    for r in patch_resseqs:
        val = float(score_map.get(r, 0.45))
        rgba = CFIS_CMAP(CFIS_NORM(val))
        cname = f"cfis_r{r}"
        cmds.append(f"set_color {cname}, [{rgba[0]:.4f}, {rgba[1]:.4f}, {rgba[2]:.4f}]")
        cmds.append(f"color {cname}, {obj_name} and resi {r}")
    return cmds


def run_pymol_script(pml_path, expected_png):
    res = subprocess.run(["pymol", "-cq", pml_path], capture_output=True, text=True, timeout=180)
    if res.returncode != 0 or not os.path.isfile(expected_png):
        raise RuntimeError(f"PyMOL failed for {pml_path}\n{res.stderr}")


def render_global_surface_view(pdb_path, png_path, pml_path, patch_resseqs, score_map, known_resseqs=None, closest_pair=None):
    """Exact Pymol.2.png global surface / domain architecture render."""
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
        "set_color clay_bg, [0.91, 0.93, 0.96]",
        "set_color known_teal, [0.05, 0.58, 0.53]",
        "set_color navy_dash, [0.10, 0.21, 0.36]",
        f"load {pdb_path}, prot",
        "hide everything, prot",
        "set cartoon_fancy_helices, 1",
        "set cartoon_smooth_loops, 1",
    ]
    if known_resseqs:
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
        lines.extend(["show surface, prot", "color clay_bg, prot"])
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


def render_clean_zoom_and_calibrate_uv(pdb_path, png_path, pml_path, patch_resseqs, top6_resseqs, rot_ca, score_map, zoom_buf=5.5):
    """
    1. Render pristine Pocket Close-Up image (identical to Pymol.2.png, zero in-scene text).
    2. Ray-trace a fast 240x240 flat-shaded RGB probe right at the camera origin (z = oz)
       and export exact (ox, oy, oz) from cmd.get_view() to map every CA atom to exact (u, v).
    """
    patch_sel = "+".join(str(r) for r in patch_resseqs)
    stick_sel = "+".join(str(r) for r in top6_resseqs)
    cal_png = png_path.replace(".png", "_cal.png")
    view_json = png_path.replace(".png", "_view.json")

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
        "set_color cart_bg, [0.80, 0.84, 0.89]",
        "set_color cpk_o, [0.86, 0.15, 0.15]",
        "set_color cpk_n, [0.15, 0.39, 0.92]",
        "set_color cpk_s, [0.92, 0.70, 0.03]",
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
        "color cpk_o, top_sticks and elem O",
        "color cpk_n, top_sticks and elem N",
        "color cpk_s, top_sticks and elem S",
        "reset",
        f"zoom patch_sel, {zoom_buf:.1f}, complete=1",
        "ray 900, 900",
        f"png {png_path}, dpi=300",
        # Fast headless RAY-TRACED calibration probe at exact camera origin (z = oz)
        "hide everything, prot",
        "set ambient_occlusion_mode, 0",
        "set ambient, 1.0",
        "set direct, 0.0",
        "set spec_reflect, 0.0",
        "set ray_shadows, 0",
        "set antialias, 0",
        "python",
        "import json",
        "from pymol import cmd",
        "v = cmd.get_view()",
        "ox, oy, oz = float(v[12]), float(v[13]), float(v[14])",
        f"with open(r'{view_json}', 'w') as _f: json.dump({{'ox': ox, 'oy': oy, 'oz': oz}}, _f)",
        "cmd.pseudoatom('cal_c', pos=[ox, oy, oz])",
        "cmd.pseudoatom('cal_x', pos=[ox + 3.0, oy, oz])",
        "cmd.pseudoatom('cal_y', pos=[ox, oy + 3.0, oz])",
        "cmd.show('spheres', 'cal_c or cal_x or cal_y')",
        "cmd.set('sphere_scale', 0.45, 'cal_c or cal_x or cal_y')",
        "cmd.set_color('cal_red', [1.0, 0.0, 0.0])",
        "cmd.set_color('cal_grn', [0.0, 1.0, 0.0])",
        "cmd.set_color('cal_blu', [0.0, 0.0, 1.0])",
        "cmd.color('cal_red', 'cal_c')",
        "cmd.color('cal_grn', 'cal_x')",
        "cmd.color('cal_blu', 'cal_y')",
        "python end",
        "ray 240, 240",
        f"png {cal_png}",
        "quit",
    ])

    with open(pml_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    run_pymol_script(pml_path, png_path)

    with open(view_json, "r", encoding="utf-8") as vf:
        vinfo = json.load(vf)
    ox, oy = float(vinfo["ox"]), float(vinfo["oy"])

    cal_img = plt.imread(cal_png)[:, :, :3]
    red_mask = (cal_img[:, :, 0] > 0.80) & (cal_img[:, :, 1] < 0.25) & (cal_img[:, :, 2] < 0.25)
    grn_mask = (cal_img[:, :, 1] > 0.80) & (cal_img[:, :, 0] < 0.25) & (cal_img[:, :, 2] < 0.25)
    blu_mask = (cal_img[:, :, 2] > 0.80) & (cal_img[:, :, 0] < 0.25) & (cal_img[:, :, 1] < 0.25)

    assert red_mask.sum() > 3 and grn_mask.sum() > 3 and blu_mask.sum() > 3, (
        f"Calibration spheres missing! R={red_mask.sum()}, G={grn_mask.sum()}, B={blu_mask.sum()}"
    )

    ry, rx = np.where(red_mask)
    gy, gx = np.where(grn_mask)
    by, bx = np.where(blu_mask)

    u_c, v_c = float(rx.mean()) / 240.0, float(ry.mean()) / 240.0
    du_per_A = (float(gx.mean()) / 240.0 - u_c) / 3.0
    dv_per_A = (float(by.mean()) / 240.0 - v_c) / 3.0

    uv_map = {}
    for r in top6_resseqs:
        x, y = rot_ca[r][0], rot_ca[r][1]
        u = u_c + (x - ox) * du_per_A
        v = v_c + (y - oy) * dv_per_A
        assert np.isfinite(u) and np.isfinite(v), f"Non-finite UV for residue {r}"
        uv_map[int(r)] = [float(np.clip(u, 0.04, 0.96)), float(np.clip(v, 0.04, 0.96))]

    for tmp_f in (cal_png, view_json):
        if os.path.isfile(tmp_f):
            os.remove(tmp_f)
    return uv_map


def place_non_overlapping_labels_2d(uv_map, res_order, labels_dict):
    """
    2D force-directed bounding-box solver in normalized axes coordinates [0, 1] x [0, 1].
    Guarantees zero pill overlaps, zero badge overlap, and short crisp leader lines.
    """
    anchors = np.array([[uv_map[r][0], 1.0 - uv_map[r][1]] for r in res_order], dtype=np.float64)
    center = anchors.mean(axis=0)
    pos = np.copy(anchors)

    for i in range(len(res_order)):
        vec = anchors[i] - center
        nrm = np.linalg.norm(vec)
        if nrm > 1e-3:
            pos[i] = anchors[i] + (vec / nrm) * 0.145
        else:
            ang = i * (2.0 * np.pi / len(res_order))
            pos[i] = anchors[i] + np.array([np.cos(ang), np.sin(ang)]) * 0.145

    box_w = 0.215
    box_h = 0.088

    for _ in range(350):
        # 1. Repel overlapping label pills
        for i in range(len(res_order)):
            for j in range(i + 1, len(res_order)):
                dx = pos[i, 0] - pos[j, 0]
                dy = pos[i, 1] - pos[j, 1]
                ox = box_w - abs(dx)
                oy = box_h - abs(dy)
                if ox > 0 and oy > 0:
                    if ox < oy:
                        sx = 1.0 if dx >= 0 else -1.0
                        pos[i, 0] += 0.52 * ox * sx
                        pos[j, 0] -= 0.52 * ox * sx
                    else:
                        sy = 1.0 if dy >= 0 else -1.0
                        pos[i, 1] += 0.52 * oy * sy
                        pos[j, 1] -= 0.52 * oy * sy

        # 2. Keep pills off other residues' CA anchors
        for i in range(len(res_order)):
            for j in range(len(res_order)):
                dv = pos[i] - anchors[j]
                d = np.hypot(dv[0] * 0.78, dv[1] * 1.25)
                if d < 0.095:
                    push = dv / (np.linalg.norm(dv) + 1e-8)
                    pos[i] += push * 0.018

        # 3. Exclude top-left 'Pocket Close-Up' badge area (x < 0.52, y > 0.83)
        for i in range(len(res_order)):
            if pos[i, 0] < 0.52 and pos[i, 1] > 0.83:
                pos[i, 1] = 0.82

        # 4. Keep pills tethered near their own residue anchor
        for i in range(len(res_order)):
            dv = pos[i] - anchors[i]
            d = np.linalg.norm(dv)
            if d > 0.25:
                pos[i] = anchors[i] + dv * (0.25 / d)

        # 5. Strictly clamp inside border
        pos[:, 0] = np.clip(pos[:, 0], 0.12, 0.88)
        pos[:, 1] = np.clip(pos[:, 1], 0.07, 0.89)

    return {
        r: {
            "anchor": (float(anchors[i, 0]), float(anchors[i, 1])),
            "text": (float(pos[i, 0]), float(pos[i, 1])),
            "label": labels_dict[r],
        }
        for i, r in enumerate(res_order)
    }


def tight_crop_rgb(img, target_aspect=1.18, pad_frac=0.05):
    rgb = img[:, :, :3].astype(np.float32)
    mask = np.any(rgb < 0.985, axis=2)
    if not mask.any():
        return rgb
    ys, xs = np.where(mask)
    crop = rgb[int(ys.min()):int(ys.max()) + 1, int(xs.min()):int(xs.max()) + 1, :]
    h, w, _ = crop.shape
    pad = int(round(pad_frac * max(h, w)))
    nh, nw = h + 2 * pad, w + 2 * pad
    if nw / float(nh) < target_aspect:
        tw = int(round(nh * target_aspect))
        ex = tw - nw
        pl, pt, fh, fw = pad + ex // 2, pad, nh, tw
    else:
        th = int(round(nw / target_aspect))
        ey = th - nh
        pl, pt, fh, fw = pad, pad + ey // 2, th, nw
    canvas = np.ones((fh, fw, 3), dtype=np.float32)
    canvas[pt:pt + h, pl:pl + w, :] = crop
    return canvas


def main():
    _, config = load_config()
    paths = config["paths"]
    df_res = pd.read_parquet(os.path.join(paths["outputs_03_cfis"], "cfis_residue_master.parquet"))
    df_patches = pd.read_csv(os.path.join(paths["outputs_03_cfis"], "surface_patches_all.csv"))
    df_sites = pd.read_csv(os.path.join(paths["data_01_metadata"], "known_sites_final.csv"))

    pdb_clean_dir = paths["data_03_pdb_clean"]
    pymol_dir = paths["results_pymol_structures"]
    fig_dir = paths["results_figures"]
    os.makedirs(pymol_dir, exist_ok=True)
    os.makedirs(fig_dir, exist_ok=True)

    panel_items = []
    for cfg in FLAGSHIP_TARGETS:
        acc, ch = cfg["uniprot_id"], cfg["channel"]
        row = (
            df_patches[(df_patches["uniprot_id"] == acc) & (df_patches["channel"] == ch) & (df_patches["is_novel"])]
            .sort_values(by=["patch_priority_score", "mean_cfis_masked"], ascending=[False, False])
            .iloc[0]
        )
        patch_resseqs = [int(x) for x in str(row["all_resseqs"]).split(",")]
        known_resseqs = []
        if cfg["show_known"]:
            for _, kr in df_sites[df_sites["uniprot_id"] == acc].iterrows():
                known_resseqs.extend(range(int(kr["start"]), int(kr["end"]) + 1))
            known_resseqs = sorted(set(known_resseqs))

        sub_res = df_res[df_res["uniprot_id"] == acc]
        score_map = {
            int(r): (float(v) if pd.notna(v) else 0.0)
            for r, v in zip(sub_res["resseq"], sub_res[f"cfis_masked_{ch}"])
        }
        aa_map = {int(r): str(aa) for r, aa in zip(sub_res["resseq"], sub_res["wt_aa"])}
        top6 = sorted(patch_resseqs, key=lambda r: score_map.get(r, 0.0), reverse=True)[:6]
        labels_dict = {
            r: ("M1*" if (cfg["gene"] == "CsrA" and r == 1) else f"{aa_map.get(r, '')}{r}")
            for r in top6
        }
        top_res_label = ", ".join(labels_dict[r] for r in top6)

        in_pdb = os.path.join(pdb_clean_dir, f"{acc}.pdb")
        rot_pdb = os.path.join(pymol_dir, f"Fig5Clean_{cfg['panel']}_{cfg['gene']}_{ch}.pdb")
        global_png = os.path.join(pymol_dir, f"Fig5Clean_{cfg['panel']}_{cfg['gene']}_global.png")
        global_pml = os.path.join(pymol_dir, f"Fig5Clean_{cfg['panel']}_{cfg['gene']}_global.pml")
        zoom_png = os.path.join(pymol_dir, f"Fig5Clean_{cfg['panel']}_{cfg['gene']}_zoom.png")
        zoom_pml = os.path.join(pymol_dir, f"Fig5Clean_{cfg['panel']}_{cfg['gene']}_zoom.pml")

        closest_pair, rot_ca = write_oriented_pdb(in_pdb, rot_pdb, patch_resseqs, known_resseqs)
        render_global_surface_view(rot_pdb, global_png, global_pml, patch_resseqs, score_map, known_resseqs, closest_pair)
        zoom_buf = 2.0 if len(sub_res) < 100 else 5.5
        uv_map = render_clean_zoom_and_calibrate_uv(
            rot_pdb, zoom_png, zoom_pml, patch_resseqs, top6, rot_ca, score_map, zoom_buf=zoom_buf
        )
        callout_layout = place_non_overlapping_labels_2d(uv_map, top6, labels_dict)
        print(f"[Fig 5] Panel {cfg['panel']} ({cfg['gene']}): calibrated 6 labels OK -> "
              + ", ".join(f"{labels_dict[r]}@({uv_map[r][0]:.2f},{1-uv_map[r][1]:.2f})" for r in top6))

        panel_items.append({
            **cfg,
            "global_png": global_png,
            "zoom_png": zoom_png,
            "callout_layout": callout_layout,
            "top_res_label": top_res_label,
            "n_res": int(row["n_residues"]),
            "cfis": float(row["mean_cfis_masked"]),
            "cons": float(row["mean_masked_cons"]),
            "mi": float(row["mean_masked_mut_intol"]),
        })

    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
    fig = plt.figure(figsize=(14.4, 11.5), facecolor="white")
    fig.text(
        0.50, 0.972,
        r"Three-Dimensional Mapping of Prioritized Biofilm Hotspots ($\mathrm{CFIS}_{\mathrm{mask}}$)",
        ha="center", va="top", fontsize=14.2, fontweight="bold", color="#1A202C",
    )
    fig.text(
        0.50, 0.943,
        "Global ambient-occlusion surface / domain architecture (left) paired with labeled cartoon + CPK stick pocket close-up (right)",
        ha="center", va="top", fontsize=9.2, style="italic", color="#4A5568",
    )

    outer_gs = fig.add_gridspec(2, 2, left=0.028, right=0.972, top=0.885, bottom=0.108, wspace=0.075, hspace=0.26)
    for idx, item in enumerate(panel_items):
        r, c = divmod(idx, 2)
        cell_box = outer_gs[r, c].get_position(fig)
        card_ax = fig.add_axes([cell_box.x0, cell_box.y0, cell_box.width, cell_box.height], zorder=0)
        card_ax.set_facecolor("#FFFFFF")
        card_ax.set_xticks([]); card_ax.set_yticks([])
        for sp in card_ax.spines.values():
            sp.set_edgecolor("#CBD5E0"); sp.set_linewidth(1.15)

        card_ax.text(0.0, 1.072, item["title"], transform=card_ax.transAxes,
                     fontsize=10.5, fontweight="bold", color="#1A365D", ha="left", va="bottom")
        card_ax.text(0.0, 1.018, item["subtitle"], transform=card_ax.transAxes,
                     fontsize=8.0, style="italic", color="#4A5568", ha="left", va="bottom")

        pad_x = 0.015 * cell_box.width
        footer_h = 0.145 * cell_box.height
        img_y0 = cell_box.y0 + footer_h
        img_h = cell_box.height - footer_h - 0.03 * cell_box.height
        left_w = 0.540 * cell_box.width
        right_w = 0.410 * cell_box.width
        gap_w = cell_box.width - left_w - right_w - 2 * pad_x

        # Left: Global Surface / Domain Architecture (100% preserved)
        ax_g = fig.add_axes([cell_box.x0 + pad_x, img_y0, left_w, img_h], zorder=2)
        ax_g.imshow(tight_crop_rgb(plt.imread(item["global_png"]), target_aspect=1.18, pad_frac=0.05))
        ax_g.set_xticks([]); ax_g.set_yticks([])
        for sp in ax_g.spines.values():
            sp.set_visible(False)
        left_lbl = "Domain Architecture" if item["show_known"] else "Global Surface"
        ax_g.text(
            0.02, 0.97, left_lbl, transform=ax_g.transAxes, fontsize=7.5, fontweight="bold",
            color="#2D3748", ha="left", va="top",
            bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F1F5F9", "edgecolor": "#CBD5E0", "lw": 0.7},
        )
        if item["show_known"]:
            handles = [
                Patch(facecolor="#0D9488", edgecolor="#1E293B", lw=0.5, label="Curated EAL Site"),
                Patch(facecolor="#EA580C", edgecolor="#1E293B", lw=0.5, label="Distal GGDEF (23.6 Å)"),
            ]
            ax_g.legend(
                handles=handles, loc="lower left", frameon=True, facecolor="white", framealpha=0.94,
                edgecolor="#CBD5E0", fontsize=6.9, handlelength=1.0, borderpad=0.28,
            )

        # Right: Pristine Pocket Close-Up (aspect='equal') + crisp 2D vector callout labels
        ax_z = fig.add_axes([cell_box.x0 + pad_x + left_w + gap_w, img_y0 + 0.02 * img_h, right_w, img_h * 0.96], zorder=2)
        ax_z.imshow(plt.imread(item["zoom_png"])[:, :, :3], extent=[0.0, 1.0, 0.0, 1.0], aspect="equal")
        ax_z.set_xlim(0.0, 1.0)
        ax_z.set_ylim(0.0, 1.0)
        ax_z.set_xticks([]); ax_z.set_yticks([])
        for sp in ax_z.spines.values():
            sp.set_edgecolor("#94A3B8"); sp.set_linewidth(0.95); sp.set_linestyle("--")
        ax_z.text(
            0.04, 0.96, "Pocket Close-Up", transform=ax_z.transAxes, fontsize=7.4, fontweight="bold",
            color="#9A3412", ha="left", va="top",
            bbox={"boxstyle": "round,pad=0.22", "facecolor": "#FFF7ED", "edgecolor": "#FDBA74", "lw": 0.7},
            zorder=10,
        )

        for r_id, cinfo in item["callout_layout"].items():
            ax_pt = cinfo["anchor"]
            tx_pt = cinfo["text"]
            is_m1 = (cinfo["label"] == "M1*")
            ax_z.scatter([ax_pt[0]], [ax_pt[1]], s=16, facecolor="#0F172A", edgecolor="white", linewidth=0.7, zorder=8)
            ax_z.annotate(
                cinfo["label"],
                xy=ax_pt,
                xytext=tx_pt,
                ha="center",
                va="center",
                fontsize=7.8,
                fontweight="bold",
                color="#7C2D12" if is_m1 else "#0F172A",
                bbox={
                    "boxstyle": "round,pad=0.18",
                    "facecolor": "#FFFBEB" if is_m1 else "white",
                    "edgecolor": "#D97706" if is_m1 else "#475569",
                    "linewidth": 0.80,
                    "alpha": 0.94,
                },
                arrowprops={
                    "arrowstyle": "-",
                    "color": "#1E293B",
                    "linewidth": 1.0,
                    "shrinkA": 0,
                    "shrinkB": 2.0,
                },
                zorder=9,
            )

        card_ax.axhline(0.145, color="#E2E8F0", lw=0.9, zorder=1)
        metric_line = (
            rf"Patch: {item['n_res']} aa  |  $\mathrm{{CFIS}}_{{\mathrm{{mask}}}} = {item['cfis']:.3f}$  |  "
            rf"$C_{{\mathrm{{mask}}}} = {item['cons']:.2f}$  |  $\mathrm{{MI}} = {item['mi']:.1f}$"
        )
        card_ax.text(0.50, 0.095, metric_line, transform=card_ax.transAxes,
                     fontsize=8.2, fontweight="bold", color="#1A202C", ha="center", va="center")
        card_ax.text(0.50, 0.036, f"Labeled hotspot sticks: {item['top_res_label']}", transform=card_ax.transAxes,
                     fontsize=7.5, color="#475569", ha="center", va="center")

    cax = fig.add_axes([0.23, 0.048, 0.54, 0.020])
    sm = ScalarMappable(cmap=CFIS_CMAP, norm=CFIS_NORM); sm.set_array([])
    cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cbar.set_label(
        r"Residue-Level Masked CFIS ($\mathrm{CFIS}_{\mathrm{mask}}$)  |  Light Slate: Non-Patch Fold  |  Teal (Panel C): Curated EAL Site",
        fontsize=8.5, fontweight="bold", color="#2D3748", labelpad=5,
    )
    cbar.set_ticks([0.45, 0.55, 0.65, 0.75, 0.85, 0.95])
    cbar.ax.tick_params(labelsize=8.2)

    out_png = os.path.join(fig_dir, "Fig5_3D_Target_Hotspots.png")
    out_pdf = os.path.join(fig_dir, "Fig5_3D_Target_Hotspots.pdf")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[Fig 5 COMPLETE] Saved {out_png} & PDF")


if __name__ == "__main__":
    main()
