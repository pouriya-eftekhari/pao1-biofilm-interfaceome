reinitialize
bg_color white
set orthoscopic, on
set ray_opaque_background, on
set antialias, 2
set ray_trace_mode, 0
set ray_shadows, 0
set ambient, 0.45
set direct, 0.55
set spec_reflect, 0.18
set spec_power, 80
set depth_cue, 0
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set cartoon_oval_width, 0.24
set cartoon_oval_length, 1.25
set stick_radius, 0.21
set valence, 0
set_color cart_bg, [0.80, 0.84, 0.89]
set_color cpk_o, [0.86, 0.15, 0.15]
set_color cpk_n, [0.15, 0.39, 0.92]
set_color cpk_s, [0.92, 0.70, 0.03]
load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_C_MucR_ion.pdb, prot
hide everything, prot
show cartoon, prot
color cart_bg, prot
set_color cfis_r301, [0.7481, 0.1375, 0.1024]
color cfis_r301, prot and resi 301
set_color cfis_r302, [0.8498, 0.2621, 0.0692]
color cfis_r302, prot and resi 302
set_color cfis_r303, [0.9303, 0.4258, 0.0459]
color cfis_r303, prot and resi 303
set_color cfis_r304, [0.9922, 0.8784, 0.2784]
color cfis_r304, prot and resi 304
set_color cfis_r305, [0.8589, 0.2731, 0.0663]
color cfis_r305, prot and resi 305
set_color cfis_r306, [0.9268, 0.4032, 0.0462]
color cfis_r306, prot and resi 306
set_color cfis_r343, [0.9557, 0.5873, 0.0436]
color cfis_r343, prot and resi 343
set_color cfis_r344, [0.7820, 0.1790, 0.0913]
color cfis_r344, prot and resi 344
set_color cfis_r345, [0.8837, 0.3036, 0.0581]
color cfis_r345, prot and resi 345
select patch_sel, prot and resi 301+302+303+304+305+306+343+344+345
select top_sticks, prot and resi 301+344+302+305+345+306 and not name C+N+O
show sticks, top_sticks
color cpk_o, top_sticks and elem O
color cpk_n, top_sticks and elem N
color cpk_s, top_sticks and elem S
reset
zoom patch_sel, 5.5, complete=1
ray 900, 900
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_C_MucR_zoom.png, dpi=300
hide everything, prot
set ambient_occlusion_mode, 0
set ambient, 1.0
set direct, 0.0
set spec_reflect, 0.0
set ray_shadows, 0
set antialias, 0
python
import json
from pymol import cmd
v = cmd.get_view()
ox, oy, oz = float(v[12]), float(v[13]), float(v[14])
with open(r'/content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_C_MucR_zoom_view.json', 'w') as _f: json.dump({'ox': ox, 'oy': oy, 'oz': oz}, _f)
cmd.pseudoatom('cal_c', pos=[ox, oy, oz])
cmd.pseudoatom('cal_x', pos=[ox + 3.0, oy, oz])
cmd.pseudoatom('cal_y', pos=[ox, oy + 3.0, oz])
cmd.show('spheres', 'cal_c or cal_x or cal_y')
cmd.set('sphere_scale', 0.45, 'cal_c or cal_x or cal_y')
cmd.set_color('cal_red', [1.0, 0.0, 0.0])
cmd.set_color('cal_grn', [0.0, 1.0, 0.0])
cmd.set_color('cal_blu', [0.0, 0.0, 1.0])
cmd.color('cal_red', 'cal_c')
cmd.color('cal_grn', 'cal_x')
cmd.color('cal_blu', 'cal_y')
python end
ray 240, 240
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_C_MucR_zoom_cal.png
quit
