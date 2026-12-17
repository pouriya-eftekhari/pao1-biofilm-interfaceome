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
load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_A_PqsH_ligand.pdb, prot
hide everything, prot
show cartoon, prot
color cart_bg, prot
set_color cfis_r6, [0.9582, 0.6035, 0.0434]
color cfis_r6, prot and resi 6
set_color cfis_r7, [0.7255, 0.1098, 0.1098]
color cfis_r7, prot and resi 7
set_color cfis_r8, [0.9242, 0.3871, 0.0465]
color cfis_r8, prot and resi 8
set_color cfis_r9, [0.7323, 0.1181, 0.1076]
color cfis_r9, prot and resi 9
set_color cfis_r10, [0.9258, 0.3968, 0.0463]
color cfis_r10, prot and resi 10
set_color cfis_r11, [0.9293, 0.4194, 0.0460]
color cfis_r11, prot and resi 11
set_color cfis_r12, [0.7255, 0.1098, 0.1098]
color cfis_r12, prot and resi 12
set_color cfis_r29, [0.9859, 0.8267, 0.2314]
color cfis_r29, prot and resi 29
set_color cfis_r30, [0.7956, 0.1956, 0.0869]
color cfis_r30, prot and resi 30
set_color cfis_r31, [0.9767, 0.7505, 0.1622]
color cfis_r31, prot and resi 31
set_color cfis_r32, [0.9922, 0.8784, 0.2784]
color cfis_r32, prot and resi 32
set_color cfis_r34, [0.9922, 0.8784, 0.2784]
color cfis_r34, prot and resi 34
set_color cfis_r35, [0.9807, 0.7840, 0.1926]
color cfis_r35, prot and resi 35
set_color cfis_r36, [0.9844, 0.8145, 0.2203]
color cfis_r36, prot and resi 36
set_color cfis_r37, [0.9922, 0.8784, 0.2784]
color cfis_r37, prot and resi 37
set_color cfis_r38, [0.9922, 0.8784, 0.2784]
color cfis_r38, prot and resi 38
set_color cfis_r41, [0.9547, 0.5809, 0.0437]
color cfis_r41, prot and resi 41
set_color cfis_r42, [0.9803, 0.7810, 0.1899]
color cfis_r42, prot and resi 42
set_color cfis_r43, [0.9922, 0.8784, 0.2784]
color cfis_r43, prot and resi 43
set_color cfis_r100, [0.7730, 0.1679, 0.0943]
color cfis_r100, prot and resi 100
set_color cfis_r104, [0.9781, 0.7627, 0.1732]
color cfis_r104, prot and resi 104
set_color cfis_r121, [0.9922, 0.8784, 0.2784]
color cfis_r121, prot and resi 121
set_color cfis_r150, [0.7730, 0.1679, 0.0943]
color cfis_r150, prot and resi 150
set_color cfis_r151, [0.7255, 0.1098, 0.1098]
color cfis_r151, prot and resi 151
set_color cfis_r152, [0.7368, 0.1236, 0.1061]
color cfis_r152, prot and resi 152
set_color cfis_r153, [0.9733, 0.7231, 0.1373]
color cfis_r153, prot and resi 153
set_color cfis_r154, [0.9652, 0.6561, 0.0764]
color cfis_r154, prot and resi 154
set_color cfis_r155, [0.9232, 0.3806, 0.0466]
color cfis_r155, prot and resi 155
set_color cfis_r156, [0.9922, 0.8784, 0.2784]
color cfis_r156, prot and resi 156
set_color cfis_r279, [0.9922, 0.8784, 0.2784]
color cfis_r279, prot and resi 279
set_color cfis_r280, [0.7504, 0.1403, 0.1017]
color cfis_r280, prot and resi 280
set_color cfis_r281, [0.7278, 0.1126, 0.1091]
color cfis_r281, prot and resi 281
set_color cfis_r282, [0.8250, 0.2316, 0.0773]
color cfis_r282, prot and resi 282
set_color cfis_r286, [0.9922, 0.8784, 0.2784]
color cfis_r286, prot and resi 286
set_color cfis_r288, [0.9374, 0.4710, 0.0453]
color cfis_r288, prot and resi 288
set_color cfis_r291, [0.9689, 0.6866, 0.1040]
color cfis_r291, prot and resi 291
set_color cfis_r293, [0.7730, 0.1679, 0.0943]
color cfis_r293, prot and resi 293
set_color cfis_r294, [0.9192, 0.3548, 0.0469]
color cfis_r294, prot and resi 294
set_color cfis_r297, [0.9253, 0.3935, 0.0464]
color cfis_r297, prot and resi 297
select patch_sel, prot and resi 6+7+8+9+10+11+12+29+30+31+32+34+35+36+37+38+41+42+43+100+104+121+150+151+152+153+154+155+156+279+280+281+282+286+288+291+293+294+297
select top_sticks, prot and resi 7+12+151+281+9+152 and not name C+N+O
show sticks, top_sticks
color cpk_o, top_sticks and elem O
color cpk_n, top_sticks and elem N
color cpk_s, top_sticks and elem S
reset
zoom patch_sel, 5.5, complete=1
ray 900, 900
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_A_PqsH_zoom.png, dpi=300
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
with open(r'/content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_A_PqsH_zoom_view.json', 'w') as _f: json.dump({'ox': ox, 'oy': oy, 'oz': oz}, _f)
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
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_A_PqsH_zoom_cal.png
quit
