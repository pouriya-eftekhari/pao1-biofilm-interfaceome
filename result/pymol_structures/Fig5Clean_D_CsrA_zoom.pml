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
load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_D_CsrA_dna_rna.pdb, prot
hide everything, prot
show cartoon, prot
color cart_bg, prot
set_color cfis_r1, [0.8702, 0.2870, 0.0626]
color cfis_r1, prot and resi 1
set_color cfis_r2, [0.8385, 0.2482, 0.0729]
color cfis_r2, prot and resi 2
set_color cfis_r3, [0.9572, 0.5970, 0.0435]
color cfis_r3, prot and resi 3
set_color cfis_r4, [0.9557, 0.5873, 0.0436]
color cfis_r4, prot and resi 4
set_color cfis_r5, [0.9918, 0.8754, 0.2757]
color cfis_r5, prot and resi 5
set_color cfis_r6, [0.7617, 0.1541, 0.0980]
color cfis_r6, prot and resi 6
set_color cfis_r7, [0.9715, 0.7079, 0.1234]
color cfis_r7, prot and resi 7
set_color cfis_r8, [0.9922, 0.8784, 0.2784]
color cfis_r8, prot and resi 8
set_color cfis_r9, [0.9815, 0.7901, 0.1982]
color cfis_r9, prot and resi 9
set_color cfis_r10, [0.9329, 0.4420, 0.0457]
color cfis_r10, prot and resi 10
set_color cfis_r11, [0.9922, 0.8784, 0.2784]
color cfis_r11, prot and resi 11
set_color cfis_r13, [0.9922, 0.8784, 0.2784]
color cfis_r13, prot and resi 13
set_color cfis_r16, [0.9922, 0.8784, 0.2784]
color cfis_r16, prot and resi 16
set_color cfis_r17, [0.9922, 0.8784, 0.2784]
color cfis_r17, prot and resi 17
set_color cfis_r19, [0.9922, 0.8784, 0.2784]
color cfis_r19, prot and resi 19
set_color cfis_r21, [0.9922, 0.8784, 0.2784]
color cfis_r21, prot and resi 21
set_color cfis_r23, [0.9922, 0.8784, 0.2784]
color cfis_r23, prot and resi 23
set_color cfis_r24, [0.9922, 0.8784, 0.2784]
color cfis_r24, prot and resi 24
set_color cfis_r25, [0.9822, 0.7962, 0.2037]
color cfis_r25, prot and resi 25
set_color cfis_r26, [0.9922, 0.8784, 0.2784]
color cfis_r26, prot and resi 26
set_color cfis_r27, [0.9678, 0.6775, 0.0957]
color cfis_r27, prot and resi 27
set_color cfis_r28, [0.9922, 0.8784, 0.2784]
color cfis_r28, prot and resi 28
set_color cfis_r29, [0.9641, 0.6470, 0.0681]
color cfis_r29, prot and resi 29
set_color cfis_r30, [0.9319, 0.4355, 0.0458]
color cfis_r30, prot and resi 30
set_color cfis_r31, [0.9577, 0.6002, 0.0434]
color cfis_r31, prot and resi 31
set_color cfis_r32, [0.9572, 0.5970, 0.0435]
color cfis_r32, prot and resi 32
set_color cfis_r33, [0.7910, 0.1901, 0.0884]
color cfis_r33, prot and resi 33
set_color cfis_r34, [0.9476, 0.5356, 0.0443]
color cfis_r34, prot and resi 34
set_color cfis_r35, [0.9922, 0.8784, 0.2784]
color cfis_r35, prot and resi 35
set_color cfis_r36, [0.8521, 0.2648, 0.0685]
color cfis_r36, prot and resi 36
set_color cfis_r37, [0.9041, 0.3285, 0.0515]
color cfis_r37, prot and resi 37
set_color cfis_r38, [0.9815, 0.7901, 0.1982]
color cfis_r38, prot and resi 38
set_color cfis_r39, [0.9922, 0.8784, 0.2784]
color cfis_r39, prot and resi 39
set_color cfis_r40, [0.9863, 0.8297, 0.2341]
color cfis_r40, prot and resi 40
set_color cfis_r41, [0.9922, 0.8784, 0.2784]
color cfis_r41, prot and resi 41
set_color cfis_r42, [0.9420, 0.5001, 0.0448]
color cfis_r42, prot and resi 42
set_color cfis_r43, [0.9395, 0.4840, 0.0451]
color cfis_r43, prot and resi 43
set_color cfis_r44, [0.7775, 0.1735, 0.0928]
color cfis_r44, prot and resi 44
set_color cfis_r47, [0.9652, 0.6561, 0.0764]
color cfis_r47, prot and resi 47
select patch_sel, prot and resi 1+2+3+4+5+6+7+8+9+10+11+13+16+17+19+21+23+24+25+26+27+28+29+30+31+32+33+34+35+36+37+38+39+40+41+42+43+44+47
select top_sticks, prot and resi 6+44+33+2+36+1 and not name C+N+O
show sticks, top_sticks
color cpk_o, top_sticks and elem O
color cpk_n, top_sticks and elem N
color cpk_s, top_sticks and elem S
reset
zoom patch_sel, 2.0, complete=1
ray 900, 900
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_D_CsrA_zoom.png, dpi=300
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
with open(r'/content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_D_CsrA_zoom_view.json', 'w') as _f: json.dump({'ox': ox, 'oy': oy, 'oz': oz}, _f)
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
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_D_CsrA_zoom_cal.png
quit
