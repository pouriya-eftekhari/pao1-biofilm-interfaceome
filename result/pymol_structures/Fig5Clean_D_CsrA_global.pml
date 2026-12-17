reinitialize
bg_color white
set orthoscopic, on
set ray_opaque_background, on
set antialias, 2
set ray_trace_mode, 0
set ray_shadows, 0
set ambient_occlusion_mode, 1
set ambient_occlusion_scale, 14
set ambient_occlusion_smooth, 10
set ambient, 0.42
set direct, 0.52
set spec_reflect, 0.12
set spec_power, 65
set depth_cue, 0
set surface_quality, 1
set_color clay_bg, [0.91, 0.93, 0.96]
set_color known_teal, [0.05, 0.58, 0.53]
set_color navy_dash, [0.10, 0.21, 0.36]
load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_D_CsrA_dna_rna.pdb, prot
hide everything, prot
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
show surface, prot
color clay_bg, prot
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
reset
zoom prot, 1.5, complete=1
ray 1100, 1000
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_D_CsrA_global.png, dpi=300
quit
