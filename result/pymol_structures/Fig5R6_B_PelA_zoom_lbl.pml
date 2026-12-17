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
set_color lbl_navy, [0.08, 0.14, 0.25]
set label_font_id, 7
set label_size, 23
set label_color, lbl_navy
set label_outline_color, white
set label_bg_color, white
set label_bg_transparency, 0.15
set label_connector, on
set label_connector_color, lbl_navy
set label_connector_width, 1.4
load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5R6_B_PelA_ion.pdb, prot
hide everything, prot
show cartoon, prot
color cart_bg, prot
set_color cfis_r528, [0.7255, 0.1098, 0.1098]
color cfis_r528, prot and resi 528
set_color cfis_r530, [0.7255, 0.1098, 0.1098]
color cfis_r530, prot and resi 530
set_color cfis_r565, [0.9187, 0.3516, 0.0470]
color cfis_r565, prot and resi 565
set_color cfis_r600, [0.7255, 0.1098, 0.1098]
color cfis_r600, prot and resi 600
set_color cfis_r604, [0.7255, 0.1098, 0.1098]
color cfis_r604, prot and resi 604
set_color cfis_r664, [0.7255, 0.1098, 0.1098]
color cfis_r664, prot and resi 664
set_color cfis_r665, [0.9456, 0.5227, 0.0445]
color cfis_r665, prot and resi 665
set_color cfis_r666, [0.7323, 0.1181, 0.1076]
color cfis_r666, prot and resi 666
set_color cfis_r687, [0.9176, 0.3451, 0.0471]
color cfis_r687, prot and resi 687
set_color cfis_r722, [0.8476, 0.2593, 0.0699]
color cfis_r722, prot and resi 722
set_color cfis_r724, [0.9278, 0.4097, 0.0461]
color cfis_r724, prot and resi 724
set_color cfis_r759, [0.7255, 0.1098, 0.1098]
color cfis_r759, prot and resi 759
set_color cfis_r761, [0.7255, 0.1098, 0.1098]
color cfis_r761, prot and resi 761
select patch_sel, prot and resi 528+530+565+600+604+664+665+666+687+722+724+759+761
select top_sticks, prot and resi 600+761+528+530+604+759 and not name C+N+O
show sticks, top_sticks
color cpk_o, top_sticks and elem O
color cpk_n, top_sticks and elem N
color cpk_s, top_sticks and elem S
label (prot and resi 600 and name CA), "H600"
set label_position, [2.40, 1.44, 5.5], (prot and resi 600 and name CA)
label (prot and resi 761 and name CA), "H761"
set label_position, [-1.16, -1.69, 5.5], (prot and resi 761 and name CA)
label (prot and resi 528 and name CA), "D528"
set label_position, [1.08, -2.61, 5.5], (prot and resi 528 and name CA)
label (prot and resi 530 and name CA), "D530"
set label_position, [-1.45, 2.39, 5.5], (prot and resi 530 and name CA)
label (prot and resi 604 and name CA), "H604"
set label_position, [0.68, 2.72, 5.5], (prot and resi 604 and name CA)
label (prot and resi 759 and name CA), "Y759"
set label_position, [-2.35, -2.83, 5.5], (prot and resi 759 and name CA)
reset
zoom patch_sel, 6.2, complete=1
ray 950, 950
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5R6_B_PelA_zoom_lbl.png, dpi=300
quit
