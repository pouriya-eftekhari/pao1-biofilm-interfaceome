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
load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_B_PelA_ion.pdb, prot
hide everything, prot
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
show surface, prot
color clay_bg, prot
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
reset
zoom prot, 1.5, complete=1
ray 1100, 1000
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_B_PelA_global.png, dpi=300
quit
