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
load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_C_MucR_ion.pdb, prot
hide everything, prot
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set_color mucr_cart, [0.80, 0.84, 0.90]
show cartoon, prot
color mucr_cart, prot
create known_obj, prot and resi 455+469+472+473+528+533+560+590+591+614+647+650+669
create patch_obj, prot and resi 301+302+303+304+305+306+343+344+345
hide everything, known_obj or patch_obj
show surface, known_obj or patch_obj
color known_teal, known_obj
set_color cfis_r301, [0.7481, 0.1375, 0.1024]
color cfis_r301, patch_obj and resi 301
set_color cfis_r302, [0.8498, 0.2621, 0.0692]
color cfis_r302, patch_obj and resi 302
set_color cfis_r303, [0.9303, 0.4258, 0.0459]
color cfis_r303, patch_obj and resi 303
set_color cfis_r304, [0.9922, 0.8784, 0.2784]
color cfis_r304, patch_obj and resi 304
set_color cfis_r305, [0.8589, 0.2731, 0.0663]
color cfis_r305, patch_obj and resi 305
set_color cfis_r306, [0.9268, 0.4032, 0.0462]
color cfis_r306, patch_obj and resi 306
set_color cfis_r343, [0.9557, 0.5873, 0.0436]
color cfis_r343, patch_obj and resi 343
set_color cfis_r344, [0.7820, 0.1790, 0.0913]
color cfis_r344, patch_obj and resi 344
set_color cfis_r345, [0.8837, 0.3036, 0.0581]
color cfis_r345, patch_obj and resi 345
distance gap_line, (prot and resi 533 and name CA), (prot and resi 304 and name CA)
hide labels, gap_line
color navy_dash, gap_line
set dash_width, 4.5
set dash_gap, 0.40
set dash_length, 0.70
reset
zoom (known_obj or patch_obj), 19.0, complete=1
ray 1100, 1000
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5Clean_C_MucR_global.png, dpi=300
quit
