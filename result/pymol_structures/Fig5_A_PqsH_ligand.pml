reinitialize
bg_color white
set ray_opaque_background, on
set antialias, 2
set ray_trace_mode, 1
set ray_trace_gain, 0.08
set ray_shadows, 0
set ambient, 0.38
set direct, 0.55
set spec_reflect, 0.20
set depth_cue, 0
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set surface_quality, 1
set stick_radius, 0.18

load /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5_A_PqsH_ligand_oriented.pdb, prot
hide everything, prot
show cartoon, prot
color gray85, prot
set cartoon_transparency, 0.15, prot

select patch, prot and resi 6+7+8+9+10+11+12+29+30+31+32+34+35+36+37+38+41+42+43+100+104+121+150+151+152+153+154+155+156+279+280+281+282+286+288+291+293+294+297
show sticks, patch and not name C+N+O
show surface, patch
set transparency, 0.32, patch
spectrum b, yellow_orange_red, patch, minimum=45, maximum=95
set cartoon_transparency, 0.0, patch

reset
zoom prot, 2.0, complete=1
ray 1200, 920
png /content/drive/MyDrive/PAO1_Biofilm_Interfaceome_v1/results/pymol_structures/Fig5_A_PqsH_ligand.png, dpi=300
quit
