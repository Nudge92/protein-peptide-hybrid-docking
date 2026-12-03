# Figure 2 — experimental vs Boltz-2
# Three Boltz-2 models are shown: best DockQ, highest confidence, median.
# All objects are already on the 1YCR receptor frame (scripts/23).
@pymol_scripts/00_common.pml

load structures/case_study/01_crystal_1YCR.pdb,                        cry
load structures/case_study/03_boltz2_best_dockq_aligned.pdb,           b_best
load structures/case_study/04_boltz2_highest_confidence_aligned.pdb,   b_conf
load structures/case_study/05_boltz2_median_dockq_aligned.pdb,         b_med

show cartoon, cry and chain A
color c_grey, cry and chain A
set cartoon_transparency, 0.6, cry and chain A

show cartoon, cry and chain B
color black, cry and chain B
set cartoon_tube_radius, 0.35

show cartoon, b_best and chain B
show cartoon, b_conf and chain B
show cartoon, b_med  and chain B
color c_green,  b_best and chain B
color c_orange, b_conf and chain B
color c_amber,  b_med  and chain B
hide everything, (b_best or b_conf or b_med) and chain A

# Legend for the slide (add as text in the deck, not baked into the image):
#   black  crystal p53 TAD
#   green  Boltz-2 best DockQ            0.835  (ipTM 0.9430 = LOWEST of the 15)
#   orange Boltz-2 highest confidence    0.676  (ipTM 0.9632 = HIGHEST of the 15)
#   amber  Boltz-2 median                0.672
# Source: raw_results/23_case_study_index.csv

face_peptide cry and chain A, cry and chain B
png figures_out/02_exp_vs_boltz2.png, width=2000, height=1500, dpi=300, ray=1
