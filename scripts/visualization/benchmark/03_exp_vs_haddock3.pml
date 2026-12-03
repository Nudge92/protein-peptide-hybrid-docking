# Figure 3 — experimental vs HADDOCK3
# NOTE on fairness: HADDOCK3 was GIVEN 12 active residues (p53 19/23/26 and nine
# MDM2 residues).  Boltz-2 was given sequence only.  Say so on the slide.
@pymol_scripts/00_common.pml

load structures/case_study/01_crystal_1YCR.pdb,                     cry
load structures/case_study/06_haddock3_best_score_aligned.pdb,      h_score
load structures/case_study/07_haddock3_best_dockq_aligned.pdb,      h_dockq

show surface, cry and chain A
color c_grey, cry and chain A
set transparency, 0.5, cry and chain A

show cartoon, cry and chain B
color black, cry and chain B
show cartoon, h_score and chain B
show cartoon, h_dockq and chain B
color c_pink, h_score and chain B
color c_blue, h_dockq and chain B
hide everything, (h_score or h_dockq) and chain A

# the point of the figure: the best-scored pose puts Phe19 16.4 A from its pocket
select cry_f19,  cry and chain B and resi 19
select hs_f19,   h_score and chain B and resi 19
show sticks, cry_f19 or hs_f19
color c_orange, cry_f19
distance d_f19, cry_f19 and name CZ, hs_f19 and name CZ
color red, d_f19
# NOTE the label PyMOL draws here is the CZ-CZ atom distance (~18 A).
# The number quoted in the documents is 16.38 A, which is the SIDE-CHAIN CENTROID
# distance from raw_results/24_hotspot_distances.csv.  They are different
# measurements of the same displacement - do not mix them on one slide.

hide cartoon, cry and chain A
face_peptide cry and chain A, cry and chain B
png figures_out/03_exp_vs_haddock3.png, width=2000, height=1500, dpi=300, ray=1
