# Figure 10 — hybrid refinement, before and after, on the SAME model
# black  = crystal peptide
# blue   = B  Boltz-2 prediction (the input to the hybrid step)
# green  = C1 + energy minimisation
# orange = C2b + semi-flexible refinement with prediction-derived restraints
#
# Numbers for the caption are in raw_results/48_paired_hybrid_per_model.csv
# mdm2p53 and MODEL are set by scripts/50_make_figures.py before running.
@pymol_scripts/00_common.pml

load structures/hybrid/mdm2p53_reference.pdb,        cry
load structures/hybrid/mdm2p53_mdm2_p53_model_4_B_boltz2.pdb,          boltz
load structures/hybrid/mdm2p53_mdm2_p53_model_4_C1.pdb,         c1
load structures/hybrid/mdm2p53_mdm2_p53_model_4_C2b.pdb,        c2b

# Every object must be put on the CRYSTAL receptor frame before anything is
# compared. Boltz-2 writes its own frame and HADDOCK keeps that frame, so without
# this step the peptides are not comparable and the picture is meaningless.
super boltz and chain A and polymer.protein, cry and chain A and polymer.protein
super c1    and chain A and polymer.protein, cry and chain A and polymer.protein
super c2b   and chain A and polymer.protein, cry and chain A and polymer.protein

show surface, cry and chain A
color c_grey, cry and chain A
set transparency, 0.5, cry and chain A
hide cartoon, cry and chain A

show cartoon, cry and chain B
color black, cry and chain B
show cartoon, boltz and chain B
show cartoon, c1    and chain B
show cartoon, c2b   and chain B
color c_blue,   boltz and chain B
color c_green,  c1    and chain B
color c_orange, c2b   and chain B
hide everything, (boltz or c1 or c2b) and chain A

face_peptide cry and chain A, cry and chain B
png figures/10_hybrid_before_after_mdm2p53.png, width=2000, height=1500, dpi=300, ray=1
