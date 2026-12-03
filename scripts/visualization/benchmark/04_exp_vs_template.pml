# Figure 4 — experimental vs template-superposition baseline (4HFZ onto 1YCR)
# This baseline reaches DockQ 0.826 but uses ANOTHER CRYSTAL of the same protein
# pair.  It is an upper bound, not a method available for a novel PPI.
@pymol_scripts/00_common.pml

load structures/case_study/01_crystal_1YCR.pdb,                 cry
load structures/case_study/08_template_baseline_aligned.pdb,    tmpl
load structures/case_study/09_extended_baseline_aligned.pdb,    ext

show cartoon, cry and chain A
color c_grey, cry and chain A
set cartoon_transparency, 0.6, cry and chain A

show cartoon, cry and chain B
color black, cry and chain B
show cartoon, tmpl and chain B
color c_green, tmpl and chain B
show cartoon, ext and chain B
color c_pink, ext and chain B
hide everything, (tmpl or ext) and chain A

face_peptide cry and chain A, cry and chain B
png figures_out/04_exp_vs_template.png, width=2000, height=1500, dpi=300, ray=1
