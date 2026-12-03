# Figure 7 — representative FAILURE from the 81-complex benchmark
# 24sq  HRas + AP6296 (12 aa, 5 non-standard residues -> only 7 scored)
# official DockQ 0.061 (incorrect) · interaction recall 0.000
# The peptide is placed on the wrong face of the protein.
@pymol_scripts/00_common.pml

load structures/benchmark_cases/24sq_crystal.pdb,            cry
load structures/benchmark_cases/24sq_predicted_aligned.pdb,  prd

show surface, cry and chain A
color c_grey, cry and chain A
set transparency, 0.3, cry and chain A
show cartoon, cry and chain I
color black, cry and chain I
show cartoon, prd and chain B
color c_orange, prd and chain B
hide everything, prd and chain A

hide cartoon, cry and chain A
face_peptide cry and chain A, cry and chain I
png figures_out/07_benchmark_failure.png, width=2000, height=1500, dpi=300, ray=1
