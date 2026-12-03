# Figure 6 — representative SUCCESS from the 81-complex benchmark
# 8vjp  Mcl-1 + stapled BH3 alpha-helix (15 aa), released 2024-05-15 (post-cutoff)
# official DockQ 0.911 (high) · interaction recall 0.714
@pymol_scripts/00_common.pml

load structures/benchmark_cases/8vjp_crystal.pdb,            cry
load structures/benchmark_cases/8vjp_predicted_aligned.pdb,  prd

show surface, cry and chain A
color c_grey, cry and chain A
set transparency, 0.3, cry and chain A
show cartoon, cry and chain B
color black, cry and chain B
show cartoon, prd and chain B
color c_green, prd and chain B
hide everything, prd and chain A

hide cartoon, cry and chain A
face_peptide cry and chain A, cry and chain B
png figures_out/06_benchmark_success.png, width=2000, height=1500, dpi=300, ray=1
