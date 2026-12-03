# Figure 8 — rigid-body -> semi-flexible refinement -> energy minimisation
# unbound_extended, outcome group 2 (9 of the 20 selected models).
#
# The point: the HADDOCK score improved by 81.7 units while DockQ FELL 0.079.
#   A1 rigid    DockQ 0.300   score  -31.757
#   A2 flexref  DockQ 0.221   score -113.413   <- big energy gain, worse structure
#   A3 emref    DockQ 0.220   score  -63.624
# Source: raw_results/31_haddock_metric_changes.csv
@pymol_scripts/00_common.pml

load structures/haddock_stages/reference_1YCR.pdb,                              cry
load structures/haddock_stages/unbound_extended_group2_A1_rigid_aligned.pdb,    rigid
load structures/haddock_stages/unbound_extended_group2_A2_flexref_aligned.pdb,  flexref
load structures/haddock_stages/unbound_extended_group2_A3_emref_aligned.pdb,    emref

show surface, cry and chain A
color c_grey, cry and chain A
set transparency, 0.5, cry and chain A
hide cartoon, cry and chain A

show cartoon, cry and chain B
color black, cry and chain B

show cartoon, rigid   and chain B
show cartoon, flexref and chain B
show cartoon, emref   and chain B
color c_blue,   rigid   and chain B
color c_orange, flexref and chain B
color c_green,  emref   and chain B
hide everything, (rigid or flexref or emref) and chain A

# Legend for the slide (not baked into the image):
#   black   crystal p53 peptide
#   blue    A1 rigid-body        DockQ 0.300
#   orange  A2 semi-flexible     DockQ 0.221
#   green   A3 energy minimised  DockQ 0.220

face_peptide cry and chain A, cry and chain B
png figures_out/08_rigid_vs_flexible.png, width=2000, height=1500, dpi=300, ray=1
