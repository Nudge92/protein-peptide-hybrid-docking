# Figure 5 — the three sub-pockets: Phe19 / Trp23 / Leu26
# Crystal partners measured with PLIP (raw_results/25_plip_interactions_detail.csv):
#   p53 Phe19 : MDM2 Ile61, Gln72, Val75, Val93
#   p53 Trp23 : MDM2 Leu57, Ile61, Val93
#   p53 Leu26 : MDM2 Leu54
@pymol_scripts/00_common.pml

load structures/case_study/01_crystal_1YCR.pdb,              cry
load structures/case_study/03_boltz2_best_dockq_aligned.pdb, pred

select mdm2,    cry and chain A
select p53,     cry and chain B
select f19,     p53 and resi 19
select w23,     p53 and resi 23
select l26,     p53 and resi 26
select pocket,  mdm2 and resi 54+57+61+72+75+93

show surface, mdm2
color white, mdm2
set transparency, 0.15, mdm2
color c_grey, pocket

show cartoon, p53
color c_blue, p53
set cartoon_transparency, 0.4, p53

show sticks, f19 or w23 or l26
color c_orange, f19
color c_green,  w23
color c_amber,  l26

show sticks, pocket
util.cnc("pocket")
label pocket and name CA, "%s%s" % (resn, resi)

# the prediction's own hotspot side chains, for overlay
show sticks, pred and chain B and resi 5+9+12
color c_pink, pred and chain B and resi 5+9+12
hide everything, pred and chain A
# NOTE Boltz-2 numbers the peptide 1-15, so Phe19 = resi 5, Trp23 = 9, Leu26 = 12.
# Measured distances to the crystal sub-pocket centres: 0.25 / 0.49 / 0.79 A
# (raw_results/24_hotspot_distances.csv)

hide cartoon, mdm2
face_peptide mdm2, p53
png figures_out/05_hotspot_pocket.png, width=2000, height=1500, dpi=300, ray=1
