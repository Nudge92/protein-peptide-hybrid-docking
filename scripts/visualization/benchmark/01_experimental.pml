# Figure 1 — MDM2-p53 experimental structure (1YCR, 2.60 A)
# MDM2 = transparent surface, p53 TAD = cartoon helix, hotspots = orange sticks.
@pymol_scripts/00_common.pml

load structures/case_study/01_crystal_1YCR.pdb, cry

select mdm2,  cry and chain A and polymer.protein
select p53,   cry and chain B and polymer.protein
select hot,   p53 and resi 19+23+26 and not (name C+N+O)

show surface, mdm2
color c_grey, mdm2
set transparency, 0.55, mdm2

show cartoon, p53
color c_blue, p53
set cartoon_transparency, 0.0, p53

show sticks, hot
color c_orange, hot
set stick_radius, 0.22

label p53 and resi 19+23+26 and name CA, "%s%s" % (resn, resi)
set label_position, (0, 0, 4)

# view the groove face-on: orient on the peptide, then back off to show the pocket
hide cartoon, mdm2
face_peptide mdm2, p53
png figures_out/01_experimental.png, width=2000, height=1500, dpi=300, ray=1
