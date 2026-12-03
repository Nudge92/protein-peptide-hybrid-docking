# Figure 9 — what actually moved during semi-flexible refinement
# Config says nseg1 = nseg2 = -1 : interface segments of BOTH molecules are
# semi-flexible (auto-defined from contacts), nfle = 0 : nothing fully flexible.
# Measured receptor displacement (PyMOL super, chain A only):
#   A1 rigid 0.001 A   ->   A2 flexref 0.413 A   ->   A3 emref 0.519 A
# Source: raw_results/31_haddock_alignment.csv
@pymol_scripts/00_common.pml

load structures/haddock_stages/unbound_extended_group2_A1_rigid.pdb,    rigid
load structures/haddock_stages/unbound_extended_group2_A2_flexref.pdb,  flexref

# receptor only: rigid vs refined, to show the receptor is NOT held fixed
show cartoon, rigid   and chain A
show cartoon, flexref and chain A
color c_grey,   rigid   and chain A
color c_orange, flexref and chain A
set cartoon_transparency, 0.35, rigid and chain A

# interface residues HADDOCK was told about (p53 hotspot shell on MDM2)
select air_shell, (rigid or flexref) and chain A and resi 54+58+61+62+67+72+93+96+99
show sticks, air_shell
color c_blue, rigid   and air_shell
color c_green, flexref and air_shell
label rigid and air_shell and name CA, "%s%s" % (resn, resi)

hide everything, (rigid or flexref) and chain B

orient air_shell
zoom air_shell, 4
png figures_out/09_flexref_receptor_motion.png, width=2000, height=1500, dpi=300, ray=1
