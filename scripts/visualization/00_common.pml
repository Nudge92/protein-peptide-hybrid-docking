# Shared look-and-feel.  Run this first, or `@00_common.pml` from another script.
# Paths are relative to the PACKAGE ROOT, so launch pymol from there:
#   cd PROTEIN_PEPTIDE_PORTFOLIO_FINAL && pymol pymol_scripts/01_experimental.pml
#
# PyMOL 2.5.0 from a conda env:
#   /home/nudge/miniforge3/envs/cheapcross/bin/python -m pymol -cq <script>
# NOTE: the system /usr/bin/pymol is BROKEN on this machine (`from imp import
# find_module` was removed in python 3.12).  Use the conda env.

bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_trace_mode, 0
set cartoon_transparency, 0.0
set surface_quality, 1
set two_sided_lighting, on
set specular, 0.2
set ambient, 0.25
set cartoon_fancy_helices, 1
set label_size, 16
set label_color, black
set dash_color, grey40
set dash_gap, 0.3
set dash_width, 2.0
hide everything

# colour-blind-safe set, same hues used by the graph data
set_color c_blue,   [0.145, 0.490, 0.878]
set_color c_orange, [0.957, 0.447, 0.188]
set_color c_green,  [0.000, 0.725, 0.580]
set_color c_amber,  [0.949, 0.651, 0.000]
set_color c_pink,   [0.933, 0.498, 0.675]
set_color c_grey,   [0.600, 0.600, 0.600]

# ---------------------------------------------------------------- view helper
# face_peptide <receptor_sel>, <peptide_sel>
#   Points the camera along (receptor centre -> peptide centre) so the peptide is
#   in FRONT of the receptor, never hidden behind it.  Deterministic: no hand
#   tuning, and it works for any complex, so the same call is reused in every
#   figure script.
python
from pymol import cmd
import numpy as _np

def face_peptide(rec_sel, pep_sel, buffer=4.0):
    rc = _np.array(cmd.centerofmass(rec_sel))
    pc = _np.array(cmd.centerofmass(pep_sel))
    z = pc - rc                      # camera should look along -z, i.e. from pc side
    n = _np.linalg.norm(z)
    if n < 1e-6:
        cmd.orient(pep_sel); return
    z = z / n
    up = _np.array([0.0, 0.0, 1.0])
    if abs(_np.dot(up, z)) > 0.9:
        up = _np.array([0.0, 1.0, 0.0])
    x = _np.cross(up, z); x /= _np.linalg.norm(x)
    y = _np.cross(z, x)
    # PyMOL view: first 9 numbers are the ROW-major rotation matrix (world -> camera)
    rot = [x[0], x[1], x[2], y[0], y[1], y[2], z[0], z[1], z[2]]
    ext = cmd.get_extent(rec_sel + " or " + pep_sel)
    span = max(_np.array(ext[1]) - _np.array(ext[0]))
    dist = span * 2.2 + buffer
    origin = (rc + pc) / 2.0
    view = rot + [0.0, 0.0, -dist] + list(origin) + [dist - span, dist + span, -20.0]
    cmd.set_view(view)

cmd.extend("face_peptide", face_peptide)
python end
