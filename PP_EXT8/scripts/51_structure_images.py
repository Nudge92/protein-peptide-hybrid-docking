#!/usr/bin/env python3
"""Phase 8 (second half) - one structure image per target.

For each target: the crystal peptide, the TOP-RANKED Boltz-2 peptide, and the
top-ranked C1 and C2b peptides, all superposed on the crystal receptor.

The models are chosen by each arm's own ranking signal (ipTM for B, HADDOCK score
for the hybrid arms) - never by DockQ, which would be choosing with the answer in
hand.  The chosen model ids and their DockQ are written to a CSV so the picture
and the caption cannot drift apart.

PyMOL 2.5.0 from the cheapcross conda env; /usr/bin/pymol is broken on this
machine (python >= 3.12 removed `imp`).
"""
from __future__ import annotations
import argparse, csv, gzip, pathlib, shutil, subprocess, sys
import pandas as pd

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
RES = EXT / "results"
STR = EXT / "structures"
FIG = EXT / "figures"
PML = EXT / "work" / "pml"
PYMOL = "/home/nudge/miniforge3/envs/cheapcross/bin/python"
COMMON = pathlib.Path("/home/nudge/Project/ppd-github/scripts/visualization/00_common.pml")

TEMPLATE = """# {target}: crystal vs top-ranked AI vs top-ranked hybrid
# grey surface = crystal receptor   black = crystal peptide
# blue = B (Boltz-2, top by ipTM)   green = C1   orange = C2b  (top by HADDOCK score)
@{common}

# 00_common.pml defines c_blue/c_green/c_orange only, and its c_orange (#f47230) is
# the colour every chart in this study gives to METHOD A. Using it for C2b here
# would make the structure images contradict the charts, so C2b and C0 get the
# chart palette's own purple and red.
set_color c_purple, [0.557, 0.267, 0.678]
set_color c_red,    [0.882, 0.114, 0.282]

load {ref}, cry
{loads}
{supers}

# 00_common.pml runs `hide everything` BEFORE anything is loaded, so every object
# loaded afterwards keeps PyMOL's default `lines` representation.  Those lines are
# coloured by element (cyan/red/blue), and with every model's receptor drawn they
# turn the picture into a hairball.  Hide again HERE, after the loads, and then show
# only what the caption claims is shown.
hide everything

# cartoon_trace_atoms traces EVERY atom of whatever is shown as cartoon, side
# chains included, which turns a short peptide into a knot.  Keep it on -- short
# peptides have no secondary structure for PyMOL to lay a cartoon on -- but show
# the cartoon only for CA, so the trace follows the backbone and nothing else.
set cartoon_trace_atoms, 1
cartoon tube
set cartoon_tube_radius, 0.42

# a half-transparent surface ray-traces its own interior silhouette as thin dark
# contour lines; colouring the interior removes them
set ray_interior_color, grey90
set transparency_mode, 2
show surface, cry and chain A
color c_grey, cry and chain A
set transparency, 0.5, cry and chain A

show cartoon, cry and chain B and name CA
color black, cry and chain B
{shows}

# face_peptide fixes the camera ROTATION (peptide in front of the receptor);
# zoom then fixes the framing, because face_peptide's own distance estimate cuts
# the complex off at this aspect ratio.
face_peptide cry and chain A, cry and chain B
# `zoom cry, 2` framed only the crystal, so a prediction that runs outside the
# crystal peptide was cut off at the image edge -- 8KDX's Method B tail left the
# frame, which reads as a rendering fault rather than as the result it is.
zoom visible, 3
png {png}, width=2000, height=1500, dpi=300, ray=1
"""
# must stay in step with ARM_COLOR in 50_figures.py and LEGEND below
COLOR = {"B": "c_blue", "C1": "c_green", "C2b": "c_purple", "C0": "c_red"}



LEGEND = {"B": ("#257de0", "B  Boltz-2, top by ipTM"),
          "C1": ("#00b894", "C1  hybrid, EM"),
          "C2b": ("#8e44ad", "C2b  hybrid, flexible refinement")}   # == COLOR above


def compose(raw, out, target, chosen, dq):
    """Put a colour key and the DockQ of each drawn model onto the render.

    A bare PyMOL PNG carries no key, so a reader cannot tell which tube is which
    method, and the DockQ that makes the picture worth looking at sits in a CSV
    somewhere else.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    img = plt.imread(str(raw))
    h, w = img.shape[:2]
    FIG_W, HEAD, FOOT = 9.0, 1.00, 0.46            # inches
    img_h = FIG_W * h / w
    fig_h = HEAD + img_h + FOOT
    fig = plt.figure(figsize=(FIG_W, fig_h), facecolor="white")
    # explicit rect, and NO bbox_inches="tight": with the axes pinned at y=0 the
    # render covered the footnote, and "tight" then cropped to the overlap.
    ax = fig.add_axes([0.0, FOOT / fig_h, 1.0, img_h / fig_h])
    ax.imshow(img); ax.axis("off")

    fig.text(0.022, (FOOT + img_h + 0.56) / fig_h,
             f"{target.upper()}  -  crystal, AI co-folding and hybrid",
             fontsize=12.5, color="#1b1f24", va="baseline")
    handles = [Line2D([], [], color="black", lw=3.4, label="crystal peptide")]
    for arm in ("B", "C1", "C2b"):
        if arm not in chosen:
            continue
        c, lab = LEGEND[arm]
        v = dq.get(arm)
        handles.append(Line2D([], [], color=c, lw=3.4,
                              label=f"{lab}   DockQ {v:.3f}" if pd.notna(v) else lab))
    fig.legend(handles=handles, frameon=False, fontsize=9.1, ncol=2,
               loc="upper left", bbox_to_anchor=(0.022, (FOOT + img_h + 0.40) / fig_h),
               labelcolor="#1b1f24", handlelength=1.8, columnspacing=2.4)
    fig.text(0.022, 0.30 / fig_h,
             "Grey surface: crystal receptor. Each model's receptor is superposed on "
             "it, then only that model's peptide is drawn.\nTop-ranked model of each "
             "arm; no reference structure was used to choose it.",
             fontsize=7.4, color="#6a737d", va="top", linespacing=1.5)
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def materialise(path, dst):
    p = pathlib.Path(path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    if p.suffix == ".gz":
        with gzip.open(p, "rb") as f, open(dst, "wb") as o:
            shutil.copyfileobj(f, o)
    else:
        shutil.copyfile(p, dst)
    return dst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", nargs="*")
    ap.add_argument("--metrics", default=None,
                    help="read the metrics table from here (dry run)")
    ap.add_argument("--out-root", default=None,
                    help="write structures/ and images here instead of the project dirs")
    a = ap.parse_args()
    global FIG, STR, PML
    if a.out_root:
        root = pathlib.Path(a.out_root); root.mkdir(parents=True, exist_ok=True)
        FIG = root / "figures"; STR = root / "structures"; PML = root / "pml"
    M = pd.read_csv(pathlib.Path(a.metrics) if a.metrics
                    else RES / "all_model_metrics.csv")
    M = M[M.dockq_ok == True].copy()
    for c in ("official_dockq", "iptm", "haddock_score"):
        M[c] = pd.to_numeric(M.get(c), errors="coerce")
    targets = a.targets or sorted(set(M.target))
    picks = []
    for t in targets:
        d = M[M.target == t]
        ref = d.reference.iloc[0]
        chosen = {}
        for arm in ("B", "C1", "C2b"):
            s = d[d.arm == arm]
            if s.empty:
                continue
            if arm == "B":
                s = s.sort_values(["iptm", "model"], ascending=[False, True])
                sig = f"iptm={s.iptm.iloc[0]:.4f}"
            else:
                s = s.sort_values(["haddock_score", "model"], ascending=[True, True])
                sig = f"haddock_score={s.haddock_score.iloc[0]:.3f}"
            r = s.iloc[0]
            dst = materialise(r.model_path, STR / t / f"{t}_{arm}_top.pdb"
                              if not str(r.model_path).endswith(".cif")
                              else STR / t / f"{t}_{arm}_top.cif")
            chosen[arm] = dst
            picks.append(dict(target=t, arm=arm, ranking_signal=sig,
                              model_id=r.model_id, official_dockq=r.official_dockq,
                              source=r.model_path, shipped_as=str(dst)))
        if not chosen:
            continue
        refdst = materialise(ref, STR / t / f"{t}_reference.pdb")
        loads, supers, shows = [], [], []
        for arm, p in chosen.items():
            # NEVER name an object "b": in PyMOL `b` is the B-FACTOR selection
            # operator, so `color c_blue, b and chain B` is parsed as a b-factor
            # expression and the Method B peptide silently never gets drawn.
            # (Found by looking at the render: blue was simply absent.)
            name = "m_" + arm.lower()
            loads.append(f"load {p}, {name}")
            supers.append(f"super {name} and chain A and polymer.protein, "
                          f"cry and chain A and polymer.protein")
            # only the peptide of each model is drawn: its receptor was superposed
            # onto the crystal receptor, so drawing it again adds nothing but clutter
            shows.append(f"show cartoon, {name} and chain B and name CA\n"
                         f"color {COLOR[arm]}, {name} and chain B")
        PML.mkdir(parents=True, exist_ok=True)
        png = FIG / "structures" / "raw" / f"{t}_raw.png"
        png.parent.mkdir(parents=True, exist_ok=True)
        script = PML / f"{t}.pml"
        script.write_text(TEMPLATE.format(
            target=t, common=COMMON, ref=refdst, png=png,
            loads="\n".join(loads), supers="\n".join(supers), shows="\n".join(shows)))
        r = subprocess.run([PYMOL, "-m", "pymol", "-cq", str(script)],
                           capture_output=True, text=True)
        ok = png.exists()
        if ok:
            out = FIG / "structures" / f"{t}_crystal_vs_ai_vs_hybrid.png"
            dq = {row["arm"]: row["official_dockq"]
                  for row in picks if row["target"] == t}
            compose(png, out, t, chosen, dq)
            print(f"{t}: wrote {out.name}  ({', '.join(chosen)})")
        else:
            print(f"{t}: FAILED  ({', '.join(chosen)})")
            print("   ", (r.stdout + r.stderr)[-400:])
    # make the directory: on a fresh checkout figures/data does not exist, and the
    # crash lands AFTER every PyMOL render, throwing the expensive work away.
    (FIG / "data").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(picks).to_csv(FIG / "data" / "structure_image_picks.csv", index=False)
    print(f"\npicks -> figures/data/structure_image_picks.csv")


if __name__ == "__main__":
    main()
