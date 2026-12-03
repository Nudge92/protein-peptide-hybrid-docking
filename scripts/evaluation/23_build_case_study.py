#!/usr/bin/env python3
"""Assemble the MDM2-p53 case study: 8 structures, all on the 1YCR receptor frame.

Alignment is done with PyMOL `super` on the RECEPTOR ONLY (chain A), then the
transform applies to the whole object, so peptide placement stays comparable.
Everything is copied from existing files; nothing is predicted.

Writes structures/case_study/*.pdb and raw_results/23_case_study_index.csv
"""
from __future__ import annotations
import json, pathlib, shutil, subprocess, sys, textwrap
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
M = pathlib.Path("/home/nudge/Project/elix/mdm2p53")
OUT = R / "structures/case_study"
PYMOL_PY = "/home/nudge/miniforge3/envs/cheapcross/bin/python"
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


OUT.mkdir(parents=True, exist_ok=True)
im = json.loads((M / "results/out/dev/p1/interface_metrics.json").read_text())
pm = pd.DataFrame(im["dockq_by_model_seed"])
msa = pm[(pm.native == "1YCR") & (pm.condition == "msa")].sort_values("dockq")

best = msa.iloc[-1]
median = msa.iloc[len(msa) // 2]
hiconf = msa.sort_values("iptm").iloc[-1]


def boltz_path(row):
    return (M / f"results/work/dev/p1/boltz/msa_seed{row.seed}/boltz_results_mdm2_p53/"
            f"predictions/mdm2_p53/{row.model}")


hd = json.loads((M / "results/work/dev/p2_peptide/haddock_summary.json").read_text())
rb = pd.DataFrame([x for x in hd["conditions"]["unbound_extended"]["capri_rows"]
                   if x["stage"] == "2_caprieval"])
hd_best_score = rb.sort_values("haddock_score").iloc[0]
hd_best_dockq = rb.sort_values("dockq").iloc[-1]
n_tied = int((rb.dockq == rb.dockq.max()).sum())
HD_DIR = M / "results/work/dev/p2_peptide/haddock/unbound_extended/run/1_rigidbody"

ITEMS = [
    dict(key="01_crystal_1YCR", label="Experimental structure (1YCR)",
         src=M / "results/work/dev/p1/natives/native_1YCR_AB.pdb", method="X-ray 2.60 A",
         dockq=None, note="reference; MDM2 chain A 25-109, p53 TAD chain B 17-29 (13 of 15 aa modelled)"),
    dict(key="02_crystal_4HFZ", label="Second experimental structure (4HFZ, E69A/K70A)",
         src=M / "results/work/dev/p1/natives/native_4HFZ_AB.pdb", method="X-ray 2.69 A",
         dockq=None, note="alternative reference; mutant, so not an independent re-check"),
    dict(key="03_boltz2_best_dockq", label="Boltz-2 best DockQ",
         src=boltz_path(best), method="Boltz-2 co-folding (MSA 321)",
         dockq=float(best.dockq), iptm=float(best.iptm),
         note=f"{best.model} seed {best.seed}; LOWEST ipTM of the 15 models"),
    dict(key="04_boltz2_highest_confidence", label="Boltz-2 highest confidence (ipTM)",
         src=boltz_path(hiconf), method="Boltz-2 co-folding (MSA 321)",
         dockq=float(hiconf.dockq), iptm=float(hiconf.iptm),
         note=f"{hiconf.model} seed {hiconf.seed}; what a confidence filter would have picked"),
    dict(key="05_boltz2_median_dockq", label="Boltz-2 median DockQ",
         src=boltz_path(median), method="Boltz-2 co-folding (MSA 321)",
         dockq=float(median.dockq), iptm=float(median.iptm),
         note=f"{median.model} seed {median.seed}; the typical model"),
    dict(key="06_haddock3_best_score", label="HADDOCK3 best HADDOCK score",
         src=HD_DIR / (pathlib.Path(hd_best_score.model).name + ".gz"),
         method="HADDOCK3 rigidbody, AIR restraints (12 active residues GIVEN)",
         dockq=float(hd_best_score.dockq), score=float(hd_best_score.haddock_score),
         note="what HADDOCK's own scoring ranked first"),
    dict(key="07_haddock3_best_dockq", label="HADDOCK3 best DockQ",
         src=HD_DIR / (pathlib.Path(hd_best_dockq.model).name + ".gz"),
         method="HADDOCK3 rigidbody, AIR restraints (12 active residues GIVEN)",
         dockq=float(hd_best_dockq.dockq), score=float(hd_best_dockq.haddock_score),
         note=f"one of {n_tied} models tied at this DockQ; score rank 173-195 of 200"),
    dict(key="08_template_baseline", label="Template superposition baseline (4HFZ onto 1YCR)",
         src=M / "results/work/dev/p1/baselines/baseline_template_4HFZ_on_1YCR.pdb",
         method="rigid superposition of another crystal of the SAME protein pair",
         dockq=0.826, note="strongest possible template; unavailable for a novel PPI"),
    dict(key="09_extended_baseline", label="Extended peptide baseline (floor)",
         src=M / "results/work/dev/p1/baselines/baseline_extended_1YCR.pdb",
         method="peptide built extended and placed at the interface",
         dockq=0.349, note="floor: shows DockQ is not 0 just from being in the right place"),
]

log("=" * 78)
log("MDM2-p53 case study: collecting 9 structures (8 requested + 4HFZ reference)")
log("=" * 78)
rows = []
for it in ITEMS:
    src = it["src"]
    dst = OUT / f"{it['key']}.pdb"
    if not src.exists():
        log(f"  MISSING {it['key']}: {src}")
        rows.append(dict(key=it["key"], status="source_missing", source=str(src)))
        continue
    if src.suffix == ".gz":
        import gzip
        dst.write_bytes(gzip.decompress(src.read_bytes()))
    elif src.suffix == ".cif":
        # convert mmCIF -> PDB with gemmi so PyMOL/PLIP get a uniform format
        r = subprocess.run(["/home/nudge/miniforge3/envs/mdm2p53-core/bin/python", "-c",
                            f"import gemmi;s=gemmi.read_structure({str(src)!r});"
                            f"s.setup_entities();s.write_pdb({str(dst)!r})"],
                           capture_output=True, text=True)
        if r.returncode != 0:
            log(f"  CIF->PDB FAILED {it['key']}: {r.stderr.strip()[-200:]}")
            rows.append(dict(key=it["key"], status="cif_convert_failed", source=str(src)))
            continue
    else:
        shutil.copyfile(src, dst)
    rows.append(dict(key=it["key"], label=it["label"], method=it["method"],
                     dockq=it.get("dockq"), iptm=it.get("iptm"),
                     haddock_score=it.get("score"), note=it["note"],
                     source=str(src), file=dst.name, status="ok"))
    log(f"  ok  {it['key']:32s} <- {src.name}")

idx = pd.DataFrame(rows)
idx.to_csv(R / "raw_results/23_case_study_index.csv", index=False)

# ---------------------------------------------------------------- align on receptor
log("")
log("Aligning every structure onto the 1YCR receptor frame (chain A only)")
log("PyMOL `super` is sequence-independent; the transform is applied to the whole object")
script = textwrap.dedent(f"""
    import glob, os, json
    from pymol import cmd
    out = {str(OUT)!r}
    ref = os.path.join(out, "01_crystal_1YCR.pdb")
    cmd.load(ref, "ref")
    res = {{}}
    for f in sorted(glob.glob(os.path.join(out, "*.pdb"))):
        name = os.path.splitext(os.path.basename(f))[0]
        if name == "01_crystal_1YCR":
            res[name] = dict(rmsd=0.0, n_atoms=cmd.count_atoms("ref and chain A and name CA"),
                             note="reference")
            continue
        cmd.load(f, name)
        r = cmd.super(f"{{name}} and chain A and polymer.protein",
                      "ref and chain A and polymer.protein")
        cmd.save(os.path.join(out, name + "_aligned.pdb"), name)
        res[name] = dict(rmsd=round(r[0], 3), n_atoms=int(r[1]), cycles=int(r[2]),
                         raw_rmsd=round(r[3], 3) if len(r) > 3 else None)
        cmd.delete(name)
    print("ALIGN_JSON " + json.dumps(res))
""")
r = subprocess.run([PYMOL_PY, "-c", script], capture_output=True, text=True)
line = next((l for l in r.stdout.splitlines() if l.startswith("ALIGN_JSON ")), None)
if line is None:
    log("  PyMOL alignment FAILED:")
    log("  " + (r.stderr or r.stdout)[-800:])
    sys.exit(2)
al = json.loads(line[len("ALIGN_JSON "):])
at = pd.DataFrame([dict(key=k, **v) for k, v in sorted(al.items())])
at.to_csv(R / "raw_results/23_case_study_alignment.csv", index=False)
log(at.to_string(index=False))
log("")
log("NOTE: PyMOL `super` does sequence-independent structural alignment with outlier")
log("rejection, so these RMSDs are NOT the receptor-superposition RMSD that DockQ")
log("reports.  They are here only to show the objects share one frame.")
(R / "logs/23_build_case_study.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
