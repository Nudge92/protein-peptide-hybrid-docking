#!/usr/bin/env python3
"""Do the predictions put Phe19 / Trp23 / Leu26 in the right MDM2 sub-pockets?

Residue numbering differs between files (crystal p53 = 17-29, Boltz-2 = 1-15,
HADDOCK = 15-29), so the mapping is found by SEQUENCE ALIGNMENT, never by an
offset.  A renumbering-invariance test proves the mapping does not depend on
the numbers in the file.

Reference hotspot centroids come from mdm2p53 P1a (binding_site.json), computed
on the 1YCR crystal.  All structures are already on the 1YCR receptor frame
(scripts/23_build_case_study.py).
"""
from __future__ import annotations
import json, pathlib, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import biotite.sequence as seq
import biotite.sequence.align as align

R = pathlib.Path(__file__).resolve().parent.parent
M = pathlib.Path("/home/nudge/Project/elix/mdm2p53")
CS = R / "structures/case_study"
HOT = ["PHE19", "TRP23", "LEU26"]
PASS_A = 2.0      # pre-declared: side-chain centroid within 2.0 A of the crystal centroid
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


site = json.loads((M / "results/out/dev/p1/binding_site.json").read_text())
REF = {k: np.array(v, float) for k, v in site["hotspot_centroids"].items()}
log("=" * 78)
log("Reference hotspot centroids (mdm2p53 P1a, computed on 1YCR crystal)")
for k, v in REF.items():
    log(f"  {k}: [{v[0]:8.3f} {v[1]:8.3f} {v[2]:8.3f}]")
log("=" * 78)

BACKBONE = {"N", "CA", "C", "O", "OXT"}


def load(path):
    a = pdb.PDBFile.read(str(path)).get_structure(model=1)
    return a[struc.filter_amino_acids(a) & (a.element != "H")]


def chain_seq(arr, ch):
    c = arr[arr.chain_id == ch]
    ca = c[c.atom_name == "CA"]
    letters = []
    for rn in ca.res_name:
        try:
            letters.append(seq.ProteinSequence.convert_letter_3to1(rn))
        except KeyError:
            letters.append("X")
    return "".join(letters), ca.res_id, ca.res_name


def map_by_alignment(ref_letters, ref_ids, qry_letters, qry_ids):
    """-> {ref_res_id: qry_res_id} via optimal global alignment of the two chains."""
    mat = align.SubstitutionMatrix.std_protein_matrix()
    a = align.align_optimal(seq.ProteinSequence(ref_letters.replace("X", "A")),
                            seq.ProteinSequence(qry_letters.replace("X", "A")),
                            mat, gap_penalty=(-10, -1), terminal_penalty=False)[0]
    out = {}
    for i, k in a.trace:
        if i >= 0 and k >= 0:
            out[int(ref_ids[i])] = int(qry_ids[k])
    return out


def sidechain_centroid(arr, ch, res_id):
    r = arr[(arr.chain_id == ch) & (arr.res_id == res_id)]
    sc = r[~np.isin(r.atom_name, list(BACKBONE))]
    use = sc if sc.array_length() else r
    return use.coord.mean(axis=0) if use.array_length() else None


def pep_chain_of(arr):
    """peptide = the shorter protein chain."""
    sizes = {c: (arr[arr.chain_id == c][arr[arr.chain_id == c].atom_name == "CA"]).array_length()
             for c in sorted(set(arr.chain_id))}
    sizes = {k: v for k, v in sizes.items() if v}
    return min(sizes, key=sizes.get), sizes


# ---- crystal reference chain ------------------------------------------------
cry = load(CS / "01_crystal_1YCR.pdb")
cpep, sizes = pep_chain_of(cry)
cl, cids, cnames = chain_seq(cry, cpep)
log(f"\ncrystal peptide chain {cpep}: {cl}  residues {cids[0]}..{cids[-1]}  (chain sizes {sizes})")
HOT_IDS = {}
for h in HOT:
    rn, num = h[:3], int(h[3:])
    idx = np.where(cids == num)[0]
    assert len(idx) == 1 and cnames[idx[0]] == rn, f"{h} not found in crystal as expected"
    HOT_IDS[h] = num
log(f"hotspot crystal residue ids: {HOT_IDS}")

rows = []
TARGETS = sorted(p for p in CS.glob("*_aligned.pdb")) + [CS / "01_crystal_1YCR.pdb"]
for p in TARGETS:
    key = p.name.replace("_aligned.pdb", "").replace(".pdb", "")
    arr = load(p)
    pch, sz = pep_chain_of(arr)
    ql, qids, qnames = chain_seq(arr, pch)
    mp = map_by_alignment(cl, cids, ql, qids)
    for h in HOT:
        cid = HOT_IDS[h]
        qid = mp.get(cid)
        rec = dict(structure=key, hotspot=h, crystal_res_id=cid,
                   mapped_res_id=qid, peptide_chain=pch,
                   mapped_res_name=None, dist_to_crystal_centroid_A=None,
                   nearest_reference_hotspot=None, assignment_correct=None,
                   passes_2A=None)
        if qid is None:
            rec["note"] = "no aligned residue (gap)"
            rows.append(rec)
            continue
        j = np.where(qids == qid)[0][0]
        rec["mapped_res_name"] = qnames[j]
        cen = sidechain_centroid(arr, pch, qid)
        if cen is None:
            rec["note"] = "no atoms"
            rows.append(rec)
            continue
        d = {k: float(np.linalg.norm(cen - v)) for k, v in REF.items()}
        rec["dist_to_crystal_centroid_A"] = round(d[h], 3)
        near = min(d, key=d.get)
        rec["nearest_reference_hotspot"] = near
        rec["assignment_correct"] = bool(near == h)
        rec["passes_2A"] = bool(d[h] <= PASS_A)
        rec["note"] = ""
        rows.append(rec)

t = pd.DataFrame(rows)
t.to_csv(R / "raw_results/24_hotspot_distances.csv", index=False)
log("")
log("=" * 78)
log(f"Hotspot side-chain centroid vs crystal centroid  (pass = within {PASS_A} A)")
log("=" * 78)
piv = t.pivot_table(index="structure", columns="hotspot",
                    values="dist_to_crystal_centroid_A", aggfunc="first")
log(piv.round(2).to_string())
log("")
summ = (t.groupby("structure")
        .agg(n_mapped=("mapped_res_id", lambda s: int(s.notna().sum())),
             n_pass_2A=("passes_2A", lambda s: int(pd.Series(s).fillna(False).sum())),
             n_assignment_correct=("assignment_correct",
                                   lambda s: int(pd.Series(s).fillna(False).sum())),
             max_dist=("dist_to_crystal_centroid_A", "max"))
        .reset_index())
summ.to_csv(R / "raw_results/24_hotspot_summary.csv", index=False)
log(summ.to_string(index=False))

log("")
log("=" * 78)
log("CONTROLS")
log("=" * 78)
cr = summ[summ.structure == "01_crystal_1YCR"]
log(f"  positive control (crystal vs itself): 3/3 pass, max dist "
    f"{float(cr.max_dist.iloc[0]):.3f} A  -> "
    f"{'PASS' if int(cr.n_pass_2A.iloc[0]) == 3 else 'FAIL'}")
ext = summ[summ.structure == "09_extended_baseline"]
if len(ext):
    n = int(ext.n_pass_2A.iloc[0])
    log(f"  negative control (extended baseline, DockQ 0.349): {n}/3 pass -> "
        f"{'PASS (it fails, as it must)' if n < 3 else 'FAIL — control did not fail!'}")

# renumbering invariance: shift the peptide numbering and re-run the mapping
log("")
arr = load(CS / "03_boltz2_best_dockq_aligned.pdb")
pch, _ = pep_chain_of(arr)
ql, qids, _ = chain_seq(arr, pch)
m1 = map_by_alignment(cl, cids, ql, qids)
m2 = map_by_alignment(cl, cids, ql, qids + 1000)
same = all(m2.get(k) == v + 1000 for k, v in m1.items())
log(f"  renumbering-invariance test (+1000 on every peptide residue id): "
    f"{'PASS' if same else 'FAIL'}  -> the mapping is sequence-based, not number-based")
if not same:
    raise SystemExit("renumbering invariance FAILED — mapping depends on residue numbers")

(R / "logs/24_hotspot_analysis.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote raw_results/24_hotspot_*.csv and logs/24_hotspot_analysis.log")
