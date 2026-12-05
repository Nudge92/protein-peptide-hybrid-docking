#!/usr/bin/env python3
"""Phase 6 question 6 - classify the BOUND peptide conformation of each target
from its reference structure, so 'does performance depend on peptide form' can be
asked against a measured property instead of a recollection.

Classification is from backbone dihedrals only (gemmi), with the per-residue
assignments written out so the call can be checked:
  alpha      phi in [-100,-30], psi in [-80,-5]
  PPII       phi in [-100,-45], psi in [+110,+180]
  beta/ext   phi in [-180,-90], psi in [+90,+180] and not PPII
  other      anything else (includes termini with one missing dihedral)
The label is the majority class over residues that have both dihedrals; ties and
mixed cases are reported as 'mixed', never forced.
"""
from __future__ import annotations
import csv, math, pathlib, warnings
warnings.filterwarnings("ignore")
import gemmi

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
PPF = pathlib.Path("/home/nudge/Project/PP_FINAL/hybrid")
MDM = pathlib.Path("/home/nudge/Project/elix/mdm2p53")
REFS = {
    "mdm2p53": MDM / "results/work/dev/p1/natives/native_1YCR_AB.pdb",
    "36ou": PPF / "work/refs/36ou_reference.pdb",
    "8kdx": PPF / "work/refs/8kdx_reference.pdb",
    "1d4t": EXT / "work/refs/1d4t_reference.pdb",
    "1evh": EXT / "work/refs/1evh_reference.pdb",
    "1pq1": EXT / "work/refs/1pq1_reference.pdb",
    "1qjb": EXT / "work/refs/1qjb_reference.pdb",
}


def dihedral(a, b, c, d):
    return math.degrees(gemmi.calculate_dihedral(a, b, c, d))


def classify(phi, psi):
    if phi is None or psi is None:
        return "other"
    if -100 <= phi <= -30 and -80 <= psi <= -5:
        return "alpha"
    if -100 <= phi <= -45 and 110 <= psi <= 180:
        return "PPII"
    if -180 <= phi <= -90 and 90 <= psi <= 180:
        return "beta_extended"
    return "other"


rows, per_res = [], []
for t, ref in REFS.items():
    if not ref.exists():
        print(f"{t}: reference missing"); continue
    st = gemmi.read_structure(str(ref)); st.setup_entities()
    pep = next((c for c in st[0] if c.name == "B"), None)
    if pep is None:
        print(f"{t}: no chain B"); continue
    res = [r for r in pep]
    labels = []
    for i, r in enumerate(res):
        def at(rr, n):
            a = rr.find_atom(n, "*")
            return a.pos if a else None
        phi = psi = None
        if i > 0 and all(x is not None for x in (at(res[i-1], "C"), at(r, "N"),
                                                 at(r, "CA"), at(r, "C"))):
            phi = dihedral(at(res[i-1], "C"), at(r, "N"), at(r, "CA"), at(r, "C"))
        if i < len(res) - 1 and all(x is not None for x in (at(r, "N"), at(r, "CA"),
                                                           at(r, "C"), at(res[i+1], "N"))):
            psi = dihedral(at(r, "N"), at(r, "CA"), at(r, "C"), at(res[i+1], "N"))
        lab = classify(phi, psi)
        labels.append(lab)
        per_res.append(dict(target=t, resi=r.seqid.num, resn=r.name,
                            phi=None if phi is None else round(phi, 1),
                            psi=None if psi is None else round(psi, 1), label=lab))
    scored = [l for l in labels if l != "other"]
    counts = {k: scored.count(k) for k in set(scored)}
    if not counts:
        call = "undetermined"
    else:
        top = max(counts.values())
        winners = [k for k, v in counts.items() if v == top]
        call = winners[0] if len(winners) == 1 and top > len(scored) / 2 else "mixed"
    # end-to-end / contour as a shape number independent of the dihedral call
    ca = [r.find_atom("CA", "*") for r in res]
    ca = [a.pos for a in ca if a]
    e2e = ca[0].dist(ca[-1]) if len(ca) > 1 else None
    rows.append(dict(target=t, peptide_residues=len(res),
                     conformation_call=call,
                     n_alpha=counts.get("alpha", 0), n_PPII=counts.get("PPII", 0),
                     n_beta_extended=counts.get("beta_extended", 0),
                     n_other=labels.count("other"),
                     ca_end_to_end_A=None if e2e is None else round(e2e, 2),
                     ca_end_to_end_per_residue_A=None if e2e is None else
                     round(e2e / max(len(ca) - 1, 1), 2)))
    print(f"{t:9s} {len(res):3d} res  call={call:14s} "
          f"alpha={counts.get('alpha',0)} PPII={counts.get('PPII',0)} "
          f"beta={counts.get('beta_extended',0)} other={labels.count('other')}  "
          f"end-to-end {e2e:.1f} A ({e2e/max(len(ca)-1,1):.2f} A/res)" if e2e else "")

out = EXT / "results" / "peptide_conformation.csv"
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
with open(EXT / "results" / "peptide_conformation_per_residue.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(per_res[0].keys())); w.writeheader(); w.writerows(per_res)
print(f"\nwrote {out}")
