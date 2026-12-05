#!/usr/bin/env python3
"""Measure how far a HADDOCK output moved the input coordinates.

Required by the C0 design: a rescoring arm may only claim 'coordinates unchanged'
if that is measured.  Three different quantities, because they answer three
different questions:

  raw            per-atom displacement in the deposited frame.  HADDOCK/CNS is
                 free to re-centre and re-orient the whole system, so a large
                 raw number does NOT by itself mean the model changed.
  internal       RMSD after optimal superposition of ALL atoms.  Non-zero only
                 if the geometry itself changed.
  relative pose  superpose on the RECEPTOR only, then measure the PEPTIDE.  This
                 is the docking question: did the two chains move with respect
                 to each other?  DockQ depends on exactly this and not on the
                 other two.

Hydrogens are excluded: topoaa adds them, so they have no counterpart.
"""
from __future__ import annotations
import argparse, json, warnings
import numpy as np
warnings.filterwarnings("ignore")
import gemmi


def heavy(path):
    st = gemmi.read_structure(str(path)); st.setup_entities()
    return {(c.name, r.seqid.num, r.name, a.name): (a.pos.x, a.pos.y, a.pos.z)
            for c in st[0] for r in c for a in r
            if a.element != gemmi.Element("H")}


def kabsch(P, Q):
    """Rotation+translation that best maps P onto Q; returns rmsd and the map."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    def apply(X):
        return (R @ (X - pc).T).T + qc
    return float(np.sqrt(((apply(P) - Q) ** 2).sum(1).mean())), apply


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", nargs="+", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--rec-chain", default="A")
    ap.add_argument("--pep-chain", default="B")
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--json")
    a = ap.parse_args()

    before = {}
    for p in a.inputs:
        before.update(heavy(p))
    after = heavy(a.output)
    common = sorted(set(before) & set(after))
    B = np.array([before[k] for k in common])
    A = np.array([after[k] for k in common])
    raw = np.linalg.norm(A - B, axis=1)

    internal, _ = kabsch(A, B)

    recm = [i for i, k in enumerate(common) if k[0] == a.rec_chain]
    pepm = [i for i, k in enumerate(common) if k[0] == a.pep_chain]
    rel = float("nan")
    rec_internal = pep_internal = float("nan")
    if recm and pepm:
        _, onto = kabsch(A[recm], B[recm])
        rel = float(np.sqrt(((onto(A[pepm]) - B[pepm]) ** 2).sum(1).mean()))
        rec_internal, _ = kabsch(A[recm], B[recm])
        pep_internal, _ = kabsch(A[pepm], B[pepm])

    res = dict(output=a.output, n_matched=len(common),
               n_unmatched_in_output=len(set(after) - set(before)),
               raw_max=round(float(raw.max()), 6), raw_mean=round(float(raw.mean()), 6),
               internal_rmsd_all=round(internal, 6),
               internal_rmsd_receptor=round(rec_internal, 6),
               internal_rmsd_peptide=round(pep_internal, 6),
               relative_pose_rmsd=round(rel, 6),
               verdict_internal="UNCHANGED" if internal <= a.tol else "CHANGED",
               verdict_relative_pose="UNCHANGED" if rel <= a.tol else "CHANGED")
    print(f"inputs {a.inputs}\noutput {a.output}")
    print(f"  matched heavy atoms {len(common)} (unmatched in output "
          f"{res['n_unmatched_in_output']})")
    print(f"  raw displacement        max {res['raw_max']:.4f}  mean {res['raw_mean']:.4f} A")
    print(f"  internal RMSD (all)        {res['internal_rmsd_all']:.6f} A  "
          f"-> {res['verdict_internal']}")
    print(f"  internal RMSD receptor     {res['internal_rmsd_receptor']:.6f} A")
    print(f"  internal RMSD peptide      {res['internal_rmsd_peptide']:.6f} A")
    print(f"  RELATIVE POSE RMSD         {res['relative_pose_rmsd']:.6f} A  "
          f"-> {res['verdict_relative_pose']}")
    if a.json:
        open(a.json, "w").write(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
