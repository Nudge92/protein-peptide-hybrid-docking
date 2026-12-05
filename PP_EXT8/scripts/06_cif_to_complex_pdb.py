#!/usr/bin/env python3
"""Write a Boltz-2 mmCIF complex as ONE PDB holding both chains, and prove that
no coordinate moved.

The hybrid arms C1/C2b need the two chains in separate files (HADDOCK3 `molecules`
takes one file per molecule).  The RESCORING arm C0 needs the opposite: HADDOCK3's
scoring modules treat each `molecules` entry as a separate structure to score, so
a split complex is scored as two monomers.  This script produces the single-file
form, with the same atom-by-atom check script 40 applies to the split form.
"""
from __future__ import annotations
import argparse, pathlib, sys, warnings
import numpy as np
warnings.filterwarnings("ignore")
import gemmi


def table(st):
    return {(c.name, r.seqid.num, r.name, a.name, a.altloc):
            (a.pos.x, a.pos.y, a.pos.z)
            for m in [st[0]] for c in m for r in c for a in r}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cif", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chains", default="A,B")
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--break-checker", action="store_true",
                    help="TEST HOOK: shift one atom so the check must fail")
    a = ap.parse_args()

    want = a.chains.split(",")
    st = gemmi.read_structure(a.cif); st.setup_entities()
    before = table(st)
    for ch in list(st[0]):
        if ch.name not in want:
            st[0].remove_chain(ch.name)
    st.remove_empty_chains()
    if a.break_checker:
        at = st[0][0][0][0]
        at.pos = gemmi.Position(at.pos.x + 0.5, at.pos.y, at.pos.z)
    out = pathlib.Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    st.write_pdb(str(out))

    back = gemmi.read_structure(str(out)); back.setup_entities()
    after = table(back)
    missing = [k for k in after if k not in before]
    worst, wa = 0.0, None
    for k in after:
        if k in before:
            d = float(np.linalg.norm(np.array(after[k]) - np.array(before[k])))
            if d > worst:
                worst, wa = d, k
    print(f"{a.cif} -> {out}")
    print(f"  chains kept {want}; atoms source {len(before)} written {len(after)}")
    print(f"  atoms in output absent from source: {len(missing)}")
    print(f"  max displacement {worst:.6f} A at {wa}")
    if missing or worst > a.tol:
        sys.exit(f"FAIL: coordinates not preserved (missing {len(missing)}, "
                 f"max shift {worst:.6f} A)")
    print(f"  [PASS] every atom within {a.tol} A")


if __name__ == "__main__":
    main()
