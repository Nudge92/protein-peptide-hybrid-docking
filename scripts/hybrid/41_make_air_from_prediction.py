#!/usr/bin/env python3
"""Build HADDOCK3 ambiguous restraints (AIR) from the PREDICTED complex only.

The reference/crystal structure is NEVER read here.  The interface is taken from
the Boltz-2 prediction that is being refined, so the restraints carry no
information from the answer key.  The provenance is written into the .tbl header.
"""
from __future__ import annotations
import argparse, pathlib, warnings
import numpy as np
warnings.filterwarnings("ignore")
import gemmi


def interface_residues(st, rec_chain, pep_chain, cutoff):
    model = st[0]
    rec = {c.name: c for c in model}[rec_chain]
    pep = {c.name: c for c in model}[pep_chain]
    rc = [(r.seqid.num, np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r
                                  if a.element != gemmi.Element("H")])) for r in rec]
    pc = [(r.seqid.num, np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r
                                  if a.element != gemmi.Element("H")])) for r in pep]
    act_r, act_p = set(), set()
    for ri, ra in rc:
        if ra.size == 0:
            continue
        for pi, pa in pc:
            if pa.size == 0:
                continue
            d = np.linalg.norm(ra[:, None, :] - pa[None, :, :], axis=-1).min()
            if d <= cutoff:
                act_r.add(ri)
                act_p.add(pi)
    return sorted(act_r), sorted(act_p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred", required=True, help="PREDICTED complex (cif/pdb). NOT the reference.")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rec-chain", default="A")
    ap.add_argument("--pep-chain", default="B")
    ap.add_argument("--cutoff", type=float, default=5.0)
    ap.add_argument("--dist", type=float, default=2.0)
    a = ap.parse_args()

    st = gemmi.read_structure(a.pred)
    st.setup_entities()
    ar, apx = interface_residues(st, a.rec_chain, a.pep_chain, a.cutoff)
    print(f"source (PREDICTION ONLY): {a.pred}")
    print(f"  receptor active residues ({len(ar)}): {ar}")
    print(f"  peptide  active residues ({len(apx)}): {apx}")
    if not ar or not apx:
        raise SystemExit("FAIL: no interface found in the prediction")

    lines = [
        "! Ambiguous interaction restraints (AIR)",
        f"! DERIVED FROM THE PREDICTED COMPLEX ONLY: {a.pred}",
        "! The reference/crystal structure was NOT read when generating this file.",
        f"! heavy-atom contact cutoff {a.cutoff} A; target distance {a.dist} A",
        f"! receptor active: {ar}",
        f"! peptide  active: {apx}",
        "",
    ]
    for ri in ar:
        body = "\n        or\n".join(
            f"        ( resid {pi} and segid {a.pep_chain} )" for pi in apx)
        lines.append(f"assign ( resid {ri} and segid {a.rec_chain} )\n"
                     f"       (\n{body}\n       )  {a.dist} {a.dist} 0.0\n")
    for pi in apx:
        body = "\n        or\n".join(
            f"        ( resid {ri} and segid {a.rec_chain} )" for ri in ar)
        lines.append(f"assign ( resid {pi} and segid {a.pep_chain} )\n"
                     f"       (\n{body}\n       )  {a.dist} {a.dist} 0.0\n")
    p = pathlib.Path(a.out)
    p.write_text("\n".join(lines), encoding="utf-8")
    print(f"  wrote {p}  ({len(ar) + len(apx)} assign blocks)")


if __name__ == "__main__":
    main()
