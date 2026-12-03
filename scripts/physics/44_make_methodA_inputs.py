#!/usr/bin/env python3
"""Method A inputs: crystal receptor + extended peptide built from sequence.

Mirrors the existing MDM2-p53 `unbound_extended` condition:
  receptor  = crystal receptor chain (holo - no apo exists for MDM2; kept
              consistent across all three targets and labelled as such)
  peptide   = ETKDGv3 conformer generated from the SEQUENCE ONLY
  restraints= crystal interface residues  -> this is BINDING-SITE-GUIDED docking,
              NOT blind docking.  Labelled accordingly everywhere.
"""
from __future__ import annotations
import argparse, pathlib, warnings
import numpy as np
warnings.filterwarnings("ignore")
import gemmi
from rdkit import Chem
from rdkit.Chem import AllChem


def extended_peptide(seq, out, renumber_from):
    mol = Chem.MolFromSequence(seq)
    if mol is None:
        raise SystemExit(f"RDKit cannot read sequence: {seq}")
    mol = Chem.AddHs(mol)
    ok = False
    for att in range(3):
        p = AllChem.ETKDGv3()
        p.randomSeed = 1 + att
        p.useRandomCoords = att > 0
        p.maxIterations = 2000
        if AllChem.EmbedMolecule(mol, p) == 0:
            ok = True
            break
    if not ok:
        raise SystemExit("ETKDG embedding failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    mol = Chem.RemoveHs(mol)
    Chem.MolToPDBFile(mol, str(out))
    st = gemmi.read_structure(str(out))
    st.setup_entities()
    for model in st:
        for ch in model:
            ch.name = "B"
            for i, res in enumerate(ch):
                res.seqid.num = renumber_from + i
    st.write_pdb(str(out))
    return sum(1 for m in st for c in m for r in c)


def interface(ref_pdb, cutoff=5.0):
    st = gemmi.read_structure(str(ref_pdb))
    st.setup_entities()
    m = st[0]
    rec = {c.name: c for c in m}["A"]
    pep = {c.name: c for c in m}["B"]
    rc = [(r.seqid.num, np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])) for r in rec]
    pc = [(r.seqid.num, np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])) for r in pep]
    ar, ap = set(), set()
    for ri, ra in rc:
        for pi, pa in pc:
            if ra.size and pa.size and np.linalg.norm(ra[:, None] - pa[None], axis=-1).min() <= cutoff:
                ar.add(ri); ap.add(pi)
    return sorted(ar), sorted(ap)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference", required=True)
    ap.add_argument("--pep-seq", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)

    st = gemmi.read_structure(a.reference); st.setup_entities()
    for model in st:
        for ch in list(model):
            if ch.name != "A":
                model.remove_chain(ch.name)
    st.remove_empty_chains()
    st.write_pdb(str(out / "receptor.pdb"))
    nrec = sum(1 for m in st for c in m for r in c)

    stp = gemmi.read_structure(a.reference); stp.setup_entities()
    first = min(r.seqid.num for m in stp for c in m if c.name == "B" for r in c)
    npep = extended_peptide(a.pep_seq, out / "peptide.pdb", first)

    ar, apx = interface(a.reference)
    lines = ["! Method A AIR restraints",
             f"! Interface residues taken from the CRYSTAL reference {a.reference}",
             "! => this is BINDING-SITE-GUIDED docking, not blind docking.",
             f"! receptor active: {ar}", f"! peptide active: {apx}", ""]
    for ri in ar:
        body = "\n        or\n".join(f"        ( resid {pi} and segid B )" for pi in apx)
        lines.append(f"assign ( resid {ri} and segid A )\n       (\n{body}\n       )  2.0 2.0 0.0\n")
    for pi in apx:
        body = "\n        or\n".join(f"        ( resid {ri} and segid A )" for ri in ar)
        lines.append(f"assign ( resid {pi} and segid B )\n       (\n{body}\n       )  2.0 2.0 0.0\n")
    (out / "ambig.tbl").write_text("\n".join(lines))
    import shutil; shutil.copyfile(a.reference, out / "reference.pdb")
    print(f"  receptor {nrec} residues, extended peptide {npep} residues "
          f"(numbered from {first})")
    print(f"  AIR: receptor active {len(ar)}, peptide active {len(apx)}  [CRYSTAL-DERIVED]")


if __name__ == "__main__":
    main()
