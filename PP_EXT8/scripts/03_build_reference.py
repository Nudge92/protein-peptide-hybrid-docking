#!/usr/bin/env python3
"""Build a 2-chain reference complex (receptor->A, peptide->B) from an mmCIF.

Rule, copied from the existing study (docs/reports/hybrid_three_targets/
05_EXPERIMENTAL_DESIGN.md section 6):
  - alternative conformations resolved with gemmi.remove_alternative_conformations()
  - waters, ligands and hydrogens removed
  - chains renamed receptor -> A, peptide -> B, so every mapping is AB:AB
  - author residue numbering PRESERVED

MODIFIED AMINO ACIDS ARE KEPT (e.g. SEP phosphoserine).  They are part of the
polymer; deleting them or mutating them to the standard residue would change the
chemistry of the target.  Non-amino-acid caps (ACE) are dropped with --drop-caps
and the drop is reported, because neither Boltz-2's sequence input nor the
peptide-builder can represent them.
"""
from __future__ import annotations
import argparse, pathlib, warnings
warnings.filterwarnings("ignore")
import gemmi


def is_aa(name):
    i = gemmi.find_tabulated_residue(name)
    return i is not None and i.is_amino_acid()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cif", required=True)
    ap.add_argument("--rec-chain", required=True)
    ap.add_argument("--pep-chain", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--drop-caps", action="store_true",
                    help="drop non-amino-acid residues inside the kept chains (e.g. ACE)")
    a = ap.parse_args()

    st = gemmi.read_structure(a.cif)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    st.remove_ligands_and_waters()

    model = st[0]
    keep = {a.rec_chain: "A", a.pep_chain: "B"}
    for ch in list(model):
        if ch.name not in keep:
            model.remove_chain(ch.name)
    st.remove_empty_chains()

    dropped = []
    for ch in st[0]:
        for r in list(ch):
            if not is_aa(r.name):
                dropped.append((ch.name, r.seqid.num, r.name))
                if a.drop_caps:
                    # gemmi has no remove_residue; rebuild the chain
                    pass
    if a.drop_caps and dropped:
        for ch in st[0]:
            for i in range(len(ch) - 1, -1, -1):
                if not is_aa(ch[i].name):
                    del ch[i]

    # rename AFTER filtering so a receptor named B cannot collide
    tmp = {}
    for ch in st[0]:
        tmp[ch.name] = keep[ch.name]
    for ch in st[0]:
        ch.name = "__" + tmp[ch.name]
    for ch in st[0]:
        ch.name = ch.name[2:]
    order = {"A": 0, "B": 1}
    st[0].sort(key=lambda c: order[c.name]) if hasattr(st[0], "sort") else None

    st.setup_entities()
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    st.write_pdb(str(out))

    n = {}
    mods = []
    for ch in st[0]:
        n[ch.name] = len(ch)
        for r in ch:
            if r.name not in {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS",
                              "ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP",
                              "TYR","VAL"}:
                mods.append((ch.name, r.seqid.num, r.name))
    print(f"wrote {out}")
    print(f"  residues: {n}")
    print(f"  modified residues KEPT: {mods if mods else 'none'}")
    print(f"  non-amino-acid residues seen: {dropped if dropped else 'none'}"
          f"{'  -> DROPPED' if (a.drop_caps and dropped) else ''}")


if __name__ == "__main__":
    main()
