#!/usr/bin/env python3
"""Which chain pairs actually touch, and how much.  Heavy atoms, 5 A, model 1."""
import itertools, pathlib, warnings
warnings.filterwarnings("ignore")
import numpy as np, gemmi

RAW = pathlib.Path("/home/nudge/Project/PP_EXT8/data/raw")
AA3 = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
       "MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}

def polymer_chains(st):
    out = {}
    for ch in st[0]:
        res = [r for r in ch
               if (lambda i: i is not None and i.is_amino_acid())(gemmi.find_tabulated_residue(r.name))]
        if res:
            out[ch.name] = res
    return out

def coords(res):
    return np.array([[a.pos.x, a.pos.y, a.pos.z] for r in res for a in r
                     if a.element != gemmi.Element("H")])

for pid in ["1EVH", "1PQ1", "1QJB", "1D4T", "1EG4"]:
    f = RAW / f"{pid}.cif"
    if not f.exists():
        print(f"{pid}: not downloaded"); continue
    st = gemmi.read_structure(str(f)); st.setup_entities()
    # keep only the first altloc-resolved copy
    st.remove_alternative_conformations()
    ch = polymer_chains(st)
    print("=" * 70)
    print(pid, "polymer chains:", {k: len(v) for k, v in ch.items()})
    for a, b in itertools.combinations(ch, 2):
        ca, cb = coords(ch[a]), coords(ch[b])
        d = np.linalg.norm(ca[:, None, :] - cb[None, :, :], axis=-1)
        n_at = int((d <= 5.0).sum())
        if n_at == 0:
            continue
        ra = sorted({ch[a][i].seqid.num for i in
                     {j // cb.shape[0] for j in np.flatnonzero((d <= 5.0).ravel())}} ) if False else None
        # residue-level interface
        ia, ib = set(), set()
        oa = 0
        for r in ch[a]:
            pa = np.array([[x.pos.x, x.pos.y, x.pos.z] for x in r if x.element != gemmi.Element("H")])
            if pa.size == 0: continue
            for s in ch[b]:
                pb = np.array([[x.pos.x, x.pos.y, x.pos.z] for x in s if x.element != gemmi.Element("H")])
                if pb.size == 0: continue
                if np.linalg.norm(pa[:, None] - pb[None], axis=-1).min() <= 5.0:
                    ia.add(f"{r.name}{r.seqid.num}"); ib.add(f"{s.name}{s.seqid.num}")
        print(f"  {a}-{b}: atom pairs<=5A {n_at:5d}   iface res {a}={len(ia)} {b}={len(ib)}")
        if len(ib) <= 20:
            print(f"      {b} iface: {sorted(ib, key=lambda s: int(''.join(c for c in s if c.isdigit() or c=='-')))}")
