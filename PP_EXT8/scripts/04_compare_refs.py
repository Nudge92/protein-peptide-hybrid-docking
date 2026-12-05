#!/usr/bin/env python3
"""POSITIVE CONTROL: does the new reference builder reproduce the references the
existing study actually scored against?  Compare atom by atom."""
import pathlib, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, gemmi

OLD = pathlib.Path("/home/nudge/Project/PP_FINAL/hybrid/work/refs")
NEW = pathlib.Path("/home/nudge/Project/PP_EXT8/work/control_refs")

def table(p):
    st = gemmi.read_structure(str(p)); st.setup_entities()
    return {(c.name, r.seqid.num, r.name, a.name, a.altloc): (a.pos.x, a.pos.y, a.pos.z)
            for c in st[0] for r in c for a in r}

bad = 0
for tgt in ("8kdx", "36ou"):
    o, n = table(OLD / f"{tgt}_reference.pdb"), table(NEW / f"{tgt}_reference.pdb")
    only_o, only_n = set(o) - set(n), set(n) - set(o)
    common = set(o) & set(n)
    d = [np.linalg.norm(np.array(o[k]) - np.array(n[k])) for k in common]
    worst = max(d) if d else float("nan")
    ok = not only_o and not only_n and worst <= 1e-3
    bad += 0 if ok else 1
    print(f"{tgt}: old {len(o)} atoms, new {len(n)} atoms, common {len(common)}")
    print(f"   only in old: {len(only_o)}   only in new: {len(only_n)}   "
          f"max displacement {worst:.6f} A   -> {'MATCH' if ok else 'DIFFERS'}")
    if only_o:
        print("   e.g. only-old:", sorted(only_o)[:5])
    if only_n:
        print("   e.g. only-new:", sorted(only_n)[:5])

# NEGATIVE CONTROL: the comparison must flag a file that really is different
d = [np.linalg.norm(np.array(a) - np.array(b)) for a, b in
     zip(list(table(OLD / "8kdx_reference.pdb").values())[:50],
         list(table(OLD / "36ou_reference.pdb").values())[:50])]
print(f"\nnegative control (8kdx vs 36ou coords): max displacement {max(d):.3f} A "
      f"-> {'DETECTED as different' if max(d) > 1e-3 else 'NOT DETECTED (checker is dead)'}")
sys.exit(1 if bad else 0)
