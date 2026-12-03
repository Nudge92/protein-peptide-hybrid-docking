#!/usr/bin/env python3
"""H1/H2 — convert a Boltz-2 complex (mmCIF) into HADDOCK3 inputs, and PROVE the
coordinates did not move.

Boltz-2 writes one mmCIF holding both chains.  HADDOCK3's topoaa takes molecules
as separate files.  Splitting must not change a single coordinate, so every
common atom is compared back to the source and the script fails if any moved.

No restraints are produced.  The hybrid refinement deliberately uses NO
ambiguous restraints, so nothing derived from the reference complex can leak in.
"""
from __future__ import annotations
import argparse, pathlib, sys, tempfile, warnings
import numpy as np
warnings.filterwarnings("ignore")
import gemmi


def load_cif(path):
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    return st


def atom_table(st):
    """{(chain, resseq, resname, atomname, altloc): (x,y,z)}"""
    out = {}
    for model in st:
        for ch in model:
            for res in ch:
                for a in res:
                    k = (ch.name, res.seqid.num, res.name, a.name, a.altloc)
                    out[k] = (a.pos.x, a.pos.y, a.pos.z)
        break
    return out


def write_chain_pdb(cif, want, dst, mutate=None):
    """Read the source mmCIF, keep only chain `want`, optionally corrupt it, write PDB.

    This is the SAME write path the conversion uses, which is what makes it
    usable as a negative control (see `negative_controls`).  `mutate` receives
    the filtered gemmi structure and may change it in place.
    """
    st = load_cif(cif)
    for model in st:
        for ch in list(model):
            if ch.name != want:
                model.remove_chain(ch.name)
    st.remove_empty_chains()
    n = sum(1 for m in st for c in m for r in c for _ in r)
    if n == 0:
        return None, 0
    if mutate is not None:
        mutate(st)
    st.write_pdb(str(dst))
    return dst, n


def compare_to_source(before, written, break_checker="none"):
    """Re-read every written PDB and compare EVERY common atom back to `before`.

    Returns (n_checked, missing_keys, worst_displacement, worst_atom).
    `break_checker` is a TEST HOOK that deliberately disables one half of the
    comparison so the negative controls below can be seen to go red:
      displacement -> the distance test always reports 0.0
      keys         -> atoms whose key is absent from the source are ignored
    """
    worst, worst_atom, n_checked, missing = 0.0, None, 0, []
    for tag, p in written:
        st = gemmi.read_structure(str(p))
        st.setup_entities()
        after = atom_table(st)
        for k, v in after.items():
            if k not in before:
                if break_checker != "keys":
                    missing.append((tag, k))
                continue
            d = 0.0 if break_checker == "displacement" else \
                float(np.linalg.norm(np.array(v) - np.array(before[k])))
            n_checked += 1
            if d > worst:
                worst, worst_atom = d, (tag, k)
    return n_checked, missing, worst, worst_atom


def negative_controls(cif, before, want, tol, break_checker="none"):
    """Prove the coordinate checker is live by making it look at BROKEN output.

    FIXED 2026-12-02 (Phase 1, C4).  The previous control added 0.5 to a tuple
    held in memory and asserted norm((.5,.5,.5)) > 1e-3 -- an arithmetic identity
    that is True whatever the conversion does, and that never touched
    atom_table() key matching, the PDB writer or the reader.  Both controls below
    now go through the real path: corrupt -> write_pdb -> read_structure ->
    atom_table -> compare_to_source.

    NC1 moves one atom by 0.5 A: the displacement test must flag it.
    NC2 renumbers one residue: the key-matching test must report it missing,
        which is the failure mode (wrong key => silently zero atoms compared)
        that the old control could not see.
    """
    results = []
    with tempfile.TemporaryDirectory(prefix="h2_negctrl_") as td:
        td = pathlib.Path(td)

        def shift_first_atom(st):
            a0 = st[0][0][0][0]
            a0.pos = gemmi.Position(a0.pos.x + 0.5, a0.pos.y + 0.5, a0.pos.z + 0.5)

        p1, n1 = write_chain_pdb(cif, want, td / "nc1_displaced.pdb", shift_first_atom)
        n_chk, miss, worst, wa = compare_to_source(before, [("nc1", p1)], break_checker)
        results.append(dict(name="NC1 one atom moved 0.5 A",
                            detected=bool(worst > tol), n_checked=n_chk,
                            detail=f"max displacement {worst:.6f} A at {wa}, "
                                   f"{len(miss)} unmatched keys"))

        def renumber_first_residue(st):
            st[0][0][0].seqid.num = 9000

        p2, n2 = write_chain_pdb(cif, want, td / "nc2_renumbered.pdb",
                                 renumber_first_residue)
        n_chk2, miss2, worst2, wa2 = compare_to_source(before, [("nc2", p2)],
                                                       break_checker)
        results.append(dict(name="NC2 one residue renumbered (key mismatch)",
                            detected=bool(len(miss2) > 0), n_checked=n_chk2,
                            detail=f"{len(miss2)} atoms present in output but absent "
                                   f"from source, max displacement {worst2:.6f} A"))
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cif", required=True, help="Boltz-2 *_model_0.cif")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--receptor-chain", default="A")
    ap.add_argument("--peptide-chain", default="B")
    ap.add_argument("--tol", type=float, default=1e-3, help="max allowed coord shift (A)")
    ap.add_argument("--assert-coords-unchanged", action="store_true", default=True)
    ap.add_argument("--break-checker", choices=("none", "displacement", "keys"),
                    default="none",
                    help="TEST HOOK: disable one half of the coordinate comparison "
                         "so the negative controls can be seen to go red")
    a = ap.parse_args()

    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    src = load_cif(a.cif)
    before = atom_table(src)
    print(f"source {a.cif}")
    print(f"  atoms: {len(before)}   chains: {sorted({k[0] for k in before})}")

    written = {}
    for tag, want in (("receptor", a.receptor_chain), ("peptide", a.peptide_chain)):
        p, n = write_chain_pdb(a.cif, want, out / f"{tag}.pdb")
        if p is None:
            sys.exit(f"FAIL: chain {want} has no atoms in {a.cif}")
        written[tag] = (p, want, n)
        print(f"  wrote {p.name:14s} chain {want}  {n} atoms")

    # ---------------- H2: coordinate preservation ----------------
    print("\nH2 — coordinate preservation check (source mmCIF vs written PDB)")
    n_checked, missing, worst, worst_atom = compare_to_source(
        before, [(tag, v[0]) for tag, v in written.items()], a.break_checker)
    print(f"  common atoms compared: {n_checked}")
    print(f"  atoms present in output but not in source: {len(missing)}")
    print(f"  max displacement: {worst:.6f} A   at {worst_atom}")

    # negative controls: corrupt a WRITTEN file and make the real comparison
    # path (write_pdb -> read_structure -> atom_table -> compare) catch it.
    print("\nH2 negative controls (the checker must go red on broken output)")
    if a.break_checker != "none":
        print(f"  !! --break-checker={a.break_checker}: the comparison is "
              f"deliberately disabled; the controls below MUST fail")
    nc = negative_controls(a.cif, before, a.receptor_chain, a.tol, a.break_checker)
    for r in nc:
        print(f"  [{'DETECTED' if r['detected'] else 'NOT DETECTED'}] {r['name']}"
              f"  ({r['detail']})")
    if not all(r["detected"] for r in nc):
        sys.exit("FAIL: the coordinate checker did not catch deliberately broken "
                 "output -> " + "; ".join(r["name"] for r in nc if not r["detected"]))
    print("  -> checker is live on the real comparison path")

    if a.assert_coords_unchanged:
        if missing:
            sys.exit(f"FAIL: {len(missing)} atoms in output are absent from source")
        if worst > a.tol:
            sys.exit(f"FAIL: coordinates moved by {worst:.6f} A (> {a.tol})")
    print(f"  [PASS] every common atom is within {a.tol} A of the source")

    tot = sum(v[2] for v in written.values())
    print(f"\n  split check: {written['receptor'][2]} + {written['peptide'][2]} = {tot} "
          f"vs source {len(before)}  -> {'PASS' if tot == len(before) else 'MISMATCH'}")
    if tot != len(before):
        sys.exit("FAIL: atoms were lost or duplicated in the split")


if __name__ == "__main__":
    main()
