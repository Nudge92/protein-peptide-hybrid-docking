#!/usr/bin/env python3
"""Recover the seed of the existing study's surviving hybrid runs.

The pre-2026-12-02 work-directory names carried no seed, so a run directory alone
does not say which of the three seeds produced its input.  But each run directory
still holds the exact input it was given -- `receptor.pdb` and `peptide.pdb`, written
by the mmCIF->PDB converter, which preserves coordinates.  So the input can be
matched back against the 15 Boltz-2 models on disk, atom by atom.

This turns "seed unknown" into a measurement.  Both the best and the second-best
match are reported: if the gap between them were small the identification would be
worthless, so the separation is part of the evidence.

Read-only with respect to PP_FINAL and elix.
"""
from __future__ import annotations
import argparse, csv, importlib.util, pathlib, re, sys

import numpy as np
import gemmi

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
PPF = pathlib.Path("/home/nudge/Project/PP_FINAL/hybrid")
MDM = pathlib.Path("/home/nudge/Project/elix/mdm2p53")

spec = importlib.util.spec_from_file_location("u30", EXT / "scripts/30_unified_dockq.py")
U = importlib.util.module_from_spec(spec); sys.modules["u30"] = U; spec.loader.exec_module(U)

TARGETS = ["mdm2p53", "36ou", "8kdx"]


def heavy_xyz(pairs):
    """Heavy atoms keyed by (role, resid, resname, atomname).

    `pairs` is [(path, role), ...].  The role -- "A" for receptor, "B" for peptide --
    comes from WHICH FILE the atom was read from, not from the chain letter inside it:
    the converter may rename chains, and in these targets the receptor and the peptide
    reuse the same residue numbers (8KDX: receptor 1-61, peptide 1-15), so a key
    without the role silently collides.  That collision is what made the first version
    of this script refuse 8KDX and MDM2-p53 outright.
    """
    out = {}
    for path, role in pairs:
        st = gemmi.read_structure(str(path))
        st.setup_entities()
        for ch in st[0]:
            for r in ch:
                for a in r:
                    if a.element == gemmi.Element("H"):
                        continue
                    k = (role, r.seqid.num, r.name, a.name)
                    if k in out:
                        return None          # genuine duplicate even with the role
                    out[k] = (a.pos.x, a.pos.y, a.pos.z)
    return out


def model_xyz(cif):
    """Same keying for a Boltz-2 model: chain A -> role A, chain B -> role B."""
    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    out = {}
    for ch in st[0]:
        role = "A" if ch.name == "A" else ("B" if ch.name == "B" else None)
        if role is None:
            continue
        for r in ch:
            for a in r:
                if a.element == gemmi.Element("H"):
                    continue
                out[(role, r.seqid.num, r.name, a.name)] = (a.pos.x, a.pos.y, a.pos.z)
    return out or None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(EXT / "results/92_existing_input_provenance.csv"))
    a = ap.parse_args()

    rows = []
    for tgt in TARGETS:
        cand = []
        for m in U.boltz_models(tgt):
            mp = pathlib.Path(m)
            xyz = model_xyz(mp)
            cand.append((U.seed_of(mp), mp.name, xyz, str(mp)))
        print(f"=== {tgt}: {len(cand)} Boltz-2 models to match against")
        base = PPF / f"work/hybrid_{tgt}"
        for wd in sorted(base.glob("*")):
            rec, pep = wd / "receptor.pdb", wd / "peptide.pdb"
            if not (rec.exists() and pep.exists()):
                continue
            q = heavy_xyz([(rec, "A"), (pep, "B")])
            if q is None:
                rows.append(dict(target=tgt, work_tag=wd.name,
                                 verdict="KEY_COLLISION_cannot_identify"))
                continue
            scored = []
            for seed, name, xyz, path in cand:
                if xyz is None:
                    continue
                keys = sorted(set(q) & set(xyz))
                if len(keys) < 20:
                    continue
                P = np.array([q[k] for k in keys]); Q = np.array([xyz[k] for k in keys])
                scored.append((float(np.abs(P - Q).max()), len(keys), seed, name, path))
            if not scored:
                rows.append(dict(target=tgt, work_tag=wd.name, verdict="NO_OVERLAP"))
                continue
            scored.sort()
            best, second = scored[0], (scored[1] if len(scored) > 1 else None)
            rows.append(dict(
                target=tgt, work_tag=wd.name,
                seed_in_directory_name=(U.seed_of(wd.name) or ""),
                identified_seed=best[2], identified_model=best[3],
                max_atom_deviation_A=round(best[0], 6), atoms_compared=best[1],
                second_best_deviation_A=(round(second[0], 6) if second else None),
                separation_factor=(round(second[0] / best[0], 1)
                                   if second and best[0] > 0 else None),
                verdict=("IDENTIFIED" if best[0] < 0.01 else "AMBIGUOUS"),
                name_agrees_with_structure=(
                    None if not U.seed_of(wd.name) else U.seed_of(wd.name) == best[2]),
                identified_model_path=best[4]))
            print(f"   {wd.name[:54]:54s} -> {best[2]} {best[3]}  "
                  f"dev {best[0]:.6f} A (2nd {second[0]:.3f} A)" if second else
                  f"   {wd.name[:54]:54s} -> {best[2]} {best[3]}  dev {best[0]:.6f} A")

    pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    keys = ["target", "work_tag", "seed_in_directory_name", "identified_seed",
            "identified_model", "max_atom_deviation_A", "atoms_compared",
            "second_best_deviation_A", "separation_factor", "verdict",
            "name_agrees_with_structure", "identified_model_path"]
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

    ident = [r for r in rows if r.get("verdict") == "IDENTIFIED"]
    named = [r for r in ident if r.get("name_agrees_with_structure") is not None]
    print(f"\n{len(ident)}/{len(rows)} 작업 디렉터리의 입력 모델을 확정했다")
    print(f"이름에 seed가 적혀 있던 {len(named)}개 중 구조와 일치: "
          f"{sum(1 for r in named if r['name_agrees_with_structure'])} "
          f"(이게 양성 대조다 - 틀리면 이 방법 자체를 못 쓴다)")
    from collections import Counter
    for t in TARGETS:
        c = Counter(r["identified_seed"] for r in ident if r["target"] == t)
        print(f"  {t}: " + ", ".join(f"{k}x{v}" for k, v in sorted(c.items())))
    print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
