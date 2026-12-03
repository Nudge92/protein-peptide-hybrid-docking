#!/usr/bin/env python3
"""Collect representative structures and instantiate the PyMOL templates.

Picks, per target:
  reference, the Boltz-2 model used for hybrid, its C1 and C2b outputs,
  and the top-ranked Method A model.
Writes structures/ and concrete .pml files; does not render images.
"""
from __future__ import annotations
import csv, hashlib, importlib.util, pathlib, shutil, subprocess, sys, tempfile
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
H = pathlib.Path("/home/nudge/Project/PP_FINAL/hybrid")
MD = pathlib.Path("/home/nudge/Project/elix/mdm2p53")

# scripts/43 owns the work-directory naming rule.  Import it instead of
# re-deriving the name here: the two must never drift apart again (see the
# provenance check below).  The module name starts with a digit, so it cannot be
# imported with a plain `import` statement.
_spec = importlib.util.spec_from_file_location(
    "hybrid_batch43", pathlib.Path(__file__).resolve().parent / "43_hybrid_batch.py")
_H43 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_H43)
CONVERT = pathlib.Path(__file__).resolve().parent / "40_boltz_to_haddock.py"


def sha256_of(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def capri_dockq(run_dir):
    """DockQ that HADDOCK3's own caprieval wrote for THIS run directory."""
    caps = sorted(pathlib.Path(run_dir).glob("*_caprieval/capri_ss.tsv"))
    if not caps:
        return None
    rows = list(csv.DictReader(open(caps[-1]), delimiter="\t"))
    if not rows:
        return None
    v = rows[0].get("dockq")
    return float(v) if v not in (None, "", "-") else None


def provenance_ok(tag_dir, model_path):
    """Does `tag_dir` really hold the HADDOCK run of `model_path`?

    FIXED 2026-12-02 (Phase 1, C2/C3).  This step used to locate the refined
    structures with `d.name.endswith(mp.stem)`, which cannot tell two seeds
    apart because scripts/43's tag carried no seed.  For 36ou and 8kdx it
    therefore copied the LAST seed's structures while labelling them with the
    DockQ of the seed that was actually picked (36ou 0.844 vs 0.792,
    8kdx 0.692 vs 0.498), and scripts/52 then measured PLIP on the wrong file.

    The check below re-runs the conversion (scripts/40) on `model_path` and
    compares the bytes with the receptor.pdb / peptide.pdb that are sitting in
    `tag_dir`.  A directory that holds another model's inputs fails it.
    """
    tag_dir = pathlib.Path(tag_dir)
    have = [tag_dir / "receptor.pdb", tag_dir / "peptide.pdb"]
    if not all(p.exists() for p in have):
        return False, "work dir has no receptor.pdb/peptide.pdb to compare"
    with tempfile.TemporaryDirectory(prefix="prov_") as td:
        r = subprocess.run([GEM, "-I", str(CONVERT), "--cif", str(model_path),
                            "--out", td], capture_output=True, text=True)
        if r.returncode != 0:
            return False, f"re-conversion failed: {(r.stderr or r.stdout)[-160:]}"
        for p in have:
            if sha256_of(p) != sha256_of(pathlib.Path(td) / p.name):
                return False, f"{p.name} differs from a fresh conversion of the model"
    return True, "receptor.pdb+peptide.pdb byte-match a fresh conversion of the model"
(R / "structures/hybrid").mkdir(parents=True, exist_ok=True)
(R / "structures/three_methods").mkdir(parents=True, exist_ok=True)
(R / "figures").mkdir(parents=True, exist_ok=True)
GEM = "/home/nudge/miniforge3/envs/mdm2p53-core/bin/python"

REFS = {"36ou": H / "work/refs/36ou_reference.pdb",
        "8kdx": H / "work/refs/8kdx_reference.pdb",
        "mdm2p53": MD / "results/work/dev/p1/natives/native_1YCR_AB.pdb"}
METHOD_A = {"36ou": H / "work/methodA_36ou/run_A",
            "8kdx": H / "work/methodA_8kdx/run_A",
            "mdm2p53": MD / "results/work/dev/p2_peptide/haddock/unbound_extended/run"}

def cif2pdb(src, dst):
    r = subprocess.run([GEM, "-c",
        f"import gemmi;s=gemmi.read_structure({str(src)!r});s.setup_entities();"
        f"s.remove_ligands_and_waters();s.write_pdb({str(dst)!r})"],
        capture_output=True, text=True)
    return r.returncode == 0

rows = []
for target in ["mdm2p53", "36ou", "8kdx"]:
    f = R / f"raw_results/44_hybrid_{target}.csv"
    if not f.exists():
        print(f"  skip {target}: {f.name} missing"); continue
    c = pd.read_csv(f); c = c[c.status == "ok"]
    if c.empty:
        continue
    # pick the model whose C2b result is the best of that target (a concrete example)
    c2b = c[c.arm == "C2b"]
    pick = c2b.loc[c2b.dockq.idxmax()]
    mp = pathlib.Path(pick.model_path)
    if not mp.is_absolute():       # paths in the hybrid CSVs are relative to H
        mp = (H / mp).resolve()
    base = f"{target}_{mp.stem}"
    ref_dst = R / f"structures/hybrid/{target}_reference.pdb"
    shutil.copyfile(REFS[target], ref_dst)
    b_dst = R / f"structures/hybrid/{base}_B_boltz2.pdb"
    ok = cif2pdb(mp, b_dst) if mp.suffix == ".cif" else bool(shutil.copyfile(mp, b_dst))
    # ---- locate the refined outputs for EXACTLY this model (seed included) ----
    work_root = H / f"work/hybrid_{target}"
    want_tag = _H43.model_tag(target, mp)
    tag_dir, how = None, ""
    if (work_root / want_tag).is_dir():
        tag_dir, how = work_root / want_tag, "tag"
    else:
        # legacy work dirs were named without the seed; accept one only if the
        # provenance check below confirms it holds THIS model's inputs.
        cands = sorted(d for d in work_root.glob(f"*{mp.stem}") if d.is_dir())
        tag_dir, how = (cands[0], "legacy_glob") if cands else (None, "not_found")
    prov_ok, prov_note = (False, "no work dir found")
    if tag_dir is not None:
        prov_ok, prov_note = provenance_ok(tag_dir, mp)
        if not prov_ok:
            print(f"  !! {target}: work dir {tag_dir.name} does NOT belong to "
                  f"{mp} ({prov_note}); refusing to deploy its structures")
            tag_dir = None
    c1_dst = R / f"structures/hybrid/{base}_C1.pdb"
    c2_dst = R / f"structures/hybrid/{base}_C2b.pdb"
    got, arm_dockq = {}, {}
    if tag_dir:
        import gzip
        for arm, dst in (("C1", c1_dst), ("C2b", c2_dst)):
            hits = sorted((tag_dir / f"run_{arm}").rglob("emref_*.pdb*"))
            if hits:
                data = gzip.decompress(hits[0].read_bytes()) if hits[0].suffix == ".gz" else hits[0].read_bytes()
                dst.write_bytes(data); got[arm] = dst.name
                arm_dockq[arm] = capri_dockq(tag_dir / f"run_{arm}")
    # the label the CSV row carries, and the DockQ of the run the file came from
    label_c1 = c[(c.arm == "C1") & (c.model_path == pick.model_path)]
    label_c1 = float(label_c1.dockq.iloc[0]) if len(label_c1) else None
    rows.append(dict(target=target, model=mp.name, model_path=str(mp),
                     seed=_H43.seed_of(mp), work_dir=tag_dir.name if tag_dir else "",
                     work_dir_found_by=how, provenance_ok=bool(prov_ok),
                     provenance_note=prov_note,
                     reference=ref_dst.name, boltz2=b_dst.name if ok else "",
                     c1=got.get("C1", ""), c2b=got.get("C2b", ""),
                     c1_dockq_label=label_c1, c2b_dockq=float(pick.dockq),
                     c1_dockq_from_file=arm_dockq.get("C1"),
                     c2b_dockq_from_file=arm_dockq.get("C2b"),
                     reference_sha256=sha256_of(ref_dst),
                     boltz2_sha256=sha256_of(b_dst) if ok else "",
                     c1_sha256=sha256_of(c1_dst) if got.get("C1") else "",
                     c2b_sha256=sha256_of(c2_dst) if got.get("C2b") else ""))
    print(f"  {target}: {mp.name} seed={_H43.seed_of(mp)}  dir={tag_dir.name if tag_dir else '-'}"
          f" ({how}, provenance={prov_ok})")
    print(f"      B->{ok}  C1->{bool(got.get('C1'))} dockq {arm_dockq.get('C1')} "
          f"(label {label_c1})  C2b->{bool(got.get('C2b'))} dockq {arm_dockq.get('C2b')} "
          f"(label {float(pick.dockq)})")

    # instantiate the template
    tpl = (R / "pymol_scripts/10_hybrid_before_after.pml").read_text()
    # ORDER MATTERS: "B_FILE" is a substring of "C2B_FILE". Replace the longest
    # tokens first, or C2B_FILE becomes "C2" + the Boltz-2 filename.
    for token, value in (("C2B_FILE", got.get("C2b", b_dst.name)),
                         ("C1_FILE", got.get("C1", b_dst.name)),
                         ("REF_FILE", ref_dst.name),
                         ("B_FILE", b_dst.name),
                         ("TARGET", target)):
        tpl = tpl.replace(token, value)
    s = tpl
    (R / f"pymol_scripts/10_hybrid_before_after_{target}.pml").write_text(s)

df = pd.DataFrame(rows)
df.to_csv(R / "raw_results/50_figure_structures.csv", index=False)
print(f"\nwrote {len(rows)} targets -> raw_results/50_figure_structures.csv")

# ---- GATE (Phase 1, C2): the deployed file and the printed label must agree ----
# The label comes from raw_results/44_hybrid_<target>.csv (the run that was
# picked); *_dockq_from_file is read from the caprieval of the work directory the
# structure was actually copied from.  If they differ, the package would again
# ship a structure that does not match its number.
bad = []
for _, r in df.iterrows():
    for arm, lab, got in (("C1", r.c1_dockq_label, r.c1_dockq_from_file),
                          ("C2b", r.c2b_dockq, r.c2b_dockq_from_file)):
        if not r.provenance_ok:
            bad.append(f"{r.target} {arm}: provenance not confirmed ({r.provenance_note})")
        elif lab is None or got is None or pd.isna(lab) or pd.isna(got):
            bad.append(f"{r.target} {arm}: missing DockQ (label={lab}, file={got})")
        elif abs(float(lab) - float(got)) > 1e-6:
            bad.append(f"{r.target} {arm}: label {lab} != file {got}")
print("\nstructure/label agreement gate")
if bad:
    for b in bad:
        print(f"  [MISMATCH] {b}")
    sys.exit(f"FAIL: {len(bad)} deployed structure(s) do not match their label")
print(f"  [OK] {2 * len(df)} (structure, label) pairs agree to 1e-6")
