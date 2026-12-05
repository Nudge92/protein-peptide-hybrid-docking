#!/usr/bin/env python3
"""Phase 5 - score EVERY model of EVERY arm with the SAME official DockQ 2.1.3.

Nothing is predicted or docked here.  Only structures already on disk are read.

Why this script exists: the existing study scored Method B with the official DockQ
package (10 A interface) and Methods A/C with HADDOCK3's own caprieval (5 A
interface).  Those are two different scales, and its own reports say so.  Every
number in this extension's comparison therefore comes from one implementation
with one setting, including a re-scoring of the existing study's structures.

The existing study's structures are READ ONLY.  Nothing under PP_FINAL, elix or
peptide_pipeline is written to.
"""
from __future__ import annotations
import argparse, csv, glob, gzip, json, os, pathlib, re, shutil, subprocess, sys, time

DQ = "/home/nudge/miniforge3/envs/mdm2p53-core/bin/DockQ"
EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
PPF = pathlib.Path("/home/nudge/Project/PP_FINAL/hybrid")
MDM = pathlib.Path("/home/nudge/Project/elix/mdm2p53")
CACHE = EXT / "work" / "dockq_inputs"
SEED_RE = re.compile(r"seed\d+")

# Which accelerator produced each target's Boltz-2 models.  This is not cosmetic:
# the same seed on CPU and GPU gives different structures (bit-identical within one
# accelerator, 0/5 identical across them) and DockQ differs by +0.044 on average in
# GPU's favour over 45 paired models -- see results/14_accelerator_summary.csv and
# docs/02_EXPERIMENTAL_DESIGN.md section 2.4.  1QJB does not fit in this card's 8 GiB
# at any diffusion-sample count, so it is CPU-only and is NOT on the same footing as
# the other six targets.
ACCELERATOR = {
    "mdm2p53": "gpu", "36ou": "gpu", "8kdx": "gpu",
    "1d4t": "gpu", "1evh": "gpu", "1pq1": "gpu",
    "1qjb": "cpu",
}

EXISTING = ["mdm2p53", "36ou", "8kdx"]
NEW = ["1d4t", "1evh", "1pq1", "1qjb"]

REFS = {
    "mdm2p53": MDM / "results/work/dev/p1/natives/native_1YCR_AB.pdb",
    "36ou": PPF / "work/refs/36ou_reference.pdb",
    "8kdx": PPF / "work/refs/8kdx_reference.pdb",
    **{t: EXT / f"work/refs/{t}_reference.pdb" for t in NEW},
}
METHOD_A_RUN = {
    "mdm2p53": MDM / "results/work/dev/p2_peptide/haddock/unbound_extended/run",
    "36ou": PPF / "work/methodA_36ou/run_A",
    "8kdx": PPF / "work/methodA_8kdx/run_A",
    **{t: EXT / f"work/methodA_{t}/run_A" for t in NEW},
}


def seed_of(p):
    hits = [m.group(0) for part in pathlib.Path(p).resolve().parts
            for m in [SEED_RE.search(part)] if m]
    return hits[-1] if hits else ""


def ungz(p: pathlib.Path) -> pathlib.Path:
    """Decompress into the extension's cache; the source is never touched."""
    CACHE.mkdir(parents=True, exist_ok=True)
    key = str(p.resolve()).replace("/", "_").lstrip("_")
    dst = CACHE / key[:-3] if key.endswith(".gz") else CACHE / key
    if not dst.exists():
        with gzip.open(p, "rb") as f, open(dst, "wb") as o:
            shutil.copyfileobj(f, o)
    return dst


def confidence_of(cif: pathlib.Path):
    j = cif.parent / f"confidence_{cif.stem}.json"
    if not j.exists():
        return {}
    d = json.loads(j.read_text())
    return dict(iptm=d.get("iptm"), ptm=d.get("ptm"),
                complex_plddt=d.get("complex_plddt"),
                complex_iplddt=d.get("complex_iplddt"),
                confidence_score=d.get("confidence_score"))


def capri_rows(run_dir: pathlib.Path):
    """(caprieval directory, rows) for the LAST caprieval of a run.

    The `model` column is relative to the caprieval directory ("../6_emref/..."),
    not to the run directory, so the directory has to be returned with the rows.
    """
    caps = sorted(run_dir.glob("*_caprieval/capri_ss.tsv"))
    if not caps:
        return None, []
    return caps[-1].parent, list(csv.DictReader(open(caps[-1]), delimiter="\t"))


def boltz_models(target):
    """Method B structures for one target."""
    if target == "mdm2p53":
        pats = [str(MDM / "results/work/dev/p1/boltz/msa_seed*/**/mdm2_p53_model_*.cif")]
    elif target in ("36ou", "8kdx"):
        pats = [str(PPF / f"work/boltz/{target}_seed*/**/{target}_model_*.cif")]
    else:
        pats = [str(EXT / f"work/boltz/{target}_seed*/**/{target}_model_*.cif")]
    out = []
    for p in pats:
        out += glob.glob(p, recursive=True)
    return sorted(set(out))


def own_score(run_dir):
    """The HADDOCK score this run's own caprieval recorded for its single model."""
    _, rows = capri_rows(run_dir)
    return rows[0].get("score") if rows else None


def hybrid_models(target, arm):
    """C1/C2b refined structures: one emref output per input model."""
    base = (PPF / f"work/hybrid_{target}") if target in EXISTING \
        else (EXT / f"work/hybrid_{target}")
    out = []
    for wd in sorted(base.glob("*")):
        rd = wd / f"run_{arm}"
        if not rd.is_dir():
            continue
        hits = sorted(rd.glob("*_emref/emref_1.pdb*"))
        if hits:
            out.append((wd.name, hits[-1], own_score(rd)))
    return out


def c0_models(target):
    base = EXT / f"work/c0_{target}"
    out = []
    for wd in sorted(base.glob("*")):
        rd = wd / "run_C0"
        hits = sorted(rd.glob("*_emscoring/emscoring_1.pdb*")) if rd.is_dir() else []
        if hits:
            out.append((wd.name, hits[-1], own_score(rd)))
    return out


def build_inventory():
    inv = []
    for target in EXISTING + NEW:
        study = "existing" if target in EXISTING else "new"
        accel = ACCELERATOR[target]
        ref = REFS[target]
        if not ref.exists():
            print(f"  !! reference missing for {target}: {ref}")
            continue
        # ---- Method B
        for m in boltz_models(target):
            mp = pathlib.Path(m)
            inv.append(dict(study=study, target=target, arm="B", seed=seed_of(mp),
                            boltz_accelerator=accel,
                            model=mp.name, model_id=f"{target}|B|{seed_of(mp)}|{mp.stem}",
                            path=str(mp), reference=str(ref), **confidence_of(mp)))
        # ---- Method C1 / C2b
        for arm in ("C1", "C2b"):
            for tag, p, sc in hybrid_models(target, arm):
                inv.append(dict(study=study, target=target, arm=arm,
                                boltz_accelerator=accel,
                                seed=seed_of(tag) or "unknown_prefix_tag",
                                model=p.name, model_id=f"{target}|{arm}|{tag}",
                                work_tag=tag, haddock_score=sc,
                                path=str(p), reference=str(ref)))
        # ---- Method C0 (new study only; the existing study has no C0 arm)
        for tag, p, sc in c0_models(target):
            inv.append(dict(study=study, target=target, arm="C0", seed=seed_of(tag),
                            boltz_accelerator=accel,
                            model=p.name, model_id=f"{target}|C0|{tag}",
                            work_tag=tag, haddock_score=sc,
                            path=str(p), reference=str(ref)))
        # ---- Method A: every final model of the run
        rd = METHOD_A_RUN.get(target)
        if rd and rd.is_dir():
            capdir, rows = capri_rows(rd)
            for r in rows:
                p = (capdir / r["model"]).resolve()
                cands = [p, pathlib.Path(str(p) + ".gz")]
                hit = next((c for c in cands if c.exists()), None)
                if hit is None:
                    continue
                inv.append(dict(study=study, target=target, arm="A", seed="",
                                boltz_accelerator="n/a_no_prediction_step",
                                model=hit.name,
                                model_id=f"{target}|A|rank{r.get('caprieval_rank')}|{hit.name}",
                                path=str(hit), reference=str(ref),
                                haddock_score=r.get("score"),
                                haddock_rank=r.get("caprieval_rank")))
    return inv


def dockq(model, native):
    """Official DockQ with the AB:AB mapping verified, three strategies tried."""
    attempts = []
    for strat, mapping in (("explicit", "AB:AB"), ("native_only", ":AB"), ("auto", None)):
        cmd = [DQ, str(model), str(native), "--short"]
        if mapping:
            cmd += ["--mapping", mapping]
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        except subprocess.TimeoutExpired:
            attempts.append(f"{strat}:timeout"); continue
        if p.returncode != 0:
            tail = [l for l in (p.stderr or p.stdout or "").strip().splitlines() if l.strip()]
            attempts.append(f"{strat}:exit{p.returncode}:{tail[-1][:80] if tail else '?'}")
            continue
        line = next((l for l in p.stdout.splitlines() if l.startswith("DockQ ")), None)
        if line is None:
            attempts.append(f"{strat}:no_dockq_line"); continue
        tok = line.split()
        g = {}
        for k in ("DockQ", "iRMSD", "LRMSD", "fnat", "fnonnat", "F1", "clashes"):
            try:
                g[k] = float(tok[tok.index(k) + 1])
            except (ValueError, IndexError):
                g[k] = None
        used = tok[tok.index("mapping") + 1] if "mapping" in tok else None
        if used is not None and used != "AB:AB":
            attempts.append(f"{strat}:mapping_{used}")
            continue
        return dict(ok=True, mapping_strategy=strat, mapping_used=used,
                    attempts=" | ".join(attempts), **g)
    return dict(ok=False, mapping_strategy="none", attempts=" | ".join(attempts))


def capri_class(x):
    if x is None:
        return None
    return ("high" if x >= 0.80 else "medium" if x >= 0.49
            else "acceptable" if x >= 0.23 else "incorrect")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--inventory-out")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    if os.path.exists(a.out) and not a.force:
        sys.exit(f"REFUSING to overwrite {a.out}")

    inv = build_inventory()
    if a.only:
        inv = [r for r in inv if r["target"] in a.only]
    print(f"inventory: {len(inv)} structures")
    from collections import Counter
    for k, v in sorted(Counter((r["target"], r["arm"]) for r in inv).items()):
        print(f"   {k[0]:9s} {k[1]:4s} {v}")
    if a.inventory_out:
        keys = sorted({k for r in inv for k in r})
        with open(a.inventory_out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(inv)

    rows, t0 = [], time.time()
    for i, r in enumerate(inv, 1):
        p = pathlib.Path(r["path"])
        model = ungz(p) if p.suffix == ".gz" else p
        d = dockq(model, r["reference"])
        rec = dict(r)
        rec.pop("path", None)
        rec["model_path"] = r["path"]
        rec.update(official_dockq=d.get("DockQ"), official_irmsd=d.get("iRMSD"),
                   official_lrmsd=d.get("LRMSD"), official_fnat=d.get("fnat"),
                   official_fnonnat=d.get("fnonnat"), official_clashes=d.get("clashes"),
                   official_capri=capri_class(d.get("DockQ")),
                   mapping_strategy=d.get("mapping_strategy"),
                   mapping_used=d.get("mapping_used"),
                   dockq_ok=d.get("ok"), dockq_attempts=d.get("attempts"))
        rows.append(rec)
        if i % 25 == 0 or i == len(inv):
            print(f"  {i}/{len(inv)}  {time.time()-t0:.0f}s", flush=True)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    nok = sum(1 for r in rows if r["dockq_ok"])
    print(f"\n{nok}/{len(rows)} scored -> {a.out}")
    if nok != len(rows):
        for r in rows:
            if not r["dockq_ok"]:
                print(f"  FAILED {r['model_id']}: {r['dockq_attempts'][:160]}")


if __name__ == "__main__":
    main()
