#!/usr/bin/env python3
"""Re-score every EXISTING predicted complex with the official DockQ 2.1.3.

No prediction is run.  Reads only structures already on disk.
Three scales per pair:
  inhouse   - peptide_pipeline/src/scoring.py  (CA atoms, 5 A interface)
  official  - DockQ 2.1.3 default              (backbone, 10 A interface, Fnat 5 A)
  capri_pep - DockQ 2.1.3 --capri_peptide      (backbone,  8 A interface, Fnat 4 A)

Writes raw_results/20_dockq_three_scales.csv and logs/20_official_dockq.log
Every failure is recorded with its reason; nothing is silently dropped.
"""
from __future__ import annotations
import argparse, csv, json, os, subprocess, sys, time
from pathlib import Path

DQ = "/home/nudge/miniforge3/envs/mdm2p53-core/bin/DockQ"
PEP = Path("/home/nudge/Project/peptide_pipeline")
MDM2 = Path("/home/nudge/Project/elix/mdm2p53")
OUT = Path(__file__).resolve().parent.parent
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def _invoke(model: Path, native: Path, mapping: str | None, capri: bool) -> dict:
    """One DockQ subprocess.  Parses --short output including the mapping it used."""
    cmd = [DQ, str(model), str(native), "--short"]
    if mapping is not None:
        cmd += ["--mapping", mapping]
    if capri:
        cmd.append("--capri_peptide")
    t0 = time.time()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        return dict(ok=False, reason="timeout 600s", wall_s=600.0)
    dt = round(time.time() - t0, 2)
    if p.returncode != 0:
        tail = [l for l in (p.stderr or p.stdout or "").strip().splitlines() if l.strip()]
        return dict(ok=False, reason=f"exit {p.returncode}: {tail[-1][:160] if tail else '?'}",
                    wall_s=dt)
    line = next((l for l in p.stdout.splitlines() if l.startswith("DockQ ")), None)
    if line is None:
        return dict(ok=False, reason="no DockQ line in output", wall_s=dt)
    tok = line.split()
    g = {}
    for k in ("DockQ", "iRMSD", "LRMSD", "fnat", "fnonnat", "F1", "clashes"):
        try:
            g[k] = float(tok[tok.index(k) + 1])
        except (ValueError, IndexError):
            g[k] = None
    # trailing form:  ... mapping AB:AM <model> A B -> <native> A M
    used = None
    if "mapping" in tok:
        used = tok[tok.index("mapping") + 1]
    nat_used = tok[-2:] if "->" in tok else None
    return dict(ok=True, wall_s=dt, dockq=g["DockQ"], irmsd=g["iRMSD"], lrmsd=g["LRMSD"],
                fnat=g["fnat"], fnonnat=g["fnonnat"], f1=g["F1"], clashes=g["clashes"],
                mapping_used=used, native_chains_used="".join(nat_used) if nat_used else None)


# DockQ 2.1.3: passing an explicit --mapping raises KeyError/UnboundLocalError on some
# entries whose crystal has extra label_asym chains, even though the auto-search then
# selects the SAME mapping and succeeds.  So we try three invocations in order and
# record which one worked -- and whenever the mapping was not pinned we VERIFY that the
# interface DockQ actually scored is the receptor/peptide pair we intended.
MAPPING_STRATEGIES = ("explicit", "native_only", "auto")


def run_dockq(model: Path, native: Path, want: str, capri: bool) -> dict:
    """want = '<rec><pep>' native chain pair we intend to score."""
    attempts = []
    for strat in MAPPING_STRATEGIES:
        mapping = {"explicit": f"AB:{want}", "native_only": f":{want}",
                   "auto": None}[strat]
        d = _invoke(model, native, mapping, capri)
        attempts.append(f"{strat}={'ok' if d['ok'] else d['reason'][:60]}")
        if not d["ok"]:
            continue
        d["mapping_strategy"] = strat
        d["mapping_attempts"] = " | ".join(attempts)
        # verification: which native chains did it actually use?
        got = d.get("native_chains_used")
        if strat == "explicit":
            d["mapping_verified"] = "pinned"
        elif got and set(got) == set(want):
            d["mapping_verified"] = f"auto_selected_matches_expected({got})"
        else:
            d["ok"] = False
            d["reason"] = (f"mapping not verified: expected native chains {want}, "
                           f"DockQ scored {got}")
            d["mapping_verified"] = "MISMATCH"
            continue
        return d
    return dict(ok=False, reason="all 3 mapping strategies failed",
                mapping_attempts=" | ".join(attempts), wall_s=0.0,
                mapping_strategy="none", mapping_verified="n/a")


def capri(x):
    if x is None:
        return None
    return ("high" if x >= 0.80 else "medium" if x >= 0.49
            else "acceptable" if x >= 0.23 else "incorrect")


def find_pred(stage_dir: Path, code: str) -> Path | None:
    """Predicted model_0.cif for a code: plain run first, then MSA-truncated run."""
    for pat in (f"o_{code}/**/{code}_model_0.cif",
                f"ot_{code}/**/{code}_t_model_0.cif"):
        hits = sorted(stage_dir.glob(pat))
        if hits:
            return hits[0]
    hits = sorted(stage_dir.glob(f"**/{code}_model_0.cif")) or \
           sorted(stage_dir.glob(f"**/{code}_t_model_0.cif"))
    return hits[0] if hits else None


def collect_peptide_pipeline() -> list[dict]:
    """81 complexes: crystal + predicted already on disk."""
    jobs = []
    # set49
    ch = {r["pdb_id"]: r for r in csv.DictReader(
        open(PEP / "data/set49/chains.tsv"), delimiter="\t")}
    sc = {r["pdb_id"]: r for r in csv.DictReader(open(PEP / "results/03_merged_scores.csv"))}
    for code, r in ch.items():
        jobs.append(dict(source="peptide_pipeline", set="set49", pdb_id=code,
                         rec_chain=r["rec_chain"], pep_chain=r["pep_chain"],
                         native=PEP / f"data/set49/structures/{code}.cif",
                         pred_root=PEP / "runs",
                         inhouse_dockq=sc.get(code, {}).get("dockq"),
                         inhouse_lrmsd=sc.get(code, {}).get("lrmsd"),
                         inhouse_irmsd=sc.get(code, {}).get("irmsd"),
                         inhouse_fnat=sc.get(code, {}).get("fnat"),
                         protocol=sc.get(code, {}).get("protocol"),
                         pep_len=r["pep_len_core"], rec_len=r["rec_len"]))
    # post-cutoff
    pc = {r["pdb_id"]: r for r in csv.DictReader(
        open(PEP / "results/07_postcutoff_scores.csv"))}
    for code, r in pc.items():
        jobs.append(dict(source="peptide_pipeline", set="postcutoff", pdb_id=code,
                         rec_chain=r["rec_chain"] if "rec_chain" in r else None,
                         pep_chain=r["pep_chain"] if "pep_chain" in r else None,
                         native=PEP / f"data/postcutoff/structures/{code}.cif",
                         pred_root=PEP / "runs",
                         inhouse_dockq=r.get("dockq"), inhouse_lrmsd=r.get("lrmsd"),
                         inhouse_irmsd=r.get("irmsd"), inhouse_fnat=r.get("fnat"),
                         protocol=r.get("protocol"),
                         pep_len=r.get("pep_len"), rec_len=r.get("rec_len")))
    # post-cutoff chains come from set_eval.tsv
    ev = {r["pdb_id"]: r for r in csv.DictReader(
        open(PEP / "data/postcutoff/set_eval.tsv"), delimiter="\t")}
    for j in jobs:
        if j["set"] == "postcutoff":
            e = ev[j["pdb_id"]]
            j["rec_chain"], j["pep_chain"] = e["rec_chain"], e["pep_chain"]
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(OUT / "raw_results/20_dockq_three_scales.csv"))
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    if Path(a.out).exists():
        sys.exit(f"REFUSING to overwrite {a.out} — move it aside first.")

    log("=" * 78)
    log("Official DockQ 2.1.3 re-evaluation of EXISTING predicted structures")
    log(f"DockQ binary: {DQ}")
    log(f"started {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log("=" * 78)

    jobs = collect_peptide_pipeline()
    if a.limit:
        jobs = jobs[:a.limit]
    log(f"peptide_pipeline jobs: {len(jobs)}")

    rows, n_ok, n_fail = [], 0, 0
    for i, j in enumerate(jobs, 1):
        code = j["pdb_id"]
        pred = find_pred(j["pred_root"], code)
        rec = dict({k: v for k, v in j.items() if k not in ("native", "pred_root")},
                   native_path=str(j["native"]), pred_path=str(pred) if pred else "")
        if pred is None:
            rec.update(status="no_prediction_on_disk",
                       note="Boltz-2 produced no model_0.cif (recorded failure)")
            n_fail += 1
            rows.append(rec)
            log(f"  [{i:3}/{len(jobs)}] {code:5s} NO PREDICTION FILE")
            continue
        if not j["native"].exists():
            rec.update(status="no_native_on_disk", note="crystal mmCIF missing")
            n_fail += 1
            rows.append(rec)
            log(f"  [{i:3}/{len(jobs)}] {code:5s} NO NATIVE FILE")
            continue
        want = f"{j['rec_chain']}{j['pep_chain']}"
        rec["mapping"] = f"AB:{want}"
        d_off = run_dockq(pred, j["native"], want, capri=False)
        d_cap = run_dockq(pred, j["native"], want, capri=True)
        rec["mapping_strategy"] = d_off.get("mapping_strategy")
        rec["mapping_verified"] = d_off.get("mapping_verified")
        rec["mapping_attempts"] = d_off.get("mapping_attempts")
        for tag, d in (("official", d_off), ("capri_pep", d_cap)):
            if d["ok"]:
                rec[f"{tag}_dockq"] = d["dockq"]
                rec[f"{tag}_irmsd"] = d["irmsd"]
                rec[f"{tag}_lrmsd"] = d["lrmsd"]
                rec[f"{tag}_fnat"] = d["fnat"]
                rec[f"{tag}_fnonnat"] = d["fnonnat"]
                rec[f"{tag}_clashes"] = d["clashes"]
                rec[f"{tag}_capri"] = capri(d["dockq"])
            else:
                rec[f"{tag}_dockq"] = None
                rec[f"{tag}_fail_reason"] = d["reason"]
        rec["wall_s"] = round(d_off.get("wall_s", 0) + d_cap.get("wall_s", 0), 2)
        rec["status"] = ("ok" if d_off["ok"] and d_cap["ok"]
                         else "official_failed" if not d_off["ok"]
                         else "capri_failed")
        if rec["status"] == "ok":
            n_ok += 1
            ih = rec.get("inhouse_dockq")
            ihv = float(ih) if ih not in (None, "", "nan") else float("nan")
            log(f"  [{i:3}/{len(jobs)}] {code:5s} inhouse {ihv:6.3f} | "
                f"official {d_off['dockq']:6.3f} | capri_pep {d_cap['dockq']:6.3f} | "
                f"d={d_off['dockq']-ihv:+.3f}")
        else:
            n_fail += 1
            log(f"  [{i:3}/{len(jobs)}] {code:5s} {rec['status']}: "
                f"{rec.get('official_fail_reason') or rec.get('capri_pep_fail_reason')}")
        rows.append(rec)

    cols = ["source", "set", "pdb_id", "rec_chain", "pep_chain", "rec_len", "pep_len",
            "protocol", "mapping", "mapping_strategy", "mapping_verified",
            "mapping_attempts", "status",
            "inhouse_dockq", "inhouse_irmsd", "inhouse_lrmsd", "inhouse_fnat",
            "official_dockq", "official_irmsd", "official_lrmsd", "official_fnat",
            "official_fnonnat", "official_clashes", "official_capri",
            "capri_pep_dockq", "capri_pep_irmsd", "capri_pep_lrmsd", "capri_pep_fnat",
            "capri_pep_fnonnat", "capri_pep_clashes", "capri_pep_capri",
            "official_fail_reason", "capri_pep_fail_reason", "wall_s", "note",
            "native_path", "pred_path"]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    log("")
    log(f"scored ok: {n_ok} / {len(jobs)}   failures: {n_fail}")
    log(f"wrote {a.out}")
    (OUT / "logs/20_official_dockq.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
