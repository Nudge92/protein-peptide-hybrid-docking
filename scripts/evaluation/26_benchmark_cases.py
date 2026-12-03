#!/usr/bin/env python3
"""Interaction analysis for 4 representative benchmark cases (2 success, 2 failure).

Named list only - this is deliberately NOT a general automation system (per scope).
Crystal and prediction are converted to PDB, the prediction is superposed on the
crystal receptor, PLIP runs on both, and interactions are compared with BOTH
residue numberings mapped to crystal numbering by sequence alignment.
"""
from __future__ import annotations
import csv, json, pathlib, subprocess, warnings, xml.etree.ElementTree as ET
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

R = pathlib.Path(__file__).resolve().parent.parent
PEP = pathlib.Path("/home/nudge/Project/peptide_pipeline")
OUT = R / "structures/benchmark_cases"
WORK = pathlib.Path("/home/nudge/Project/PP_FINAL/work/bench")
PYMOL_PY = "/home/nudge/miniforge3/envs/cheapcross/bin/python"
GEMMI_PY = "/home/nudge/miniforge3/envs/mdm2p53-core/bin/python"
OUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


CASES = [
    dict(pdb="36ou", kind="success", why="PDZ domain (PSD-95) + CRIPT peptide"),
    dict(pdb="8vjp", kind="success", why="Mcl-1 + stapled BH3 alpha-helix, 15 aa"),
    dict(pdb="7yaa", kind="partial", why="Bcl-xL + cp3 BH3-like peptide — a BH3 case that did NOT work"),
    dict(pdb="24sq", kind="failure", why="HRas + AP6296, 12 aa with 5 non-standard residues"),
    dict(pdb="7z8o", kind="failure", why="Spike S1 + stapled peptide — lowest DockQ in the set"),
]

dq = pd.read_csv(R / "raw_results/20_dockq_three_scales.csv").set_index("pdb_id")
ev = {r["pdb_id"]: r for r in csv.DictReader(
    open(PEP / "data/postcutoff/set_eval.tsv"), delimiter="\t")}


def cif_to_pdb(src, dst):
    r = subprocess.run([GEMMI_PY, "-c",
                        f"import gemmi;s=gemmi.read_structure({str(src)!r});"
                        f"s.setup_entities();s.remove_ligands_and_waters();"
                        f"s.write_pdb({str(dst)!r})"], capture_output=True, text=True)
    return r.returncode == 0, (r.stderr or "")[-200:]


log("=" * 78)
log("Representative benchmark cases — structure preparation")
log("=" * 78)
prepared = []
for c in CASES:
    code = c["pdb"]
    row = dq.loc[code]
    e = ev[code]
    cry_cif = PEP / f"data/postcutoff/structures/{code}.cif"
    pred_cif = pathlib.Path(row.pred_path)
    cry_pdb = OUT / f"{code}_crystal.pdb"
    pred_pdb = OUT / f"{code}_predicted.pdb"
    ok1, e1 = cif_to_pdb(cry_cif, cry_pdb)
    ok2, e2 = cif_to_pdb(pred_cif, pred_pdb)
    if not (ok1 and ok2):
        log(f"  {code}: CONVERSION FAILED  {e1} {e2}")
        continue
    prepared.append(dict(pdb_id=code, kind=c["kind"], why=c["why"],
                         rec_chain=e["rec_chain"], pep_chain=e["pep_chain"],
                         official_dockq=float(row.official_dockq),
                         capri_pep_dockq=float(row.capri_pep_dockq),
                         capri=row.official_capri,
                         pep_len=int(row.pep_len), pep_seq=e["pep_seq"],
                         receptor=e["rec_desc"], partner=e["pep_desc"],
                         crystal=cry_pdb.name, predicted=pred_pdb.name))
    log(f"  {code}: ok  DockQ {float(row.official_dockq):.3f} ({row.official_capri})  "
        f"{c['kind']}  chains {e['rec_chain']}/{e['pep_chain']}")

# superpose predictions onto their crystal receptor
log("")
log("Superposing each prediction onto its crystal receptor (receptor atoms only)")
script = "from pymol import cmd\nimport json\nres={}\n"
for p in prepared:
    script += (
        f"cmd.delete('all')\n"
        f"cmd.load({str(OUT / p['crystal'])!r},'cry')\n"
        f"cmd.load({str(OUT / p['predicted'])!r},'prd')\n"
        f"r=cmd.super('prd and chain A and polymer.protein',"
        f"'cry and chain {p['rec_chain']} and polymer.protein')\n"
        f"cmd.save({str(OUT / (p['pdb_id'] + '_predicted_aligned.pdb'))!r},'prd')\n"
        f"res[{p['pdb_id']!r}]=dict(rmsd=round(r[0],3),n=int(r[1]))\n")
script += "print('ALIGN_JSON '+json.dumps(res))\n"
r = subprocess.run([PYMOL_PY, "-c", script], capture_output=True, text=True)
line = next((l for l in r.stdout.splitlines() if l.startswith("ALIGN_JSON ")), None)
if line is None:
    log("  PyMOL FAILED: " + (r.stderr or r.stdout)[-600:])
    raise SystemExit(2)
al = json.loads(line[len("ALIGN_JSON "):])
for p in prepared:
    p["receptor_super_rmsd"] = al[p["pdb_id"]]["rmsd"]
    p["receptor_super_atoms"] = al[p["pdb_id"]]["n"]
    log(f"  {p['pdb_id']}: receptor superposition RMSD {p['receptor_super_rmsd']} A "
        f"over {p['receptor_super_atoms']} atoms")

idx = pd.DataFrame(prepared)
idx.to_csv(R / "raw_results/26_benchmark_case_index.csv", index=False)

# ------------------------------------------------------------------ PLIP both sides
# re-use script 25's helpers without running its main body
src = (R / "scripts/25_plip_interactions.py").read_text()
head = src.split("# ------------------------------------------------------------------ run them")[0]
ns: dict = {"__file__": str(R / "scripts/25_plip_interactions.py"), "__name__": "p25_helpers"}
exec(compile(head, "p25_helpers", "exec"), ns)
chains_and_seqs = ns["chains_and_seqs"]
align_map = ns["align_map"]
parse_plip = ns["parse_plip"]
TYPES = ns["TYPES"]
PLIP = ns["PLIP"]


def plip(path, pep_chain, name):
    o = WORK / name
    o.mkdir(parents=True, exist_ok=True)
    subprocess.run([PLIP, "-f", str(path), "--peptides", pep_chain, "-o", str(o),
                    "-x", "--name", name], capture_output=True, text=True, timeout=600)
    x = o / f"{name}.xml"
    return x if x.exists() else None


log("")
log("=" * 78)
log("PLIP on crystal and prediction, interactions compared in crystal numbering")
log("=" * 78)
rows, detail = [], []
for p in prepared:
    code = p["pdb_id"]
    cp, cs, ci, crc, crs, cri = chains_and_seqs(OUT / p["crystal"])
    pp, ps, pi, prc, prs, pri = chains_and_seqs(OUT / f"{code}_predicted_aligned.pdb")
    xc = plip(OUT / p["crystal"], p["pep_chain"], f"{code}_cry")
    xp = plip(OUT / f"{code}_predicted_aligned.pdb", pp, f"{code}_prd")
    if xc is None or xp is None:
        log(f"  {code}: PLIP failed (crystal={xc is not None}, pred={xp is not None})")
        rows.append(dict(pdb_id=code, status="plip_failed"))
        continue
    ic = parse_plip(xc, {int(i): int(i) for i in ci}, {int(i): int(i) for i in cri})
    ip = parse_plip(xp, align_map(cs, ci, ps, pi), align_map(crs, cri, prs, pri))
    for r_ in ic:
        r_.update(pdb_id=code, side="crystal")
    for r_ in ip:
        r_.update(pdb_id=code, side="predicted")
    detail += ic + ip

    def ks(rs, types=None):
        return {(r["rec_resnr_crystal"], r["pep_resnr_crystal"], r["type"]) for r in rs
                if r["rec_resnr_crystal"] is not None and r["pep_resnr_crystal"] is not None
                and (types is None or r["type"] in types)}
    kc, kp = ks(ic), ks(ip)
    rows.append(dict(pdb_id=code, kind=p["kind"], official_dockq=p["official_dockq"],
                     capri=p["capri"], status="ok",
                     n_crystal=len(kc), n_predicted=len(kp), n_recovered=len(kc & kp),
                     recall=round(len(kc & kp) / len(kc), 3) if kc else None,
                     precision=round(len(kc & kp) / len(kp), 3) if kp else None,
                     hydrophobic_recall=(
                         round(len(ks(ic, ["hydrophobic_interaction"]) &
                                   ks(ip, ["hydrophobic_interaction"])) /
                               max(len(ks(ic, ["hydrophobic_interaction"])), 1), 3)),
                     hbond_recall=(
                         round(len(ks(ic, ["hydrogen_bond"]) & ks(ip, ["hydrogen_bond"])) /
                               max(len(ks(ic, ["hydrogen_bond"])), 1), 3))))
    log(f"  {code} ({p['kind']:8s} DockQ {p['official_dockq']:.3f}): crystal {len(kc):2d} "
        f"interactions, prediction recovered {len(kc & kp):2d} "
        f"(recall {rows[-1]['recall']}, precision {rows[-1]['precision']})")

pd.DataFrame(detail).to_csv(R / "raw_results/26_benchmark_plip_detail.csv", index=False)
t = pd.DataFrame(rows)
t.to_csv(R / "raw_results/26_benchmark_plip_reproduction.csv", index=False)
log("")
log(t.to_string(index=False))
ok = t[t.status == "ok"]
if len(ok) > 2:
    from scipy.stats import spearmanr
    rho = spearmanr(ok.official_dockq, ok.recall).statistic
    log("")
    log(f"DockQ vs interaction recall across these {len(ok)} cases: Spearman {rho:+.3f}")
    log("  (n is tiny — this is an illustration, not a measurement)")
(R / "logs/26_benchmark_cases.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote raw_results/26_*.csv and logs/26_benchmark_cases.log")
