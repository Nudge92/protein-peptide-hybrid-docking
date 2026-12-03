#!/usr/bin/env python3
"""Typed interactions (PLIP) for the three targets: crystal vs Boltz-2 vs hybrid.

Named list only - not a general automation system. BOTH chain numberings are
mapped to crystal numbering by SEQUENCE ALIGNMENT; joining on raw residue
numbers silently scores zero recovery (a bug this project hit before).
"""
from __future__ import annotations
import hashlib, pathlib, subprocess, warnings, xml.etree.ElementTree as ET
import pandas as pd
warnings.filterwarnings("ignore")
import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import biotite.sequence as seq
import biotite.sequence.align as align

R = pathlib.Path(__file__).resolve().parent.parent
S = R / "structures/hybrid"
PLIP = "/home/nudge/miniforge3/envs/opharm/bin/plip"
WORK = pathlib.Path("/home/nudge/Project/PP_FINAL/work/plip3")
WORK.mkdir(parents=True, exist_ok=True)
TYPES = ["hydrophobic_interaction", "hydrogen_bond", "salt_bridge", "pi_stack",
         "pi_cation_interaction", "water_bridge"]
LOG = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def sha256_of(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def chains(path):
    a = pdb.PDBFile.read(str(path)).get_structure(model=1)
    a = a[struc.filter_amino_acids(a) & (a.element != "H")]
    sz = {}
    for c in sorted(set(a.chain_id)):
        n = (a[(a.chain_id == c) & (a.atom_name == "CA")]).array_length()
        if n:
            sz[c] = n
    pep, rec = min(sz, key=sz.get), max(sz, key=sz.get)

    def cs(ch):
        ca = a[(a.chain_id == ch) & (a.atom_name == "CA")]
        L = []
        for rn in ca.res_name:
            try:
                L.append(seq.ProteinSequence.convert_letter_3to1(rn))
            except KeyError:
                L.append("X")
        return "".join(L), ca.res_id
    ps, pi = cs(pep)
    rs, ri = cs(rec)
    return pep, ps, pi, rec, rs, ri


def amap(rl, ri_, ql, qi):
    m = align.SubstitutionMatrix.std_protein_matrix()
    al = align.align_optimal(seq.ProteinSequence(rl.replace("X", "A")),
                             seq.ProteinSequence(ql.replace("X", "A")),
                             m, gap_penalty=(-10, -1), terminal_penalty=False)[0]
    return {int(qi[k]): int(ri_[i]) for i, k in al.trace if i >= 0 and k >= 0}


def run_plip(path, ch, name):
    o = WORK / name
    o.mkdir(parents=True, exist_ok=True)
    subprocess.run([PLIP, "-f", str(path), "--peptides", ch, "-o", str(o), "-x",
                    "--name", name], capture_output=True, text=True, timeout=600)
    x = o / f"{name}.xml"
    return x if x.exists() else None


def parse(xml, pmap, rmap):
    out = []
    for site in ET.parse(xml).getroot().iter("bindingsite"):
        for t in TYPES:
            h = site.find(f".//{t}s")
            if h is None:
                continue
            for it in h:
                def g(tag):
                    e = it.find(tag)
                    return e.text if e is not None else None
                rr, pr = g("resnr"), g("resnr_lig")
                if pr is None or rr is None:
                    continue
                out.append(dict(type=t, rec=rmap.get(int(rr)), pep=pmap.get(int(pr))))
    return out


idx = pd.read_csv(R / "raw_results/50_figure_structures.csv")
rows, detail = [], []
for _, r in idx.iterrows():
    t = r.target
    ref = S / r.reference
    cp, cs_, ci, crc, crs, cri = chains(ref)
    xc = run_plip(ref, cp, f"{t}_cry")
    if xc is None:
        log(f"  {t}: PLIP failed on the reference")
        continue
    ic = parse(xc, {int(i): int(i) for i in ci}, {int(i): int(i) for i in cri})
    kc = {(x["rec"], x["pep"], x["type"]) for x in ic if x["rec"] and x["pep"]}
    for x in ic:
        detail.append(dict(target=t, side="crystal", **x))
    rows.append(dict(target=t, arm="reference", status="ok", structure_file=str(r.reference),
                     structure_sha256=sha256_of(ref), n_crystal=len(kc)))
    log(f"  {t:8s} reference  sha {sha256_of(ref)[:12]}  interactions {len(kc)}")
    for arm, fname in (("B_boltz2", r.boltz2), ("C1", r.c1), ("C2b", r.c2b)):
        p = S / str(fname)
        if not isinstance(fname, str) or not fname or not p.exists():
            continue
        pc2, ps, pi, prc, prs, pri = chains(p)
        xp = run_plip(p, pc2, f"{t}_{arm}")
        if xp is None:
            rows.append(dict(target=t, arm=arm, status="plip_failed",
                             structure_file=str(fname), structure_sha256=sha256_of(p)))
            continue
        ip = parse(xp, amap(cs_, ci, ps, pi), amap(crs, cri, prs, pri))
        kp = {(x["rec"], x["pep"], x["type"]) for x in ip if x["rec"] and x["pep"]}
        # structure_sha256 로 raw_results/50_figure_structures.csv (= Phase 1 C2 표) 와
        # 같은 파일을 봤음을 증명한다.  수정 전에는 이 열이 없었고, 실제로 8kdx/36ou 는
        # 라벨과 다른 시드의 구조에 PLIP 을 돌렸다.
        rows.append(dict(target=t, arm=arm, status="ok",
                         structure_file=str(fname), structure_sha256=sha256_of(p),
                         n_crystal=len(kc),
                         n_pred=len(kp), n_recovered=len(kc & kp),
                         recall=round(len(kc & kp) / len(kc), 3) if kc else None,
                         precision=round(len(kc & kp) / len(kp), 3) if kp else None))
        for x in ip:
            detail.append(dict(target=t, side=arm, **x))
        log(f"  {t:8s} {arm:9s} crystal {len(kc):2d}  predicted {len(kp):2d}  "
            f"recovered {len(kc & kp):2d}  recall {rows[-1]['recall']}")

RES = pd.DataFrame(rows)
# ---- GATE (Phase 1, C3): PLIP 이 읽은 파일 == 50_figure_structures.csv 가 지정한 파일
bad = []
for _, r in idx.iterrows():
    for arm, col in (("B_boltz2", "boltz2_sha256"), ("C1", "c1_sha256"), ("C2b", "c2b_sha256")):
        if col not in idx.columns:
            bad.append(f"{r.target}: 50_figure_structures.csv has no {col} column")
            continue
        g = RES[(RES.target == r.target) & (RES.arm == arm)]
        if g.empty:
            continue
        if str(g.structure_sha256.iloc[0]) != str(r[col]):
            bad.append(f"{r.target} {arm}: PLIP read {g.structure_sha256.iloc[0][:12]} "
                       f"but the index names {str(r[col])[:12]}")
log("")
log("PLIP input sha256 vs raw_results/50_figure_structures.csv")
if bad:
    for b in bad:
        log(f"  [MISMATCH] {b}")
else:
    log("  [OK] every PLIP input is the file the index names")
RES.to_csv(R / "raw_results/52_interaction_recovery.csv", index=False)
pd.DataFrame(detail).to_csv(R / "raw_results/52_interaction_detail.csv", index=False)
(R / "logs/52_interactions.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote raw_results/52_*.csv")
