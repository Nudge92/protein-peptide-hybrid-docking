#!/usr/bin/env python3
"""Typed interaction analysis (PLIP) on the MDM2-p53 case study + 4 benchmark cases.

For each structure: hydrophobic contacts, hydrogen bonds, salt bridges, pi-stacking,
pi-cation, water bridges.  Then, per interaction type, the reproduction rate against
the crystal: |predicted ∩ crystal| / |crystal|, where an interaction is identified by
(receptor residue number, peptide residue number mapped to CRYSTAL numbering, type).

Peptide residue numbers are mapped to crystal numbering by SEQUENCE ALIGNMENT
(scripts/24 proved this mapping is renumbering-invariant).

This is NOT a general automation system - it runs on a named list of structures.
"""
from __future__ import annotations
import json, pathlib, subprocess, warnings, xml.etree.ElementTree as ET
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import biotite.sequence as seq
import biotite.sequence.align as align

R = pathlib.Path(__file__).resolve().parent.parent
CS = R / "structures/case_study"
PLIP = "/home/nudge/miniforge3/envs/opharm/bin/plip"
WORK = pathlib.Path("/home/nudge/Project/PP_FINAL/work/plip")
WORK.mkdir(parents=True, exist_ok=True)
TYPES = ["hydrophobic_interaction", "hydrogen_bond", "salt_bridge",
         "pi_stack", "pi_cation_interaction", "water_bridge"]
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def _chain_seq(a, ch):
    ca = a[(a.chain_id == ch) & (a.atom_name == "CA")]
    letters = []
    for rn in ca.res_name:
        try:
            letters.append(seq.ProteinSequence.convert_letter_3to1(rn))
        except KeyError:
            letters.append("X")
    return "".join(letters), ca.res_id


def chains_and_seqs(path):
    """-> (pep_chain, pep_seq, pep_ids, rec_chain, rec_seq, rec_ids)

    BOTH chains are returned because BOTH numberings differ between files:
    crystal 1YCR is receptor 25-109 / peptide 17-29, Boltz-2 is 1-109 / 1-15.
    Joining interactions on raw residue numbers silently scores 0 recovery.
    """
    a = pdb.PDBFile.read(str(path)).get_structure(model=1)
    a = a[struc.filter_amino_acids(a) & (a.element != "H")]
    sizes = {}
    for c in sorted(set(a.chain_id)):
        ca = a[(a.chain_id == c) & (a.atom_name == "CA")]
        if ca.array_length():
            sizes[c] = ca.array_length()
    pep = min(sizes, key=sizes.get)
    rec = max(sizes, key=sizes.get)
    ps, pi = _chain_seq(a, pep)
    rs, ri = _chain_seq(a, rec)
    return pep, ps, pi, rec, rs, ri


def pep_chain_and_seq(path):
    pep, ps, pi, _, _, _ = chains_and_seqs(path)
    return pep, ps, pi


def align_map(ref_letters, ref_ids, qry_letters, qry_ids):
    mat = align.SubstitutionMatrix.std_protein_matrix()
    al = align.align_optimal(seq.ProteinSequence(ref_letters.replace("X", "A")),
                             seq.ProteinSequence(qry_letters.replace("X", "A")),
                             mat, gap_penalty=(-10, -1), terminal_penalty=False)[0]
    return {int(qry_ids[k]): int(ref_ids[i]) for i, k in al.trace if i >= 0 and k >= 0}


def run_plip(path: pathlib.Path, pep_chain: str, name: str) -> pathlib.Path | None:
    out = WORK / name
    out.mkdir(parents=True, exist_ok=True)
    cmd = [PLIP, "-f", str(path), "--peptides", pep_chain, "-o", str(out), "-x",
           "--name", name]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    xml = out / f"{name}.xml"
    if not xml.exists():
        log(f"    PLIP produced no XML: {(p.stderr or p.stdout).strip()[-200:]}")
        return None
    return xml


def parse_plip(xml: pathlib.Path, pep2crystal: dict,
               rec2crystal: dict | None = None) -> list[dict]:
    root = ET.parse(xml).getroot()
    out = []
    for site in root.iter("bindingsite"):
        for t in TYPES:
            holder = site.find(f".//{t}s")
            if holder is None:
                continue
            for it in holder:
                def g(tag):
                    e = it.find(tag)
                    return e.text if e is not None else None
                rec_resnr = g("resnr")
                rec_type = g("restype")
                rec_chain = g("reschain")
                pep_resnr = g("resnr_lig")
                pep_type = g("restype_lig")
                if pep_resnr is None:
                    continue
                mapped = pep2crystal.get(int(pep_resnr))
                rec_mapped = (rec2crystal.get(int(rec_resnr))
                              if (rec2crystal is not None and rec_resnr) else
                              (int(rec_resnr) if rec_resnr else None))
                out.append(dict(type=t, rec_resnr=int(rec_resnr) if rec_resnr else None,
                                rec_resnr_crystal=rec_mapped,
                                rec_restype=rec_type, rec_chain=rec_chain,
                                pep_resnr_file=int(pep_resnr), pep_restype=pep_type,
                                pep_resnr_crystal=mapped,
                                dist=float(g("dist")) if g("dist") else
                                     (float(g("dist_h-a")) if g("dist_h-a") else None)))
    return out


# ------------------------------------------------------------------ run them
(cry_ch, cry_seq, cry_ids, cry_rch, cry_rseq, cry_rids) = chains_and_seqs(
    CS / "01_crystal_1YCR.pdb")
log("=" * 78)
log(f"PLIP 3.0.1 typed interactions")
log(f"  crystal peptide  chain {cry_ch}: {cry_seq}  ids {cry_ids[0]}..{cry_ids[-1]}")
log(f"  crystal receptor chain {cry_rch}: {len(cry_rseq)} aa  ids {cry_rids[0]}..{cry_rids[-1]}")
log("  BOTH numberings are mapped to crystal numbering by sequence alignment.")
log("=" * 78)

TARGETS = [("01_crystal_1YCR", CS / "01_crystal_1YCR.pdb"),
           ("02_crystal_4HFZ", CS / "02_crystal_4HFZ_aligned.pdb"),
           ("03_boltz2_best_dockq", CS / "03_boltz2_best_dockq_aligned.pdb"),
           ("04_boltz2_highest_confidence", CS / "04_boltz2_highest_confidence_aligned.pdb"),
           ("05_boltz2_median_dockq", CS / "05_boltz2_median_dockq_aligned.pdb"),
           ("06_haddock3_best_score", CS / "06_haddock3_best_score_aligned.pdb"),
           ("07_haddock3_best_dockq", CS / "07_haddock3_best_dockq_aligned.pdb"),
           ("08_template_baseline", CS / "08_template_baseline_aligned.pdb"),
           ("09_extended_baseline", CS / "09_extended_baseline_aligned.pdb")]

all_rows, failed = [], []
for name, path in TARGETS:
    if not path.exists():
        failed.append(dict(structure=name, reason=f"file missing: {path}"))
        log(f"  {name}: FILE MISSING")
        continue
    ch, s, ids, rch, rs, rids = chains_and_seqs(path)
    m = align_map(cry_seq, cry_ids, s, ids)
    mrec = align_map(cry_rseq, cry_rids, rs, rids)
    xml = run_plip(path, ch, name)
    if xml is None:
        failed.append(dict(structure=name, reason="PLIP produced no XML"))
        continue
    rows = parse_plip(xml, m, mrec)
    for r in rows:
        r["structure"] = name
    all_rows += rows
    cnt = pd.Series([r["type"] for r in rows]).value_counts().to_dict()
    log(f"  {name:32s} chain {ch} n_interactions {len(rows):3d}  {cnt}")

det = pd.DataFrame(all_rows)
det.to_csv(R / "raw_results/25_plip_interactions_detail.csv", index=False)
if failed:
    pd.DataFrame(failed).to_csv(R / "raw_results/25_plip_failures.csv", index=False)

log("")
log("=" * 78)
log("Counts by type")
log("=" * 78)
piv = det.pivot_table(index="structure", columns="type", values="dist", aggfunc="count").fillna(0).astype(int)
piv["TOTAL"] = piv.sum(axis=1)
piv.to_csv(R / "raw_results/25_plip_counts_by_type.csv")
log(piv.to_string())

log("")
log("=" * 78)
log("Reproduction of the crystal's interactions")
log("  key = (receptor residue number, peptide residue in CRYSTAL numbering, type)")
log("=" * 78)


def keyset(df, types=None):
    d = df if types is None else df[df.type.isin(types)]
    d = d.dropna(subset=["pep_resnr_crystal", "rec_resnr_crystal"])
    return {(int(r.rec_resnr_crystal), int(r.pep_resnr_crystal), r.type)
            for r in d.itertuples()}


cry_keys = keyset(det[det.structure == "01_crystal_1YCR"])
rows = []
for name, _ in TARGETS:
    if name not in set(det.structure):
        continue
    k = keyset(det[det.structure == name])
    inter = cry_keys & k
    rec = dict(structure=name, n_crystal=len(cry_keys), n_predicted=len(k),
               n_recovered=len(inter),
               recall=round(len(inter) / len(cry_keys), 3) if cry_keys else None,
               precision=round(len(inter) / len(k), 3) if k else None)
    for t in ["hydrophobic_interaction", "hydrogen_bond", "salt_bridge", "pi_stack"]:
        ck = keyset(det[det.structure == "01_crystal_1YCR"], [t])
        pk = keyset(det[det.structure == name], [t])
        rec[f"{t}_crystal"] = len(ck)
        rec[f"{t}_recovered"] = len(ck & pk)
        rec[f"{t}_recall"] = round(len(ck & pk) / len(ck), 3) if ck else None
    rows.append(rec)
rt = pd.DataFrame(rows)
rt.to_csv(R / "raw_results/25_plip_reproduction.csv", index=False)
log(rt[["structure", "n_crystal", "n_predicted", "n_recovered", "recall", "precision",
        "hydrophobic_interaction_recall", "hydrogen_bond_recall"]].to_string(index=False))

log("")
log("CONTROLS")
pos = rt[rt.structure == "01_crystal_1YCR"]
log(f"  positive control (crystal vs itself) recall = {float(pos.recall.iloc[0]):.3f} "
    f"-> {'PASS' if float(pos.recall.iloc[0]) == 1.0 else 'FAIL'}")
neg = rt[rt.structure == "09_extended_baseline"]
if len(neg):
    v = float(neg.recall.iloc[0])
    log(f"  negative control (extended baseline) recall = {v:.3f} -> "
        f"{'PASS (low, as it must be)' if v < 0.3 else 'FAIL — control too high'}")

log("")
log("=" * 78)
log("Hotspot residues only (crystal p53 19 / 23 / 26)")
log("=" * 78)
hs = det[det.pep_resnr_crystal.isin([19, 23, 26])]
h = hs.pivot_table(index="structure", columns="pep_resnr_crystal", values="dist",
                   aggfunc="count").fillna(0).astype(int)
h.columns = [f"p53_{c}" for c in h.columns]
h.to_csv(R / "raw_results/25_plip_hotspot_counts.csv")
log(h.to_string())
log("")
log("crystal partners of each hotspot (receptor residues):")
for rn in [19, 23, 26]:
    p = sorted({f"{int(r.rec_resnr_crystal)}{r.rec_restype}"
                for r in hs[(hs.structure == '01_crystal_1YCR') &
                            (hs.pep_resnr_crystal == rn)].itertuples()})
    log(f"  p53 {rn}: {' '.join(p)}")

(R / "logs/25_plip_interactions.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote raw_results/25_plip_*.csv and logs/25_plip_interactions.log")
