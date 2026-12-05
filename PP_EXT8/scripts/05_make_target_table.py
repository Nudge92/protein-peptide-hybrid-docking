#!/usr/bin/env python3
"""Phase 2 deliverable - target_manifest.csv + the Boltz-2 input table.

EVERY field is read from the downloaded mmCIF or the downloaded RCSB entry JSON.
No sequence is typed by hand.

Sequence rule (copied from the existing 3-target study, work/targets.tsv):
  Boltz-2 receives the DEPOSITED SEQRES sequence of each chain, not the observed
  one.  Verified against 8KDX: targets.tsv rec_seq is 61 aa = SEQRES, while the
  scored reference has 60 observed residues.

Modified residues are NOT deleted and NOT mutated to the standard residue:
  - a modified AMINO ACID (e.g. SEP) keeps its parent one-letter code in the
    sequence and is declared to Boltz-2 as `modifications: [{position, ccd}]`
  - a non-amino-acid CAP (e.g. ACE) cannot be expressed as a sequence position
    at all; it is dropped and the drop is recorded in the manifest.
"""
from __future__ import annotations
import csv, itertools, json, pathlib, warnings
warnings.filterwarnings("ignore")
import numpy as np, gemmi

RAW = pathlib.Path("/home/nudge/Project/PP_EXT8/data/raw")
OUTD = pathlib.Path("/home/nudge/Project/PP_EXT8/data")
RES = pathlib.Path("/home/nudge/Project/PP_EXT8/results")
STD = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
       "MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}

# target -> (pdb id, receptor auth chain, peptide auth chain)
# The chain choice is the one the structure supports; see 02_interfaces.py output.
PLAN = [
    ("1evh", "1EVH", "A", "B"),
    ("1pq1", "1PQ1", "A", "B"),
    ("1qjb", "1QJB", "A", "Q"),
    ("1d4t", "1D4T", "A", "B"),
]
BOLTZ_CUTOFF = "2023-06-01"


def is_aa(name):
    i = gemmi.find_tabulated_residue(name)
    return i is not None and i.is_amino_acid()


def one_letter(name):
    i = gemmi.find_tabulated_residue(name)
    c = i.one_letter_code if i else "x"
    return c.upper() if c and c.isalpha() else "X"


def entity_of_chain(blk, auth_chain):
    """label_entity_id for an auth chain, from _atom_site."""
    tab = blk.find("_atom_site.", ["auth_asym_id", "label_entity_id"])
    for row in tab:
        if row.str(0) == auth_chain:
            return row.str(1)
    return None


def entity_poly_seq(blk, entity_id):
    """[(label_seq_id, mon_id)] for one entity, in order."""
    out = []
    for row in blk.find("_entity_poly_seq.", ["entity_id", "num", "mon_id"]):
        if row.str(0) == entity_id:
            out.append((int(row.str(1)), row.str(2)))
    return sorted(out)


def entity_desc(blk, entity_id):
    for row in blk.find("_entity.", ["id", "?pdbx_description"]):
        if row.str(0) == entity_id:
            return row.str(1) if row.has(1) else ""
    return ""


def observed(cif, auth_chain):
    st = gemmi.read_structure(str(cif)); st.setup_entities()
    st.remove_alternative_conformations()
    for ch in st[0]:
        if ch.name == auth_chain:
            return [r for r in ch if is_aa(r.name)]
    return []


def iface(cif, rec, pep, cutoff=5.0):
    st = gemmi.read_structure(str(cif)); st.setup_entities()
    st.remove_alternative_conformations()
    ch = {c.name: [r for r in c if is_aa(r.name)] for c in st[0]}
    def xyz(r):
        return np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r
                         if a.element != gemmi.Element("H")])
    ir, ip = [], []
    for r in ch[rec]:
        pr = xyz(r)
        if pr.size == 0: continue
        for s in ch[pep]:
            ps = xyz(s)
            if ps.size == 0: continue
            if np.linalg.norm(pr[:, None] - ps[None], axis=-1).min() <= cutoff:
                ir.append(f"{r.name}{r.seqid.num}"); ip.append(f"{s.name}{s.seqid.num}")
    return sorted(set(ir)), sorted(set(ip))


rows, tgt_rows = [], []
for name, pid, rc, pc in PLAN:
    cif = RAW / f"{pid}.cif"
    blk = gemmi.cif.read(str(cif)).sole_block()
    ent = json.loads((RAW / f"{pid}_entry.json").read_text())

    out = {}
    for tag, auth in (("rec", rc), ("pep", pc)):
        eid = entity_of_chain(blk, auth)
        seqres = entity_poly_seq(blk, eid)
        letters, mods, dropped = [], [], []
        for num, mon in seqres:
            if is_aa(mon):
                letters.append(one_letter(mon))
                if mon not in STD:
                    mods.append((len(letters), mon))   # 1-indexed into the sequence
            else:
                dropped.append((num, mon))
        out[tag] = dict(auth=auth, entity=eid, seq="".join(letters),
                        mods=mods, dropped=dropped,
                        desc=entity_desc(blk, eid), seqres_n=len(seqres),
                        obs=observed(cif, auth))

    ir, ip = iface(cif, rc, pc)
    obs_nums = {t: [r.seqid.num for r in out[t]["obs"]] for t in ("rec", "pep")}
    missing = {}
    for t in ("rec", "pep"):
        n_seqres_aa = len(out[t]["seq"])
        missing[t] = n_seqres_aa - len(out[t]["obs"])
    gaps = {}
    for t in ("rec", "pep"):
        g = [f"{a}->{b}" for a, b in zip(obs_nums[t], obs_nums[t][1:]) if b - a > 1]
        gaps[t] = ";".join(g)

    released = str((ent.get("rcsb_accession_info") or {}).get("initial_release_date"))[:10]
    rows.append(dict(
        target=name, pdb_id=pid,
        protein_name=out["rec"]["desc"], peptide_name=out["pep"]["desc"],
        protein_chain=rc, peptide_chain=pc,
        protein_sequence=out["rec"]["seq"], peptide_sequence=out["pep"]["seq"],
        protein_length=len(out["rec"]["seq"]), peptide_length=len(out["pep"]["seq"]),
        protein_observed=len(out["rec"]["obs"]), peptide_observed=len(out["pep"]["obs"]),
        experimental_method=(ent.get("exptl", [{}])[0].get("method")),
        resolution_A=(ent.get("rcsb_entry_info") or {}).get("resolution_combined", [None])[0],
        release_date=released,
        boltz2_training_cutoff=BOLTZ_CUTOFF,
        released_before_boltz2_cutoff=(released < BOLTZ_CUTOFF),
        missing_residues_protein=missing["rec"], missing_residues_peptide=missing["pep"],
        protein_internal_gaps=gaps["rec"], peptide_internal_gaps=gaps["pep"],
        modified_residues_protein=";".join(f"{p}:{m}" for p, m in out["rec"]["mods"]) or "none",
        modified_residues_peptide=";".join(f"{p}:{m}" for p, m in out["pep"]["mods"]) or "none",
        nonstandard_dropped_protein=";".join(f"{n}:{m}" for n, m in out["rec"]["dropped"]) or "none",
        nonstandard_dropped_peptide=";".join(f"{n}:{m}" for n, m in out["pep"]["dropped"]) or "none",
        deposited_polymer_chains=(ent.get("rcsb_entry_info") or {}).get(
            "deposited_polymer_entity_instance_count"),
        biological_assembly=(ent.get("rcsb_entry_info") or {}).get("assembly_count"),
        interface_residues_protein=len(ir), interface_residues_peptide=len(ip),
        interface_peptide_list=";".join(ip),
        total_residues_for_prediction=len(out["rec"]["seq"]) + len(out["pep"]["seq"]),
    ))
    tgt_rows.append(dict(target=name, pdb_id=pid,
                         rec_chain=rc, pep_chain=pc,
                         rec_seq=out["rec"]["seq"], pep_seq=out["pep"]["seq"],
                         rec_len=len(out["rec"]["seq"]), pep_len=len(out["pep"]["seq"]),
                         rec_mods=";".join(f"{p}:{m}" for p, m in out["rec"]["mods"]),
                         pep_mods=";".join(f"{p}:{m}" for p, m in out["pep"]["mods"])))

RES.mkdir(parents=True, exist_ok=True)
with open(RES / "target_manifest.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
with open(OUTD / "targets_new.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(tgt_rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(tgt_rows)

for r in rows:
    print(f"{r['target']}  {r['pdb_id']}  rec {r['protein_chain']} {r['protein_length']}aa "
          f"(obs {r['protein_observed']}, gaps {r['protein_internal_gaps'] or '-'})  "
          f"pep {r['peptide_chain']} {r['peptide_length']}aa (obs {r['peptide_observed']})")
    print(f"      protein: {r['protein_name']}")
    print(f"      peptide: {r['peptide_name']}  seq {r['peptide_sequence']}  "
          f"mods {r['modified_residues_peptide']}  dropped {r['nonstandard_dropped_peptide']}")
    print(f"      released {r['release_date']}  pre-Boltz2-cutoff={r['released_before_boltz2_cutoff']}  "
          f"res {r['resolution_A']} A  total_for_prediction {r['total_residues_for_prediction']}")
print(f"\nwrote {RES/'target_manifest.csv'} and {OUTD/'targets_new.tsv'}")
