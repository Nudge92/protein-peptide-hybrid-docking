#!/usr/bin/env python3
"""Phase 2 - survey the 5 new PDB entries from the DOWNLOADED FILES ONLY.

Every field printed comes from the local mmCIF or the local RCSB entry JSON.
Nothing is recalled from memory.
"""
import json, pathlib, warnings
warnings.filterwarnings("ignore")
import gemmi

RAW = pathlib.Path("/home/nudge/Project/PP_EXT8/data/raw")
IDS = ["1EG3", "1EVH", "1PQ1", "1QJB", "1D4T"]
AA3 = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
       "MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}


def kind(name):
    info = gemmi.find_tabulated_residue(name)
    if info is None:
        return "unknown"
    if info.is_water():
        return "water"
    if info.is_amino_acid():
        return "aa"
    if info.is_nucleic_acid():
        return "na"
    return "het"


for pid in IDS:
    cif = RAW / f"{pid}.cif"
    doc = gemmi.cif.read(str(cif))
    blk = doc.sole_block()
    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    ent = json.loads((RAW / f"{pid}_entry.json").read_text())
    print("=" * 78)
    print(f"{pid}  models_in_file={len(st)}")
    print("  title:", (blk.find_value("_struct.title") or "").strip('"\''))
    print("  method:", ent.get("exptl", [{}])[0].get("method"))
    print("  resolution:", (ent.get("rcsb_entry_info") or {}).get("resolution_combined"))
    print("  released:", str((ent.get("rcsb_accession_info") or {}).get("initial_release_date"))[:10])
    print("  deposited:", str((ent.get("rcsb_accession_info") or {}).get("deposit_date"))[:10])

    print("  -- _entity_poly (SEQRES, as deposited):")
    for row in blk.find("_entity_poly.", ["entity_id", "?pdbx_strand_id",
                                          "?pdbx_seq_one_letter_code_can",
                                          "?pdbx_seq_one_letter_code"]):
        can = (row.str(2) if row.has(2) else "").replace("\n", "").replace(" ", "")
        raw = (row.str(3) if row.has(3) else "").replace("\n", "").replace(" ", "")
        print(f"    entity {row.str(0)}  strands {row.str(1) if row.has(1) else '?'}  len(can)={len(can)}")
        print(f"      can: {can}")
        if raw and raw != can:
            print(f"      raw: {raw}")

    print("  -- observed chains (model 1):")
    for ch in st[0]:
        aa = [r for r in ch if kind(r.name) == "aa"]
        het = sorted({r.name for r in ch if kind(r.name) == "het"})
        nums = [r.seqid.num for r in aa]
        nonstd = sorted({r.name for r in aa if r.name not in AA3})
        gaps = []
        for a, b in zip(nums, nums[1:]):
            if b - a > 1:
                gaps.append(f"{a}->{b}")
        print(f"    {ch.name:3s} aa={len(aa)} range={min(nums) if nums else '-'}..{max(nums) if nums else '-'}"
              f"  gaps={gaps if gaps else 'none'}  nonstd_aa={nonstd}  het={het}")
        if aa:
            seq = gemmi.one_letter_code([r.name for r in aa])
            print(f"        observed seq: {seq}")

    mod = blk.find("_pdbx_struct_mod_residue.", ["label_comp_id", "?auth_asym_id",
                                                 "?auth_seq_id", "?details"])
    if len(mod):
        print("  -- _pdbx_struct_mod_residue:")
        for row in mod:
            print(f"    {row.str(0)} chain {row.str(1) if row.has(1) else '?'} "
                  f"resi {row.str(2) if row.has(2) else '?'}  "
                  f"{row.str(3) if row.has(3) else ''}")
    else:
        print("  -- _pdbx_struct_mod_residue: (absent)")

    for row in blk.find("_pdbx_struct_assembly.", ["id", "?details", "?oligomeric_count"]):
        print(f"  assembly {row.str(0)}: {row.str(1) if row.has(1) else '?'} "
              f"n={row.str(2) if row.has(2) else '?'}")
    for row in blk.find("_pdbx_struct_assembly_gen.", ["assembly_id", "?asym_id_list"]):
        print(f"    gen {row.str(0)} asyms {row.str(1) if row.has(1) else '?'}")
