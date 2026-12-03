#!/usr/bin/env python3
"""Verify candidate PDB entries against RCSB. Read-only public metadata query."""
import json, sys, urllib.request

GQL = "https://data.rcsb.org/graphql"
Q = """query($ids:[String!]!){ entries(entry_ids:$ids){
  rcsb_id
  struct { title }
  rcsb_accession_info { initial_release_date }
  rcsb_entry_info { resolution_combined experimental_method
                    deposited_polymer_entity_instance_count
                    polymer_entity_count_protein nonpolymer_entity_count }
  exptl { method }
  polymer_entities {
    rcsb_id
    entity_poly { rcsb_sample_sequence_length pdbx_seq_one_letter_code_can rcsb_entity_polymer_type }
    rcsb_polymer_entity { pdbx_description }
    rcsb_polymer_entity_container_identifiers { auth_asym_ids }
  }
  nonpolymer_entities { rcsb_nonpolymer_entity { pdbx_description }
                        nonpolymer_comp { chem_comp { id name } } }
}}"""

ids = [x.upper() for x in sys.argv[1:]]
req = urllib.request.Request(GQL, data=json.dumps({"query": Q, "variables": {"ids": ids}}).encode(),
                             headers={"Content-Type": "application/json",
                                      "User-Agent": "structure-benchmark-audit/1.0"})
with urllib.request.urlopen(req, timeout=90) as r:
    d = json.load(r)
if "errors" in d:
    print("GraphQL errors:", d["errors"][:2])
out = []
for e in (d.get("data", {}).get("entries") or []):
    if e is None:
        continue
    ei = e.get("rcsb_entry_info") or {}
    res = (ei.get("resolution_combined") or [None])[0]
    ents = []
    for pe in e.get("polymer_entities") or []:
        ep = pe.get("entity_poly") or {}
        ents.append(dict(
            desc=((pe.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "")[:48],
            length=ep.get("rcsb_sample_sequence_length"),
            type=ep.get("rcsb_entity_polymer_type"),
            chains=",".join((pe.get("rcsb_polymer_entity_container_identifiers") or {}).get("auth_asym_ids") or []),
            seq=(ep.get("pdbx_seq_one_letter_code_can") or "")))
    het = []
    for ne in e.get("nonpolymer_entities") or []:
        cc = ((ne.get("nonpolymer_comp") or {}).get("chem_comp") or {})
        if cc.get("id"):
            het.append(cc["id"])
    out.append(dict(pdb_id=e["rcsb_id"],
                    title=((e.get("struct") or {}).get("title") or "")[:70],
                    method=(e.get("exptl") or [{}])[0].get("method"),
                    resolution=res,
                    released=(e.get("rcsb_accession_info") or {}).get("initial_release_date", "")[:10],
                    n_protein_entities=ei.get("polymer_entity_count_protein"),
                    n_nonpolymer=ei.get("nonpolymer_entity_count"),
                    hetero=",".join(sorted(set(het)))[:40],
                    entities=ents))
print(json.dumps(out, indent=1))
