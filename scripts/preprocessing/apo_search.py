#!/usr/bin/env python3
"""Find candidate APO structures: entries with exactly ONE protein entity for a
given UniProt accession, X-ray, decent resolution.  Read-only RCSB search API."""
import json, sys, urllib.request, time

URL = "https://search.rcsb.org/rcsbsearch/v2/query"


def search(acc, name):
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": acc}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.polymer_entity_count_protein",
            "operator": "equals", "value": 1}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "exptl.method", "operator": "exact_match",
            "value": "X-RAY DIFFRACTION"}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.resolution_combined",
            "operator": "less_or_equal", "value": 2.5}},
    ]}, "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 25},
                            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined",
                                      "direction": "asc"}]}}
    req = urllib.request.Request(URL, data=json.dumps(q).encode(),
                                 headers={"Content-Type": "application/json",
                                          "User-Agent": "structure-benchmark-audit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.load(r)
    except urllib.error.HTTPError as e:
        print(f"{name:22s} ({acc}): HTTP {e.code} — no hits or query refused")
        return []
    ids = [x["identifier"] for x in d.get("result_set", [])]
    print(f"{name:22s} ({acc}): {d.get('total_count', 0)} single-protein-entity X-ray entries "
          f"<=2.5 A   top: {' '.join(ids[:8])}")
    return ids


for acc, name in [("Q00987", "MDM2"), ("P78352", "PSD-95 / DLG4"),
                  ("P06241", "FYN"), ("Q8N8S7", "ENAH / Mena"),
                  ("P07900", "HSP90AA1")]:
    search(acc, name)
    time.sleep(0.5)
