#!/usr/bin/env python3
"""Tidy CSVs for the six requested graphs.  No plots are drawn (out of scope).

Each file is long-format and self-describing: one row per data point, with the
columns a plotting tool needs and nothing else.  A companion README names the
suggested chart type and the exact source of every column.
"""
from __future__ import annotations
import csv, pathlib
import numpy as np, pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
G = R / "raw_results/graph_data"
PEP = pathlib.Path("/home/nudge/Project/peptide_pipeline")
G.mkdir(parents=True, exist_ok=True)

dq = pd.read_csv(R / "raw_results/20_dockq_three_scales.csv")
written = []


def put(name, df, chart, note):
    df.to_csv(G / name, index=False)
    written.append(dict(file=name, rows=len(df), suggested_chart=chart, note=note))
    print(f"  {name:42s} {len(df):4d} rows   {chart}")


def capri(x):
    if not np.isfinite(x):
        return "unscored"
    return ("high" if x >= 0.80 else "medium" if x >= 0.49
            else "acceptable" if x >= 0.23 else "incorrect")


print("writing graph source data")

# ---------------------------------------------------------------- 1. method comparison
rows = []
for f, method, info, scale in [
        ("results/03_merged_scores.csv", "Boltz-2 co-folding", "sequence only", "in-house"),
        ("results/03b_docking_D2.csv", "smina docking (blind)", "sequence only", "in-house"),
        ("results/03b_docking_D1.csv", "smina docking (site given)", "binding site GIVEN", "in-house"),
        ("results/03b_docking_D2_postcutoff.csv", "smina docking (blind)", "sequence only", "in-house")]:
    st = "postcutoff" if "postcutoff" in f else "set49"
    for r in csv.DictReader(open(PEP / f)):
        try:
            v = float(r["dockq"])
        except (TypeError, ValueError, KeyError):
            continue
        rows.append(dict(set=st, method=method, information_given=info,
                         scale=scale, pdb_id=r["pdb_id"], dockq=v, capri=capri(v)))
for _, r in dq.iterrows():
    for col, scale in [("official_dockq", "official DockQ 2.1.3"),
                       ("capri_pep_dockq", "official --capri_peptide")]:
        v = pd.to_numeric(pd.Series([r[col]]), errors="coerce").iloc[0]
        if np.isfinite(v):
            rows.append(dict(set=r["set"], method="Boltz-2 co-folding",
                             information_given="sequence only", scale=scale,
                             pdb_id=r.pdb_id, dockq=float(v), capri=capri(v)))
md = pd.DataFrame(rows)
put("g1_method_comparison.csv", md, "grouped box plot (x = method, facet = set)",
    "one row per complex per method per scale; NEVER compare across the `scale` column without saying so")

# ---------------------------------------------------------------- 2. DockQ distribution
put("g2_dockq_distribution.csv",
    md[md.scale.isin(["official DockQ 2.1.3", "in-house"])][
        ["set", "method", "scale", "pdb_id", "dockq", "capri"]],
    "histogram or strip plot (x = dockq, colour = capri)",
    "CAPRI bands: incorrect <0.23, acceptable 0.23-0.49, medium 0.49-0.80, high >=0.80")

# ---------------------------------------------------------------- 3. confidence vs DockQ
conf = pd.read_csv(PEP / "results/08_confidence_scores.csv")
conf = conf[conf.used == 1]
j = conf.merge(dq[["pdb_id", "inhouse_dockq", "official_dockq", "capri_pep_dockq"]],
               on="pdb_id", how="left")
long = []
for _, r in j.iterrows():
    for m, lab in [("iptm", "ipTM"), ("ptm", "pTM"), ("complex_iplddt", "interface pLDDT"),
                   ("complex_plddt", "complex pLDDT"), ("complex_ipde", "interface PDE"),
                   ("confidence_score", "confidence_score")]:
        for col, scale in [("inhouse_dockq", "in-house"),
                           ("official_dockq", "official DockQ 2.1.3"),
                           ("capri_pep_dockq", "official --capri_peptide")]:
            v = pd.to_numeric(pd.Series([r[col]]), errors="coerce").iloc[0]
            if np.isfinite(v) and pd.notna(r[m]):
                long.append(dict(pdb_id=r.pdb_id, set=r["set"], metric=lab,
                                 confidence_value=float(r[m]), scale=scale,
                                 dockq=float(v), capri=capri(v)))
put("g3_confidence_vs_dockq.csv", pd.DataFrame(long),
    "scatter (x = confidence_value, y = dockq), facet by metric, colour by set",
    "BETWEEN-complex relationship only; the within-complex question is g6")

# ---------------------------------------------------------------- 4. confidence metric comparison
put("g4_confidence_metric_comparison.csv",
    pd.read_csv(R / "raw_results/22_confidence_between_complexes.csv"),
    "dot plot with error bars (y = metric, x = spearman, error = ci95)",
    "paired test of interface-pLDDT vs ipTM is in 22_iplddt_vs_iptm_paired.csv — the gap is NOT significant")

# ---------------------------------------------------------------- 5. success rate
rows = []
for (st, method, scale), g in md.groupby(["set", "method", "scale"]):
    n = len(g)
    for thr, lab in [(0.23, "acceptable or better"), (0.49, "medium or better"),
                     (0.80, "high")]:
        rows.append(dict(set=st, method=method, scale=scale, n_scored=n,
                         threshold=thr, band=lab,
                         n_success=int((g.dockq >= thr).sum()),
                         success_rate=round(float((g.dockq >= thr).mean()), 4)))
put("g5_success_rate.csv", pd.DataFrame(rows),
    "grouped bar (x = method, y = success_rate, group = band)",
    "n_scored differs between methods — print it on the chart")

# ---------------------------------------------------------------- 6. within-complex selection
put("g6_within_complex_selection.csv",
    pd.read_csv(R / "raw_results/22_confidence_within_complex.csv"),
    "slope chart: median_dockq -> top1_dockq -> best_dockq, one line per metric",
    "MDM2-p53 only (the single complex with >1 model). oracle_gap is the headroom a selector could win")

# ---------------------------------------------------------------- 7. hotspot analysis
h = pd.read_csv(R / "raw_results/24_hotspot_distances.csv")
put("g7_hotspot_distances.csv",
    h[["structure", "hotspot", "mapped_res_id", "dist_to_crystal_centroid_A",
       "nearest_reference_hotspot", "assignment_correct", "passes_2A"]],
    "grouped bar (x = structure, y = dist, group = hotspot) with a 2.0 A rule line",
    "distance from the predicted side-chain centroid to the crystal sub-pocket centre")
put("g8_interaction_reproduction.csv",
    pd.read_csv(R / "raw_results/25_plip_reproduction.csv"),
    "bar (x = structure, y = recall) with the 4HFZ crystal-vs-crystal value as a ceiling line",
    "4HFZ is a SECOND CRYSTAL of the same complex: its recall is the experimental ceiling")

# ---------------------------------------------------------------- 8. scale agreement
put("g9_scale_agreement.csv",
    dq[dq.status == "ok"][["pdb_id", "set", "pep_len", "inhouse_dockq",
                           "official_dockq", "capri_pep_dockq"]],
    "scatter (x = inhouse_dockq, y = official_dockq) + Bland-Altman of the difference",
    "limits of agreement are in 21_scale_agreement.csv")

idx = pd.DataFrame(written)
idx.to_csv(G / "README_graph_data.csv", index=False)
(G / "README.md").write_text(
    "# Graph source data\n\n"
    "Long-format CSVs for the requested charts.  No plots are drawn here — the deck\n"
    "author makes them.  Every column traces back to `raw_results/` as noted.\n\n"
    "| file | rows | suggested chart | note |\n|---|---|---|---|\n" +
    "\n".join(f"| `{r['file']}` | {r['rows']} | {r['suggested_chart']} | {r['note']} |"
              for r in written) +
    "\n\n## Rules that must survive into the chart\n\n"
    "1. **Never plot the three DockQ scales on one axis without labelling them.**\n"
    "   They are different metrics (see `21_scale_agreement.csv`).\n"
    "2. **Print n on every bar.** The number of scored complexes differs by method.\n"
    "3. **Mark which methods were given the binding site.** `information_given`\n"
    "   separates blind predictions from site-given ones.\n"
    "4. **The interface-pLDDT vs ipTM gap is not significant** (paired bootstrap CI\n"
    "   includes 0 on all three scales). Draw the error bars, not just the points.\n"
    "5. **g6 is one complex.** Do not present it as a benchmark result.\n",
    encoding="utf-8")
print(f"\nwrote {len(written)} files + README to raw_results/graph_data/")


# ---------------------------------------------------------------- 10-12. rigid vs flexible
tr = pd.read_csv(R / "raw_results/30_haddock_tracked_models.csv")
long = []
for _, r in tr.iterrows():
    for stage, pre in [("A1_rigid_body", "rigid"), ("A2_semiflexible", "flex"),
                       ("A3_energy_min", "em")]:
        long.append(dict(condition=r.condition, model_id=r.rigidbody, stage=stage,
                         dockq=r.get(f"{pre}_dockq"), irmsd=r.get(f"{pre}_irmsd"),
                         lrmsd=r.get(f"{pre}_lrmsd"), fnat=r.get(f"{pre}_fnat"),
                         haddock_score=r.get(f"{pre}_score"),
                         vdw=r.get(f"{pre}_vdw"), elec=r.get(f"{pre}_elec"),
                         desolv=r.get(f"{pre}_desolv"), air=r.get(f"{pre}_air")))
put("g10_rigid_vs_flexible_stages.csv", pd.DataFrame(long),
    "slope chart, one line per model_id, x = stage",
    "WARNING: haddock_score uses DIFFERENT weights per stage - see 30_haddock_common_weight_scores.csv")

put("g11_refinement_paired_change.csv",
    tr[["condition", "rigidbody", "flexref", "emref",
        "rigid_dockq", "flex_dockq", "em_dockq",
        "d_dockq_flex", "d_dockq_em", "d_dockq_total",
        "verdict_flex", "verdict_em"]],
    "paired dumbbell plot (before vs after), coloured by verdict",
    "the 20 models per condition collapse into 2 distinct outcomes - say so on the chart")

st = pd.read_csv(R / "raw_results/30_haddock_stage_models.csv")
put("g12_haddock_score_vs_dockq.csv",
    st[["condition", "stage", "model_file", "dockq", "score", "vdw", "elec",
        "desolv", "air", "bsa"]],
    "scatter (x = score, y = dockq), facet by stage and condition",
    "HADDOCK score is lower=better; weights differ per stage so do NOT pool stages on one axis")

idx = pd.DataFrame(written)
idx.to_csv(G / "README_graph_data.csv", index=False)
print(f"\ntotal {len(written)} graph files")
