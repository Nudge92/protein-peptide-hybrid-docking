# Graph source data

Long-format CSVs for the requested charts.  No plots are drawn here — the deck
author makes them.  Every column traces back to `raw_results/` as noted.

| file | rows | suggested chart | note |
|---|---|---|---|
| `g1_method_comparison.csv` | 316 | grouped box plot (x = method, facet = set) | one row per complex per method per scale; NEVER compare across the `scale` column without saying so |
| `g2_dockq_distribution.csv` | 241 | histogram or strip plot (x = dockq, colour = capri) | CAPRI bands: incorrect <0.23, acceptable 0.23-0.49, medium 0.49-0.80, high >=0.80 |
| `g3_confidence_vs_dockq.csv` | 1308 | scatter (x = confidence_value, y = dockq), facet by metric, colour by set | BETWEEN-complex relationship only; the within-complex question is g6 |
| `g4_confidence_metric_comparison.csv` | 24 | dot plot with error bars (y = metric, x = spearman, error = ci95) | paired test of interface-pLDDT vs ipTM is in 22_iplddt_vs_iptm_paired.csv — the gap is NOT significant |
| `g5_success_rate.csv` | 24 | grouped bar (x = method, y = success_rate, group = band) | n_scored differs between methods — print it on the chart |
| `g6_within_complex_selection.csv` | 24 | slope chart: median_dockq -> top1_dockq -> best_dockq, one line per metric | MDM2-p53 only (the single complex with >1 model). oracle_gap is the headroom a selector could win |
| `g7_hotspot_distances.csv` | 27 | grouped bar (x = structure, y = dist, group = hotspot) with a 2.0 A rule line | distance from the predicted side-chain centroid to the crystal sub-pocket centre |
| `g8_interaction_reproduction.csv` | 9 | bar (x = structure, y = recall) with the 4HFZ crystal-vs-crystal value as a ceiling line | 4HFZ is a SECOND CRYSTAL of the same complex: its recall is the experimental ceiling |
| `g9_scale_agreement.csv` | 75 | scatter (x = inhouse_dockq, y = official_dockq) + Bland-Altman of the difference | limits of agreement are in 21_scale_agreement.csv |

## Rules that must survive into the chart

1. **Never plot the three DockQ scales on one axis without labelling them.**
   They are different metrics (see `21_scale_agreement.csv`).
2. **Print n on every bar.** The number of scored complexes differs by method.
3. **Mark which methods were given the binding site.** `information_given`
   separates blind predictions from site-given ones.
4. **The interface-pLDDT vs ipTM gap is not significant** (paired bootstrap CI
   includes 0 on all three scales). Draw the error bars, not just the points.
5. **g6 is one complex.** Do not present it as a benchmark result.
