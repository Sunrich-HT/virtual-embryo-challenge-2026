# Stored parameters

T1 and T2 heart use the original parameter snapshots included here. They contain per-gene statistics
calculated from external mouse atlases. T2 embryo requires the original placement snapshot at the path
below. T3 has no separate parameter snapshot.

| file | used by | what it is | how it was produced |
|---|---|---|---|
| `t1/offsets.npz` | T1, shift | Per-gene platform offsets, three float32 arrays of 32,285 values (`dropseq`, `nuc10x`, `sci3`): log1p(CP10K) of each platform minus 10x whole-cell. The board uses `nuc10x` for the WT610 rows and `dropseq` for the HeartMat rows; `sci3` is unused. | Fitted beforehand on public late-heart references only, all later than E13.5. For each platform, up to 4,000 cells (seed 0) of its E14.5 / E16.5 heart source were compared with up to 4,000 stage-matched 10x whole-cell heart cells. The difference of lineage means was averaged over the CM, ENDO and MES lineages and the matched stages; genes not measured on both sides are 0. Recomputing it needs the full multi-source late-heart atlas. |
| `heart/mosta_rate_M.tsv` | heart, shift | Per-gene developmental rate M for the 500 panel genes, in panel order, as exact float64 values. | M = ln((E14.5 + 1) / (E9.5 + 1)) / ln(14.5 / 9.5), computed on the panel CP10K pseudobulk of the heart bins of the public MOSTA Stereo-seq atlas (Chen et al., Cell 2022). MOSTA is not part of the build data. |
| `embryo/des_OVF_EC.npz` | embryo, head | The placement design: 5,000 positions (`X`, 5,000 × 3, float64) to which the head assigns the drawn cells. SHA-256 `4e3fc322…a57da489`, checked at load. | A geometry-only optimiser moved the positions to raise a weighted mean of shape scores against candidate E7.75 geometries built from the released E7.5 and E8.0 embryos: E7.5 0.1, optimal-transport interpolations at 25/50/75 % 0.2/0.4/0.2, E8.0 0.1. It ran on a GPU under a 48-minute wall-clock budget, so its output depends on timing and cannot be recomputed exactly. |

## Source attribution

- `t1/offsets.npz` contains three vectors of team-computed differences between lineage-averaged
  expression values. The sources are Feulner and Wünnemann et al. ([HeartMat, GSE150817][heartmat]),
  Leonard et al. ([WT610, GSM8394736][wt]), Ren et al. ([GSE230531][ren]), Lu et al. ([GSE205394][lu]),
  Wang et al. ([GSE294340][wang]), Feng et al. ([GSE193346][feng]) and Qiu et al. ([GSE228590][qiu]).
  Qiu et al. contributed to the stored `sci3` vector. T1 uses the `dropseq` and `nuc10x` vectors.
  HeartMat was accessed through [CELLxGENE Discover under CC BY 4.0][czi]. For the other datasets,
  see the linked records and the [GEO data terms][geo].
- `heart/mosta_rate_M.tsv` contains the team's developmental-rate estimates from the public MOSTA
  atlas at E9.5 and E14.5. Credit Chen et al., *Cell* (2022), [doi:10.1016/j.cell.2022.04.003][mosta-paper]
  and [STOmicsDB STDS0000058][mosta-data], in line with the [STOmicsDB Data Sharing Policy][st-policy].

[heartmat]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150817
[wt]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8394736
[ren]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230531
[lu]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205394
[wang]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294340
[feng]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193346
[qiu]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228590
[czi]: https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data
[geo]: https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html
[mosta-paper]: https://doi.org/10.1016/j.cell.2022.04.003
[mosta-data]: https://db.cngb.org/stomics/datasets/STDS0000058/
[st-policy]: https://db.cngb.org/stomics/policy
