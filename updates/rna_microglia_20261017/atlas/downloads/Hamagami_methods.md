# Mouse microglial TE-containing enhancers

## Main result

The supplied v2 BED files specify 38 full enhancers, 152 enhancer–promoter pairs, 142 unique TSS coordinates and 136 gene symbols. The HTML review agrees with both BED files. The different numbers reflect alternative promoter starts and repeated nominations. The supplied enhancer intervals already use mm10. The original review reports a reciprocal lift from mm39. An ABC score is a relative prediction for a complete regulatory element paired with a promoter. A high score alone cannot establish that the TE bases drive regulation.

| Profile | Scored pairs | ≥0.016 | ≥0.020 | ≥0.025 | ≥0.050 | ≥0.10 | ≥0.025 in distinct bins | Enhancers with ≥1 pair at 0.025 | Zero scores |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| WT 3 mo | 152 | 69 | 57 | 45 | 18 | 5 | 33 | 23 | 34 |
| WT 21 mo | 152 | 68 | 58 | 51 | 22 | 6 | 38 | 25 | 34 |
| 5xFAD | 152 | 70 | 66 | 47 | 17 | 6 | 34 | 24 | 34 |
| 5xFAD with tdNeg | 152 | 85 | 68 | 62 | 21 | 5 | 49 | 26 | 28 |
| 5xFAD with tdPos | 152 | 65 | 61 | 47 | 17 | 2 | 38 | 23 | 27 |

The three main profiles use the same WT histone reference. 43 pairs meet 0.025 in all three. 34 meet it in all five profiles. 25 pairs in distinct contact bins meet 0.025 in all five profiles and every ATAC leave-one-mouse-out analysis, with a recorded contact in both maps. See tables/Distinct_bin_shortlist.tsv. This is a conservative prioritization rule. It is not a significance test. Of 152 scored pairs, 17 have both endpoints in one bin and 48 share the same promoter bin with at least one other nomination for that enhancer.

7 pairs reach 0.10 in at least one primary profile. 4 of these have distinguishable bins. The strongest scores can arise at very short distances. No expression filter or selective threshold adjustment was used.

## Examples

The order throughout is WT 3 months, WT 21 months and 5xFAD 3 months.

- D02.01 (B1_Mur4 to Gnptab) has scores of 0.0749, 0.1287, 0.0539. With tdNeg and tdPos H3K27ac, the 5xFAD scores are 0.0541 and 0.0720. Gnptab is a context nomination. The 25 kb contact cannot identify the functional bases.
- D03.03 (L1M4 to Timp2) has scores of 0.0000, 0.0000, 0.0000. With tdNeg and tdPos H3K27ac, the 5xFAD scores are 0.0168 and 0.0282. WT H3K27ac is zero in this single track. The tdPos result is sensitive to the choice of reference.
- C02.02 (B4 to Pex7) has scores of 0.0984, 0.1272, 0.1113. With tdNeg and tdPos H3K27ac, the 5xFAD scores are 0.0994 and 0.1179. This is a separate-bin comparison. Other elements share the enhancer bin.
- E01.01 (RMER5 to Mgat5) has scores of 0.0420, 0.0566, 0.0482. With tdNeg and tdPos H3K27ac, the 5xFAD scores are 0.0769 and 0.0315.
- E10.01 (L1MB3 to Glul) has scores of 0.0306, 0.0273, 0.0316. With tdNeg and tdPos H3K27ac, the 5xFAD scores are 0.0280 and 0.0303. The Mir8114 TSS is just 3 bp away. This map cannot distinguish those two promoters.

## What was measured

Full enhancers are from 02_full_enhancers_mm10.bed. Region start is inclusive and end exclusive. The thick segment represents the intersection with the TE. Only the full enhancer defines the candidate for scoring. For 03_paired_promoters_mm10.bed the thick segment is the exact one-base TSS. The full 2,001 bp promoter window is used for paired coverage. No target is reassigned to its nearest gene. The TSS share is a separate quantity, the unforced contribution of the regulatory interval containing the TSS in the same denominator. It need not span the display window and is not an independent probability.

Hamagami annotation and coverage serve separate roles. The supplied S3 annotation defines the full enhancer intervals. Per the review, D02 and D03 meet the published DAM rule of positive H3K4me1 log2 fold change at FDR < 0.05 and positive H3K27ac log2 fold change, comparing tdPos with tdNeg. Those labels come from the supplied source table, not a significance test on these individual runs.

The baseline WT tracks are ERR18294735 (H3K27ac) and ERR18294768 (H3K4me1). The corresponding 5xFAD tdNeg tracks are ERR18294723 and ERR18294759. The tdPos tracks are ERR18294729 and ERR18294763. ERR15772525 and ERR15772528 are WGBS and were excluded. No Saeki histone values or peak requirement enter any score. See tables/histone_QC.tsv for accessions, checksums and retained reads. Each CUT&Tag track represents one run or part of a replicate. Duplication before deduplication ranges from 89.66% to 99.09%. DeepTools RPGC coverage uses 100 bp bins and effective size 2,700,000,000.

The WT6, tdNeg and tdPos tracks have positive H3K27ac at 27, 31, 29 of 38 enhancers respectively. Overlapping positive values for both marks occur in 19, 6 and 14 full enhancers and over the selected TE segment in 7, 1 and 6. These are same-coordinate coverage observations at the track resolution. They are neither replicated peak calls nor same-cell co-occupancy. Zero can reflect sampling. H3K4me1 supports annotation, while H3K27ac enters activity.

## Prediction method

The primary model uses mapped-read RPM across the full interval, averaged across four ATAC mice. Use tables/scores_measured.tsv and the separate Hamagami_candidates_measured.zip download to review these scores. All 12 microglial ATAC mice contribute equally within their groups. The coverage plots show per-mouse ATAC divided by genome mean and then averaged. Their windows are centered at the enhancer midpoint and the exact TSS. On the profiles page the 152 nominations are reduced to 142 distinct genomic TSSs. Windows run left to right with genomic position regardless of strand.

The source background is the project Microglia candidateRegions set including accessible intervals and promoters. Unrepresented TSSs are added from the promoter list and supplied BED. Every candidate overlapping a supplied full enhancer is replaced by the one full element. Overlapping non-target candidates are merged to prevent counting the same interval twice. This gives 12,934 candidates across the four chromosomes before pair-specific 5 Mb and validity restrictions.

For each candidate, activity is the square root of ATAC times mean H3K27ac. Profiles WT3, WT21 and FAD hold WT six-month H3K27ac constant. FAD_neg and FAD_pos each swap H3K27ac for every candidate while holding 5xFAD ATAC and the WT contact proxy fixed. These sensitivities do not measure sorted-state ATAC or 5xFAD-specific contacts.

Mouse microglial snm3C data use 8-week contacts for WT 3 mo and as a proxy for 5xFAD, and 18-month contacts for WT 21 mo. The contact maps pool nuclei within each age. The 25 kb pixel links the enhancer midpoint and exact TSS. Both endpoints require valid ICE weights at both ages. The observed contact uses the ICE weights divided by the chromosome mean positive row sum. For a positive same-bin count, the larger adjacent contact replaces the diagonal. A power-law prior fitted to genome-wide 50 kb–5 Mb mean contacts is added, with distance floored at 25 kb. The original observed count, prior, substituted contact and ratios to the fit are retained. The observed-only sensitivity still applies the diagonal rule. A zero raw count can be prior-supported only. Overlapping contact bins cannot resolve specific enhancer or promoter contributions.

ABC is activity times contact divided by the sum of those products for all eligible candidates within 5 Mb of that TSS, including promoters and non-TE competitors. Scores sum to one per TSS and profile. Ranks of zero-activity elements are left blank. This is an adapted ABC analysis using variable full enhancer widths, mixed-age references and lower-resolution contacts. It is not a calibrated implementation of the original cell-line benchmark.

The alternative coverage analysis uses ATAC signal per base relative to the genome mean in the same regions. The interval-length, ATAC-only, observed-only and distance-only scores are sensitivity checks. scores_distance.tsv is an entirely distance-based control. It does not substitute for missing observations. In the leave-one-out check all other inputs and candidate locations stay fixed. Only ATAC is reaveraged and the entire denominator recalculated. These checks do not assess histone or contact replicate variability.

## Thresholds

The ABC documentation reports different thresholds at a particular recall in benchmark data. ATAC plus H3K27ac with K562 Hi-C used 0.025, and with average Hi-C or a power-law model used 0.016. The previous project reference was 0.020. We report all three plus 0.05 and 0.10. None defines statistical significance or a validated cutoff for this mouse model. If calibration is needed, independently perturbation-supported enhancer–gene positives and experimentally tested negatives matched by distance and activity should be split by locus for calibration and held-out evaluation. Assess precision and recall on held-out loci. Other promoters and missing contacts are not reliable negatives.

## References

- [Hamagami et al., State-specific enhancer landscapes govern microglial plasticity](https://www.sciencedirect.com/science/article/pii/S1074761325005254) and [PRJEB101014](https://www.ebi.ac.uk/ena/browser/view/PRJEB101014)
- [Project EasySci data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212606)
- [Microglial snm3C, GSE292803](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292803)
- [ABC detailed methods and threshold table](https://abc-enhancer-gene-prediction.readthedocs.io/en/latest/usage/methods.html)

## Human chr10 and chr11 projected to mm10

See the projection figure in the atlas and human/Mouse_and_human_152_pairs.tsv. The first five ABC columns are the full mouse models. All 152 strict human scores are NA. All human computations are separate from the primary mouse model.

For each of the young, aged and AD pools from [Meng et al.](https://www.nature.com/articles/s41597-023-01948-z), we used both human source chromosomes 10 and 11. These are bulk prefrontal cortex data. Pairing young with WT 3 mo, aged with WT 21 mo and AD with 5xFAD is exploratory. Species, ages, disease and cell composition differ.

We inspected the project's hg38-to-mm10 contact projections, requiring usable weights in all three pools at both ends, the same source chromosome, strand and alignment chain. We also tested the original full intervals against [reciprocal-best chains](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/vsMm10/reciprocalBest/) in both directions using UCSC liftOver with minMatch 0.5. We required return to the original chromosome and strand, overlap of at least 80% of the larger of original and returned lengths and projected-to-original length between 0.5 and 2. Interval midpoints had to agree with the projected bins. The mm10 promoter windows are centered precisely on the supplied 1 bp TSSs. Ungapped aligned bases were counted independently of bin assignment.

Only B05 has aligned enhancer bases on either requested chromosome. Of 1,168 bp, 446 align to hg38 chr10. None of the 146 B1_Mus2 bases align. No full enhancer–promoter pair passes. At 25 kb, only B05.03 through B05.06 have both contact bins on the same chain, all from human chr10. Two distinct pixels cover these four nominations because both Ascc1 promoters and Anapc16 share one. At 100 kb, no pair passes even the bin check. These findings are limited to the requested source chromosomes.

For the four regional estimates, we verified raw projected pixels and ICE weights against the original 25 kb maps. For each human pool we fit a distance prior on the native chromosome at 50 kb–5 Mb. Products use mouse activity and projected human contact plus the prior. We kept candidates within 5 Mb in mouse and within 5 Mb by source bins in human on the same chain with usable weights. Only 115 or 116 of 270 mouse candidates remain. Mouse scores were recomputed over that identical subset for comparison. These conditional estimates use different denominators from the full model. They cannot establish conservation of the TE or support a human TE-specific ABC call. No mouse or distance-only replacement was made where a pair failed mapping.

The regional human-contact scores span 0.00600–0.00965 in the three main profiles. human/bin_only_ABC.tsv also includes the two tdNeg and tdPos sensitivities. human/bin_only_competitors.tsv.gz contains both sets of contributions. human/mapping_audit.tsv, human/aligned_bases.tsv and human/map_qc.tsv cover both endpoints, sequence alignment and input hashes. Every missing value is NA.


## Files in this release

Use tables/Pair_scores.tsv for the five mouse profiles. See tables/Scored_pairs_with_checks.tsv for individual score terms and sensitivity checks, tables/Paired_signal.tsv for the two complete intervals and tables/tracks_100bp.tsv.gz for plotted values. The last file uses genomic windows around the enhancer midpoint and the transcription start. The primary ATAC input is measured over the regulatory interval. The browser tracks show normalized coverage per bin. The 25-pair shortlist is a fixed analysis at 0.025.

Human results are separate. See human/Mouse_and_human_152_pairs.tsv for the full mouse model, strict human mapping status and comparisons restricted to projected regions. Missing values are NA. All coordinates use zero-based genomic positions and half-open intervals. Internal storage paths and correspondence are omitted. Each candidate contribution table is a separate download on the atlas.
