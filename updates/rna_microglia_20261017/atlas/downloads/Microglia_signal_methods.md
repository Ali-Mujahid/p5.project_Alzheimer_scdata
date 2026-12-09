# Microglial RNA and accessibility across the mouse genome

## Cohort and contrasts

WT 21 mo and 5xFAD 3 mo were each compared with WT 3 mo (GSE212606). All available microglial nuclei in the previously admitted manuscript mice contributed within each assay. RNA included 4 WT 3 mo, 3 WT 21 mo and 4 5xFAD mice. The manuscript exclusion of WT_21mo_female_1 applied to RNA. ATAC included 4 mice in each condition. Condition means weight mice equally. The two assays profiled separate nuclei. Chromosome Y means use male mice only.

## TE copies

All 3,651,522 mm10 TE copies in the project annotation were included, independently of clusters, peak overlap, RNA detection and direction of change. RNA is the mouse IRescue assignment to the TE copy per million gene UMIs from the same admitted nuclei. IRescue estimates can be fractional. ATAC is base-integrated per-mouse bigWig signal across the complete copy divided by copy length and by the mouse-specific track normalization mean (bigWig sumData/nBasesCovered). A region with no covered bases on a present contig contributes zero. The primary table contains the TE coordinates, strand, subfamily, family, class, three RNA means, three ATAC means and both contrasts. Overlapping copies can share ATAC coverage.

## Genome-wide signal

The 66 sequences in the project mm10 BAM header were tiled in nonoverlapping 10,000 bp windows including partial terminal windows. RNA signal sums the aligned read bases in each window and divides by window length and the number of retained alignments in millions within that mouse. The source BAMs select microglial barcodes before TE intersection. The calculation drops unmapped, secondary, supplementary, duplicate-flagged and QC-failed records and excludes skipped and deleted CIGAR bases. Primary multimappers are represented at their primary alignment. This track captures alignment coverage including host transcripts. IRescue provides the separate TE-copy quantification. Per-mouse window sums reconcile to retained aligned base totals. Twelve occupied windows per RNA mouse were independently checked with samtools bedcov. Genome-window ATAC integrates the same bigWig tracks and normalization as the copy analysis. Window integrals were checked against exact pyBigWig statistics.

## Interpreting the figure

Axes are log2[(target mean + offset)/(WT 3 mo mean + offset)]. The offsets are 1 for TE-assigned RNA, 0.01 for window RNA, and 0.1 for relative ATAC. They retain one-sided detections. These ratios and sign counts are descriptive. A positive value in either arm defines detection for that assay. The “both assays” category can include an RNA detection in one arm and ATAC in the other. The comparison summary also reports the Spearman correlation of unoffset fold changes among features positive in each arm of both assays. Different offsets, feature definitions or detection filters can affect results. A 10 kb association and a TE-body association address different questions.

The primary scatterplots bin all finite coordinates and encode bin count with symbol size. Axis-aligned series retain their exact zero coordinates. There is no random jitter or point subsampling. Changing the plot limits changes only the display. The complete-precision source tables can be downloaded from the explorer. The genome coverage viewer uses float32 group means. Normalized source TSVs are saved to 8 or 9 significant figures.

## Earlier selections and histone tracks

The explorer also includes the previous C1–C5 results, four RNA states, and 24 native RNA and 12 native ATAC clusters. In native cell-state comparisons the other assay uses whole microglia. The unoffset ATAC cluster scatter uses estimable RNA fits and excludes chrY. Colors in cluster effects use nominal mouse-level RNA P < 0.05. Cluster selection included both assays. The Zhu H3K27me3 and H3K4me3 tracks are adult reference microglia in GSE152020. The marks provide baseline chromatin context. The archived cluster analysis includes the source tables, per-mouse values, adjusted P values and panel-specific eligibility rules.

The two signal-by-condition views use log2(1 + normalized signal) on each axis. They show paired RNA and ATAC means at the same coordinates within each group. RNA and ATAC coverage can also be displayed as aligned chromosome tracks with separate vertical axes. Chart exports carry the selected scaling, visible series, size, colors and markers.
