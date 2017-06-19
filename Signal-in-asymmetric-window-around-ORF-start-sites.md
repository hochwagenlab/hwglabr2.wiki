You can use the `normalizeToMatrix` function in the [`EnrichedHeatmap`](http://bioconductor.org/packages/devel/bioc/html/EnrichedHeatmap.html) Bioconductor package to collect signal at a specified asymmetric interval around provided positions.

Here is how you would collect wild type signal mapped to "sacCer3" in an asymmetric window of, for example, 0.5 and 1 kb up and downstream of all ORF start sites. You would start by importing the GFF file into a `GRanges` object. This example uses the `import.gff` function from the [`rtracklayer`](http://bioconductor.org/packages/release/bioc/html/rtracklayer.html) Bioconductor package. 

```r
gff_file <- '/Volumes/LabShare/GenomeSequences/s288C_annotation_R64_modified.gff'

gff <- rtracklayer::import.gff(gff_file)
```

You would then drop ORF end positions to keep only ORF start sites. Keep in mind that the gene orientation depends on the DNA strand.

```r
library(GenomicRanges)

gff_starts <- gff
start(gff_starts) <- ifelse(strand(gff) == '+', start(gff), end(gff))
end(gff_starts) <- start(gff_starts)
```

Next load the signal track data, in this case input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly.

```r
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)
```

You can now use the `normalizeToMatrix` function to collect the signal. The extension is defined as a vector fo the up and downstream extensions, 500 and 1000 bp. In this case the window is set to 10, which will average the signal in 10-bp windows. The argument `value_column` takes the name of the meta data column in the signal track `GRanges` object containing the signal values.

```r
signal_at_starts <- EnrichedHeatmap::normalizeToMatrix(signal, gff_starts,
                                                       extend=c(500, 1000), w=10,
                                                       mean_mode="weighted",
                                                       value_column="score")
```

This generates a `matrix` with one row per genomic position (each ORF start) and one column for every 10 coordinates in the 1.5-kb interval around the positions. You can easily compute the average signal and plot the result with the following code.

```r
signal_at_starts_avrg <- colMeans(signal_at_starts, na.rm = T)

plot(x=seq(-49, 100), y=signal_at_starts_avrg,
     xaxt = 'n',
     xlab='Distance to ORF start', ylab='Average signal', type='l')
axis(1, at=seq(-50, 100, by=50), labels = c(-500, 0, 500, 1000))
abline(v=0, lty=3)
```

Be sure to check out function `EnrichedHeatmap` to build heatmaps from the output of `normalizeToMatrix`.