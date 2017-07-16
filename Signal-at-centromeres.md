You can use the `normalizeToMatrix` function in the [`EnrichedHeatmap`](http://bioconductor.org/packages/devel/bioc/html/EnrichedHeatmap.html) Bioconductor package to collect signal at a specified interval around provided positions.

Here is how you would collect wild type signal mapped to "sacCer3" at 10 kb intervals centered on the 16 yeast centromeres. You would start by preparing a `Granges` object containing the centromere midpoints. `hwglabr2` includes a convenience function to access centromere coordinates (as well as chromosome lengths).

```r
# Get centromeres
centromeres <- hwglabr2::get_chr_coordinates(genome='sacCer3', as_df=FALSE)

# Replace start and end centromere positions by midpoint
library(GenomicRanges)

midpoint <- floor(width(centromeres) / 2)
start(centromeres) <- start(centromeres) + midpoint
end(centromeres) <- start(centromeres)
```
Load the signal track data, in this case input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly.

```r
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)
```

You can now use the `normalizeToMatrix` function to collect the signal. The extension is defined as 5000 bp on either side of the centromere midpoint and the window is set to 1 bp, to keep every position in the output. The argument `value_column` takes the name of the meta data column in the signal track `GRanges` object containing the signal values.

```r
signal_at_cens <- EnrichedHeatmap::normalizeToMatrix(signal, centromeres,
                                                     extend=5000, w=1,
                                                     mean_mode="weighted",
                                                     value_column="score")
```

This generates a `matrix` with one row per genomic position (each of the 16 centromeres) and one column per coordinate in the 10 kb interval around the positions. You can easily compute the average signal and plot the result with the following code.

```r
signal_at_cens_avrg <- colMeans(signal_at_cens, na.rm = T)

plot(x=seq(-4999, 5000), y=signal_at_cens_avrg,
     xlab='Distance to centromere midpoint',
     ylab='Average signal', type='l')
```
[[https://github.com/hochwagenlab/hwglabr2/blob/master/wiki_images/Red1_signal_at_centromeres.png|alt=signal_at_cens_plot]]

Be sure to check out function `EnrichedHeatmap` to build heatmaps from the output of `normalizeToMatrix`.