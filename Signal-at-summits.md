You can use the `normalizeToMatrix` function in the [`EnrichedHeatmap`](http://bioconductor.org/packages/devel/bioc/html/EnrichedHeatmap.html) Bioconductor package to collect signal at a specified interval around provided positions.

Here is how you would collect wild type signal mapped to "sacCer3" at 2 kb intervals centered on all Red1 ChIP-seq peak summits. You would start by getting the required summit coordinates as a `Granges` object. `hwglabr2` includes a convenience function to get the summits of Red1 ChIP-seq peaks in the wild type strain (averages of four replicate experiments).

```r
summits <- hwglabr2::get_Red1_summits(genome='sacCer3')
```

Alternatively, you could also import a `BED` file containing the summit coordinates into a `Granges` object. This example uses the `import.bed` function from the [`rtracklayer`](http://bioconductor.org/packages/release/bioc/html/rtracklayer.html) Bioconductor package. This allows you to use any arbitrary positions.

```r
summits_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_summits.bed')

summits <- rtracklayer::import.bed(summits_file)
```

Next load the signal track data, in this case input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly.

```r
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)
```

You can now use the `normalizeToMatrix` function to collect the signal. The extension is defined as 1000 bp on either side of the summit coordinate and the window is set to 1 bp, to keep every position in the output. The argument `value_column` takes the name of the meta data column in the signal track `GRanges` object containing the signal values.

```r
signal_at_summits <- EnrichedHeatmap::normalizeToMatrix(signal, summits,
                                                        extend=1000, w=1,
                                                        mean_mode="weighted",
                                                        value_column="score")
```

This generates a `matrix` with one row per genomic position (peak summit) and one column per coordinate in the 2-kb interval around the positions. You can easily compute the average signal and plot the result with the following code.

```r
signal_at_summits_avrg <- colMeans(signal_at_summits, na.rm = T)

plot(x=seq(-999, 1000), y=signal_at_summits_avrg,
     xlab='Distance to summit', ylab='Average signal', type='l')

```

Be sure to check out function `EnrichedHeatmap` to build heatmaps from the output of `normalizeToMatrix`.