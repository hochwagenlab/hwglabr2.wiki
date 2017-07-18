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

This generates a `matrix` with one row per genomic position (peak summit) and one column per coordinate in the 2-kb interval around the positions.

You can now build a heatmap, along with the average data line plot, using the same `EnrichedHeatmap` package.

```
library(EnrichedHeatmap)

EnrichedHeatmap(signal_at_summits, col = c("white", "red"), name = "Red1 signal",
                axis_name_rot = 0, axis_name = c("-1 kb", "Summit", "1 kb"),
                column_title = "Signal at Red1 summits",
                top_annotation = HeatmapAnnotation(lines = anno_enriched()),
                top_annotation_height = unit(2, "cm"))
```

[[https://github.com/hochwagenlab/hwglabr2/blob/master/wiki_images/Red1_signal_at_Red1_summits_with_heatmap.png|alt=heatmap]]

You can also easily make a line plot of the average signal with confidence intervals. You start by computing the average signal using `hwglabr2`'s function `signal_mean_and_ci`.

```r
signal_at_summits_avrg <- hwglabr2::signal_mean_and_ci(signal_at_summits,
                                                       ci=0.95, rep_bootstrap=1000,
                                                       na_rm=TRUE)
```

The function call above sets the bootstrap confidence interval to 95% and runs the bootstrap 1000 times (which takes a few minutes to complete). The output is a matrix with 2000 rows (one for each position) and five columns:

* Mean value
* Lower limit of the bootstrap confidence interval
* Upper limit of the bootstrap confidence interval
* Standard deviation
* Standard error of the mean.

We can now plot the mean curve of the signal along the meta ORF +/- the 95% confidence interval. Here is an example using ggplot2.

```r
# Make a data frame for ggplot2
signal_at_summits_avrg <- data.frame(Position=seq(-999, 1000), signal_at_summits_avrg)

# Set up the plot
library(ggplot2)
p <- ggplot(signal_at_summits_avrg, aes(Position, Mean)) +
  labs(title = "Signal at Red1 summits",
       x = "Distance to summit (bp)", y = "Average Red1\nChIP-seq signal") +
  geom_vline(xintercept = 0, lty = 3) +
  scale_x_continuous(breaks = c(-1000, 0, 1000),
                     labels = c("-1 kb", "summit", "1 kb"))

# Add confidence interval as a ribbon
p <- p + geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha=0.3)

# Add signal line
p + geom_line()
```

[[https://github.com/hochwagenlab/hwglabr2/blob/master/wiki_images/Red1_signal_at_Red1_summits_with_CI.png|alt=plot]]