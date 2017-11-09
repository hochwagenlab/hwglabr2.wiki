There is a dedicated function to collect signal at ORF in `hwglabr2`. It collects signal at all provided ORFs scaled to a constant length, flanked by 1/2 of the respective ORF length on either side. This can then be averaged to yield meta ORF data.

Here is an example of how to generate meta ORF data for wild type signal mapped to "sacCer3". Start by importing the signal track data, here input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly, and the GFF data containing ORF coordinates.

```r
# Load signal track data
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)

# Load GFF data as GRanges object using the dedicated package function
gff <- hwglabr2::get_gff(genome = 'sacCer3')
```
You can also use a path to a GFF file (will be automatically imported) or a loaded GFF file as a `GRanges` object. If you are interested in a specific subset of genes, simply use a subsetted GFF containing those genes only as the input.

You can now run `signal_at_orf2` function to collect the signal. You can control the signal averaging window along the length of the scaled ORFs using the argument `window_size`. The example here runs the default `window_size = 1` (window of 1 bp, i.e. no averaging); increasing `window_size` reduces the output size (by a corresponding factor), as well as the function run time.

```r
# Collect signal
signal_at_ORFs <- hwglabr2::signal_at_orf2(signal_data=signal, gff=gff,
                                           write_to_file=FALSE)
```
This outputs an `EnrichedHeatmap matrix` with one row per ORF and 1000 / `window_size` columns corresponding to the signal along the collected positions:
  
* 250 / `window_size` columns for the upstream flank
* 500 / `window_size` columns for the gene body
* 250 / `window_size` columns for the downstream flank

You are now ready to visualize the result. The following are two options to do that:

* Meta ORF line plot together with heatmap of all positions
* Meta ORF line plot with a bootstrap confidence interval

### Meta ORF and heatmap

The output can be plotted directly using the Bioconductor package `EnrichedHeatmap`.

```r
library(EnrichedHeatmap)

EnrichedHeatmap(signal_at_ORFs, col = c("white", "red"), name = "Red1 signal",
                axis_name_rot = 0, column_title = "Signal at meta ORF",
                top_annotation = HeatmapAnnotation(lines = anno_enriched()),
                top_annotation_height = unit(2, "cm"))
```

[[https://github.com/hochwagenlab/hwglabr2/blob/master/wiki_images/Red1_signal_at_meta_ORF_with_heatmap.png|alt=heatmap]]

### Meta ORF line plot with confidence interval

You can compute the average signal at each of the 1000 positions to yield signal at meta ORF and get some measures of the dispersion of the data, including bootstrap confidence intervals, using `hwglabr2`'s function `signal_mean_and_ci`.

```r
# Calculate average signal to get signal at meta ORF
signal_at_metaORF <- hwglabr2::signal_mean_and_ci(signal_data=signal_at_ORFs,
                                                  ci=0.95, rep_bootstrap=1000,
                                                  na_rm=TRUE)
```

In this instance, we chose a 95% bootstrap confidence interval and ran the bootstrap 1000 times (which takes a few minutes to complete). The output is a matrix with 1000 rows (one for each position) and five columns:

* Mean value
* Lower limit of the bootstrap confidence interval
* Upper limit of the bootstrap confidence interval
* Standard deviation
* Standard error of the mean.

We can now plot the mean curve of the signal along the meta ORF +/- the 95% confidence interval. Here is an example using [`ggplot2`](http://ggplot2.tidyverse.org/reference/).

```r
# Make a data frame for ggplot2
signal_at_metaORF <- data.frame(Position=seq(1, 1000), signal_at_metaORF)

# Set up the plot
library(ggplot2)
p <- ggplot(signal_at_metaORF, aes(Position, Mean)) +
     labs(title = "Signal at meta ORF",
          x = "Scaled ORF", y = "Red1\nChIP-seq signal") +
     geom_vline(xintercept = c(250, 750), lty = 3) +
     scale_x_continuous(breaks = c(0, 250, 750, 1000),
                        labels = c("", "start", "stop", ""))

# Add confidence interval as a ribbon
p <- p + geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha=0.3)

# Add signal line
p + geom_line()
```

[[https://github.com/hochwagenlab/hwglabr2/blob/master/wiki_images/Red1_signal_at_meta_ORF_with_CI.png|alt=meta_orf_plot]]