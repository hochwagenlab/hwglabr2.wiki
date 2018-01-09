A basic use case of ChIP-seq signal analysis is to plot the signal along one or more chosen chromosomes. This is an instance of the __resampling__ problem in digital signal processing: summarize a numeric variable on (here fixed-size) tiling windows.

You can use functionality in the [`GenomicRanges`](https://bioconductor.org/packages/release/bioc/html/GenomicRanges.html) Bioconductor package to resample ChIP-seq signal along a chosen chromosome. This can then be easily plotted for visualization. Here is, for example, how you would plot wild type Red1 signal averaged over 100-bp windows on "sacCer3" chromosome III.

You would start by loading the signal track data, in this case input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly.

```r
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)
```

You would then divide the genome in 100-bp fixed-width windows (100-bp tiling windows). This requires information about the length of the chromosomes to be contained in the `GRanges` object (under `seqinfo` or `seqlengths`). Our loaded object does not contain that information by default, so we need to add it first (`hwglabr2` includes a convenience function to access that information).

```r
# Get "seqlengths"
genome_info <- hwglabr2::get_chr_coordinates(genome = 'sacCer3')

# Sort sequences and levels to make sure they match
signal <- sort(GenomeInfoDb::sortSeqlevels(signal))
genome_info <- GenomeInfoDb::sortSeqlevels(genome_info)

# Add info to signal object
GenomeInfoDb::seqlengths(signal) <- GenomeInfoDb::seqlengths(genome_info)
```

>_Note:_ When running the code above you will likely see a `Warning message` starting with something similar to the following:

```
Warning message:
In valid.GenomicRanges.seqinfo(x, suggest.trim = TRUE) :
  GRanges object contains 282 out-of-bound ranges located on sequences chrI, chrII, ...
```
> This is because the `signal` data contains intervals spanning positions higher than the length of the chromosome, likely due to the read extension step in the `MACS2` analysis pipeline. You can safely ignore the warning.

We are now ready to build the tiled genome object. Since we want to plot the signal, it is useful to "compress" the data by resampling the signal. Here we are using 100-bp windows.

>_Note:_ If you wanted to keep all signal points without resampling, you would simply set the `tilewidth` argument to `1`.

```r
# Compute 100-bp tiling windows
bins <- GenomicRanges::tileGenome(GenomeInfoDb::seqlengths(signal),
                                  tilewidth=100,
                                  cut.last.tile.in.chrom=TRUE)
```

The next step is to compute average signal in each window. We need to get the signal along the genome as an `RleList` object and then average it within each tile.

```r
# Get signal as "RleList"; the signal is stored in the "score" metadata column
score <- GenomicRanges::coverage(signal, weight="score")

# Compute average signal per tile
bins <- GenomicRanges::binnedAverage(bins, score, "binned_score")
```

This generates a `GRanges` object with the 100-bp genome tiles as the intervals and a metadata column named "binned_score" containing the average signal in each interval. Let's keep chr III and drop all other chromosomes.

```r
# Keep only chr III
bins <- GenomeInfoDb::keepSeqlevels(bins, "chrIII")
```
>_Note:_ If you see an error message when running the code above, change the command (as suggested in the error message) to:
>
>`bins <- GenomeInfoDb::keepSeqlevels(bins, "chrIII", pruning.mode="coarse")`

Bioconductor provides functionality to plot directly from `GRanges` objects, but we can also extract the data as a `data.frame` and plot it using base R.

```r
# Get positions as the midpoints of the intervals
positions <- bins@ranges@start + floor(bins@ranges@width / 2)

# Make data frame (convert positions to Kb; signal is the binned score)
df <- data.frame(position=positions / 1000, signal=bins$binned_score)

plot(df, xlab='Position on chrIII (Kb)', ylab='Average signal', type='l', lwd=2)
```

[[https://github.com/hochwagenlab/hwglabr2/blob/master/wiki_images/Red1_signal_on_chrIII.png|alt=plot]]

__Note:__ In this example, even though we are plotting chr III only, we worked with the complete genome and dropped the remaining chromosomes only at the end (just before extracting the data to a `data.frame`). This works well, because the functions are very efficient, but you could also have worked with chr III only from the very beginning. In particular when you are computing signal in small tiles, which is more computationally expensive, you may want to avoid doing the work for chromosomes you won't actually be using.