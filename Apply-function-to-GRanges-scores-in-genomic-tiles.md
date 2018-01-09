The [`GenomicRanges`](https://bioconductor.org/packages/release/bioc/html/GenomicRanges.html) Bioconductor package provides the useful `binnedAverage` function to compute the binned average of a numerical variable defined along a genome. This is an instance of the __resampling__ problem in digital signal processing: summarize a numeric variable on (here fixed-size) tiling windows. You can see an example use of `binnedAverage` in the [[Plot signal along chromosome|Plot signal along chromosome]] analysis recipe in this Wiki.

At the moment of this writing, however, no function is available to allow you to apply a different resampling function, instead of the mean, to summarize the numeric variable. The following is an example of how you can use `hwglabr2` to do this.

Everything up to the use of the binned function is the same as when you're using `binnedAverage`, so I start by just running the code as explained in [[Plot signal along chromosome|Plot signal along chromosome]]. In that example, we analyze wild-type Red1 signal averaged over 100-bp windows on "sacCer3" chromosome III.

```r
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)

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

```r
# Compute 100-bp tiling windows
bins <- GenomicRanges::tileGenome(GenomeInfoDb::seqlengths(signal),
                                  tilewidth=100,
                                  cut.last.tile.in.chrom=TRUE)

# Get signal as "RleList"; the signal is stored in the "score" metadata column
score <- GenomicRanges::coverage(signal, weight="score")
```

Now we are ready to apply the summary function. We can use `binnedAverage` to compute mean signal, as previously exemplified.

```r
# Compute average signal per tile
binned_data <- GenomicRanges::binnedAverage(bins, score, "binned_score")
```

Or we can use `hwglabr2` and apply a different function instead, such as the `sum`, `max`, `min` or any other function that can operate on a numeric vector and output a scalar summary. for this example, let's get the maximum score value in each tile.

>_Note:_ While `GenomicRanges::binnedAverage` returns the input `GRanges` object with the new data as the single metadata column, `hwglabr2::binned_function` returns the metadata column data only (as an R vector). We can simply assign it as a new metadata column to the input `GRanges` object.

```r
# Compute average signal per tile
binned_data$maximum_score <- hwglabr2::binned_function(bins, score, max)
```

This generates a `GRanges` object with the 100-bp genome tiles as the intervals and a metadata column named "maximum_score" containing the maximum signal value in each interval. Just like when using `binnedAverage`, we can drop all unnecessary chromosomes (keep only chr III).

```r
# Keep only chr III
binned_data <- GenomeInfoDb::keepSeqlevels(binned_data, "chrIII")
```
>_Note:_ If you see an error message when running the code above, change the command (as suggested in the error message) to:
>
>`bins <- GenomeInfoDb::keepSeqlevels(bins, "chrIII", pruning.mode="coarse")`

__Note:__ In this example, even though we are plotting chr III only, we worked with the complete genome and dropped the remaining chromosomes only at the end (just before extracting the data to a `data.frame`). This works well, because the functions are very efficient, but you could also have worked with chr III only from the very beginning. In particular when you are computing signal in small tiles, which is more computationally expensive, you may want to avoid doing the work for chromosomes you won't actually be using.