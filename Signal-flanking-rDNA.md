There is a dedicated function in `hwglabr2` to collect signal flanking the rDNA. Here is how you would collect wild type signal mapped to "sacCer3" at 40-kb intervals up and downstream of the rDNA. You would start by loading the signal track data, in this case input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly.

```r
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)
```

You can now use the `signal_flanking_rDNA` function to collect the signal. The flank length is 40000 bp on either side of the rDNA (the default value).

```r
signal_flanking_rDNA <- hwglabr2::signal_flanking_rDNA(signal, flank_length=40000,
                                                       genome='sacCer3')
```

This generates a `GRanges` object including the "score" metadata column containing the ChIP-seq signal.

We can also plot the signal in the collected regions. In order to do that, we want to unroll any intervals of constant signal present in the data into consecutive width-1 positions. We can do that by building a genome tile series of width 1 bp and then getting the binned average signal over all tiles. Let's start with the genome tiles. They will start at position 1, so we will then drop all positions outside the area we want to plot.

```r
# Set chromosome length to the last position in the collected data
# (this will avoid the creation of genome tiles for positions downstream of the rDNA)
last_position <- tail(GenomicRanges::end(signal_flanking_rDNA), 1)
seq_length <- c('chrXII'=last_position)

# Compute 1-bp tiling windows
bins <- GenomicRanges::tileGenome(seq_length, tilewidth=1,
                                  cut.last.tile.in.chrom=TRUE)

# Keep only required region
first_position <- head(GenomicRanges::start(signal_flanking_rDNA), 1)

greater_than_start <- GenomicRanges::start(bins) >= first_position
smaller_than_end <- GenomicRanges::end(bins) <= last_position

bins <- bins[greater_than_start & smaller_than_end]
```

Now we can compute binned average signal over all tiles.

```r
# Keep signal data for chr XII only, since this object's `seqlevels` must match bins'
signal_flanking_rDNA <- GenomeInfoDb::keepSeqlevels(signal_flanking_rDNA, "chrXII")

# Get signal as "RleList"; the signal is stored in the "score" metadata column
score <- GenomicRanges::coverage(signal_flanking_rDNA, weight="score")

# Compute average signal per tile
bins <- GenomicRanges::binnedAverage(bins, score, "binned_score")
```

Finally, we can put the data in a `data.frame` and plot.

```r
# Plot
# Make data frame (convert positions to Kb; signal is the binned score)
df <- data.frame(position=GenomicRanges::start(bins) / 1000,
                 signal=bins$binned_score)

plot(df, xlab='Position on chrXII (Kb)', ylab='ChIP signal', type='l')
```