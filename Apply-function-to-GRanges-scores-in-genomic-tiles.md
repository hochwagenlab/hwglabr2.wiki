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
binned_data <- GenomicRanges::binnedAverage(bins, score, "average_score")

binned_data
```
```
GRanges object with 120721 ranges and 1 metadata column:
           seqnames           ranges strand |        average_score
              <Rle>        <IRanges>  <Rle> |            <numeric>
       [1]     chrI       [  1, 100]      * |            0.4320672
       [2]     chrI       [101, 200]      * |            0.4168548
       [3]     chrI       [201, 300]      * |            0.6806713
       [4]     chrI       [301, 400]      * |            0.6523318
       [5]     chrI       [401, 500]      * |            0.5497706
       ...      ...              ...    ... .                  ...
  [120717]   chrXVI [947601, 947700]      * |                    0
  [120718]   chrXVI [947701, 947800]      * |                    0
  [120719]   chrXVI [947801, 947900]      * |            0.0005474
  [120720]   chrXVI [947901, 948000]      * |              0.00119
  [120721]   chrXVI [948001, 948066]      * | 0.000973636363636364
  -------
  seqinfo: 16 sequences from an unspecified genome
```

Or we can use `hwglabr2` and apply a different function instead, such as the `sum`, `max`, `min` or any other function that can operate on a numeric vector and output a scalar summary. for this example, let's get the maximum score value in each tile.

>_Note:_ While `GenomicRanges::binnedAverage` returns the input `GRanges` object with the new data as the single metadata column, `hwglabr2::binned_function` returns the metadata column data only (as an R vector). We can simply assign it as a new metadata column to the input `GRanges` object.

```r
# Compute average signal per tile
binned_data$maximum_score <- hwglabr2::binned_function(bins, score, max)
```

This generates a `GRanges` object with the 100-bp genome tiles as the intervals and a metadata column named "maximum_score" containing the maximum signal value in each interval.

```r
binned_data
```
```
GRanges object with 120721 ranges and 2 metadata columns:
           seqnames           ranges strand |        average_score maximum_score
              <Rle>        <IRanges>  <Rle> |            <numeric>     <numeric>
       [1]     chrI       [  1, 100]      * |            0.4320672       0.53485
       [2]     chrI       [101, 200]      * |            0.4168548       0.51367
       [3]     chrI       [201, 300]      * |            0.6806713       0.88249
       [4]     chrI       [301, 400]      * |            0.6523318       0.79314
       [5]     chrI       [401, 500]      * |            0.5497706       0.67571
       ...      ...              ...    ... .                  ...           ...
  [120717]   chrXVI [947601, 947700]      * |                    0             0
  [120718]   chrXVI [947701, 947800]      * |                    0             0
  [120719]   chrXVI [947801, 947900]      * |            0.0005474       0.00119
  [120720]   chrXVI [947901, 948000]      * |              0.00119       0.00119
  [120721]   chrXVI [948001, 948066]      * | 0.000973636363636364       0.00119
  -------
  seqinfo: 16 sequences from an unspecified genome
```

Just like when using `binnedAverage`, we can drop all unnecessary chromosomes (keep only chr III).

```r
# Keep only chr III
binned_data <- GenomeInfoDb::keepSeqlevels(binned_data, "chrIII")
```
>_Note:_ If you see an error message when running the code above, change the command (as suggested in the error message) to:
>
>`bins <- GenomeInfoDb::keepSeqlevels(bins, "chrIII", pruning.mode="coarse")`

__Note:__ In this example, even though we are plotting chr III only, we worked with the complete genome and dropped the remaining chromosomes only at the end (just before extracting the data to a `data.frame`). This works well, because the functions are very efficient, but you could also have worked with chr III only from the very beginning. In particular when you are computing signal in small tiles, which is more computationally expensive, you may want to avoid doing the work for chromosomes you won't actually be using.

And here's the final output.

```r
binned_data
```
```
GRanges object with 3167 ranges and 2 metadata columns:
         seqnames           ranges strand | average_score maximum_score
            <Rle>        <IRanges>  <Rle> |     <numeric>     <numeric>
     [1]   chrIII       [  1, 100]      * |     0.4937933       0.77737
     [2]   chrIII       [101, 200]      * |     0.6412532       0.75688
     [3]   chrIII       [201, 300]      * |     0.6506993       0.68907
     [4]   chrIII       [301, 400]      * |     0.9903572       1.10689
     [5]   chrIII       [401, 500]      * |     0.7678127       1.11657
     ...      ...              ...    ... .           ...           ...
  [3163]   chrIII [316201, 316300]      * |     0.0879612       0.10442
  [3164]   chrIII [316301, 316400]      * |     0.0862184       0.35597
  [3165]   chrIII [316401, 316500]      * |     0.3420911       0.36191
  [3166]   chrIII [316501, 316600]      * |     0.3875495       0.49599
  [3167]   chrIII [316601, 316620]      * |      0.175732        0.1768
  -------
  seqinfo: 1 sequence from an unspecified genome
```