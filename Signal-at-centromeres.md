
You can use the `normalizeToMatrix` function in the [`EnrichedHeatmap`](http://bioconductor.org/packages/devel/bioc/html/EnrichedHeatmap.html) Bioconductor package to collect signal at a specified interval around provided positions.

Here is how you would collect wild type signal mapped to "sacCer3" at 10 kb intervals centered on the 16 yeast centromeres. You would start by preparing a `Granges` object containing the centromere midpoints.

```
# Get centromeres
centromeres <- hwglabr2::get_chr_coordinates(genome='sacCer3', as_df=FALSE)

# Replace start and end centromere positions by midpoint
library(GenomicRanges)
midpoint <- floor(width(centromeres) / 2)
start(centromeres) <- start(centromeres) + midpoint
end(centromeres) <- start(centromeres)

centromeres
GRanges object with 16 ranges and 0 metadata columns:
  seqnames           ranges strand
<Rle>        <IRanges>  <Rle>
  [1]     chrI [151524, 151524]      *
  [2]    chrII [238266, 238266]      *
  [3]   chrIII [114444, 114444]      *
  [4]    chrIV [449767, 449767]      *
  [5]     chrV [152046, 152046]      *
  ...      ...              ...    ...
[12]   chrXII [150888, 150888]      *
  [13]  chrXIII [268091, 268091]      *
  [14]   chrXIV [628817, 628817]      *
  [15]    chrXV [326644, 326644]      *
  [16]   chrXVI [556016, 556016]      *
  -------
  seqinfo: 16 sequences from an unspecified genome
```
Load the signal track data, in this case input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly.

```
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

WT_Red1 <- hwglabr2::import_bedGraph(WT_Red1_file)

WT_Red1
GRanges object with 10872136 ranges and 1 metadata column:
  seqnames           ranges strand   |     score
<Rle>        <IRanges>  <Rle>   | <numeric>
  [1]     chrV     [1351, 1351]      *   |   0.00356
[2]     chrV     [1352, 1499]      *   |   0.01543
[3]     chrV     [1500, 1500]      *   |   0.01661
[4]     chrV     [1501, 1535]      *   |   0.02373
[5]     chrV     [1536, 1550]      *   |   0.02492
...      ...              ...    ... ...       ...
[10872132]  chrVIII [562726, 562726]      *   |   0.06645
[10872133]  chrVIII [562727, 562731]      *   |   0.06408
[10872134]  chrVIII [562732, 562732]      *   |    0.0617
[10872135]  chrVIII [562733, 562734]      *   |   0.06052
[10872136]  chrVIII [562735, 562738]      *   |   0.05933
-------
  seqinfo: 16 sequences from an unspecified genome; no seqlengths
```

You can now use the `normalizeToMatrix` function to collect the signal. The extension is defined to 5000 bp on either side of the centromere midpoint and the window is set to 1 bp, to keep every position in the output.

```
# Collect signal
WT_Red1_at_cens <- EnrichedHeatmap::normalizeToMatrix(WT_Red1, centromeres,
                                                      extend=5000, w=1,
                                                      mean_mode="weighted",
                                                      value_column="score")

```

This generates a `matrix` with one row per position (each of the 16 centromeres) and one column per coordinate in the 10 kb interval around each position. You can easily compute the average signal and plot the result with the following code.
  
```
WT_Red1_at_cens_avrg <- colMeans(WT_Red1_at_cens, na.rm = T)

plot(x=seq(-4999, 5000), y=WT_Red1_at_cens_avrg,
     xlab='Distance to centromere midpoint',
     ylab='Average signal', type='l')
```




















You can use the general purpose `signal_at_position` function to collect ChIP-seq signal at chromosome centromeres. This function will collect signal at intervals defined by the specified extensions around the provided positions (defaults are 1000 bp up and downstream; the extensions can be different).

Here is how you would collect wild type signal mapped to "sacCer3" at 10 kb intervals centered on the centromeres:

```
library(hwglabr2)

# Load signal track data
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

WT <- hwglabr2::import_bedGraph(WT_Red1_file)

# Get centromeres
centromeres <- hwglabr2::get_chr_coordinates(genome='sacCer3', as_df=FALSE)

# Replace start and end centromere positions by midpoint integer
library(GenomicRanges)
midpoint <- floor(width(centromeres) / 2)
start(centromeres) <- start(centromeres) + midpoint
end(centromeres) <- start(centromeres)

# Collect signal
WT_Red1_at_cens <- signal_at_position(signal_data=WT, positions=centromeres,
                                      position_names='seqnames',
                                      up_ext=5000, down_ext=5000,
                                      write_to_file=FALSE)
```

You can easily compute the average signal and plot the result with the following code:

```
WT_Red1_at_cens_avrg <- colMeans(WT_Red1_at_cens[, 2:length(WT_Red1_at_cens)], na.rm = T)

plot(x=seq(-5000, 5000), y=WT_Red1_at_cens_avrg,
     xlab='Distance to centromere midpoint',
     ylab='Average signal', type='l')
```