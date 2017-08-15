We can check the similarity between replicates or other samples using the output of the MACS2 analysis of ChIP-seq data. The following are two example ways to do this, one using R Bioconductor packages and a second using only command line software (mainly UCSC tools).

## Bioconductor way

Start by loading the signal track data, in this case input-normalized Red1 ChIP-seq signal for the wild type strain and an example mutant strain.

```r
wt_signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                         'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                         'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

dot1_signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                           'Red1-dot1D-195-16-Reps-SacCer3-B3W3-MACS2/',
                           'Red1-dot1D-195-16-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

wt_signal <- hwglabr2::import_bedGraph(wt_signal_file)
dot1_signal <- hwglabr2::import_bedGraph(dot1_signal_file)
```

You would then make an object containing all positions in the genome (1-bp fixed-width windows, commonly referred to as "tiling windows"). This requires information about the length of the chromosomes to be contained in the GRanges object (under `seqinfo` or `seqlengths`). Our loaded object does not contain that information by default, so we need to add it first (hwglabr2 includes a convenience function to access that information).

```r
# Get "seqlengths"
genome_info <- hwglabr2::get_chr_coordinates(genome='SK1Yue')

# Sort sequences and levels to make sure they match
genome_info <- GenomeInfoDb::sortSeqlevels(genome_info)

wt_signal <- sort(GenomeInfoDb::sortSeqlevels(wt_signal))
dot1_signal <- sort(GenomeInfoDb::sortSeqlevels(dot1_signal))

# Add info to signal object
GenomeInfoDb::seqlengths(wt_signal) <- GenomeInfoDb::seqlengths(genome_info)
GenomeInfoDb::seqlengths(dot1_signal) <- GenomeInfoDb::seqlengths(genome_info)
```

>_Note:_ When running the code above you will likely see a `Warning message` starting with something similar to the following:
```
Warning message:
In valid.GenomicRanges.seqinfo(x, suggest.trim = TRUE) :
  GRanges object contains 282 out-of-bound ranges located on sequences chrI, chrII, ...
```
> This is because the `signal` data contains intervals spanning positions higher than the length of the chromosome, likely due to the read extension step in the `MACS2` analysis pipeline. You can safely ignore the warning.

Now we build the tiled genome object, setting the `tilewidth` argument to `1` in order to keep all positions in the genome.

```r
# Compute 1-bp tiling windows
bins <- GenomicRanges::tileGenome(GenomeInfoDb::seqlengths(wt_signal),
                                  tilewidth=1,
                                  cut.last.tile.in.chrom=TRUE)
```

The next step is to get the signal in each window (at each bp position). We need to get the signal along the genome as an `RleList` object and then collect it within each tile.

```r
# Get signal as "RleList"; the signal is stored in the "score" metadata column
wt_score <- GenomicRanges::coverage(wt_signal, weight="score")
dot1_score <- GenomicRanges::coverage(dot1_signal, weight="score")

# Get signal per tile
wt_bins <- GenomicRanges::binnedAverage(bins, wt_score, "binned_score")
dot1_bins <- GenomicRanges::binnedAverage(bins, dot1_score, "binned_score")
```

These objects contain signal at each bp position along the genome. Score values of `0` do not necessarily correspond to positions with zero binding of the target protein. They are actually mostly regions with no input data, i.e. regions with no aligned tags due to technical reasons (for example, repetitive sequences with no unambiguous read alignment). This way, zeros are more accurately represented as missing data.

```r
# Replace zeros by R's representation of missing data
wt_bins[wt_bins$binned_score == 0]$binned_score <- NA
dot1_bins[dot1_bins$binned_score == 0]$binned_score <- NA
```

Finally, we can compute the correlation between samples using base R.

```r
cor(x=wt_bins$binned_score, y=dot1_bins$binned_score, use="complete.obs", method="pearson")
```

## Command line way

This is an alternative way using only command line software (mainly UCSC tools). It is adapted from the [recipe](https://github.com/taoliu/MACS/wiki/Build-Signal-Track) found in the MACS2 documentation. Let's create a folder for the analysis.

```bash
# Create a directory for the analysis
mkdir Compute_corr
cd Compute_corr
```

### Convert `bedGraph` to `bigWig`

We can use the script [`bdg2bw`](https://gist.github.com/taoliu/2469050), provided by `MACS2`'s author, to convert the `bedGraph` output files to `bigWig` format. `bdg2bw` depends on UCSC tools `bedGraphToBigWig` and `bedClip`, as well as `bedtools`. Later on, we'll also use UCSC's `wigCorrelate`. The following exemplifies the download of all the required tools (for `macOSX`).

> __Note:__ `bedtools` is omitted here since it is probably already in your `PATH`; if not, you must install it and add it.

```bash
# Download bdg2bw
wget https://gist.githubusercontent.com/taoliu/2469050/raw/\
34476e91ebd3ba9d26345da88fd2a4e7b893deea/bdg2bw --output-document=bdg2bw

# Download tools
wget http://hgdownload.cse.ucsc.edu/admin/exe/macOSX.x86_64/bedGraphToBigWig
wget http://hgdownload.cse.ucsc.edu/admin/exe/macOSX.x86_64/bedClip
wget http://hgdownload.cse.ucsc.edu/admin/exe/macOSX.x86_64/wigCorrelate
```

We now need to make all the scripts executable. We will also add the folder to the `PATH` temporarily (for the duration of the current session).

```bash
chmod u+x *

PWD=$(pwd)
export PATH=$PATH:$PWD:$PATH
```

Let's get two examples and convert them from `bedGraph` to `bigwig` format. We will also need a file with the chromosome lengths (available from the lab's `GenomeSequences` folder).

```bash
cp /Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SK1Yue_MACS2_FE/\
Red1-wildtype-71-34-199-29-Reps-SK1Yue-B3W3-MACS2/\
Red1-wildtype-71-34-199-29-Reps-SK1Yue-PM_B3W3_MACS2_FE.bdg.gz .

cp /Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SK1Yue_MACS2_FE/\
Red1-dot1D-195-16-Reps-SK1Yue-B3W3-MACS2/\
Red1-dot1D-195-16-Reps-SK1Yue-PM_B3W3_MACS2_FE.bdg.gz .

bdg2bw Red1-wildtype-71-34-199-29-Reps-SK1Yue-PM_B3W3_MACS2_FE.bdg.gz \
/Volumes/LabShare/GenomeSequences/SK1_Yue_et_al_2017/chr_len.txt

bdg2bw Red1-dot1D-195-16-Reps-SK1Yue-PM_B3W3_MACS2_FE.bdg.gz \
/Volumes/LabShare/GenomeSequences/SK1_Yue_et_al_2017/chr_len.txt
```

### Compute correlation

This generated the two `bigWig` files. We can finally run `wigCorrelate` to obtain the correlation.

```bash
wigCorrelate Red1-wildtype-71-34-199-29-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz \
Red1-dot1D-195-16-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz

# Red1-wildtype-71-34-199-29-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz
# Red1-dot1D-195-16-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz
# 0.887216
```