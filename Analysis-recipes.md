This is a collection of `hwglabr2` analysis recipes. It exemplifies some of the most common analysis you can perform using `hwglabr2`.

Scroll down to find the different recipes or pick one from the list in the right side bar.

<br><br><br>
-----

### Load ChIP-seq data

There are two functions in `hwglabr2` to load input-normalized ChIP-seq data from different origins into a `GRanges` object. Here are examples of how to import wild type strain signal mapped to "sacCer3".

1. Import data from a bedGraph file using **`import_bedGraph`**:

```
library(hwglabr2)

# Load data from bedGraph file
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

WT_Red1 <- import_bedGraph(WT_Red1_file)
```

2. Import data from directory containing 16 wiggle files, one per chromosome, using **`import_wiggle`**:

```
library(hwglabr2)

# Load data from wiggle files
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE/')

WT_Red1 <- import_wiggle(WT_Red1_file, local_copy = TRUE)
```

3. You can also import data generated from our (now deprecated) ChIP-seq data analysis pipeline using median normalization, from a directory containing 16 wiggle files, using **`import_wiggle`**:

```
# Load data from wiggle files
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/',
                       'AveReps_SacCer3_MACS2/Red1-WT-29-34-71-reps-MACS2/',
                       'Red1-WT-29-34-71-reps-SacCer3-2mis-M5_MACS2_wiggle_norm/')

WT_Red1 <- import_wiggle(WT_Red1_file, local_copy = TRUE)
```


### Signal at meta ORF

There is a dedicated function to collect signal at ORF in `hwglabr2`. It collects signal at all provided ORFs scaled to a constant length. This can then be averaged to yield meta ORF data. Here is an example of how to generate meta ORF data for wild type signal mapped to "sacCer3":

```
library(hwglabr2)

# Load signal track data
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

WT_Red1 <- import_bedGraph(WT_Red1_file)

# Locate GFF file
gff_file <- '/Volumes/LabShare/GenomeSequences/s288C_annotation_R64_modified.gff'

# Collect signal
WT_Red1_ORFs <- signal_at_orf2(signal_data=WT_Red1, gff=gff_file, write_to_file=FALSE)

# Calculate average signal to get signal at meta ORF
WT_Red1_metaORF <- colMeans(WT_Red1_ORFs[, 2:length(WT_Red1_ORFs)], na.rm = TRUE)

# Plot                         
plot(x=seq(1, 1000), y=WT_Red1_metaORF, xaxt = "n",
     xlab='Position on meta ORF', ylab='Average signal', type='l')
axis(1, at=c(250, 750), labels=c('start', 'stop'))
abline(v = c(250, 750), lty=3)
```
You can also use a loaded GFF file as a `GRanges` object. If you are interested in a specific subset of genes, rather than all genes in the genome, all you need to do is use a subsetted GFF.

### Signal at summits

Use the general purpose `signal_at_position` function to collect ChIP-seq signal at peak summits. This function will collect signal at intervals defined by the specified extensions around the provided positions (defaults are 1000 bp up and downstream; the extensions can be different).

Here is how you would collect wild type signal mapped to "sacCer3" at 2 kb intervals centered on the Red1 ChIP-seq summits:

```
library(hwglabr2)

# Load signal track data
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

WT_Red1 <- import_bedGraph(WT_Red1_file)

# Load summits file
WT_Red1_summits_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                               'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                               'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_summits.bed')

WT_Red1_summits <- rtracklayer::import.bed(WT_Red1_summits_file)

# Collect signal
WT_Red1_summits <- signal_at_position(signal_data=WT_Red1, positions=WT_Red1_summits,
                                      position_names='name',
                                      up_ext=1000, down_ext=1000,
                                      write_to_file=FALSE)
```

You can easily compute the average signal and plot the result with the following code:

```
WT_Red1_summits_avrg <- colMeans(WT_Red1_summits[, 2:length(WT_Red1_summits)], na.rm = T)

plot(x=seq(-999, 1000), y=WT_Red1_summits_avrg,
     xlab='Distance to summit', ylab='Average signal', type='l')
```


### Signal at centromeres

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

plot(x=seq(-4999, 5000), y=WT_Red1_at_cens_avrg,
     xlab='Distance to centromere midpoint',
     ylab='Average signal', type='l')
```