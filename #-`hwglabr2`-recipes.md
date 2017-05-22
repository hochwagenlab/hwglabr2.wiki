# `hwglabr2` recipes

This is a collection of `hwglabr2` analysis recipes. It exemplifies some of the most common analysis you can perform using `hwglabr2`.

Pick an analysis type from the list:

[Signal at meta ORF](#signal-at-meta-ORF)

[Signal at summits](#signal-at-summits)

[Signal at centromeres](#signal-at-centromeres)

## Signal at meta ORF

There is a dedicated function to collect signal at meta ORF in `hwglabr2`. Here is an example of how to collect wild type signal mapped to "sacCer3" at all ORFs scaled to a constant length:

```
library(hwglabr2)
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

gff_file <- '/Volumes/LabShare/GenomeSequences/s288C_annotation_R64_modified.gff'

WT <- import_bedGraph(WT_Red1_file)

WT_Red1_ORFs <- signal_at_meta_orf(WT, gff=gff_file, write_to_file=FALSE)

# Calculate average signal to get signal at meta ORF
WT_Red1_metaORF <- colMeans(WT_Red1_ORFs[, 2:length(WT_Red1_ORFs)]
```
You can also use a loaded GFF file as a `GRanges` object. If you are interested in a specific subset of genes, rather than all genes in the genome, all you need to do is feed a subsetted GFF to the function.

## Signal at summits

Use the general purpose `signal_at_position` function to collect ChIP-seq signal at peak summits. This function will collect signal at intervals defined by the specified extensions around the provided positions (defaults are 1000 bp up and downstream; the extensions can be different).

Here is how you would collect wild type signal mapped to "sacCer3" at 2 kb intervals centered on the Red1 ChIP-seq summits:

```
library(hwglabr2)
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

WT_Red1_summits_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                               'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                               'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_summits.bed')

WT <- import_bedGraph(WT_Red1_file)
Red1_summits <- rtracklayer::import.bed(WT_Red1_summits_file)
WT_Red1_at_cens <- signal_at_position(signal_data=WT, positions=centromeres,
                                      position_names= 'seqnames',
                                      up_ext=5000, down_ext=5000,
                                      write_to_file=FALSE)
```

## Signal at centromeres

You can use the general purpose `signal_at_position` function to collect ChIP-seq signal at chromosome centromeres. This function will collect signal at intervals defined by the specified extensions around the provided positions (defaults are 1000 bp up and downstream; the extensions can be different).

Here is how you would collect wild type signal mapped to "sacCer3" at 10 kb intervals centered on the centromeres:

```
library(hwglabr2)
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

centromeres <- get_chr_coordinates(genome='sacCer3', as_df=FALSE)

WT <- import_bedGraph(WT_Red1_file)

WT_Red1_at_cens <- signal_at_position(signal_data=WT, positions=centromeres,
                                      position_names='seqnames',
                                      up_ext=5000, down_ext=5000,
                                      write_to_file=FALSE)
```
