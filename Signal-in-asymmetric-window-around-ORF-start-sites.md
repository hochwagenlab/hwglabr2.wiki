Use the general purpose `signal_at_position` function to collect ChIP-seq signal around ORF start sites. This function will collect signal at intervals defined by specified extensions around the provided positions (defaults are 1000 bp up and downstream; the extensions can be different).

Here is how you would collect wild type signal mapped to "sacCer3" in asymmetric extensions of, for example, 0.5 and 1 kb up and downstream of ORF start sites:
  
```
library(hwglabr2)

# Load signal track data
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                       'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

WT_Red1 <- import_bedGraph(WT_Red1_file)

# Load gff file containing ORFs you are interested in analyzing
gff_file <- '/Volumes/LabShare/GenomeSequences/s288C_annotation_R64_modified.gff'

gff <- rtracklayer::import.gff(gff_file)

# Drop end positions (keep only ORF start sites)
library(GenomicRanges)
gff_starts <- gff
start(gff_starts) <- ifelse(strand(gff) == '+', start(gff), end(gff))
end(gff_starts) <- start(gff_starts)

# Collect signal
WT_Red1_orf_start <- signal_at_position(signal_data=WT_Red1, positions=gff_starts,
                                        position_names='group',
                                        up_ext=500, down_ext=1000,
                                        write_to_file=FALSE)
```

You can now compute the average signal and plot the result with the following code:
  
```
WT_Red1_orf_start_avrg <- colMeans(WT_Red1_orf_start[, 2:length(WT_Red1_orf_start)], na.rm = T)

plot(x=seq(-500, 1000), y=WT_Red1_orf_start_avrg,
     xlab='Distance to ORF start', ylab='Average signal', type='l')
```
