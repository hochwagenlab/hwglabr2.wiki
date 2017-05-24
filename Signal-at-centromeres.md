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