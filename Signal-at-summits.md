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

plot(x=seq(-1000, 1000), y=WT_Red1_summits_avrg,
     xlab='Distance to summit', ylab='Average signal', type='l')
```
