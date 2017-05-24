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

3. You can also import data generated from our (now deprecated) ChIP-seq data analysis pipeline using median normalization, from a directory containing 16 wiggle files with **`import_wiggle`**:

```
# Load data from wiggle files
WT_Red1_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/',
                       'AveReps_SacCer3_MACS2/Red1-WT-29-34-71-reps-MACS2/',
                       'Red1-WT-29-34-71-reps-SacCer3-2mis-M5_MACS2_wiggle_norm/')

WT_Red1 <- import_wiggle(WT_Red1_file, local_copy = TRUE)
```
