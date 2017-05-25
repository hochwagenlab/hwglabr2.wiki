There is a dedicated function to collect signal at ORF in `hwglabr2`. It collects signal at all provided ORFs scaled to a constant length, flanked by 1/2 of the respective ORF length on either side. This can then be averaged to yield meta ORF data.

Here is an example of how to generate meta ORF data for wild type signal mapped to "sacCer3". Start by importing the signal track data, here input-normalized Red1 ChIP-seq signal mapped to the sacCer3 reference genome assembly, and locating the GFF file containing ORF coordinates.

```
# Load signal track data
signal_file <- paste0('/Volumes/LabShare/HTGenomics/HiSeqOutputs/AveReps_SacCer3_MACS2_FE/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-B3W3-MACS2/',
                      'Red1-wildtype-71-34-199-29-Reps-SacCer3-2mis_B3W3_MACS2_FE.bdg.gz')

signal <- hwglabr2::import_bedGraph(signal_file)

# Locate GFF file
gff_file <- '/Volumes/LabShare/GenomeSequences/s288C_annotation_R64_modified.gff'
```
You can now run `signal_at_orf2` function to collect the signal.

```
# Collect signal
signal_at_ORFs <- hwglabr2::signal_at_orf2(signal_data=signal, gff=gff_file, write_to_file=FALSE)
```

This outputs a `data frame` with one row per ORF, one column containing the gene ID, and 1000 columns corresponding to the signal along the collected positions:

* 250 columns for the upstream flank
* 500 columns for the gene body
* 250 columns for the downstream flank

You can now compute the average signal at each of the 1000 positions to yield signal at meta ORF.

```
# Calculate average signal to get signal at meta ORF
signal_at_metaORF <- colMeans(signal_at_ORFs[, 2:length(signal_at_ORFs)], na.rm = TRUE)
```

The following builds a quick plot to visualize the signal.

```
# Plot                         
plot(x=seq(1, 1000), y=signal_at_metaORF, xaxt = "n",
     xlab='Position on meta ORF', ylab='Average signal', type='l')
axis(1, at=c(250, 750), labels=c('start', 'stop'))
abline(v = c(250, 750), lty=3)
```

You can also use a loaded GFF file as a `GRanges` object, rather than the path to the file. If you are interested in a specific subset of genes, rather than all genes in the genome, you can use a subsetted GFF. You can also get subsets after running `signal_at_orf2`, using the gene IDs included in the output.

