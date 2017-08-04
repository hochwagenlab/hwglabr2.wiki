We can check the similarity between replicates or other samples using the output of the MACS2 analysis of ChIP-seq data. The following is an example adapted from the [recommendations](https://github.com/taoliu/MACS/wiki/Build-Signal-Track) found in the MACS2 documentation. It uses only command line software (mainly some popular UCSC tools). Let's create a folder for the analysis.

```bash
# create a directory for the analysis
mkdir Compute_corr
cd Compute_corr
```

### Convert `bedGraph` to `bigWig`

The first step is to convert the `bedGraph` output files to `bigWig` format. We can use a simple script named [`bdg2bw`](https://gist.github.com/taoliu/2469050) (provided by `MACS2`'s author). `bdg2bw` depends on UCSC tools `bedGraphToBigWig` and `bedClip`, as well as `bedtools`. Later on, we'll also use UCSC's `wigCorrelate`. The following exemplifies the download of all the required tools (`bedtools` is omitted here since it is probably already in your `PATH`; if not, you must install it and add it).

```bash
# Download bdg2bw
wget https://gist.githubusercontent.com/taoliu/2469050/raw/34476e91ebd3ba9d26345da88fd2a4e7b893deea/bdg2bw --output-document=bdg2bw

# Download tools
wget http://hgdownload.cse.ucsc.edu/admin/exe/macOSX.x86_64/bedGraphToBigWig
wget http://hgdownload.cse.ucsc.edu/admin/exe/macOSX.x86_64/bedClip
wget http://hgdownload.cse.ucsc.edu/admin/exe/macOSX.x86_64/wigCorrelate
```

We now need to make all the scripts executable. We will also add the folder to the `PATH` temporarily (for the duration of the current session).

```bash
chmod u+x ./*

PWD=$(pwd)
export PATH=$PATH:$PWD:$PATH
```

We are now ready to run the script on two ChIP-seq samples. Let's get two examples and convert them from `bedGraph` to `bigwig` format. we will also need a file with the chromosome lengths (available in the lab's `GenomeSequences` folder)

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

This generated the two `bigWig` files. All we need to do now is run `wigCorrelate`.

```bash
wigCorrelate Red1-wildtype-71-34-199-29-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz \
Red1-dot1D-195-16-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz
```

This outputs the correlation between the samples:

```
Red1-wildtype-71-34-199-29-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz	Red1-dot1D-195-16-Reps-SK1Yue-PM_B3W3_MACS2_FE.bw.gz	0.887216
```