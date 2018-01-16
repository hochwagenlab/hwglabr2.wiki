The lab's ChIP-seq spike-in method allows you to get semi-quantitative measurements of target protein abundance. It can be summarized in the following main steps:

1. Mix-in the SK288c spike-in strain cells with the experimental strain cells
(typically SK1) before ChIP;
1. Perform regular ChIP;
1. Sequence spiked control and test sample ChIP libraries;
1. Align the output reads to a hybrid genome between the experimental strain
(typically SK1) and the SK288c spike-in strain (using the lab's pipeline:
[ChIPseq_Pipeline_hybrid_genome](https://github.com/hochwagenlab/ChIPseq_functions/tree/master/ChIPseq_Pipeline_hybrid_genome)).
1. Compute a normalizing constant by which to multiply the test sample data to
allow semi-quantitative comparison to the reference sample.

The following is an illustration of how to perform the last step: computing the normalization factor.

We will be working with two example samples, a control and a test sample. Both strains were constructed on the SK1 background and the cells were mixed with SK288C spike-in cells (at a proportion of 80%:20%) before ChIP. We will start with the BAM alignment maps for the two strains, each with a ChIP and an Input sample.

```bash
$ ls

ctrl_chip.bam
ctrl_input.bam
test_chip.bam
test_input.bam
```

We need to compute the total number of reads mapped to each genome (SK1 and S288C) in each sample. We will use [Samtools](http://www.htslib.org/) for that, but first we need to sort and index the BAM files. Let's use a `for loop` to save some typing.

> _Note:_ If you are working with SAM files, I suggest converting to BAM format first:
`samtools view -Sb your_file.sam > your_file.bam`

> _Note 2:_ If you used the lab's ChIP-seq pipeline for hybrid genomes you already have sorted and indexed BAM files. You can safely skip this step and start at the Samtools `idxstats` step below.

```bash
for FILE in *.bam
do
    NEW_FILE=${FILE%.*}_sorted.bam
    samtools sort -o ${NEW_FILE} -O 'bam' -T 'temp' ${FILE}
    samtools index ${NEW_FILE}
done
```

We can use Samtools' `idxstats` to count the number of reads aligned to each chromosome. Here's the updated list of files.

```bash
$ ls

ctrl_chip.bam
ctrl_chip_sorted.bam
ctrl_chip_sorted.bam.bai
ctrl_input.bam
ctrl_input_sorted.bam
ctrl_input_sorted.bam.bai
test_chip.bam
test_chip_sorted.bam
test_chip_sorted.bam.bai
test_input.bam
test_input_sorted.bam
test_input_sorted.bam.bai
```
We can use another `for loop` to run `idxstats` on all files. We only need the chromosome name and the number of reads (columns one and tree of the output table), so here I am additionally using `cut` to keep only the required columns.

```bash
for FILE in *_sorted.bam
do
    NEW_FILE=counts_${FILE%_sorted.bam}.txt
    samtools idxstats ${FILE} | cut -f 1,3 > ${NEW_FILE}
done
```

Here's the new list of files.

```bash
$ ls

counts_ctrl_chip.txt
counts_ctrl_input.txt
counts_test_chip.txt
counts_test_input.txt
ctrl_chip.bam
ctrl_chip_sorted.bam
ctrl_chip_sorted.bam.bai
ctrl_input.bam
ctrl_input_sorted.bam
ctrl_input_sorted.bam.bai
test_chip.bam
test_chip_sorted.bam
test_chip_sorted.bam.bai
test_input.bam
test_input_sorted.bam
test_input_sorted.bam.bai
```

Let's take a look at one of the generated count files.

```bash
$ less counts_ctrl_chip.txt

chrI_S288C      23634
chrII_S288C     43718
chrIII_S288C    25952
chrIV_S288C     79575
chrV_S288C      34144
chrVI_S288C     28486
chrVII_S288C    59480
chrVIII_S288C   36607
chrIX_S288C     26724
chrX_S288C      39765
chrXI_S288C     33028
chrXII_S288C    119324
chrXIII_S288C   47988
chrXIV_S288C    39898
chrXV_S288C     59733
chrXVI_S288C    55529
chrI_SK1        79193
chrII_SK1       179584
chrIII_SK1      81516
chrIV_SK1       325919
chrV_SK1        136771
chrVI_SK1       122649
chrVII_SK1      238245
chrVIII_SK1     141021
chrIX_SK1       100759
chrX_SK1        159691
chrXI_SK1       137738
chrXII_SK1      215239
chrXIII_SK1     199173
chrXIV_SK1      169165
chrXV_SK1       235665
chrXVI_SK1      221117
*       0
```

Now we need to get counts of reads aligning to each of the two genomes: S288C, the spike-in genome, and SK1, the test strain genome background. We'll do that in R. Let's start by defining a couple of functions to do the work, one to read
the count files and another to compute the total number of reads aligning to each genome (by summing up the read counts aligned to each chromosome).

```r
read_aln_counts <- function(dir, id_pattern) {
    # List all files
    message('>>> Read alignment stats files:')
    files <- list.files(dir)
    # Keep only files matching provided pattern
    if (!missing(id_pattern)) {
        files <- stringr::str_subset(files, id_pattern)
    }

    # Print files to read to console
    for (file in files) {
        message('       ', file)
    }

    # Read files into tibble in list
    counts <- list()
    for (i in seq_along(files)) {
        suppressMessages(
          file <- readr::read_tsv(paste0(path, files[i]), col_names = F)
        )
        counts[[i]] <- file
    }

    # Name each list element
    names(counts) <- files

    # Return list of tibbles
    counts
}


sum_per_genome <- function(df) {
    # Compute sum of reads aligned to each genome
    S288C <- sum(
      df[apply(df, 1, function(x) stringr::str_detect(x[1],'_S288C')), 2])
    SK1 <- sum(
      df[apply(df, 1, function(x) stringr::str_detect(x[1], '_SK1')), 2])

    # Print result to console
    message('  S288C: ', formatC(S288C, big.mark=",",
                                 drop0trailing=TRUE, format="f"))
    message('  SK1: ', formatC(SK1, big.mark=",",
                               drop0trailing=TRUE, format="f"))
    message('      ', round(S288C * 100 / (SK1 + S288C), 1), '% spike-in reads')

    # Return result as named vector
    c('S288C'=S288C, 'SK1'=SK1)
}
```

We can now use these functions to get the data. We first run `read_aln_counts()` to load the data. The output is a list of `data.frame`s, each holding the read counts per chromosome for one of the samples.

```r
# The function takes a path to the directory containing the files and
# an ID pattern to identify the files to load; we named all count files
# starting with "counts_" above, so we can use that
> data <- read_aln_counts(dir='~/Desktop/Writing_recipe_for_wiki/',
                          id_pattern='counts_')

>>> Read alignment stats files:
       counts_ctrl_chip.txt
       counts_ctrl_input.txt
       counts_test_chip.txt
       counts_test_input.txt
```

The next step is to get the sum of aligned reads to each of the two genomes, using `sum_per_genome()`. The output for each `data.frame` is a named vector with the two counts. We'll keep them in a list as well.

```r
> counts <- list()
> for (i in seq_along(data)) {
      message(names(data)[i])
      counts[[i]] <- sum_per_genome(data[[i]])
      names(counts)[i] <- names(data)[i]
  }

counts_ctrl_chip.txt
  S288C: 763,994
  SK1: 2,136,481
      26.3% spike-in reads
counts_ctrl_input.txt
  S288C: 753,585
  SK1: 2,743,445
      21.5% spike-in reads
counts_test_chip.txt
  S288C: 1,798,824
  SK1: 1,782,898
      50.2% spike-in reads
counts_test_input.txt
  S288C: 715,340
  SK1: 2,175,614
      24.7% spike-in reads
```

And we are ready for the final step, computing the normalization factor to apply to the test sample. Let's define a function taking the read counts per genome (the named vectors generated above) for the two samples and outputting the normalization factor.

```r
normalization_factor <- function(ctrl_input, ctrl_chip,
                                 test_input, test_chip) {
    # ChIP vs Input normalization
    ctrl_SK1 <- ctrl_chip['SK1'] / ctrl_input['SK1']
    ctrl_S288C <- ctrl_chip['S288C'] / ctrl_input['S288C']

    test_SK1 <- test_chip['SK1'] / test_input['SK1']
    test_S288C <- test_chip['S288C'] / test_input['S288C']

    # SK1 vs spike-in normalization
    ctrl <- ctrl_SK1 / ctrl_S288C
    test <- test_SK1 / test_S288C

    # Compute and return normalization factor
    test[[1]] / ctrl[[1]]
}
```

We can now run it, with the appropriate inputs. The result is the normalization factor by which to multiply the test sample data, allowing semi-quantitative comparison to the control sample. In this example, the test sample contains about 42.4% of the amount of target protein detected in the control sample.

```r
> normalization_factor(ctrl_input=counts$counts_ctrl_input.txt,
                       ctrl_chip=counts$counts_ctrl_chip.txt,
                       test_input=counts$counts_test_input.txt,
                       test_chip=counts$counts_test_chip.txt)

[1] 0.4242515
```
