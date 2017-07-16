This is a collection of `hwglabr2` analysis recipes. It exemplifies some of the most common analyses you can perform using `hwglabr2`.

`hwglabr2` aims at providing support for some common analyses, while not reimplementing functionality that can be found on Bioconductor. The two Bioconductor packages (besides [GenomicRanges](https://bioconductor.org/packages/release/bioc/html/GenomicRanges.html)) most commonly used in these recipes are [`rtracklayer`](http://bioconductor.org/packages/release/bioc/html/rtracklayer.html) and [`EnrichedHeatmap`](http://bioconductor.org/packages/release/bioc/html/EnrichedHeatmap.html).

`rtraklayer` is useful for file I/O, while `EnrichedHeatmap` provides functionality to collect signal over specified genomic intervals (and plot heatmaps using the output). At the time of this writing, the Bioconductor version of `EnrichedHeatmap` is missing some bug fixes already provided by the development version. For that reason, installing the development version (from GitHub, NOT Bioconductor) is recommended:

```
devtools::install_github("jokergoo/EnrichedHeatmap")
```
<br/><br/>

__Pick a recipe__ from the list on the right hand side bar for details on the analysis.