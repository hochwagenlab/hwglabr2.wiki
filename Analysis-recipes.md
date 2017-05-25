Here you will find a collection of `hwglabr2` analysis recipes. It exemplifies some of the most common analysis you can perform using `hwglabr2`.

`hwglabr2` aims at providing support for some common analyses, while not reimplementing functionality that can be found on Bioconductor. The two most commonly referred packages from Bioconductor are [`rtraklayer`](http://bioconductor.org/packages/release/bioc/html/rtracklayer.html) and [`EnrichedHeatmap`](http://bioconductor.org/packages/release/bioc/html/EnrichedHeatmap.html). `rtraklayer` is useful for file I/O, while `EnrichedHeatmap` provides functionality to collect signal over specified genomic intervals (and plot heatmaps using the output). At the time of this writing, the Bioconductor version of `EnrichedHeatmap` is missing some bug fixes already provided by the development version. For that reason, installing the development version is recommended:

```
# Installing from GitHub, NOT Bioconductor
devtools::install_github("jokergoo/EnrichedHeatmap")
```

Pick one of the different recipes from the list below (or the pages list on the right hand side bar).

* [Load ChIP-seq data](https://github.com/hochwagenlab/hwglabr2/wiki/Load-ChIP-seq-data)
* [Signal at meta ORF](https://github.com/hochwagenlab/hwglabr2/wiki/Signal-at-meta-ORF)
* [Signal at summits](https://github.com/hochwagenlab/hwglabr2/wiki/Signal-at-summits)
* [Signal at centromeres](https://github.com/hochwagenlab/hwglabr2/wiki/Signal-at-centromeres)
* [Signal in asymmetric window around ORF start sites](https://github.com/hochwagenlab/hwglabr2/wiki/Signal-in-asymmetric-window-around-ORF-start-sites)