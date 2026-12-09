# GSE121212 — Psoriasis and atopic dermatitis: heatmap and differential expression

R code to reproduce a heatmap of selected immune/keratinocyte genes and
DESeq2 differential expression (lesional psoriasis and lesional atopic
dermatitis vs. healthy skin) from the public skin RNA-seq dataset
[GSE121212](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121212).

## Requirements

- R 4.2.3 (package versions are pinned with `renv`; Bioconductor 3.16)

## Data

Download `GSE121212_readcount.txt.gz` from the
[GEO supplementary files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121212),
decompress it into the project folder, and create the CSV input:

```r
write.csv(read.delim("GSE121212_readcount.txt"), "GSE121212_readcount.csv")
```

## Usage

Open the project folder in R (or `GSE121212_psoriasis.Rproj` in RStudio), then:

```r
renv::restore()                        # install pinned package versions
source("GSE121212_analysis_final.R")   # run the analysis
```

Results are written to `GSE121212_outputs/`.

## Files

- `GSE121212_analysis_final.R` — main analysis
- `heatmap3.R` — `heatmap.3()` function (adapted from [Biostars](https://www.biostars.org/p/18211/))
- `genes.txt` — genes of interest and their functional category
- `renv.lock` — pinned R package versions
