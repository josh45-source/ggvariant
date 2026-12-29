# Getting started with ggvariant

## Overview

This vignette walks through a complete `ggvariant` workflow: loading
variant data from a VCF file, a MAF file or a data frame, plotting
variant positions along a gene, summarising consequences across samples
and genes, visualising the mutational spectrum, and comparing samples
across a cohort. By the end you will have produced each of the package’s
core plot types against the bundled example data and know how to point
them at your own.

## Installation

``` r

# Install from CRAN
install.packages("ggvariant")

# Or install the development version from GitHub
# remotes::install_github("josh45-source/ggvariant")
```

``` r

library(ggvariant)
```

## Loading variant data

### Option 1: From a VCF file

[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
parses standard VCF v4.x files — including gzipped files and
multi-sample VCFs — and returns a tidy data frame called a `gvf` object.
Functional annotations from SnpEff (`ANN`), VEP (`CSQ`) or
`bcftools csq` (`BCSQ`) INFO fields are extracted automatically. A
variant often has several annotations, one per transcript. The first one
is used unless you set `annotation = "most_severe"`. The bundled file is
a small made-up example with two tumour samples.

``` r

vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
variants  <- read_vcf(vcf_file)
#> ℹ Reading VCF: example.vcf
#> ✔ Reading VCF: example.vcf [31ms]
#> 
#> Loaded 19 variant records across 7 chromosomes.

head(variants)
#> <gvf: 6 variants, 1 sample, 3 chromosomes, 4 genes>
#>   chrom      pos ref alt qual filter        consequence  gene   sample
#> 1 chr17  7577120   C   T  250   PASS   missense_variant  TP53 TUMOR_S1
#> 2 chr17  7578210   G   T   95   PASS        stop_gained  TP53 TUMOR_S1
#> 3 chr17  7579472   A   G  310   PASS synonymous_variant  TP53 TUMOR_S1
#> 4 chr13 32914437  GT   G  175   PASS frameshift_variant BRCA2 TUMOR_S1
#> 5 chr17 41244000  AT   A  310   PASS frameshift_variant BRCA1 TUMOR_S1
#> 6  chr7 55242465   C   A   90   PASS synonymous_variant  EGFR TUMOR_S1
```

The result is a plain data frame with one row per variant per sample,
with columns for chromosome, position, alleles, consequence, gene, and
sample name. Because it is a standard data frame, you can filter,
subset, and manipulate it with any R tools you already know.

### Option 2: From a MAF file

Many cancer cohorts, such as those of The Cancer Genome Atlas (TCGA),
are shared as MAF files.
[`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)
reads them into the same format:

``` r

maf_file <- system.file("extdata", "example.maf", package = "ggvariant")
cohort   <- read_maf(maf_file)
#> Loaded 16 variant records from 8 samples.
head(cohort)
#> <gvf: 6 variants, 3 samples, 4 chromosomes, 4 genes>
#>   chrom       pos ref alt       consequence   gene      sample protein_pos
#> 1    17   7578406   C   T Missense_Mutation   TP53 PATIENT_S01         175
#> 2     3 178936091   G   A Missense_Mutation PIK3CA PATIENT_S01         545
#> 3    17   7577538   C   T Missense_Mutation   TP53 PATIENT_S02         248
#> 4    12  25398284   C   T Missense_Mutation   KRAS PATIENT_S02          12
#> 5    17   7577120   C   T Missense_Mutation   TP53 PATIENT_S03         273
#> 6     7  55259515   T   G Missense_Mutation   EGFR PATIENT_S03         858
```

This bundled file is a small made-up cohort of well-known cancer
mutations. Protein positions are included, so
[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md)
can draw them directly:

``` r

plot_lollipop(cohort, gene = "TP53", position = "protein",
              protein_length = 393)
```

![](ggvariant_files/figure-html/maf-lollipop-1.png)

### Option 3: From a data frame or Excel export

If your variants are in a spreadsheet or the output of another tool, use
[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md)
to map your column names onto the format `ggvariant` expects. You only
need to specify the columns that differ from the defaults.

``` r

# Example: data exported from a custom pipeline or Excel
my_df <- read.csv("my_variants.csv")

variants <- coerce_variants(my_df,
  chrom       = "Chr",
  pos         = "Position",
  ref         = "Ref_Allele",
  alt         = "Alt_Allele",
  consequence = "Variant_Class",
  gene        = "Hugo_Symbol",
  sample      = "Tumor_Sample"
)
```

Any extra columns in your data frame are carried over automatically, so
you never lose information.

## Lollipop plot

The lollipop plot shows where variants fall along a gene, coloured by
consequence. It is particularly useful for identifying mutational
hotspots — positions that are recurrently mutated across samples.

``` r

plot_lollipop(variants, gene = "TP53")
```

![](ggvariant_files/figure-html/lollipop-basic-1.png)

### Adding protein domain annotations

Overlaying known protein domains helps interpret *where* variants fall
functionally. Provide a data frame with `name`, `start`, and `end`
columns in amino acid coordinates.

The variants must then be in amino acid coordinates too. A VCF holds
genomic positions, and these cannot simply be rescaled to a protein,
because genes contain introns and may lie on the reverse strand. If your
file was annotated with VEP, SnpEff or `bcftools csq`,
[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
takes the residue number from the annotation and stores it in
`protein_pos`. Use `position = "protein"` to plot it:

``` r

variants <- read_vcf("my_annotated.vcf")
plot_lollipop(variants, gene = "TP53", position = "protein")
```

The bundled example file has no protein positions, so here are four
well-known TP53 mutations with the column added by hand:

``` r

tp53 <- data.frame(
  gene        = "TP53",
  protein_pos = c(175, 213, 248, 273),  # R175H, R213*, R248Q, R273H
  consequence = c("missense_variant", "stop_gained",
                  "missense_variant", "missense_variant")
)

tp53_domains <- data.frame(
  name  = c("Transactivation", "DNA-binding", "Tetramerization"),
  start = c(1,   102, 323),
  end   = c(67,  292, 356)
)

plot_lollipop(tp53, position = "protein", domains = tp53_domains,
              protein_length = 393)
#> No gene specified; using most-mutated gene: "TP53"
```

![](ggvariant_files/figure-html/lollipop-domains-1.png)

`protein_length` draws the protein to its full length. Amino acids are
numbered along one transcript, so
[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md)
warns you if a gene’s positions come from several transcripts.

### Colouring by sample

To see which sample each variant comes from instead of its consequence,
change `color_by`:

``` r

plot_lollipop(variants, gene = "TP53", color_by = "sample")
```

![](ggvariant_files/figure-html/lollipop-sample-1.png)

### Customising further

Because every `ggvariant` function returns a standard `ggplot` object,
you can add any `ggplot2` layers on top:

``` r

library(ggplot2)

plot_lollipop(variants, gene = "KRAS") +
  labs(subtitle = "KRAS mutations across TUMOR_S1 and TUMOR_S2") +
  theme(legend.position = "bottom")
```

![](ggvariant_files/figure-html/lollipop-custom-1.png)

## Consequence summary

[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md)
gives an overview of what *types* of variants are present — missense,
frameshift, synonymous, and so on — broken down by sample or gene.

### By sample

``` r

plot_consequence_summary(variants)
```

![](ggvariant_files/figure-html/consequence-sample-1.png)

Each bar represents one sample, stacked by consequence type. This
immediately reveals whether two samples have similar or very different
mutational profiles.

### Proportional view

To compare samples with different total variant counts fairly, use
`position = "fill"`:

``` r

plot_consequence_summary(variants, position = "fill")
```

![](ggvariant_files/figure-html/consequence-fill-1.png)

### By gene

To see which genes carry the most variants and what types they are:

``` r

plot_consequence_summary(variants, group_by = "gene", top_n = 7)
```

![](ggvariant_files/figure-html/consequence-gene-1.png)

TP53 has the most variants in this example.

## Mutational spectrum

The mutational spectrum shows the relative frequency of each of the six
single-base substitution (SBS) classes — C\>A, C\>G, C\>T, T\>A, T\>C,
T\>G — normalised to the pyrimidine base (so A\>G is represented as
T\>C, matching COSMIC convention).

``` r

plot_variant_spectrum(variants)
#> Excluded 3 non-SNV records from spectrum plot.
```

![](ggvariant_files/figure-html/spectrum-1.png)

C\>T substitutions are the most common class in this example. In real
data, a strongly C\>T-dominant spectrum can point to processes such as
UV damage or age-related deamination, though interpreting a signature
reliably requires many more mutations than this small example contains.

### Faceted by sample

To compare mutational processes between samples side by side:

``` r

plot_variant_spectrum(variants, facet_by_sample = TRUE)
#> Excluded 3 non-SNV records from spectrum plot.
```

![](ggvariant_files/figure-html/spectrum-facet-1.png)

### The 96-class spectrum

Mutational signatures are defined on 96 classes: the six substitutions,
each split by the base before and after the variant. A VCF file does not
contain those neighbouring bases, so give
[`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md)
the reference genome your variants were called on. This needs a
`BSgenome` package from Bioconductor:

``` r

# BiocManager::install("BSgenome.Hsapiens.UCSC.hg38")
plot_variant_spectrum(variants, genome = "BSgenome.Hsapiens.UCSC.hg38")
```

If your data already has the neighbouring bases in a `context` column,
no genome is needed. MAF files often have them, and
[`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)
adds the column for you. Here are 300 simulated mutations, half of them
C\>T before a G, the pattern left by age-related deamination:

``` r

set.seed(1)
bases <- c("A", "C", "G", "T")
pick  <- function(n, from = bases) sample(from, n, replace = TRUE)
simulated <- data.frame(
  ref     = "C",
  alt     = c(rep("T", 150), pick(150, c("A", "G", "T"))),
  context = c(paste0(pick(150), "CG"), paste0(pick(150), "C", pick(150)))
)

plot_variant_spectrum(simulated, context = TRUE)
```

![](ggvariant_files/figure-html/spectrum-96-1.png)

## Clusters of mutations

[`plot_rainfall()`](https://josh45-source.github.io/ggvariant/reference/plot_rainfall.md)
shows how far each mutation of one sample is from the previous one. Most
lie far apart, so a group of low points marks a cluster of mutations,
known as kataegis. Here is a simulated genome with such a cluster on
chromosome 2:

``` r

set.seed(1)
pos <- c(sample(1e8, 200), sample(1e8, 200), 4e7 + sample(5000, 40),
         sample(1e8, 200))
simulated_genome <- data.frame(
  chrom = rep(c("chr1", "chr2", "chr3"), c(200, 240, 200)),
  pos   = pos,
  ref   = "C",
  alt   = sample(c("A", "G", "T"), length(pos), replace = TRUE)
)

plot_rainfall(simulated_genome)
```

![](ggvariant_files/figure-html/rainfall-1.png)

This works best for whole genomes. In an exome, mutations are close
together simply because only small regions were sequenced.

## Comparing samples

### Oncoprint

[`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
shows which genes are altered in which samples, with the most frequently
altered genes at the top.
[`plot_waterfall()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
is the same function under its other common name. A gene with more than
one variant in a sample is shown as `Multi_Hit`:

``` r

plot_oncoprint(variants, top_n = 6)
```

![](ggvariant_files/figure-html/oncoprint-1.png)

To add clinical data under the matrix, pass a data frame with a `sample`
column as `annotation`.

### Mutational burden

[`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md)
counts the variants in each sample. Give the size of the sequenced
region as `mb_size` to show mutations per megabase:

``` r

plot_tmb(variants, mb_size = 38)
```

![](ggvariant_files/figure-html/tmb-1.png)

Both plots only know about samples that have at least one variant. If
your cohort includes samples without any, name all of its samples in
`cohort` so that they are shown as well:

``` r

plot_tmb(variants, mb_size = 38,
         cohort = c("TUMOR_S1", "TUMOR_S2", "TUMOR_S3"))
```

![](ggvariant_files/figure-html/tmb-cohort-1.png)

## Interactive plots

All plot functions support `interactive = TRUE`, which wraps the output
in a `plotly` interactive plot. This is ideal for sharing with
collaborators who don’t use R — simply save as an HTML file and send it.

``` r

# Requires the plotly package
# install.packages("plotly")

p <- plot_lollipop(variants, gene = "TP53", interactive = TRUE)
p  # opens in RStudio viewer or browser
```

## Colour palettes and theming

### Access the built-in palettes

``` r

# See the consequence colour palette
gv_palette("consequence")
#>        missense_variant                missense       Missense_Mutation 
#>               "#FD8D3C"               "#FD8D3C"               "#FD8D3C" 
#>      synonymous_variant              synonymous                  Silent 
#>               "#74C476"               "#74C476"               "#74C476" 
#>      frameshift_variant     frameshift_deletion    frameshift_insertion 
#>               "#E31A1C"               "#E31A1C"               "#FC4E2A" 
#>             stop_gained       Nonsense_Mutation               stop_lost 
#>               "#800026"               "#800026"               "#BD0026" 
#>              start_lost    splice_donor_variant splice_acceptor_variant 
#>               "#CE1256"               "#54278F"               "#756BB1" 
#>   splice_region_variant     splice_site_variant             Splice_Site 
#>               "#CBC9E2"               "#9E9AC8"               "#9E9AC8" 
#>       inframe_insertion        inframe_deletion            In_Frame_Del 
#>               "#6BAED6"               "#2171B5"               "#2171B5" 
#>            In_Frame_Ins     5_prime_UTR_variant     3_prime_UTR_variant 
#>               "#6BAED6"               "#BCBDDC"               "#DADAEB" 
#>          intron_variant                     SNV                deletion 
#>               "#D9D9D9"               "#BDBDBD"               "#41AB5D" 
#>               insertion                     MNV                   Other 
#>               "#A1D99B"               "#F768A1"               "#7F7F7F" 
#>                 Unknown 
#>               "#C7C7C7"

# See the COSMIC SBS spectrum palette
gv_palette("spectrum")
#>       C>A       C>G       C>T       T>A       T>C       T>G 
#> "#03BDEE" "#010101" "#E52926" "#CAC9C9" "#A0CE63" "#ECC7C5"
```

### Apply the theme to your own plots

[`theme_ggvariant()`](https://josh45-source.github.io/ggvariant/reference/theme_ggvariant.md)
is exported so you can apply the same clean look to any ggplot2 figure
in your analysis:

``` r

ggplot(my_data, aes(x, y)) +
  geom_point() +
  theme_ggvariant()
```

## Summary

| Function | Input | Output |
|----|----|----|
| [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md) | VCF file path | `gvf` data frame |
| [`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md) | MAF file path | `gvf` data frame |
| [`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md) | Any data frame | `gvf` data frame |
| [`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md) | `gvf` + gene name | Lollipop `ggplot` |
| [`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md) | `gvf` | Stacked bar `ggplot` |
| [`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md) | `gvf` | SBS spectrum `ggplot` |
| [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md) / [`plot_waterfall()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md) | `gvf` | Gene-by-sample `ggplot` |
| [`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md) | `gvf` | Per-sample burden `ggplot` |
| [`plot_rainfall()`](https://josh45-source.github.io/ggvariant/reference/plot_rainfall.md) | `gvf` | Distance between mutations `ggplot` |
| [`gv_palette()`](https://josh45-source.github.io/ggvariant/reference/gv_palette.md) | palette type | Colour vector |
| [`theme_ggvariant()`](https://josh45-source.github.io/ggvariant/reference/theme_ggvariant.md) | — | `ggplot2` theme |

All plot functions return a `ggplot` object — extend them freely with
standard `ggplot2` syntax, and use `interactive = TRUE` with any of them
to get a `plotly` interactive version.

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] ggplot2_4.0.5        ggvariant_0.2.0.9000
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6       jsonlite_2.1.0     dplyr_1.2.1        compiler_4.6.2    
#>  [5] tidyselect_1.2.1   jquerylib_0.1.4    systemfonts_1.3.6  scales_1.4.0      
#>  [9] textshaping_1.1.0  yaml_2.3.12        fastmap_1.2.0      R6_2.6.1          
#> [13] labeling_0.4.3     generics_0.1.4     knitr_1.53         htmlwidgets_1.6.4 
#> [17] tibble_3.3.1       desc_1.4.3         bslib_0.12.0       pillar_1.11.1     
#> [21] RColorBrewer_1.1-3 rlang_1.3.0        cachem_1.1.0       xfun_0.64         
#> [25] fs_2.1.0           sass_0.5.0         S7_1.0.1           otel_0.3.0        
#> [29] cli_3.6.6          pkgdown_2.2.1      withr_3.0.3        magrittr_2.0.5    
#> [33] digest_0.6.39      grid_4.6.2         lifecycle_1.0.5    vctrs_0.7.4       
#> [37] evaluate_1.0.5     glue_1.8.1         farver_2.1.2       ragg_1.6.0        
#> [41] rmarkdown_2.33     tools_4.6.2        pkgconfig_2.0.3    htmltools_0.5.9
```
