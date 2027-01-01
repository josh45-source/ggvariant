# Lollipop plot of variants along a gene

Draws a lollipop (stem-and-dot) diagram showing variant positions along
a gene, coloured by consequence. Optionally overlays protein domain
annotations when domain boundaries are supplied.

## Usage

``` r
plot_lollipop(
  variants,
  gene = NULL,
  domains = NULL,
  color_by = "consequence",
  palette = NULL,
  protein_length = NULL,
  stack_dots = TRUE,
  title = NULL,
  interactive = FALSE,
  position = c("genomic", "protein")
)
```

## Arguments

- variants:

  A `gvf` object from
  [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  or
  [`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md),
  or any `data.frame` with columns `pos`, `consequence`, and optionally
  `gene`, `sample`, `ref` and `alt`.

- gene:

  Character. Gene to filter on. If `NULL` and `variants` contains a
  `gene` column, the most-mutated gene is chosen automatically.

- domains:

  A `data.frame` with columns `name`, `start`, `end` (amino acid
  positions) for domain annotation. `NULL` (default) omits domains. They
  must be on the same scale as the variants, so genomic positions need
  `position = "protein"`. Domains that lie entirely away from the
  variants, such as amino acid domains on genomic positions, are left
  out with a warning.

- color_by:

  Column name to use for dot colour. Default `"consequence"`. Set to
  `"sample"` to colour by sample instead.

- palette:

  Named character vector of colours for each category of `color_by`.
  `NULL` uses the built-in consequence palette, or generates one colour
  per category for any other column.

- protein_length:

  Integer. Total length of the protein in amino acids, used to scale the
  x-axis. If `NULL` (default), a protein is drawn up to the last variant
  or domain. With `position = "genomic"`, supplying it means that `pos`
  already holds amino acid positions, and the x-axis is labelled so.

- stack_dots:

  Logical. If `TRUE` (default), dots at the same position are stacked
  vertically (beeswarm-style) rather than overlapping.

- title:

  Character. Plot title. Defaults to the gene name.

- interactive:

  Logical. If `TRUE`, returns a `plotly` interactive plot (requires the
  `plotly` package).

- position:

  What to draw along the x-axis: `"genomic"` (default) uses the `pos`
  column, `"protein"` the amino acid positions in `protein_pos`, which
  [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  and
  [`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)
  take from the file (`pos` is then not needed). Variants with no
  protein position, such as intronic ones, are then left out with a
  message. A warning is given if the positions come from more than one
  `transcript`, because their numbering can differ.

## Value

A `ggplot` object (or a `plotly` object when `interactive = TRUE`).

## Details

`domains` accepts any protein domain boundaries you supply. Pfam
(Paysan-Lafosse et al. 2025) is one source for real domain coordinates,
rather than typing them by hand as in the `@examples` below.

## References

Paysan-Lafosse T, Andreeva A, Blum M, et al. (2025). The Pfam protein
families database: embracing AI/ML. *Nucleic Acids Research*, 53(D1),
D523-D534.
[doi:10.1093/nar/gkae997](https://doi.org/10.1093/nar/gkae997)

## See also

[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md),
[`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md),
[`gv_palette()`](https://josh45-source.github.io/ggvariant/reference/gv_palette.md)

Other ggvariant plots:
[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md),
[`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md),
[`plot_rainfall()`](https://josh45-source.github.io/ggvariant/reference/plot_rainfall.md),
[`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md),
[`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md)

## Examples

``` r
vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
variants <- read_vcf(vcf_file)
#> ℹ Reading VCF: example.vcf
#> ✔ Reading VCF: example.vcf [12ms]
#> 
#> Loaded 19 variant records across 7 chromosomes.

# Basic lollipop for the most-mutated gene
plot_lollipop(variants)
#> No gene specified; using most-mutated gene: "TP53"


# Specific gene
plot_lollipop(variants, gene = "TP53")


# With domain annotation: variants and domains in amino acid positions
tp53 <- data.frame(
  gene        = "TP53",
  protein_pos = c(175, 213, 248, 273),
  consequence = c("missense_variant", "stop_gained",
                  "missense_variant", "missense_variant")
)
tp53_domains <- data.frame(
  name  = c("Transactivation", "DNA-binding", "Tetramerization"),
  start = c(1, 102, 323),
  end   = c(67, 292, 356)
)
plot_lollipop(tp53, position = "protein", domains = tp53_domains,
              protein_length = 393)
#> No gene specified; using most-mutated gene: "TP53"

```
