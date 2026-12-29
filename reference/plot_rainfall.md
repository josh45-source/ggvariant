# Rainfall plot of the distance between neighbouring mutations

Plots every single-base substitution of one sample along the genome,
against its distance to the previous one on a log scale. Mutations that
lie close together show up as a vertical "shower" of low points, which
is how localised hypermutation (kataegis) is recognised.

## Usage

``` r
plot_rainfall(
  variants,
  sample = NULL,
  palette = NULL,
  title = NULL,
  interactive = FALSE
)
```

## Arguments

- variants:

  A `gvf` object from
  [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md),
  [`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)
  or
  [`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md),
  or any `data.frame` with columns `chrom`, `pos`, `ref` and `alt`, and
  optionally `sample`.

- sample:

  Character. The sample to plot. `NULL` (default) picks the sample with
  the most variants.

- palette:

  Named character vector with names matching substitution classes
  (`"C>A"`, `"C>G"`, etc.). `NULL` uses COSMIC-style colours.

- title:

  Character. Plot title. Defaults to the sample name.

- interactive:

  Logical. If `TRUE`, returns a `plotly` interactive plot (requires the
  `plotly` package).

## Value

A `ggplot` object (or a `plotly` object when `interactive = TRUE`).

## Details

Distances only mean something within one tumour, so the plot shows one
sample at a time. They are measured between neighbouring mutated
positions on the same chromosome. The first position of each chromosome
has no distance and is not drawn, and two changes at one position share
the same distance. Indels are left out, as in
[`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md).

Chromosomes are laid side by side in genome order, each as long as the
position of its last mutation, because the variants do not say how long
the chromosomes are.

A rainfall plot is most useful for whole genomes. In exomes and gene
panels, mutations are close together simply because only small regions
were sequenced.

## References

Nik-Zainal S, Alexandrov LB, Wedge DC, et al. (2012). Mutational
processes molding the genomes of 21 breast cancers. *Cell*, 149(5),
979-993.
[doi:10.1016/j.cell.2012.04.024](https://doi.org/10.1016/j.cell.2012.04.024)

## See also

[`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md),
[`gv_palette()`](https://josh45-source.github.io/ggvariant/reference/gv_palette.md)

Other ggvariant plots:
[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md),
[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md),
[`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md),
[`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md),
[`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md)

## Examples

``` r
# Scattered mutations on three chromosomes, with a cluster on chromosome 2
set.seed(1)
pos <- c(sample(1e8, 200), sample(1e8, 200), 4e7 + sample(5000, 40),
         sample(1e8, 200))
variants <- data.frame(
  chrom = rep(c("chr1", "chr2", "chr3"), c(200, 240, 200)),
  pos   = pos,
  ref   = "C",
  alt   = sample(c("A", "G", "T"), length(pos), replace = TRUE)
)
plot_rainfall(variants)

```
