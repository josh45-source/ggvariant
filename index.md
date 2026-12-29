# ggvariant

ggvariant reads variant data from a VCF file or a plain data frame and
produces `ggplot2` plots for common tasks in variant review: lollipop
plots of variant position along a gene, consequence summaries by sample
or gene, mutational spectrum charts, and cohort-level comparisons such
as oncoprints and per-sample mutation burden. Every function accepts
either input format and returns a standard `ggplot` object, so the
result composes with any `ggplot2` layer, scale, or theme you already
use. Designed for both wet-lab biologists and experienced
bioinformaticians.

## Installation

Install the released version from CRAN:

``` r

install.packages("ggvariant")
```

Install the development version from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("josh45-source/ggvariant")
```

## Example

Read a VCF file and plot variant positions along a gene:

``` r

library(ggvariant)

vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
variants <- read_vcf(vcf_file)

plot_lollipop(variants, gene = "TP53")
```

![](reference/figures/README-example-1.png)

If your data is already in a data frame — a spreadsheet export, say,
rather than a VCF file —
[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md)
maps your column names onto the same tidy format instead.

## Overview

- **Reading and coercing variants** —
  [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  parses VCF v4.x files, including gzipped and multi-sample files, and
  extracts SnpEff (`ANN`), VEP (`CSQ`) or bcftools (`BCSQ`) annotations
  automatically. Other INFO fields can be added as columns with
  `info_fields`.
  [`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)
  reads the MAF files in which many cancer cohorts are shared.
  [`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md)
  remaps an existing data frame’s columns onto the same format.
- **Plots** —
  [`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md),
  [`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md),
  [`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md),
  [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
  (also
  [`plot_waterfall()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md),
  an alias for the same function), and
  [`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md).
- **Palettes and themes** —
  [`gv_palette()`](https://josh45-source.github.io/ggvariant/reference/gv_palette.md)
  and
  [`theme_ggvariant()`](https://josh45-source.github.io/ggvariant/reference/theme_ggvariant.md)
  expose the built-in colours and plot theme for reuse in plots you
  build yourself.

A few of the other plot types, on the same example data:

``` r

plot_consequence_summary(variants, group_by = "gene", top_n = 6)
```

![](reference/figures/README-consequence-summary-1.png)

``` r

plot_variant_spectrum(variants)
```

![](reference/figures/README-spectrum-1.png)

``` r

plot_oncoprint(variants, top_n = 6)
```

![](reference/figures/README-oncoprint-1.png)

See
[`vignette("ggvariant")`](https://josh45-source.github.io/ggvariant/articles/ggvariant.md)
for a full walkthrough — domain annotations, colouring by sample,
proportional and faceted views, interactive `plotly` output — or the
[function
reference](https://josh45-source.github.io/ggvariant/reference/) for
argument details.

## Customisation

Every function returns a standard `ggplot` object, so any `ggplot2`
layer, scale, or theme composes onto it directly:

``` r

library(ggplot2)

plot_lollipop(variants, gene = "KRAS") +
  scale_colour_brewer(palette = "Set2") +
  theme(legend.position = "bottom") +
  labs(subtitle = "KRAS mutations in cohort X")
```

![](reference/figures/README-customise-1.png)

## Roadmap

Planned work is tracked in the
[issues](https://github.com/josh45-source/ggvariant/issues) and
[milestones](https://github.com/josh45-source/ggvariant/milestones).
Ideas on the list:

96-class trinucleotide context spectrum, with `BSgenome` support

`plot_rainfall()` — kataegis / mutation density along the genome

`plot_copy_number()` — CNV segment visualisation

Shiny module for non-coding users

## Contributing

Pull requests are welcome. Please open an issue first to discuss
proposed changes. All contributions should include tests.

## Acknowledgements

The waterfall/oncoprint visualisation in v0.2.0 was suggested by Dr
Nour-al-dain Marzouka.

## License

MIT

## Citation

If you use `ggvariant` in your research, please cite it. Run
`citation("ggvariant")` for the reference to your installed version, or
use:

> Ayo, J. J. (2026). *ggvariant: Tidy, ggplot2-native visualization for
> genomic variants*. R package.
> <https://doi.org/10.32614/CRAN.package.ggvariant>
