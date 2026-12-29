# Mutational spectrum (SBS) bar chart

Plots the single-base substitution (SBS) spectrum — the relative
frequency of each of the 6 substitution classes (C\>A, C\>G, C\>T, T\>A,
T\>C, T\>G) — optionally broken down by trinucleotide context.

## Usage

``` r
plot_variant_spectrum(
  variants,
  sample = NULL,
  context = FALSE,
  genome = NULL,
  facet_by_sample = FALSE,
  palette = NULL,
  normalize = TRUE,
  interactive = FALSE
)
```

## Arguments

- variants:

  A `gvf` object or compatible `data.frame` containing SNVs. Indels and
  alleles other than A, C, G and T are excluded.

- sample:

  Character. Sample name(s) to filter on. `NULL` uses all variants
  pooled (or facets by sample if `facet_by_sample = TRUE`).

- context:

  Logical. If `TRUE`, each substitution class is split by the bases on
  either side of the variant, giving the 96 classes used for mutational
  signatures. Default `FALSE`, which gives the 6 classes.

- genome:

  Reference genome to take the neighbouring bases from. One of: a
  `BSgenome` object, the name of an installed genome package (such as
  `"BSgenome.Hsapiens.UCSC.hg38"`), or a named set of sequences, for
  example a FASTA file read with
  [`Biostrings::readDNAStringSet()`](https://rdrr.io/pkg/Biostrings/man/XStringSet-io.html).
  Setting it implies `context = TRUE`. `NULL` (default) uses the
  `context` column of `variants`.

- facet_by_sample:

  Logical. If `TRUE`, facets the plot by sample. Default `FALSE`.

- palette:

  Named character vector with names matching substitution classes
  (`"C>A"`, `"C>G"`, etc.). `NULL` uses COSMIC-style colours.

- normalize:

  Logical. If `TRUE` (default), shows relative proportions. If `FALSE`,
  shows raw counts.

- interactive:

  Logical. If `TRUE`, returns a `plotly` interactive plot (requires the
  `plotly` package).

## Value

A `ggplot` object (or a `plotly` object when `interactive = TRUE`).

## Details

**The `context` column** holds an odd number of bases with the variant
in the middle, such as `"ACG"` for a C with an A before and a G after
it. Either strand is accepted.
[`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)
fills it in when the file has a `CONTEXT` or `flanking_bps` column.

**Reference check.** The middle base must match the reference allele.
Variants where it does not are excluded with a warning, and if that is
more than half of them, which usually means a different genome build,
the plot stops with an error. Chromosome names may differ in the `chr`
prefix.

The plot shows counts or proportions as they are. It does not correct
for how often each trinucleotide occurs in the genome or exome, and does
not fit mutational signatures; see the MutationalPatterns package for
that.

## References

Alexandrov LB, Kim J, Haradhvala NJ, et al.; PCAWG Consortium (2020).
The repertoire of mutational signatures in human cancer. *Nature*,
578(7793), 94-101.
[doi:10.1038/s41586-020-1943-3](https://doi.org/10.1038/s41586-020-1943-3)

Blokzijl F, Janssen R, van Boxtel R, Cuppen E (2018).
MutationalPatterns: comprehensive genome-wide analysis of mutational
processes. *Genome Medicine*, 10(1), 33.
[doi:10.1186/s13073-018-0539-0](https://doi.org/10.1186/s13073-018-0539-0)

## See also

[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md),
[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md),
[`gv_palette()`](https://josh45-source.github.io/ggvariant/reference/gv_palette.md)

Other ggvariant plots:
[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md),
[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md),
[`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md),
[`plot_rainfall()`](https://josh45-source.github.io/ggvariant/reference/plot_rainfall.md),
[`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md)

## Examples

``` r
vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
variants <- read_vcf(vcf_file)
#> ℹ Reading VCF: example.vcf
#> ✔ Reading VCF: example.vcf [10ms]
#> 
#> Loaded 19 variant records across 7 chromosomes.

# Basic 6-class SBS spectrum
plot_variant_spectrum(variants)
#> Excluded 3 non-SNV records from spectrum plot.


# Faceted by sample
plot_variant_spectrum(variants, facet_by_sample = TRUE)
#> Excluded 3 non-SNV records from spectrum plot.


# 96 classes, from a column with the neighbouring bases
snvs <- data.frame(
  ref     = c("C", "C", "G", "T"),
  alt     = c("T", "T", "A", "G"),
  context = c("ACG", "TCG", "CGT", "CTT")
)
plot_variant_spectrum(snvs, context = TRUE)


if (FALSE) { # \dontrun{
# 96 classes, from a reference genome package
plot_variant_spectrum(variants, genome = "BSgenome.Hsapiens.UCSC.hg19")
} # }
```
