# Changelog

## ggvariant (development version)

- `plot_consequence_summary(group_by = "gene")` reports the number of
  genes actually shown in the plot title. Gene summaries remain
  horizontal regardless of `flip`, as now documented
  ([\#30](https://github.com/josh45-source/ggvariant/issues/30)).

## ggvariant 0.3.0

This release reads MAF files, adds two plots of mutation patterns, and
corrects how
[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
handles several kinds of VCF file. **Some
[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
results change**; see “Bug fixes” for the files concerned.

### New features

#### Reading data

- New
  [`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)
  reads plain or gzipped MAF files, the format in which many cancer
  cohorts are shared
  ([\#18](https://github.com/josh45-source/ggvariant/issues/18)).
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  gains INFO field expansion: `info_fields` takes the names of INFO
  fields to add as columns, or `"all"`
  ([\#2](https://github.com/josh45-source/ggvariant/issues/2), thanks to
  M-Colley, [\#4](https://github.com/josh45-source/ggvariant/issues/4)).
  Fields declared `Number=A` are split so that each row of a
  multi-allelic site holds the value for its own allele.
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  gains an `annotation` argument: `"most_severe"` uses the most severe
  annotation of each allele, in Ensembl’s order, instead of the first
  one listed
  ([\#16](https://github.com/josh45-source/ggvariant/issues/16)).
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  reads consequences and genes from `bcftools csq` files (`BCSQ`)
  ([\#16](https://github.com/josh45-source/ggvariant/issues/16)).
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  adds `protein_pos` and `transcript` columns when the annotations
  contain them
  ([\#17](https://github.com/josh45-source/ggvariant/issues/17)).

#### Plots

- New
  [`plot_rainfall()`](https://josh45-source.github.io/ggvariant/reference/plot_rainfall.md)
  shows the distance between neighbouring mutations of one sample along
  the genome, which makes clusters (kataegis) visible
  ([\#19](https://github.com/josh45-source/ggvariant/issues/19)).
- [`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md)
  can draw the 96-class spectrum used for mutational signatures. The
  bases next to each variant come from a `context` column
  (`context = TRUE`) or from a reference genome such as a `BSgenome`
  (`genome =`)
  ([\#1](https://github.com/josh45-source/ggvariant/issues/1)).
- `plot_lollipop(position = "protein")` draws variants at their amino
  acid positions, so that they line up with protein domains
  ([\#17](https://github.com/josh45-source/ggvariant/issues/17)).
- [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
  and
  [`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md)
  gain a `cohort` argument that names every sample in the cohort, so
  that samples with no variants are shown too
  ([\#15](https://github.com/josh45-source/ggvariant/issues/15)).
- [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
  draws unaltered cells in light grey instead of leaving them blank
  ([\#15](https://github.com/josh45-source/ggvariant/issues/15)).

### Bug fixes

These change the result of
[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
on the files described. If you have used multi-allelic VCFs, VCFs
without a `GT` field, or VEP output with a custom field order, please
re-run your analysis.

- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  no longer attaches every allele of a multi-allelic site to every
  sample with a non-reference genotype. Each sample now gets only the
  alleles in its own genotype
  ([\#5](https://github.com/josh45-source/ggvariant/issues/5)).
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  now matches `ANN`/`CSQ` annotations to the ALT allele they describe,
  and reads the subfield order from the header instead of assuming it.
  If a record has both, `ANN` is used. Empty gene symbols become `NA`
  ([\#6](https://github.com/josh45-source/ggvariant/issues/6)).
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  no longer marks every sample as carrying a record that has no `GT`
  field, as in Strelka somatic calls. Such records are kept once with
  `sample = NA`, and a warning is given
  ([\#7](https://github.com/josh45-source/ggvariant/issues/7)).
- `read_vcf(samples = )` now errors on sample names that are not in the
  file, instead of ignoring the filter.
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  returns an empty `gvf` with a warning when no record passes the
  filter, instead of failing with a base R error. Records with no ALT
  allele are dropped, and symbolic alleles such as `<DEL>` are no longer
  classified by the length of their name
  ([\#8](https://github.com/josh45-source/ggvariant/issues/8)).
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  reads all of a file compressed with `bgzip`, instead of only its first
  block, in R 4.5 and older. Such files usually gave no variants
  ([\#29](https://github.com/josh45-source/ggvariant/issues/29)).

#### Plots

- `plot_lollipop(color_by = )` gives each category its own colour for
  any column other than `"consequence"`, instead of drawing every dot
  grey. On genomic positions, the x-axis now covers the variants instead
  of starting at 0. Domains on a different scale from the variants are
  left out with a warning
  ([\#10](https://github.com/josh45-source/ggvariant/issues/10)).
- [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
  shows MAF `Frame_Shift_Del` and `Frame_Shift_Ins` as frameshifts
  instead of `"Other"`. In all plots, compound terms such as
  `missense_variant&splice_region_variant` use their first, most severe
  term, and a missing consequence is shown as `"Unknown"`
  ([\#11](https://github.com/josh45-source/ggvariant/issues/11)).
- `plot_consequence_summary(position = "dodge")` draws one bar for
  labels that merge, with the correct height
  ([\#11](https://github.com/josh45-source/ggvariant/issues/11)).
- `gv_palette("consequence")` gains colours for `splice_donor_variant`,
  `splice_acceptor_variant`, `splice_region_variant` and `start_lost`
  ([\#11](https://github.com/josh45-source/ggvariant/issues/11)).
- [`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md)
  excludes alleles that are not A, C, G or T, accepts lowercase bases,
  and always shows all six classes
  ([\#12](https://github.com/josh45-source/ggvariant/issues/12)).

#### Data frames

- Factor columns are now read by their labels. Before,
  [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
  could show the wrong consequence for a gene
  ([\#12](https://github.com/josh45-source/ggvariant/issues/12)).
- [`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md)
  errors when a column that you name explicitly does not exist, instead
  of ignoring it
  ([\#12](https://github.com/josh45-source/ggvariant/issues/12)).
- Unknown sample names in the plot functions give a clear error, or a
  warning if other samples match. Variants with no sample are reported
  when a per-sample plot leaves them out
  ([\#12](https://github.com/josh45-source/ggvariant/issues/12)).
- [`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md)
  and
  [`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md)
  work with just their documented columns
  ([\#12](https://github.com/josh45-source/ggvariant/issues/12)).

### Documentation

- The introductory vignette covers
  [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
  and
  [`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md),
  and draws protein domains against real amino acid positions instead of
  rescaled genomic ones.
- The BRCA2 frameshift in the example VCF is now a one-base deletion. It
  was a substitution, which cannot cause a frameshift.

## ggvariant 0.2.0

CRAN release: 2026-08-21

### New features

- Added
  [`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
  /
  [`plot_waterfall()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md):
  a gene-by-sample mutation matrix (the same visualisation under the
  `ComplexHeatmap`/cBioPortal and `GenVisR`/`maftools` community names,
  respectively). Genes are ranked by descending number of altered
  samples; samples are ordered by the memo-sort/cascade algorithm for
  the characteristic staircase pattern. Multi-hit cells (a gene mutated
  more than once in one sample) render as a distinct `"Multi_Hit"`
  category. Supports an optional clinical annotation track from a
  sample-metadata data frame. Suggested by Nour-al-dain Marzouka.
- Added
  [`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md):
  a per-sample tumour mutational burden bar chart, raw counts or
  normalised to mutations/Mb.
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)’s
  `gvf` objects now have real
  [`print.gvf()`](https://josh45-source.github.io/ggvariant/reference/gvf-methods.md)
  and
  [`summary.gvf()`](https://josh45-source.github.io/ggvariant/reference/gvf-methods.md)
  methods, showing a compact header and consequence/ sample/chromosome
  breakdowns instead of a raw `data.frame` dump.

### Bug fixes

- **[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  no longer attaches a variant to a homozygous-reference (`"0/0"`)
  sample.** `.pivot_samples()`’s presence check only excluded literal
  missing-genotype codes, so every sample was pivoted in as carrying
  every variant regardless of its actual genotype on any multi-sample
  VCF. This affected every per-sample dimension of
  [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)’s
  output: `plot_lollipop(color_by = "sample")`,
  [`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md)’s
  per-sample bars, and both new sample-aware plots above. Predates this
  release entirely (present since 0.1.0)
  ([\#3](https://github.com/josh45-source/ggvariant/issues/3)).
- [`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md)’s
  `context`/`genome` arguments and
  [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)’s
  `info_fields` argument now abort with an informative error instead of
  being silently ignored. None of the three were actually implemented,
  despite being documented
  ([\#1](https://github.com/josh45-source/ggvariant/issues/1),
  [\#2](https://github.com/josh45-source/ggvariant/issues/2)).
- A VCF missing its `#CHROM` header line, or containing a data line with
  the wrong number of tab-separated fields, now aborts with a clear
  message instead of failing deep inside on an opaque base-R error.
- A nonexistent file path now aborts with a clear message instead of
  [`normalizePath()`](https://rdrr.io/r/base/normalizePath.html)’s
  base-R error.

### Performance

- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)’s
  `.parse_ann_csq()` (ANN/CSQ INFO field parsing) is now vectorised over
  the whole INFO column instead of looping row by row. ~8.75x faster in
  isolation on a synthetic 100,000-record VCF (8.05s -\> 0.92s); full
  [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  on the same file drops from 11.62s to 3.68s.

### Documentation

- Added a pkgdown site. The introductory vignette was renamed to
  `ggvariant.Rmd` to activate the “Get started” navbar convention, and
  three new articles (Gallery, interactive plots, customising with
  ggplot2) live in `vignettes/articles/` rather than the shipped
  vignettes, per R Packages’ guidance for graphics-heavy content.
- Removed stray scratch files (`Mutation 1.pdf`, `Rplot*.png`/`.pdf`,
  etc.) that were shipping inside the package tarball and triggering an
  `R CMD check` WARNING and NOTE.
- Added `R-CMD-check`, `test-coverage`, and `pkgdown` GitHub Actions
  workflows, and fixed the Codecov badge, which pointed at a nonexistent
  `main` branch.
- Test coverage increased from 68.12% to over 92%, including the first
  tests of malformed/edge-case input and the first `vdiffr` visual
  regression snapshots.

## ggvariant 0.1.0

CRAN release: 2026-02-27

- Initial CRAN release.
- [`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
  and
  [`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md)
  read VCF files or plain data frames into a tidy `gvf` object.
- [`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md),
  [`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md),
  and
  [`plot_variant_spectrum()`](https://josh45-source.github.io/ggvariant/reference/plot_variant_spectrum.md)
  provide `ggplot2`-native variant visualizations.
- [`gv_palette()`](https://josh45-source.github.io/ggvariant/reference/gv_palette.md)
  and
  [`theme_ggvariant()`](https://josh45-source.github.io/ggvariant/reference/theme_ggvariant.md)
  provide built-in colour palettes and a shared plot theme.
