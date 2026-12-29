# Read a MAF file into a tidy variant data frame

Reads a Mutation Annotation Format (MAF) file, the tab-separated format
in which many cancer cohorts are shared, into the same tidy `gvf` data
frame that
[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)
returns.

## Usage

``` r
read_maf(path, samples = NULL, pass_only = TRUE, extra_cols = NULL)
```

## Arguments

- path:

  Path to a `.maf`, `.maf.gz` or other tab-separated text file.

- samples:

  Character vector of tumour sample barcodes to keep. `NULL` (default)
  keeps all samples.

- pass_only:

  Logical. If `TRUE` (default) and the file has a `FILTER` column, only
  variants with `FILTER` equal to `"PASS"`, `"."` or empty are retained.

- extra_cols:

  Names of other MAF columns to keep, or `"all"`. `NULL` (default) keeps
  none. Columns that hold only numbers are converted to numeric.

## Value

A `gvf` (genomic variant frame), a `data.frame` with one row per variant
per sample and columns:

- chrom:

  Chromosome, from `Chromosome`

- pos:

  Position (integer), from `Start_Position`

- ref:

  Reference allele, `"-"` for an insertion

- alt:

  Tumour allele, `"-"` for a deletion

- filter:

  `FILTER`, if the file has it

- consequence:

  `Variant_Classification`, as written in the file

- gene:

  `Hugo_Symbol`, or `NA` where the file says `"Unknown"`

- sample:

  `Tumor_Sample_Barcode`

- protein_pos:

  Position of the first affected amino acid, if the file has any

- transcript:

  `Transcript_ID`, if the file has any

- context:

  Bases around the variant from `CONTEXT` or `flanking_bps`, if the file
  has any. Used by `plot_variant_spectrum(context = TRUE)`

followed by any `extra_cols`.

## Details

Column names are matched regardless of case. `Chromosome`,
`Start_Position`, `Reference_Allele`, `Tumor_Seq_Allele2`,
`Variant_Classification`, `Hugo_Symbol` and `Tumor_Sample_Barcode` are
required.

**Alleles.** The variant allele is `Tumor_Seq_Allele2`, or
`Tumor_Seq_Allele1` in rows where the second allele is empty or equal to
the reference. Rows with no variant allele at all are removed with a
message.

**Protein positions** come from `Protein_position` where possible, and
otherwise from the first number in `HGVSp_Short`, `HGVSp` or
`Protein_Change`. Use them with `plot_lollipop(position = "protein")`.

**Samples without mutations** are not listed in a MAF file. Name them in
the `cohort` argument of
[`plot_oncoprint()`](https://josh45-source.github.io/ggvariant/reference/plot_oncoprint.md)
and
[`plot_tmb()`](https://josh45-source.github.io/ggvariant/reference/plot_tmb.md)
to include them.

## References

National Cancer Institute, Genomic Data Commons. *GDC MAF Format*.
<https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/>

## See also

Other ggvariant input:
[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md),
[`read_vcf()`](https://josh45-source.github.io/ggvariant/reference/read_vcf.md)

## Examples

``` r
maf_file <- system.file("extdata", "example.maf", package = "ggvariant")
variants <- read_maf(maf_file)
#> Loaded 16 variant records from 8 samples.
variants
#> <gvf: 16 variants, 8 samples, 6 chromosomes, 7 genes>
#>   chrom       pos ref alt       consequence   gene      sample protein_pos
#> 1    17   7578406   C   T Missense_Mutation   TP53 PATIENT_S01         175
#> 2     3 178936091   G   A Missense_Mutation PIK3CA PATIENT_S01         545
#> 3    17   7577538   C   T Missense_Mutation   TP53 PATIENT_S02         248
#> 4    12  25398284   C   T Missense_Mutation   KRAS PATIENT_S02          12
#> 5    17   7577120   C   T Missense_Mutation   TP53 PATIENT_S03         273
#> 6     7  55259515   T   G Missense_Mutation   EGFR PATIENT_S03         858
#> # ... 10 more rows

plot_oncoprint(variants)

plot_lollipop(variants, gene = "TP53", position = "protein",
              protein_length = 393)

```
