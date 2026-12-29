# Read a VCF file into a tidy variant data frame

Parses a standard VCF (v4.x) file and returns a tidy `data.frame` (a
`gvf` object) that all `ggvariant` plotting functions accept. For users
who already have variant data in a plain `data.frame` or `tibble`, see
[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md).

## Usage

``` r
read_vcf(path, samples = NULL, pass_only = TRUE, info_fields = NULL)
```

## Arguments

- path:

  Path to a `.vcf` or `.vcf.gz` file.

- samples:

  Character vector of sample names to retain. `NULL` (default) keeps all
  samples. Names that are not in the VCF header are an error.

- pass_only:

  Logical. If `TRUE` (default), only variants with `FILTER` equal to
  `"PASS"` or `"."` are retained.

- info_fields:

  Character vector of INFO field IDs to expand into columns of the
  returned `gvf` object, or `"all"` to expand all INFO fields present in
  the file. `NULL` (default) adds no extra INFO columns (`ANN`/`CSQ`
  annotations are still parsed into `gene` and `consequence`). At
  multi-allelic sites, fields declared `Number=A` in the header (such as
  `AF`) are split so that each row holds the value for its own ALT
  allele.

## Value

A `gvf` (genomic variant frame) — a `data.frame` with columns:

- chrom:

  Chromosome (character)

- pos:

  Position (integer)

- ref:

  Reference allele

- alt:

  Alternate allele (multi-allelic sites are split into rows)

- qual:

  QUAL score (numeric)

- filter:

  FILTER field

- sample:

  Sample carrying the allele (NA if the VCF has no samples, or the
  record has no GT field to say which samples carry it)

- consequence:

  Variant consequence if ANN/CSQ INFO field is present

- gene:

  Gene symbol if ANN/CSQ INFO field is present

Additional columns are appended when `info_fields` is non-`NULL`.

## Details

**Multi-allelic sites** are split into one row per ALT allele. A sample
is attached to a row only if its genotype contains that specific allele.

**Annotations.** The order of the `ANN`/`CSQ` subfields is read from the
`##INFO` header line, falling back to the SnpEff/VEP default order. Each
row takes the first annotation listed for its own ALT allele.

**Records without genotypes.** Some callers (e.g. Strelka somatic calls)
write sample columns without a `GT` field. Those records do not say
which samples carry the variant, so they are kept once with
`sample = NA` and a warning is given.

Records with no alternate allele (`ALT` of `"."`) are dropped.

## References

Danecek P, Auton A, Abecasis G, et al.; 1000 Genomes Project Analysis
Group (2011). The variant call format and VCFtools. *Bioinformatics*,
27(15), 2156-2158.
[doi:10.1093/bioinformatics/btr330](https://doi.org/10.1093/bioinformatics/btr330)

Cingolani P, Platts A, Wang LL, et al. (2012). A program for annotating
and predicting the effects of single nucleotide polymorphisms, SnpEff:
SNPs in the genome of *Drosophila melanogaster* strain w1118; iso-2;
iso-3. *Fly*, 6(2), 80-92.
[doi:10.4161/fly.19695](https://doi.org/10.4161/fly.19695)

McLaren W, Gil L, Hunt SE, et al. (2016). The Ensembl Variant Effect
Predictor. *Genome Biology*, 17(1), 122.
[doi:10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)

## See also

[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md),
[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md),
[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md)

Other ggvariant input:
[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md)

## Examples

``` r
vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
variants <- read_vcf(vcf_file)
#> ℹ Reading VCF: example.vcf
#> ✔ Reading VCF: example.vcf [14ms]
#> 
#> Loaded 19 variant records across 7 chromosomes.
head(variants)
#> <gvf: 6 variants, 1 sample, 3 chromosomes, 4 genes>
#>   chrom      pos ref alt qual filter        consequence  gene   sample
#> 1 chr17  7577120   C   T  250   PASS   missense_variant  TP53 TUMOR_S1
#> 2 chr17  7578210   G   T   95   PASS        stop_gained  TP53 TUMOR_S1
#> 3 chr17  7579472   A   G  310   PASS synonymous_variant  TP53 TUMOR_S1
#> 4 chr13 32914437   G   A  175   PASS frameshift_variant BRCA2 TUMOR_S1
#> 5 chr17 41244000  AT   A  310   PASS frameshift_variant BRCA1 TUMOR_S1
#> 6  chr7 55242465   C   A   90   PASS synonymous_variant  EGFR TUMOR_S1
```
