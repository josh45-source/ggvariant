# Read a VCF file into a tidy variant data frame

Parses a standard VCF (v4.x) file and returns a tidy `data.frame` (a
`gvf` object) that all `ggvariant` plotting functions accept. For users
who already have variant data in a plain `data.frame` or `tibble`, see
[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md).

## Usage

``` r
read_vcf(
  path,
  samples = NULL,
  pass_only = TRUE,
  info_fields = NULL,
  annotation = c("first", "most_severe")
)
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
  the file. `NULL` (default) adds no extra INFO columns (`ANN`, `CSQ`
  and `BCSQ` annotations are still parsed into `gene` and
  `consequence`). At multi-allelic sites, fields declared `Number=A` in
  the header (such as `AF`) are split so that each row holds the value
  for its own ALT allele.

- annotation:

  Which annotation to use when an allele has several, for example one
  per transcript: `"first"` (default) takes the first one listed,
  `"most_severe"` the one whose consequence ranks highest in Ensembl's
  order of severity. `gene`, `consequence`, `protein_pos` and
  `transcript` all come from the chosen annotation.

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

  Variant consequence if an ANN, CSQ or BCSQ INFO field is present

- gene:

  Gene symbol if an ANN, CSQ or BCSQ INFO field is present

- protein_pos:

  Position of the first affected amino acid. Only present if the
  annotations of the file contain protein positions

- transcript:

  Transcript (or other feature) that the annotation refers to. Only
  present if the annotations of the file name one

Additional columns are appended when `info_fields` is non-`NULL`.

## Details

**Multi-allelic sites** are split into one row per ALT allele. A sample
is attached to a row only if its genotype contains that specific allele.

**Annotations** are read from SnpEff (`ANN`), VEP (`CSQ`) or
`bcftools csq` (`BCSQ`), in that order if a record has more than one.
The order of the subfields is read from the `##INFO` header line,
falling back to each tool's default. Each row takes an annotation of its
own ALT allele; `annotation` decides which one if there are several.

The short consequence names in `BCSQ` are converted to the terms that
VEP and SnpEff use, such as `missense_variant`. `bcftools csq` often
lists `splice_region` before the coding consequence of the same variant,
so `annotation = "most_severe"` is usually the better choice for its
files. It can also record which consequence applies to each haplotype of
a sample; this is not used.

**Protein positions** are counted along the transcript of the chosen
annotation, so they can only be compared between variants annotated on
the same `transcript`. See `position` in
[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md).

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

Danecek P, McCarthy SA (2017). BCFtools/csq: haplotype-aware variant
consequences. *Bioinformatics*, 33(13), 2037-2039.
[doi:10.1093/bioinformatics/btx100](https://doi.org/10.1093/bioinformatics/btx100)

## See also

[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md),
[`plot_lollipop()`](https://josh45-source.github.io/ggvariant/reference/plot_lollipop.md),
[`plot_consequence_summary()`](https://josh45-source.github.io/ggvariant/reference/plot_consequence_summary.md)

Other ggvariant input:
[`coerce_variants()`](https://josh45-source.github.io/ggvariant/reference/coerce_variants.md),
[`read_maf()`](https://josh45-source.github.io/ggvariant/reference/read_maf.md)

## Examples

``` r
vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
variants <- read_vcf(vcf_file)
#> ℹ Reading VCF: example.vcf
#> ✔ Reading VCF: example.vcf [18ms]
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

# Use the most severe annotation of each variant
variants <- read_vcf(vcf_file, annotation = "most_severe")
#> ℹ Reading VCF: example.vcf
#> ✔ Reading VCF: example.vcf [13ms]
#> 
#> Loaded 19 variant records across 7 chromosomes.
```
