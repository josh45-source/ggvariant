## R CMD check results

0 errors | 0 warnings | 0 notes

## Test environments

* Local: Linux, R 4.6.2
* GitHub Actions: Windows and macOS (R release), Ubuntu (R devel, release and
  oldrel-1)

## Summary of changes

ggvariant 0.3.0 is a minor release. Highlights:

  * New `read_maf()` (Mutation Annotation Format files) and `plot_rainfall()`
    (distance between neighbouring mutations).
  * `plot_variant_spectrum()` can draw the 96-class spectrum, and
    `plot_lollipop()` can use amino acid positions.
  * Fixed several bugs in `read_vcf()`. Results change for VCF files with
    multi-allelic sites, records without a GT field, or annotations in a
    non-default field order. NEWS.md describes which files are affected.

## Notes for the reviewer

  * The suggested package 'Biostrings' is on Bioconductor. It is used in one
    test, which is skipped if the package is not installed.
  * One example in `plot_variant_spectrum()` is in \dontrun{} because it needs a
    reference genome package from Bioconductor of several hundred megabytes.

## Downstream dependencies

There are no downstream dependencies for this package.
