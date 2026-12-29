# ggvariant colour palettes

Access the built-in colour palettes used by `ggvariant` plot functions.

## Usage

``` r
gv_palette(type = c("consequence", "spectrum", "domain"), n = 8L)
```

## Arguments

- type:

  One of `"consequence"` (default), `"spectrum"`, or `"domain"`.

- n:

  Integer. For `"domain"`, the number of colours to generate.

## Value

A character vector of hex colour codes, named for `"consequence"` and
`"spectrum"`.

## Details

The `"consequence"` palette covers the most common VEP/SnpEff/MAF
consequence terms; any other term is standardised to an `"Other"` bucket
(its own entry in this palette) by plot functions rather than being
dropped.

## Examples

``` r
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
gv_palette("spectrum")
#>       C>A       C>G       C>T       T>A       T>C       T>G 
#> "#03BDEE" "#010101" "#E52926" "#CAC9C9" "#A0CE63" "#ECC7C5" 
```
