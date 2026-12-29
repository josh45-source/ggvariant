#' ggvariant colour palettes
#'
#' Access the built-in colour palettes used by `ggvariant` plot functions.
#'
#' The `"consequence"` palette covers the most common VEP/SnpEff/MAF
#' consequence terms; any other term is standardised to an `"Other"` bucket
#' (its own entry in this palette) by plot functions rather than being
#' dropped.
#'
#' @param type One of `"consequence"` (default), `"spectrum"`, or `"domain"`.
#' @param n Integer. For `"domain"`, the number of colours to generate.
#'
#' @return A character vector of hex colour codes, named for `"consequence"`
#'   and `"spectrum"`.
#'
#' @examples
#' gv_palette("consequence")
#' gv_palette("spectrum")
#'
#' @export
gv_palette <- function(type = c("consequence", "spectrum", "domain"), n = 8L) {
  type <- match.arg(type)
  switch(type,
    consequence = .consequence_palette(),
    spectrum    = .spectrum_palette(),
    domain      = .domain_palette(n)
  )
}


#' ggvariant ggplot2 theme
#'
#' A clean, publication-ready theme based on `theme_minimal`. Applied
#' automatically by all `ggvariant` plot functions; export it to customise
#' further.
#'
#' @param base_size Base font size in pt. Default `12`.
#' @param base_family Base font family. Default `""` (system sans-serif).
#'
#' @return A `ggplot2` theme object.
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(mpg, wt)) + geom_point() + theme_ggvariant()
#'
#' @export
theme_ggvariant <- function(base_size = 12, base_family = "") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title        = ggplot2::element_text(face = "bold", size = base_size * 1.15,
                                                 margin = ggplot2::margin(b = 8)),
      axis.title        = ggplot2::element_text(size = base_size * 0.9, colour = "grey30"),
      axis.text         = ggplot2::element_text(size = base_size * 0.85),
      legend.title      = ggplot2::element_text(face = "bold", size = base_size * 0.9),
      legend.text       = ggplot2::element_text(size = base_size * 0.85),
      panel.grid.major  = ggplot2::element_line(colour = "grey92", linewidth = 0.4),
      panel.grid.minor  = ggplot2::element_blank(),
      panel.border      = ggplot2::element_blank(),
      strip.text        = ggplot2::element_text(face = "bold"),
      plot.margin       = ggplot2::margin(12, 12, 12, 12)
    )
}


# ── Internal colour helpers ───────────────────────────────────────────────────

.consequence_palette <- function() {
  # Inspired by Ensembl VEP consequence colours
  c(
    "missense_variant"         = "#FD8D3C",
    "missense"                 = "#FD8D3C",
    "Missense_Mutation"        = "#FD8D3C",
    "synonymous_variant"       = "#74C476",
    "synonymous"               = "#74C476",
    "Silent"                   = "#74C476",
    "frameshift_variant"       = "#E31A1C",
    "frameshift_deletion"      = "#E31A1C",
    "frameshift_insertion"     = "#FC4E2A",
    "stop_gained"              = "#800026",
    "Nonsense_Mutation"        = "#800026",
    "stop_lost"                = "#BD0026",
    "start_lost"               = "#CE1256",
    "splice_donor_variant"     = "#54278F",
    "splice_acceptor_variant"  = "#756BB1",
    "splice_region_variant"    = "#CBC9E2",
    "splice_site_variant"      = "#9E9AC8",
    "Splice_Site"              = "#9E9AC8",
    "inframe_insertion"        = "#6BAED6",
    "inframe_deletion"         = "#2171B5",
    "In_Frame_Del"             = "#2171B5",
    "In_Frame_Ins"             = "#6BAED6",
    "5_prime_UTR_variant"      = "#BCBDDC",
    "3_prime_UTR_variant"      = "#DADAEB",
    "intron_variant"           = "#D9D9D9",
    "SNV"                      = "#BDBDBD",
    "deletion"                 = "#41AB5D",
    "insertion"                = "#A1D99B",
    "MNV"                      = "#F768A1",
    "Other"                    = "#7F7F7F",
    "Unknown"                  = "#C7C7C7"
  )
}

.spectrum_palette <- function() {
  # COSMIC SBS colour scheme
  c(
    "C>A" = "#03BDEE",
    "C>G" = "#010101",
    "C>T" = "#E52926",
    "T>A" = "#CAC9C9",
    "T>C" = "#A0CE63",
    "T>G" = "#ECC7C5"
  )
}

.domain_palette <- function(n) {
  base <- c(
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2",
    "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7",
    "#9C755F", "#BAB0AC"
  )
  if (n <= length(base)) base[seq_len(n)]
  else grDevices::colorRampPalette(base)(n)
}


# ── Internal substitution helpers ─────────────────────────────────────────────

.classify_substitution <- function(ref, alt) {
  # Pyrimidine-normalise: if ref is purine (A/G), take complement
  purines <- ref %in% c("A", "G")
  ref_norm <- ref
  alt_norm <- alt
  ref_norm[purines] <- .complement(ref[purines])
  alt_norm[purines] <- .complement(alt[purines])
  paste0(ref_norm, ">", alt_norm)
}

.complement <- function(bases) {
  comp <- c(A = "T", T = "A", C = "G", G = "C")
  comp[bases]
}

# `known`: terms that pass through unchanged (after alias normalisation);
# everything else collapses to "Other". Defaults to the full set of names in
# .consequence_palette(), which keeps plot_consequence_summary()'s detailed
# per-class breakdown. Callers that want a coarser grouping (e.g.
# plot_oncoprint(), which only distinguishes a handful of core mutation
# types) pass a narrower set.
# `palette`: a caller-supplied palette. A term it names is kept as written when
# the palette has no entry for the unified label, so that a palette keyed by
# e.g. "Missense_Mutation" still applies.
.standardise_consequence <- function(x, known = names(.consequence_palette()),
                                     palette = NULL) {
  x <- as.character(x)
  # Map common aliases to a unified label for display
  lut <- c(
    "Missense_Mutation"  = "missense_variant",
    "missense"           = "missense_variant",
    "Silent"             = "synonymous_variant",
    "synonymous"         = "synonymous_variant",
    "Nonsense_Mutation"  = "stop_gained",
    "Nonstop_Mutation"   = "stop_lost",
    "Translation_Start_Site" = "start_lost",
    "Splice_Site"        = "splice_site_variant",
    "Splice_Region"      = "splice_region_variant",
    "5'UTR"              = "5_prime_UTR_variant",
    "3'UTR"              = "3_prime_UTR_variant",
    "Intron"             = "intron_variant",
    "Frame_Shift_Del"    = "frameshift_deletion",
    "Frame_Shift_Ins"    = "frameshift_insertion",
    "In_Frame_Del"       = "inframe_deletion",
    "In_Frame_Ins"       = "inframe_insertion"
  )
  # VEP and SnpEff join several terms with "&", most severe first
  compound    <- grepl("&", x, fixed = TRUE) & !(x %in% names(palette))
  x[compound] <- sub("&.*$", "", x[compound])

  alias <- unname(lut[x])
  keep  <- x %in% names(palette) & !(alias %in% names(palette))
  use   <- !is.na(alias) & !keep
  x[use] <- alias[use]
  # Any term that still isn't in `known` (e.g. a VEP/SnpEff consequence
  # outside the accepted set) collapses to the visible "Other" bucket rather
  # than falling through to an unmapped colour scale value, which ggplot2
  # silently renders as NA -- indistinguishable from a genuinely unmutated
  # cell. True missing consequence (NA) is left as NA; only
  # *present-but-unrecognised* values become "Other".
  x[!is.na(x) & !(x %in% known) & !keep] <- "Other"
  x
}

# Consequence labels for a plot: standardised, with missing ones made visible
# as "Unknown" rather than dropped.
.consequence_label <- function(x, ...) {
  x <- .standardise_consequence(x, ...)
  x[is.na(x)] <- "Unknown"
  x
}

# The default palette, or the caller's with fallback categories added.
.resolve_palette <- function(palette, extra = character()) {
  pal      <- palette %||% .consequence_palette()
  fallback <- c(.consequence_palette()[c("Other", "Unknown")], extra)
  c(pal, fallback[setdiff(names(fallback), names(pal))])
}

# The handful of core mutation types plot_oncoprint() distinguishes by
# colour; every other consequence term collapses to "Other" in its legend.
# ("Multi_Hit" is assigned upstream of .standardise_consequence() in
# .oncoprint_cells(), but is included here so it is never mistakenly
# re-collapsed if ever passed through.)
.oncoprint_known_consequences <- function() {
  c("missense_variant", "stop_gained", "frameshift_variant",
    "synonymous_variant", "Multi_Hit")
}

# plot_oncoprint() has a single frameshift category, so the MAF-derived
# insertion/deletion labels are merged into it.
.oncoprint_label <- function(x, palette = NULL) {
  x <- .standardise_consequence(x, palette = palette)
  x[x %in% c("frameshift_deletion", "frameshift_insertion")] <- "frameshift_variant"
  .consequence_label(x, known = .oncoprint_known_consequences(), palette = palette)
}


# ── Shared internal utilities ─────────────────────────────────────────────────

# Null-coalescing operator
`%||%` <- function(a, b) if (!is.null(a)) a else b

# `required`: the columns the calling plot cannot do without.
.prepare_variants <- function(x, required = c("pos", "ref", "alt")) {
  if (is.data.frame(x)) {
    missing  <- setdiff(required, colnames(x))
    if (length(missing))
      cli::cli_abort(
        "Data frame must contain columns {.val {required}}. Missing: {.val {missing}}."
      )
    x <- .factors_to_character(as.data.frame(x))
    class(x) <- c("gvf", "data.frame")
    return(x)
  }
  cli::cli_abort(
    "{.arg variants} must be a {.cls gvf} or {.cls data.frame}, not {.cls {class(x)}}."
  )
}

# Factor columns would otherwise be read as their integer codes.
.factors_to_character <- function(x) {
  cols <- intersect(
    c("chrom", "ref", "alt", "consequence", "gene", "sample", "transcript"),
    colnames(x)
  )
  is_fct <- vapply(cols, function(col) is.factor(x[[col]]), logical(1))
  for (col in cols[is_fct]) x[[col]] <- as.character(x[[col]])
  x
}

.ensure_consequence <- function(x) {
  if ("consequence" %in% colnames(x)) return(x)
  if (!all(c("ref", "alt") %in% colnames(x)))
    cli::cli_abort(
      "{.arg variants} must have a {.val consequence} column, or \\
       {.val ref} and {.val alt} to infer it from."
    )
  x$consequence <- .infer_consequence(x$ref, x$alt)
  x
}

# Rows for the requested samples. Unknown names warn if some others match, and
# abort if none do.
.filter_samples <- function(x, samples) {
  if (is.null(samples) || !"sample" %in% colnames(x)) return(x)
  unknown <- setdiff(samples, x$sample)
  if (length(unknown) == length(unique(samples)))
    cli::cli_abort("No samples remaining after filtering for {.val {samples}}.")
  .warn_unknown_samples(unknown)
  x[x$sample %in% samples, , drop = FALSE]
}

.warn_unknown_samples <- function(unknown) {
  if (length(unknown))
    cli::cli_warn("Sample{?s} not found in {.arg variants}: {.val {unknown}}.")
}

# Every sample to show: those with variants plus any others in the cohort.
.all_samples <- function(with_variants, cohort = NULL) {
  with_variants <- unique(with_variants)
  if (is.null(cohort)) return(sort(with_variants))
  cohort  <- unique(as.character(cohort[!is.na(cohort)]))
  outside <- setdiff(with_variants, cohort)
  if (length(outside))
    cli::cli_warn(c(
      "Sample{?s} with variants but not in {.arg cohort}: {.val {outside}}.",
      "i" = "{cli::qty(length(outside))}{?It is/They are} still shown. Check \\
             that the names match."
    ))
  sort(union(with_variants, cohort))
}

# Per-sample plots cannot place variants whose sample is unknown (e.g. records
# without genotypes).
.drop_unassigned <- function(x) {
  unassigned <- is.na(x$sample)
  if (any(unassigned) && !all(unassigned))
    cli::cli_inform("Left out {sum(unassigned)} variant{?s} with no sample.")
  x[!unassigned, , drop = FALSE]
}

# Single-base substitutions, with upper-case alleles. Single-character
# placeholders ("-", "*", ".", "N") are not substitutions. `plot` names the plot
# in the message.
.keep_snvs <- function(variants, plot) {
  variants$ref <- toupper(variants$ref)
  variants$alt <- toupper(variants$alt)
  bases <- c("A", "C", "G", "T")
  snvs  <- variants[variants$ref %in% bases & variants$alt %in% bases &
                      variants$ref != variants$alt, ]
  n_dropped <- nrow(variants) - nrow(snvs)
  if (n_dropped > 0)
    cli::cli_inform("Excluded {n_dropped} non-SNV record{?s} from {plot} plot.")
  if (nrow(snvs) == 0)
    cli::cli_abort("No SNVs remaining after filtering.")
  snvs
}

# Number of rows per combination of `vars`, as column `n`.
.count_variants <- function(x, vars) {
  stats::aggregate(
    list(n = rep(1L, nrow(x))), by = as.data.frame(x)[vars], FUN = sum
  )
}

.ggvariant_theme <- function() theme_ggvariant()

.label_case <- function(x) {
  gsub("_", " ", paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x))))
}

.require_plotly <- function() {
  if (!requireNamespace("plotly", quietly = TRUE))
    cli::cli_abort(
      "Package {.pkg plotly} is required for interactive plots. \\
       Install it with {.code install.packages('plotly')}."
    )
}
