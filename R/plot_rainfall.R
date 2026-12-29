#' Rainfall plot of the distance between neighbouring mutations
#'
#' Plots every single-base substitution of one sample along the genome, against
#' its distance to the previous one on a log scale. Mutations that lie close
#' together show up as a vertical "shower" of low points, which is how
#' localised hypermutation (kataegis) is recognised.
#'
#' @details
#' Distances only mean something within one tumour, so the plot shows one sample
#' at a time. They are measured between neighbouring mutated positions on the
#' same chromosome. The first position of each chromosome has no distance and is
#' not drawn, and two changes at one position share the same distance. Indels are
#' left out, as in [plot_variant_spectrum()].
#'
#' Chromosomes are laid side by side in genome order, each as long as the
#' position of its last mutation, because the variants do not say how long the
#' chromosomes are.
#'
#' A rainfall plot is most useful for whole genomes. In exomes and gene panels,
#' mutations are close together simply because only small regions were sequenced.
#'
#' @inheritParams plot_lollipop
#' @param variants A `gvf` object from [read_vcf()], [read_maf()] or
#'   [coerce_variants()], or any `data.frame` with columns `chrom`, `pos`, `ref`
#'   and `alt`, and optionally `sample`.
#' @param sample Character. The sample to plot. `NULL` (default) picks the
#'   sample with the most variants.
#' @param palette Named character vector with names matching substitution
#'   classes (`"C>A"`, `"C>G"`, etc.). `NULL` uses COSMIC-style colours.
#' @param title Character. Plot title. Defaults to the sample name.
#'
#' @return A `ggplot` object (or a `plotly` object when `interactive = TRUE`).
#'
#' @examples
#' # Scattered mutations on three chromosomes, with a cluster on chromosome 2
#' set.seed(1)
#' pos <- c(sample(1e8, 200), sample(1e8, 200), 4e7 + sample(5000, 40),
#'          sample(1e8, 200))
#' variants <- data.frame(
#'   chrom = rep(c("chr1", "chr2", "chr3"), c(200, 240, 200)),
#'   pos   = pos,
#'   ref   = "C",
#'   alt   = sample(c("A", "G", "T"), length(pos), replace = TRUE)
#' )
#' plot_rainfall(variants)
#'
#' @references
#' Nik-Zainal S, Alexandrov LB, Wedge DC, et al. (2012). Mutational processes
#' molding the genomes of 21 breast cancers. *Cell*, 149(5), 979-993.
#' \doi{10.1016/j.cell.2012.04.024}
#'
#' @family ggvariant plots
#' @seealso [plot_variant_spectrum()], [gv_palette()]
#' @export
plot_rainfall <- function(variants,
                          sample      = NULL,
                          palette     = NULL,
                          title       = NULL,
                          interactive = FALSE) {

  variants <- .prepare_variants(variants, c("chrom", "pos", "ref", "alt"))
  if (length(sample) > 1L)
    cli::cli_abort("{.arg sample} must be a single sample name.")
  if (is.null(sample)) sample <- .busiest_sample(variants)
  variants <- .filter_samples(variants, sample)

  snvs <- .keep_snvs(variants, "rainfall")
  snvs <- .mutation_distances(snvs)
  if (all(is.na(snvs$distance)))
    cli::cli_abort(
      "No chromosome has two or more mutated positions, so there are no \\
       distances to plot."
    )
  layout <- .genome_layout(snvs)
  snvs   <- snvs[!is.na(snvs$distance), ]
  snvs$x     <- snvs$pos + layout$offset[match(snvs$chrom, layout$chrom)]
  snvs$subst <- factor(.classify_substitution(snvs$ref, snvs$alt),
                       levels = names(.spectrum_palette()))

  p <- ggplot2::ggplot(snvs,
         ggplot2::aes(x = .data$x, y = .data$distance, colour = .data$subst,
                      text = .rainfall_tooltip(snvs))) +
    ggplot2::geom_vline(xintercept = layout$offset[-1], colour = "grey85",
                        linewidth = 0.3) +
    ggplot2::geom_point(size = 1, alpha = 0.8) +
    ggplot2::scale_colour_manual(values = palette %||% .spectrum_palette(),
                                 name = "Substitution") +
    ggplot2::scale_x_continuous(
      breaks = layout$offset + layout$length / 2,
      labels = sub("^chr", "", layout$chrom, ignore.case = TRUE),
      limits = c(0, sum(layout$length)),
      expand = ggplot2::expansion(mult = 0.01),
      guide  = ggplot2::guide_axis(check.overlap = TRUE)
    ) +
    ggplot2::scale_y_log10(labels = scales::comma) +
    ggplot2::labs(
      title  = title %||% sample %||% "Rainfall plot",
      x      = "Chromosome",
      y      = "Distance to previous mutation (bp)",
      colour = "Substitution"
    ) +
    .ggvariant_theme() +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank()
    )

  if (interactive) {
    .require_plotly()
    return(plotly::ggplotly(p, tooltip = "text"))
  }
  p
}

# ── Helpers ───────────────────────────────────────────────────────────────────

# The sample with the most variants, or NULL if no samples are named.
.busiest_sample <- function(variants) {
  if (!"sample" %in% colnames(variants) || all(is.na(variants$sample)))
    return(NULL)
  counts <- sort(table(variants$sample), decreasing = TRUE)
  if (length(counts) > 1L)
    cli::cli_inform(
      "No sample specified; using the one with the most variants: \\
       {.val {names(counts)[1]}}"
    )
  names(counts)[1]
}

# Sorted by chromosome and position, with the distance to the previous mutated
# position on the same chromosome (NA for the first one).
.mutation_distances <- function(snvs) {
  snvs <- snvs[!is.na(snvs$chrom) & !is.na(snvs$pos), ]
  snvs <- snvs[!duplicated(snvs[c("chrom", "pos", "ref", "alt")]), ]
  snvs <- snvs[order(match(snvs$chrom, .chrom_order(snvs$chrom)), snvs$pos), ]

  sites <- unique(as.data.frame(snvs)[c("chrom", "pos")])
  first <- !duplicated(sites$chrom)
  sites$distance <- c(NA, diff(sites$pos))
  sites$distance[first] <- NA
  snvs$distance <- sites$distance[
    match(paste(snvs$chrom, snvs$pos), paste(sites$chrom, sites$pos))
  ]
  snvs
}

# Unique chromosome names: 1, 2, ..., 22, X, Y, M, then the rest by name.
.chrom_order <- function(chrom) {
  chrom <- unique(as.character(chrom))
  key   <- toupper(sub("^chr", "", chrom, ignore.case = TRUE))
  num   <- suppressWarnings(as.numeric(key))
  other <- match(key, c("X", "Y", "M", "MT"))
  chrom[order(is.na(num), num, other, key)]
}

# Where each chromosome starts when they are laid end to end.
.genome_layout <- function(snvs) {
  chrom  <- .chrom_order(snvs$chrom)
  length <- vapply(chrom, function(k) as.numeric(max(snvs$pos[snvs$chrom == k])),
                   numeric(1), USE.NAMES = FALSE)
  data.frame(chrom = chrom, length = length,
             offset = c(0, cumsum(length)[-length(length)]),
             stringsAsFactors = FALSE)
}

.rainfall_tooltip <- function(df) {
  paste0(df$chrom, ":", scales::comma(df$pos, accuracy = 1), "<br>",
         "Change: ", df$ref, ">", df$alt, "<br>",
         "Distance: ", scales::comma(df$distance, accuracy = 1), " bp")
}
