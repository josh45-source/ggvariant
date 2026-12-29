#' Lollipop plot of variants along a gene
#'
#' Draws a lollipop (stem-and-dot) diagram showing variant positions along
#' a gene, coloured by consequence. Optionally overlays protein domain
#' annotations when domain boundaries are supplied.
#'
#' @details
#' `domains` accepts any protein domain boundaries you supply. Pfam
#' (Paysan-Lafosse et al. 2025) is one source for real domain coordinates,
#' rather than typing them by hand as in the `@examples` below.
#'
#' @param variants A `gvf` object from [read_vcf()] or [coerce_variants()],
#'   or any `data.frame` with columns `pos`, `consequence`, and optionally
#'   `gene`, `sample`, `ref` and `alt`. `position = "protein"` needs a
#'   `protein_pos` column instead of `pos`.
#' @param gene Character. Gene to filter on. If `NULL` and `variants` contains
#'   a `gene` column, the most-mutated gene is chosen automatically.
#' @param domains A `data.frame` with columns `name`, `start`, `end` (amino
#'   acid positions) for domain annotation. `NULL` (default) omits domains.
#'   They must be on the same scale as the variants, so genomic positions need
#'   `position = "protein"`. Domains that lie entirely away
#'   from the variants, such as amino acid domains on genomic positions, are
#'   left out with a warning.
#' @param color_by Column name to use for dot colour. Default `"consequence"`.
#'   Set to `"sample"` to colour by sample instead.
#' @param palette Named character vector of colours for each category of
#'   `color_by`. `NULL` uses the built-in consequence palette, or generates one
#'   colour per category for any other column.
#' @param protein_length Integer. Total length of the protein in amino acids,
#'   used to scale the x-axis. If `NULL` (default), a protein is drawn up to the
#'   last variant or domain. With `position = "genomic"`, supplying it means that
#'   `pos` already holds amino acid positions, and the x-axis is labelled so.
#' @param stack_dots Logical. If `TRUE` (default), dots at the same position
#'   are stacked vertically (beeswarm-style) rather than overlapping.
#' @param title Character. Plot title. Defaults to the gene name.
#' @param interactive Logical. If `TRUE`, returns a `plotly` interactive plot
#'   (requires the `plotly` package).
#' @param position What to draw along the x-axis: `"genomic"` (default) uses
#'   the `pos` column, `"protein"` the amino acid positions in `protein_pos`,
#'   which [read_vcf()] takes from the annotation. Variants with no protein
#'   position, such as intronic ones, are then left out with a message.
#'   A warning is given if the positions come from more than one `transcript`,
#'   because their numbering can differ.
#'
#' @return A `ggplot` object (or a `plotly` object when `interactive = TRUE`).
#'
#' @examples
#' vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
#' variants <- read_vcf(vcf_file)
#'
#' # Basic lollipop for the most-mutated gene
#' plot_lollipop(variants)
#'
#' # Specific gene
#' plot_lollipop(variants, gene = "TP53")
#'
#' # With domain annotation: variants and domains in amino acid positions
#' tp53 <- data.frame(
#'   gene        = "TP53",
#'   protein_pos = c(175, 213, 248, 273),
#'   consequence = c("missense_variant", "stop_gained",
#'                   "missense_variant", "missense_variant")
#' )
#' tp53_domains <- data.frame(
#'   name  = c("Transactivation", "DNA-binding", "Tetramerization"),
#'   start = c(1, 102, 323),
#'   end   = c(67, 292, 356)
#' )
#' plot_lollipop(tp53, position = "protein", domains = tp53_domains,
#'               protein_length = 393)
#'
#' @references
#' Paysan-Lafosse T, Andreeva A, Blum M, et al. (2025). The Pfam protein
#' families database: embracing AI/ML. *Nucleic Acids Research*, 53(D1),
#' D523-D534. \doi{10.1093/nar/gkae997}
#'
#' @family ggvariant plots
#' @seealso [plot_consequence_summary()], [plot_variant_spectrum()],
#'   [gv_palette()]
#' @export
plot_lollipop <- function(variants,
                          gene           = NULL,
                          domains        = NULL,
                          color_by       = "consequence",
                          palette        = NULL,
                          protein_length = NULL,
                          stack_dots     = TRUE,
                          title          = NULL,
                          interactive    = FALSE,
                          position       = c("genomic", "protein")) {

  position <- match.arg(position)
  if (position == "protein" && !"protein_pos" %in% colnames(variants))
    cli::cli_abort(c(
      "{.code position = \"protein\"} needs a {.field protein_pos} column.",
      "i" = "{.fn read_vcf} adds it if the file's annotations contain protein \\
             positions."
    ))
  variants <- .prepare_variants(
    variants, required = if (position == "protein") "protein_pos" else "pos"
  )
  if (color_by == "consequence") variants <- .ensure_consequence(variants)

  # Gene selection
  if (is.null(gene)) {
    if ("gene" %in% colnames(variants) && any(!is.na(variants$gene))) {
      gene <- names(sort(table(variants$gene), decreasing = TRUE))[1]
      cli::cli_inform("No gene specified; using most-mutated gene: {.val {gene}}")
    }
  }
  if (!is.null(gene) && "gene" %in% colnames(variants)) {
    variants <- variants[variants$gene == gene & !is.na(variants$gene), ]
  }
  if (nrow(variants) == 0)
    cli::cli_abort("No variants remaining after filtering for gene {.val {gene}}.")

  if (position == "protein") variants <- .use_protein_pos(variants)

  # Resolve colour column
  if (!color_by %in% colnames(variants))
    cli::cli_abort("Column {.val {color_by}} not found in variant data.")

  # `.colour` holds the displayed label; the original stays in the tooltip
  if (color_by == "consequence") {
    variants$.colour <- .consequence_label(variants$consequence,
                                           palette = palette)
    pal <- .resolve_palette(palette)
  } else {
    lvls <- sort(unique(variants[[color_by]]))
    variants$.colour <- factor(variants[[color_by]], levels = lvls)
    pal <- palette %||%
      stats::setNames(.domain_palette(length(lvls)), as.character(lvls))
  }

  # Stack / jitter y positions
  if (stack_dots) {
    variants <- .stack_positions(variants)
  } else {
    variants$y_pos <- 1L
  }

  if (!is.null(domains)) {
    .check_domain_df(domains)
    if (is.null(protein_length) && position == "genomic" &&
        !.domains_overlap(domains, variants$pos)) {
      cli::cli_warn(c(
        "{.arg domains} do not overlap the variant positions and are not drawn.",
        "i" = "Domains and variants must use the same scale. For amino acid \\
               domains, use {.code position = \"protein\"}."
      ))
      domains <- NULL
    }
  }
  if (position == "protein" && is.null(protein_length))
    protein_length <- max(variants$pos, domains$end, na.rm = TRUE)
  axis <- .lollipop_axis(variants$pos, protein_length, domains)
  plot_title <- title %||% if (!is.null(gene)) paste(gene, "variants") else "Variant lollipop"
  # A protein length is only meaningful if the positions are amino acids, so
  # giving one also marks `pos` as already rescaled by the caller.
  x_lab <- if (!is.null(protein_length)) "Amino acid position" else "Genomic position"

  p <- ggplot2::ggplot(variants,
         ggplot2::aes(x = .data$pos, y = .data$y_pos,
                      colour = .data$.colour,
                      text   = .lollipop_tooltip(variants))) +
    # Stems
    ggplot2::geom_segment(
      ggplot2::aes(xend = .data$pos, yend = 0),
      linewidth = 0.4, colour = "grey70"
    ) +
    # Dots
    ggplot2::geom_point(size = 3.5, alpha = 0.9) +
    # Protein backbone
    ggplot2::annotate("rect",
      xmin = axis$backbone[1], xmax = axis$backbone[2], ymin = -0.15, ymax = 0.15,
      fill = "#CCCCCC", colour = NA
    ) +
    ggplot2::scale_colour_manual(
      values = pal,
      name   = .label_case(color_by),
      na.value = "grey50"
    ) +
    ggplot2::scale_x_continuous(
      limits = axis$limits,
      expand = ggplot2::expansion(0),
      labels = scales::comma
    ) +
    ggplot2::scale_y_continuous(breaks = NULL) +
    ggplot2::labs(
      title  = plot_title,
      x      = x_lab,
      y      = NULL,
      # Keeps the legend title when the user replaces the colour scale
      colour = .label_case(color_by)
    ) +
    .ggvariant_theme()

  # Domain annotation layer
  if (!is.null(domains)) {
    domain_colors <- .domain_palette(nrow(domains))
    p <- p +
      ggplot2::geom_rect(
        data = domains,
        ggplot2::aes(
          xmin = .data$start, xmax = .data$end,
          ymin = -0.4, ymax = 0.4,
          fill = .data$name
        ),
        inherit.aes = FALSE, alpha = 0.7, colour = NA
      ) +
      ggplot2::scale_fill_manual(
        values = domain_colors,
        name   = "Domain"
      ) +
      ggplot2::geom_text(
        data = domains,
        ggplot2::aes(
          x     = (.data$start + .data$end) / 2,
          y     = 0,
          label = .data$name
        ),
        inherit.aes = FALSE,
        size = 2.8, fontface = "bold", colour = "white"
      )
  }

  if (interactive) {
    .require_plotly()
    return(plotly::ggplotly(p, tooltip = "text"))
  }
  p
}

# ── Helpers ───────────────────────────────────────────────────────────────────

# Puts the amino acid positions in `pos`, and drops variants without one.
.use_protein_pos <- function(variants) {
  if (!is.numeric(variants$protein_pos))
    cli::cli_abort("Column {.field protein_pos} must be numeric.")
  has_pos <- !is.na(variants$protein_pos)
  if (!any(has_pos))
    cli::cli_abort("None of the variants has a protein position.")
  if (!all(has_pos))
    cli::cli_inform(
      "Left out {sum(!has_pos)} variant{?s} with no protein position."
    )
  variants     <- variants[has_pos, , drop = FALSE]
  variants$pos <- variants$protein_pos

  transcripts <- unique(stats::na.omit(variants$transcript))
  if (length(transcripts) > 1L)
    cli::cli_warn(c(
      "Protein positions come from {length(transcripts)} transcripts, whose \\
       numbering can differ: {.val {transcripts}}.",
      "i" = "To compare positions, annotate the variants on one transcript per \\
             gene, such as the canonical one."
    ))
  variants
}

.stack_positions <- function(df) {
  df <- df[order(df$pos), ]
  df$y_pos <- stats::ave(df$pos, df$pos, FUN = function(x) seq_along(x))
  df$y_pos <- as.integer(df$y_pos)
  df
}

# x-axis limits and extent of the backbone. A protein is drawn in full, from 0
# to its length; genomic positions are drawn over the range they cover, since
# an axis starting at 0 would squeeze a whole gene into a single line.
.lollipop_axis <- function(pos, protein_length = NULL, domains = NULL) {
  if (!is.null(protein_length))
    return(list(limits = c(0, protein_length * 1.02),
                backbone = c(0, protein_length)))
  rng <- range(pos, domains$start, domains$end, na.rm = TRUE)
  pad <- max(diff(rng) * 0.05, 10)
  lim <- c(max(0, rng[1] - pad), rng[2] + pad)
  list(limits = lim, backbone = lim)
}

.domains_overlap <- function(domains, pos) {
  any(domains$start <= max(pos, na.rm = TRUE) &
        domains$end >= min(pos, na.rm = TRUE))
}

.check_domain_df <- function(d) {
  required <- c("name", "start", "end")
  missing  <- setdiff(required, colnames(d))
  if (length(missing))
    cli::cli_abort(
      "{.arg domains} must have columns {.val {required}}. \\
       Missing: {.val {missing}}."
    )
}

.lollipop_tooltip <- function(df) {
  paste0(
    "<b>", df$gene %||% "", "</b><br>",
    "Pos: ", df$pos, "<br>",
    if (all(c("ref", "alt") %in% colnames(df)))
      paste0("Change: ", df$ref, ">", df$alt, "<br>") else "",
    "Consequence: ", df$consequence,
    if ("sample" %in% colnames(df)) paste0("<br>Sample: ", df$sample) else ""
  )
}
