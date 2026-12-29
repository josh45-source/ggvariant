#' Consequence summary bar chart
#'
#' Summarises variant consequences (e.g. missense, frameshift, synonymous)
#' across one or more samples, producing a stacked or grouped bar chart.
#'
#' @inheritParams plot_lollipop
#' @param samples Character vector of sample names to include. `NULL` (default)
#'   uses all samples. Ignored if there is no `sample` column.
#' @param palette Named character vector of colours keyed by consequence.
#'   `NULL` uses the built-in `gv_palette("consequence")`.
#' @param group_by `"consequence"` (default) stacks bars by consequence per
#'   sample; `"gene"` stacks by gene per consequence.
#' @param top_n Integer. For `group_by = "gene"`, show only the top N genes by
#'   total variant count. Default `10`.
#' @param position `"stack"` (default) or `"fill"` (proportional) or
#'   `"dodge"`.
#' @param flip Logical. If `TRUE`, flips coordinates for horizontal bars.
#'   Default `FALSE`.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
#' variants <- read_vcf(vcf_file)
#'
#' # Consequence counts per sample
#' plot_consequence_summary(variants)
#'
#' # Proportional bars
#' plot_consequence_summary(variants, position = "fill")
#'
#' # Top 10 genes coloured by consequence
#' plot_consequence_summary(variants, group_by = "gene", top_n = 10)
#'
#' @family ggvariant plots
#' @seealso [plot_lollipop()], [plot_variant_spectrum()], [gv_palette()]
#' @export
plot_consequence_summary <- function(variants,
                                     samples    = NULL,
                                     group_by   = c("consequence", "gene"),
                                     top_n      = 10L,
                                     position   = c("stack", "fill", "dodge"),
                                     palette    = NULL,
                                     flip       = FALSE,
                                     interactive = FALSE) {

  group_by <- match.arg(group_by)
  position <- match.arg(position)
  variants <- .prepare_variants(variants, required = character())
  variants <- .ensure_consequence(variants)
  variants <- .filter_samples(variants, samples)
  if (nrow(variants) == 0)
    cli::cli_abort("No variants to plot.")

  pal <- .resolve_palette(palette)
  # Standardise before counting, so that labels which merge are counted together
  variants$consequence <- .consequence_label(variants$consequence,
                                             palette = palette)

  if (group_by == "consequence") {
    # X = sample (or "All" if no sample column), fill = consequence
    if (!"sample" %in% colnames(variants) || all(is.na(variants$sample))) {
      variants$sample <- "All variants"
    }
    counts <- .count_variants(.drop_unassigned(variants),
                              c("sample", "consequence"))

    # Order samples by total count
    sample_order <- names(sort(tapply(counts$n, counts$sample, sum),
                                decreasing = TRUE))
    counts$sample <- factor(counts$sample, levels = sample_order)

    p <- .consequence_bar_plot(
      counts, x_var = "sample", palette = pal, position = position,
      title  = "Variant consequence summary",
      x_lab  = "Sample",
      y_lab  = if (position == "fill") "Proportion" else "Count"
    )

  } else {
    # X = gene, fill = consequence — show top N genes
    if (!"gene" %in% colnames(variants) || all(is.na(variants$gene))) {
      cli::cli_abort("No {.val gene} column found; cannot use {.code group_by = 'gene'}.")
    }
    counts <- .count_variants(variants[!is.na(variants$gene), ],
                              c("gene", "consequence"))

    gene_totals  <- sort(tapply(counts$n, counts$gene, sum), decreasing = TRUE)
    top_genes    <- names(gene_totals)[seq_len(min(top_n, length(gene_totals)))]
    counts       <- counts[counts$gene %in% top_genes, ]
    counts$gene  <- factor(counts$gene, levels = rev(top_genes))

    p <- .consequence_bar_plot(
      counts, x_var = "gene", palette = pal, position = position,
      title  = paste0("Top ", top_n, " mutated genes"),
      x_lab  = "Gene",
      y_lab  = if (position == "fill") "Proportion" else "Count"
    ) + ggplot2::coord_flip()
    flip <- FALSE  # already flipped
  }

  p <- p + .ggvariant_theme()
  if (flip) p <- p + ggplot2::coord_flip()

  if (interactive) {
    .require_plotly()
    return(plotly::ggplotly(p))
  }
  p
}

# Shared ggplot scaffolding for both plot_consequence_summary() branches:
# geom_col() + scale_fill_manual() + labs(), varying only the x aesthetic,
# bar position, and text.
.consequence_bar_plot <- function(counts, x_var, palette, position,
                                   title, x_lab, y_lab) {
  ggplot2::ggplot(counts,
    ggplot2::aes(
      x    = .data[[x_var]],
      y    = .data$n,
      fill = .data$consequence
    )) +
    ggplot2::geom_col(position = position, width = 0.7) +
    ggplot2::scale_fill_manual(values = palette, name = "Consequence",
                               na.value = "grey70") +
    ggplot2::labs(title = title, x = x_lab, y = y_lab, fill = "Consequence")
}


#' Mutational spectrum (SBS) bar chart
#'
#' Plots the single-base substitution (SBS) spectrum — the relative frequency
#' of each of the 6 substitution classes (C>A, C>G, C>T, T>A, T>C, T>G) —
#' optionally broken down by trinucleotide context.
#'
#' @inheritParams plot_lollipop
#' @param variants A `gvf` object or compatible `data.frame` containing SNVs.
#'   Indels and alleles other than A, C, G and T are excluded.
#' @param sample Character. Sample name(s) to filter on. `NULL` uses all variants
#'   pooled (or facets by sample if `facet_by_sample = TRUE`).
#' @param context Logical. If `TRUE`, each substitution class is split by the
#'   bases on either side of the variant, giving the 96 classes used for
#'   mutational signatures. Default `FALSE`, which gives the 6 classes.
#' @param genome Reference genome to take the neighbouring bases from. One of:
#'   a `BSgenome` object, the name of an installed genome package (such as
#'   `"BSgenome.Hsapiens.UCSC.hg38"`), or a named set of sequences, for example
#'   a FASTA file read with `Biostrings::readDNAStringSet()`. Setting it implies
#'   `context = TRUE`. `NULL` (default) uses the `context` column of `variants`.
#' @param facet_by_sample Logical. If `TRUE`, facets the plot by sample.
#'   Default `FALSE`.
#' @param palette Named character vector with names matching substitution
#'   classes (`"C>A"`, `"C>G"`, etc.). `NULL` uses COSMIC-style colours.
#' @param normalize Logical. If `TRUE` (default), shows relative proportions.
#'   If `FALSE`, shows raw counts.
#'
#' @return A `ggplot` object (or a `plotly` object when `interactive = TRUE`).
#'
#' @details
#' **The `context` column** holds an odd number of bases with the variant in the
#' middle, such as `"ACG"` for a C with an A before and a G after it. Either
#' strand is accepted. [read_maf()] fills it in when the file has a `CONTEXT` or
#' `flanking_bps` column.
#'
#' **Reference check.** The middle base must match the reference allele. Variants
#' where it does not are excluded with a warning, and if that is more than half
#' of them, which usually means a different genome build, the plot stops with an
#' error. Chromosome names may differ in the `chr` prefix.
#'
#' The plot shows counts or proportions as they are. It does not correct for how
#' often each trinucleotide occurs in the genome or exome, and does not fit
#' mutational signatures; see the MutationalPatterns package for that.
#'
#' @examples
#' vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
#' variants <- read_vcf(vcf_file)
#'
#' # Basic 6-class SBS spectrum
#' plot_variant_spectrum(variants)
#'
#' # Faceted by sample
#' plot_variant_spectrum(variants, facet_by_sample = TRUE)
#'
#' # 96 classes, from a column with the neighbouring bases
#' snvs <- data.frame(
#'   ref     = c("C", "C", "G", "T"),
#'   alt     = c("T", "T", "A", "G"),
#'   context = c("ACG", "TCG", "CGT", "CTT")
#' )
#' plot_variant_spectrum(snvs, context = TRUE)
#'
#' \dontrun{
#' # 96 classes, from a reference genome package
#' plot_variant_spectrum(variants, genome = "BSgenome.Hsapiens.UCSC.hg19")
#' }
#'
#' @references
#' Alexandrov LB, Kim J, Haradhvala NJ, et al.; PCAWG Consortium (2020).
#' The repertoire of mutational signatures in human cancer. *Nature*,
#' 578(7793), 94-101. \doi{10.1038/s41586-020-1943-3}
#'
#' Blokzijl F, Janssen R, van Boxtel R, Cuppen E (2018).
#' MutationalPatterns: comprehensive genome-wide analysis of mutational
#' processes. *Genome Medicine*, 10(1), 33.
#' \doi{10.1186/s13073-018-0539-0}
#'
#' @family ggvariant plots
#' @seealso [plot_lollipop()], [plot_consequence_summary()], [gv_palette()]
#' @export
plot_variant_spectrum <- function(variants,
                                  sample          = NULL,
                                  context         = FALSE,
                                  genome          = NULL,
                                  facet_by_sample = FALSE,
                                  palette         = NULL,
                                  normalize       = TRUE,
                                  interactive     = FALSE) {

  context <- isTRUE(context) || !is.null(genome)

  variants <- .prepare_variants(variants, required = c("ref", "alt"))
  variants <- .filter_samples(variants, sample)

  # Keep SNVs only. Single-character placeholders ("-", "*", ".", "N") are not
  # substitutions.
  variants$ref <- toupper(variants$ref)
  variants$alt <- toupper(variants$alt)
  bases <- c("A", "C", "G", "T")
  snvs  <- variants[variants$ref %in% bases & variants$alt %in% bases &
                      variants$ref != variants$alt, ]
  n_dropped <- nrow(variants) - nrow(snvs)
  if (n_dropped > 0)
    cli::cli_inform("Excluded {n_dropped} non-SNV record{?s} from spectrum plot.")
  if (nrow(snvs) == 0)
    cli::cli_abort("No SNVs remaining after filtering.")

  if (context) {
    snvs$trinuc <- .snv_trinucleotide(snvs, genome)
    n_unknown   <- sum(is.na(snvs$trinuc))
    if (n_unknown == nrow(snvs))
      cli::cli_abort("The bases next to the variants are unknown for all SNVs.")
    if (n_unknown > 0)
      cli::cli_inform("Excluded {n_unknown} SNV{?s} without a usable context.")
    snvs <- snvs[!is.na(snvs$trinuc), ]
  }

  # Classify substitution class (pyrimidine-normalised)
  snvs$subst <- .classify_substitution(snvs$ref, snvs$alt)

  pal <- palette %||% .spectrum_palette()

  # Aggregate
  if (facet_by_sample && "sample" %in% colnames(snvs)) {
    if (all(is.na(snvs$sample))) snvs$sample <- "All variants"
    snvs <- .drop_unassigned(snvs)
  }
  group_vars <- if (facet_by_sample && "sample" %in% colnames(snvs))
    c("sample", "subst") else "subst"

  counts <- .count_variants(snvs, c(group_vars, if (context) "trinuc"))
  if (context) counts <- .complete_sbs96(counts)

  if (normalize) {
    if ("sample" %in% group_vars) {
      counts$freq <- ave(counts$n, counts$sample,
                         FUN = function(x) x / sum(x))
    } else {
      counts$freq <- counts$n / sum(counts$n)
    }
    y_var <- "freq"
    y_lab <- "Proportion"
  } else {
    y_var <- "n"
    y_lab <- "Count"
  }

  # Ensure all 6 classes are present
  all_subst <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
  counts$subst <- factor(counts$subst, levels = all_subst)

  x_var <- if (context) "trinuc" else "subst"
  p <- ggplot2::ggplot(counts,
         ggplot2::aes(
           x    = .data[[x_var]],
           y    = .data[[y_var]],
           fill = .data$subst
         )) +
    ggplot2::geom_col(width = 0.7, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
    ggplot2::scale_x_discrete(drop = context) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.05)),
      labels = if (normalize)
        scales::percent_format(accuracy = if (context) NULL else 1)
      else scales::comma
    ) +
    ggplot2::labs(
      title = "Mutational spectrum",
      x     = if (context) "Trinucleotide context" else "Substitution class",
      y     = y_lab
    ) +
    .ggvariant_theme()

  if (context) {
    rows <- if ("sample" %in% group_vars) ggplot2::vars(.data$sample)
    p <- p +
      ggplot2::facet_grid(rows = rows, cols = ggplot2::vars(.data$subst),
                          scales = "free") +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(size = 6, angle = 90, vjust = 0.5,
                                            hjust = 1, family = "mono"),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.spacing.x    = ggplot2::unit(3, "pt")
      )
  } else if ("sample" %in% group_vars) {
    p <- p + ggplot2::facet_wrap(~ sample, scales = "free_y")
  }

  if (interactive) {
    .require_plotly()
    return(plotly::ggplotly(p))
  }
  p
}
