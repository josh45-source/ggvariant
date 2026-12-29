#' Read a MAF file into a tidy variant data frame
#'
#' Reads a Mutation Annotation Format (MAF) file, the tab-separated format in
#' which many cancer cohorts are shared, into the same tidy `gvf` data frame
#' that [read_vcf()] returns.
#'
#' @param path Path to a `.maf`, `.maf.gz` or other tab-separated text file.
#' @param samples Character vector of tumour sample barcodes to keep. `NULL`
#'   (default) keeps all samples.
#' @param pass_only Logical. If `TRUE` (default) and the file has a `FILTER`
#'   column, only variants with `FILTER` equal to `"PASS"`, `"."` or empty are
#'   retained.
#' @param extra_cols Names of other MAF columns to keep, or `"all"`. `NULL`
#'   (default) keeps none. Columns that hold only numbers are converted to
#'   numeric.
#'
#' @return A `gvf` (genomic variant frame), a `data.frame` with one row per
#'   variant per sample and columns:
#'   \describe{
#'     \item{chrom}{Chromosome, from `Chromosome`}
#'     \item{pos}{Position (integer), from `Start_Position`}
#'     \item{ref}{Reference allele, `"-"` for an insertion}
#'     \item{alt}{Tumour allele, `"-"` for a deletion}
#'     \item{filter}{`FILTER`, if the file has it}
#'     \item{consequence}{`Variant_Classification`, as written in the file}
#'     \item{gene}{`Hugo_Symbol`, or `NA` where the file says `"Unknown"`}
#'     \item{sample}{`Tumor_Sample_Barcode`}
#'     \item{protein_pos}{Position of the first affected amino acid, if the file
#'       has any}
#'     \item{transcript}{`Transcript_ID`, if the file has any}
#'     \item{context}{Bases around the variant from `CONTEXT` or `flanking_bps`,
#'       if the file has any. Used by `plot_variant_spectrum(context = TRUE)`}
#'   }
#'   followed by any `extra_cols`.
#'
#' @details
#' Column names are matched regardless of case. `Chromosome`, `Start_Position`,
#' `Reference_Allele`, `Tumor_Seq_Allele2`, `Variant_Classification`,
#' `Hugo_Symbol` and `Tumor_Sample_Barcode` are required.
#'
#' **Alleles.** The variant allele is `Tumor_Seq_Allele2`, or
#' `Tumor_Seq_Allele1` in rows where the second allele is empty or equal to the
#' reference. Rows with no variant allele at all are removed with a message.
#'
#' **Protein positions** come from `Protein_position` where possible, and
#' otherwise from the first number in `HGVSp_Short`, `HGVSp` or
#' `Protein_Change`. Use them with `plot_lollipop(position = "protein")`.
#'
#' **Samples without mutations** are not listed in a MAF file. Name them in the
#' `cohort` argument of [plot_oncoprint()] and [plot_tmb()] to include them.
#'
#' @examples
#' maf_file <- system.file("extdata", "example.maf", package = "ggvariant")
#' variants <- read_maf(maf_file)
#' variants
#'
#' plot_oncoprint(variants)
#' plot_lollipop(variants, gene = "TP53", position = "protein",
#'               protein_length = 393)
#'
#' @references
#' National Cancer Institute, Genomic Data Commons. *GDC MAF Format*.
#' <https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/>
#'
#' @family ggvariant input
#' @export
read_maf <- function(path, samples = NULL, pass_only = TRUE,
                     extra_cols = NULL) {
  if (!file.exists(path))
    cli::cli_abort("File not found: {.path {path}}")

  maf <- .read_maf_table(path)

  required <- c("Chromosome", "Start_Position", "Reference_Allele",
                "Tumor_Seq_Allele2", "Variant_Classification", "Hugo_Symbol",
                "Tumor_Sample_Barcode")
  missing <- required[!tolower(required) %in% tolower(names(maf))]
  if (length(missing))
    cli::cli_abort(c(
      "{.file {basename(path)}} is not a MAF file {.fn read_maf} can use.",
      "x" = "Missing column{?s}: {.val {missing}}."
    ))
  extra_cols <- .match_maf_cols(extra_cols, names(maf), used = required)

  .check_samples(samples, unique(.maf_col(maf, "Tumor_Sample_Barcode")), "MAF")
  keep <- rep(TRUE, nrow(maf))
  if (!is.null(samples))
    keep <- .maf_col(maf, "Tumor_Sample_Barcode") %in% samples
  filter <- .maf_col(maf, "FILTER")
  if (pass_only && !is.null(filter)) {
    pass <- is.na(filter) | filter %in% c("PASS", ".")
    n_removed <- sum(keep & !pass)
    if (n_removed > 0)
      cli::cli_inform("Removed {n_removed} non-PASS variant{?s}.")
    keep <- keep & pass
  }
  maf <- maf[keep, , drop = FALSE]

  ref <- .maf_col(maf, "Reference_Allele")
  alt <- .maf_alt(ref, .maf_col(maf, "Tumor_Seq_Allele1"),
                  .maf_col(maf, "Tumor_Seq_Allele2"))
  if (anyNA(alt)) {
    cli::cli_inform("Removed {sum(is.na(alt))} row{?s} with no variant allele.")
    maf <- maf[!is.na(alt), , drop = FALSE]
    ref <- ref[!is.na(alt)]
    alt <- alt[!is.na(alt)]
  }
  if (nrow(maf) == 0L) cli::cli_warn("No variants to read.")

  start <- .maf_col(maf, "Start_Position")
  pos   <- suppressWarnings(as.integer(as.numeric(start)))
  if (anyNA(pos))
    cli::cli_abort(
      "{.field Start_Position} is not a number in {sum(is.na(pos))} row{?s}, \\
       for example {.val {start[is.na(pos)][1]}}."
    )
  gene <- .maf_col(maf, "Hugo_Symbol")
  gene[gene %in% "Unknown"] <- NA_character_

  out <- data.frame(chrom = .maf_col(maf, "Chromosome"), pos = pos, ref = ref,
                    alt = alt, stringsAsFactors = FALSE)
  out$filter      <- .maf_col(maf, "FILTER")
  out$consequence <- .maf_col(maf, "Variant_Classification")
  out$gene        <- gene
  out$sample      <- .maf_col(maf, "Tumor_Sample_Barcode")
  protein_pos <- .maf_protein_pos(maf)
  if (any(!is.na(protein_pos))) out$protein_pos <- protein_pos
  transcript <- .maf_col(maf, "Transcript_ID")
  if (any(!is.na(transcript))) out$transcript <- transcript
  context <- .maf_col(maf, "CONTEXT") %||% .maf_col(maf, "flanking_bps")
  if (any(!is.na(context))) out$context <- context

  if (length(extra_cols)) {
    extra <- lapply(maf[extra_cols], .numeric_if_possible)
    names(extra) <- utils::tail(make.unique(c(names(out), extra_cols)),
                                length(extra_cols))
    out[names(extra)] <- extra
  }

  class(out) <- c("gvf", "data.frame")
  validate_gvf(out)
  n_samples <- length(unique(out$sample))
  cli::cli_inform(
    "Loaded {nrow(out)} variant record{?s} from {n_samples} sample{?s}."
  )
  out
}

# All columns as character, with empty values as NA. Lines are split by hand
# because quotes and "#" are ordinary characters in a MAF.
.read_maf_table <- function(path) {
  lines <- .read_vcf_lines(path)
  lines <- lines[nzchar(lines)]
  first <- which(!startsWith(lines, "#"))[1]
  if (is.na(first))
    cli::cli_abort("{.file {basename(path)}} has no column names.")

  # The added field keeps empty values at the end of a line
  split_tabs <- function(x) strsplit(paste0(x, "\t."), "\t", fixed = TRUE)
  cols <- utils::head(split_tabs(lines[first])[[1]], -1L)
  body <- lines[seq_along(lines) > first]
  rows <- if (length(body)) split_tabs(body) else list()
  bad  <- which(lengths(rows) != length(cols) + 1L)
  if (length(bad))
    cli::cli_abort(
      "Malformed MAF: {length(bad)} row{?s} of {.file {basename(path)}} \\
       {?does/do} not have {length(cols)} columns like the header. The first \\
       is data row {bad[1]}."
    )
  maf <- lapply(seq_along(cols), function(i) {
    x <- vapply(rows, `[[`, character(1), i)
    x[!nzchar(x)] <- NA_character_
    x
  })
  names(maf) <- make.unique(cols)
  as.data.frame(maf, stringsAsFactors = FALSE, optional = TRUE)
}

# A MAF column by name, regardless of case. NULL if there is none.
.maf_col <- function(maf, name) {
  i <- match(tolower(name), tolower(names(maf)))
  if (is.na(i)) NULL else maf[[i]]
}

# The requested columns as they are spelled in the file.
.match_maf_cols <- function(cols, available, used) {
  if (is.null(cols)) return(NULL)
  if (identical(cols, "all"))
    return(available[!tolower(available) %in% tolower(
      c(used, "FILTER", "Transcript_ID", "CONTEXT")
    )])
  found <- match(tolower(cols), tolower(available))
  if (anyNA(found))
    cli::cli_abort(
      "{.arg extra_cols} not found in the MAF: {.val {cols[is.na(found)]}}."
    )
  unique(available[found])
}

# The tumour allele that differs from the reference, NA if neither does.
.maf_alt <- function(ref, allele1, allele2) {
  differs <- function(a) !is.na(a) & !(a %in% c(".", "?")) & !(a == ref & !is.na(ref))
  alt <- ifelse(differs(allele2), allele2, NA_character_)
  if (!is.null(allele1))
    alt <- ifelse(is.na(alt) & differs(allele1), allele1, alt)
  alt
}

.maf_protein_pos <- function(maf) {
  out <- .first_residue(.maf_col(maf, "Protein_position") %||%
                          rep(NA_character_, nrow(maf)))
  for (name in c("HGVSp_Short", "HGVSp", "Protein_Change")) {
    change <- .maf_col(maf, name)
    if (is.null(change)) next
    # Drop a leading "ENSP00000269305.4:", and skip values that are not protein
    # changes, such as "e7-1" for a splice site
    change <- sub("^.*p\\.", "p.", change)
    change[!grepl("^(p\\.|[(]?[A-Z*])", change)] <- NA_character_
    out <- ifelse(is.na(out), .first_residue(change), out)
  }
  out
}

.numeric_if_possible <- function(x) {
  num <- suppressWarnings(as.numeric(x))
  if (all(is.na(x)) || any(is.na(num) & !is.na(x))) x else num
}
