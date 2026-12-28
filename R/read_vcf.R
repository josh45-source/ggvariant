#' Read a VCF file into a tidy variant data frame
#'
#' Parses a standard VCF (v4.x) file and returns a tidy `data.frame` (a
#' `gvf` object) that all `ggvariant` plotting functions accept. For users
#' who already have variant data in a plain `data.frame` or `tibble`, see
#' [coerce_variants()].
#'
#' @param path Path to a `.vcf` or `.vcf.gz` file.
#' @param samples Character vector of sample names to retain. `NULL` (default)
#'   keeps all samples.
#' @param pass_only Logical. If `TRUE` (default), only variants with `FILTER`
#'   equal to `"PASS"` or `"."` are retained.
#' @param info_fields Character vector of INFO field IDs to expand into columns
#'   of the returned `gvf` object, or `"all"` to expand all INFO fields present
#'   in the file. `NULL` (default) adds no extra INFO columns (`ANN`/`CSQ`
#'   annotations are still parsed into `gene` and `consequence`).
#'
#' @return A `gvf` (genomic variant frame) — a `data.frame` with columns:
#'   \describe{
#'     \item{chrom}{Chromosome (character)}
#'     \item{pos}{Position (integer)}
#'     \item{ref}{Reference allele}
#'     \item{alt}{Alternate allele (multi-allelic sites are split into rows)}
#'     \item{qual}{QUAL score (numeric)}
#'     \item{filter}{FILTER field}
#'     \item{sample}{Sample name (NA for single-sample VCFs without GT field)}
#'     \item{consequence}{Variant consequence if ANN/CSQ INFO field is present}
#'     \item{gene}{Gene symbol if ANN/CSQ INFO field is present}
#'   }
#'   Additional columns are appended when `info_fields` is non-`NULL`.
#'
#' @examples
#' vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
#' variants <- read_vcf(vcf_file)
#' head(variants)
#'
#' @references
#' Danecek P, Auton A, Abecasis G, et al.; 1000 Genomes Project Analysis
#' Group (2011). The variant call format and VCFtools. *Bioinformatics*,
#' 27(15), 2156-2158. \doi{10.1093/bioinformatics/btr330}
#'
#' Cingolani P, Platts A, Wang LL, et al. (2012). A program for annotating
#' and predicting the effects of single nucleotide polymorphisms, SnpEff:
#' SNPs in the genome of *Drosophila melanogaster* strain w1118; iso-2;
#' iso-3. *Fly*, 6(2), 80-92. \doi{10.4161/fly.19695}
#'
#' McLaren W, Gil L, Hunt SE, et al. (2016). The Ensembl Variant Effect
#' Predictor. *Genome Biology*, 17(1), 122.
#' \doi{10.1186/s13059-016-0974-4}
#'
#' @family ggvariant input
#' @seealso [coerce_variants()], [plot_lollipop()], [plot_consequence_summary()]
#' @export
read_vcf <- function(path,
                     samples    = NULL,
                     pass_only  = TRUE,
                     info_fields = NULL) {

  info_fields <- .validate_info_fields(info_fields)

  if (!file.exists(path))
    cli::cli_abort("File not found: {.file {path}}.")
  path <- normalizePath(path, mustWork = TRUE)
  cli::cli_progress_step("Reading VCF: {.file {basename(path)}}")

  lines <- .read_vcf_lines(path)
  header_lines <- grep("^#", lines, value = TRUE)
  data_lines   <- lines[!grepl("^#", lines)]
  info_types   <- if (!is.null(info_fields)) .parse_info_header(header_lines) else character(0)

  if (length(data_lines) == 0L) {
    cli::cli_warn("VCF file contains no variant records.")
    out <- .empty_gvf()
    if (!is.null(info_fields)) {
      out <- .expand_info_fields(out, character(), info_fields, info_types)
    }
    return(out)
  }

  # Parse sample names from #CHROM header
  col_header <- tail(header_lines[grepl("^#CHROM", header_lines)], 1)
  if (length(col_header) == 0L)
    cli::cli_abort(
      "Malformed VCF: no {.code #CHROM} header line found in \\
       {.file {basename(path)}}."
    )
  col_names  <- strsplit(sub("^#", "", col_header), "\t")[[1]]
  fixed_cols <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
  sample_names_all <- setdiff(col_names, c(fixed_cols, "FORMAT"))

  # Parse body
  split_lines <- strsplit(data_lines, "\t")
  n_expected  <- length(col_names)
  bad         <- which(lengths(split_lines) != n_expected)
  if (length(bad) > 0)
    cli::cli_abort(
      "Malformed VCF: {cli::qty(length(bad))} data line{?s} {bad} of \\
       {.file {basename(path)}} {cli::qty(length(bad))} ha{?s/ve} the \\
       wrong number of tab-separated fields (expected {n_expected}, \\
       matching the {.code #CHROM} header)."
    )

  mat <- do.call(rbind, split_lines)
  colnames(mat) <- col_names[seq_len(ncol(mat))]
  df <- as.data.frame(mat, stringsAsFactors = FALSE)

  # Apply PASS filter
  if (pass_only) {
    keep <- df$FILTER %in% c("PASS", ".", "")
    n_removed <- sum(!keep)
    df <- df[keep, , drop = FALSE]
    if (n_removed > 0)
      cli::cli_inform("Removed {n_removed} non-PASS variant{?s}.")
  }

  # Split multi-allelic ALT into separate rows
  df <- .split_multiallelic(df)

  # Classify consequence from REF/ALT if no ANN present
  df$consequence <- .infer_consequence(df$REF, df$ALT)

  # Tidy columns
  out <- data.frame(
    chrom       = df$CHROM,
    pos         = as.integer(df$POS),
    ref         = df$REF,
    alt         = df$ALT,
    qual        = suppressWarnings(as.numeric(df$QUAL)),
    filter      = df$FILTER,
    consequence = df$consequence,
    gene        = NA_character_,
    sample      = NA_character_,
    stringsAsFactors = FALSE
  )

  # Expand ANN/CSQ if present
  if ("INFO" %in% colnames(df)) {
    out <- .parse_ann_csq(out, df$INFO)
    if (!is.null(info_fields)) {
      out <- .expand_info_fields(out, df$INFO, info_fields, info_types)
    }
  }

  # Pivot samples (if FORMAT/GT columns present)
  if (length(sample_names_all) > 0) {
    out <- .pivot_samples(out, df, sample_names_all, samples)
  }

  class(out) <- c("gvf", "data.frame")
  validate_gvf(out)
  cli::cli_progress_done()
  cli::cli_inform(
    "Loaded {nrow(out)} variant record{?s} across \\
     {length(unique(out$chrom))} chromosome{?s}."
  )
  out
}


#' Coerce a plain data frame to a `gvf` object
#'
#' If you already have variant data in a `data.frame` (e.g. exported from
#' Excel, a database, or another tool), use this function to prepare it for
#' use with `ggvariant` plotting functions.
#'
#' @param x A `data.frame` or `tibble`.
#' @param chrom Column name containing chromosome (default `"chrom"`).
#' @param pos Column name containing position (default `"pos"`).
#' @param ref Column name containing reference allele (default `"ref"`).
#' @param alt Column name containing alternate allele (default `"alt"`).
#' @param consequence Column name containing variant consequence annotation,
#'   e.g. `"Missense_Mutation"`. If `NULL`, consequence is inferred from
#'   REF/ALT lengths.
#' @param gene Column name containing gene symbol (default `"gene"`).
#' @param sample Column name containing sample identifier (default `"sample"`).
#'
#' @return A `gvf` object.
#'
#' @examples
#' df <- data.frame(
#'   chromosome = c("chr1", "chr1", "chr7"),
#'   position   = c(100200, 100350, 55249071),
#'   ref_allele = c("A", "G", "C"),
#'   alt_allele = c("T", "A", "T"),
#'   variant_class = c("missense_variant", "synonymous_variant", "missense_variant"),
#'   hugo_symbol = c("GENE1", "GENE1", "EGFR"),
#'   tumor_sample = c("S1", "S2", "S2")
#' )
#'
#' variants <- coerce_variants(df,
#'   chrom       = "chromosome",
#'   pos         = "position",
#'   ref         = "ref_allele",
#'   alt         = "alt_allele",
#'   consequence = "variant_class",
#'   gene        = "hugo_symbol",
#'   sample      = "tumor_sample"
#' )
#'
#' @family ggvariant input
#' @seealso [read_vcf()]
#' @export
coerce_variants <- function(x,
                            chrom       = "chrom",
                            pos         = "pos",
                            ref         = "ref",
                            alt         = "alt",
                            consequence = "consequence",
                            gene        = "gene",
                            sample      = "sample") {
  x <- as.data.frame(x)

  .check_col <- function(col, required = TRUE) {
    if (!is.null(col) && !col %in% colnames(x)) {
      if (required)
        cli::cli_abort("Column {.val {col}} not found in data frame.")
      else
        return(NULL)
    }
    col
  }

  chrom       <- .check_col(chrom)
  pos         <- .check_col(pos)
  ref         <- .check_col(ref)
  alt         <- .check_col(alt)
  consequence <- .check_col(consequence, required = FALSE)
  gene        <- .check_col(gene,        required = FALSE)
  sample      <- .check_col(sample,      required = FALSE)

  out <- data.frame(
    chrom  = x[[chrom]],
    pos    = as.integer(x[[pos]]),
    ref    = x[[ref]],
    alt    = x[[alt]],
    stringsAsFactors = FALSE
  )

  out$consequence <- if (!is.null(consequence)) x[[consequence]] else
    .infer_consequence(out$ref, out$alt)
  out$gene   <- if (!is.null(gene))   x[[gene]]   else NA_character_
  out$sample <- if (!is.null(sample)) x[[sample]] else NA_character_

  # Carry over any extra columns
  extra <- setdiff(colnames(x),
                   c(chrom, pos, ref, alt, consequence, gene, sample))
  if (length(extra)) out <- cbind(out, x[, extra, drop = FALSE])

  class(out) <- c("gvf", "data.frame")
  validate_gvf(out)
  out
}


# ── Internal helpers ──────────────────────────────────────────────────────────

.read_vcf_lines <- function(path) {
  if (grepl("\\.gz$", path)) {
    con <- gzcon(file(path, "rb"))
    on.exit(close(con))
    readLines(con, warn = FALSE)
  } else {
    readLines(path, warn = FALSE)
  }
}

.empty_gvf <- function() {
  out <- data.frame(
    chrom = character(), pos = integer(), ref = character(),
    alt = character(), qual = numeric(), filter = character(),
    consequence = character(), gene = character(), sample = character(),
    stringsAsFactors = FALSE
  )
  class(out) <- c("gvf", "data.frame")
  out
}

.split_multiallelic <- function(df) {
  needs_split <- grepl(",", df$ALT)
  if (!any(needs_split)) return(df)
  singles <- df[!needs_split, , drop = FALSE]
  multi   <- df[needs_split,  , drop = FALSE]
  split_rows <- lapply(seq_len(nrow(multi)), function(i) {
    row <- multi[i, , drop = FALSE]
    alts <- strsplit(row$ALT, ",")[[1]]
    rows <- row[rep(1, length(alts)), , drop = FALSE]
    rows$ALT <- alts
    rows
  })
  rbind(singles, do.call(rbind, split_rows))
}

.infer_consequence <- function(ref, alt) {
  ref_len <- nchar(ref)
  alt_len <- nchar(alt)
  ifelse(ref_len == 1 & alt_len == 1, "SNV",
    ifelse(ref_len > alt_len, "deletion",
      ifelse(alt_len > ref_len, "insertion", "MNV")))
}

.parse_ann_csq <- function(out, info_vec) {
  # Attempt to parse VEP CSQ or SnpEff ANN fields. Vectorised: every regex
  # step runs once over the whole vector rather than once per row.
  has_ann <- grepl("ANN=|CSQ=", info_vec)
  if (!any(has_ann)) return(out)

  # regexpr()/regmatches() on a full vector drop non-matching elements from
  # the result entirely, so results are written back via the match-position
  # mask rather than assumed to line up positionally. regexpr() returns NA
  # (not -1) for an NA input string, so the mask must exclude both.
  m    <- regexpr("(?:ANN|CSQ)=([^;]+)", info_vec, perl = TRUE)
  mask <- !is.na(m) & m != -1L
  vals <- rep(NA_character_, length(info_vec))
  vals[mask] <- regmatches(info_vec, m)

  vals  <- sub("^(?:ANN|CSQ)=", "", vals)
  first <- sub(",.*$", "", vals)          # first comma-separated annotation
  parts_list <- strsplit(first, "\\|")    # one call for the whole vector

  # ANN: [1]=allele [2]=effect [3]=impact [4]=gene
  # CSQ: order varies; we pick conservatively.
  # Out-of-range `[` indexing returns NA, so short/NA entries need no
  # special-casing here.
  gene <- vapply(parts_list, `[`, character(1), 4)
  csq  <- vapply(parts_list, `[`, character(1), 2)

  out$gene[is.na(out$gene)] <- gene[is.na(out$gene)]
  out$consequence <- ifelse(!is.na(csq), csq, out$consequence)
  out
}

.validate_info_fields <- function(info_fields) {
  if (is.null(info_fields)) return(NULL)
  if (!is.character(info_fields)) {
    cli::cli_abort(
      "{.arg info_fields} must be a character vector or {.code NULL}, \\
       not {.cls {class(info_fields)}}."
    )
  }
  fields <- unique(info_fields[!is.na(info_fields) & nzchar(info_fields)])
  if (length(fields) == 0L) return(NULL)
  fields
}

.parse_info_header <- function(header_lines) {
  info_lines <- header_lines[grepl("^##INFO=<", header_lines)]
  if (length(info_lines) == 0L) return(character(0))
  # Strip quoted strings (such as Description="...") before extracting ID/Type
  # so commas or key=value text inside descriptions cannot interfere.
  stripped <- gsub('"([^"\\\\]|\\\\.)*"', '""', info_lines, perl = TRUE)
  ids   <- .extract_header_attr(stripped, "ID")
  types <- .extract_header_attr(stripped, "Type")
  valid <- !is.na(ids) & nzchar(ids)
  stats::setNames(types[valid], ids[valid])
}

.extract_header_attr <- function(lines, attr_name) {
  pattern <- paste0("(?:^|<|,)", attr_name, "=([^,>]+)")
  m <- regexpr(pattern, lines, perl = TRUE)
  out <- rep(NA_character_, length(lines))
  mask <- !is.na(m) & m != -1L
  if (any(mask)) {
    matched <- regmatches(lines, m)
    out[mask] <- sub(paste0("^.*?", attr_name, "="), "", matched)
  }
  out
}

.expand_info_fields <- function(out, info_vec, info_fields,
                                info_types = character(0)) {
  n <- nrow(out)
  expand_all <- "all" %in% info_fields
  explicit_fields <- setdiff(info_fields, "all")

  if (n == 0L) {
    for (k in explicit_fields) {
      col_name <- .resolve_info_col_name(k, colnames(out))
      out[[col_name]] <- .empty_info_col(unname(info_types[k]))
    }
    return(out)
  }

  tokens    <- strsplit(info_vec, ";", fixed = TRUE)
  lens      <- lengths(tokens)
  row_idx   <- rep.int(seq_len(n), lens)
  flat_toks <- unlist(tokens, use.names = FALSE)

  eq_pos <- regexpr("=", flat_toks, fixed = TRUE)
  has_eq <- !is.na(eq_pos) & eq_pos > 0L

  keys <- flat_toks
  if (any(has_eq)) {
    keys[has_eq] <- substr(flat_toks[has_eq], 1L, eq_pos[has_eq] - 1L)
  }
  vals <- rep(NA_character_, length(flat_toks))
  if (any(has_eq)) {
    vals[has_eq] <- substr(
      flat_toks[has_eq],
      eq_pos[has_eq] + 1L,
      nchar(flat_toks[has_eq])
    )
  }

  valid_tok <- !is.na(keys) & keys != "." & nzchar(keys)
  keys    <- keys[valid_tok]
  vals    <- vals[valid_tok]
  has_eq  <- has_eq[valid_tok]
  row_idx <- row_idx[valid_tok]

  if (expand_all) {
    observed_keys <- unique(keys)
    hdr_keys <- intersect(names(info_types), observed_keys)
    target_keys <- unique(c(hdr_keys, observed_keys, explicit_fields))
  } else {
    target_keys <- explicit_fields
  }

  if (length(target_keys) == 0L) return(out)

  na_info <- is.na(info_vec)
  for (k in target_keys) {
    col_name <- .resolve_info_col_name(k, colnames(out))
    sel <- which(keys == k)
    r <- row_idx[sel]
    if (anyDuplicated(r)) {
      keep <- !duplicated(r)
      sel <- sel[keep]
      r <- r[keep]
    }

    htype <- unname(info_types[k])
    is_flag <- identical(htype, "Flag") ||
      (is.na(htype) && length(sel) > 0L && !any(has_eq[sel]))

    if (is_flag) {
      col <- rep(FALSE, n)
      col[na_info] <- NA
      if (length(sel) > 0L) {
        flag_vals <- rep(TRUE, length(sel))
        eq_sel <- has_eq[sel]
        if (any(eq_sel)) {
          flag_vals[eq_sel] <- !(tolower(vals[sel[eq_sel]]) %in%
            c("0", "false", "f", "."))
        }
        col[r] <- flag_vals
      }
    } else {
      col <- rep(NA_character_, n)
      if (length(sel) > 0L) {
        v <- vals[sel]
        v[v == "." | !nzchar(v)] <- NA_character_
        col[r] <- v
      }
      col <- .coerce_info_column(col, htype)
    }

    out[[col_name]] <- col
  }

  out
}

.resolve_info_col_name <- function(key, existing_cols) {
  if (!key %in% existing_cols) return(key)
  candidate <- paste0("info_", key)
  while (candidate %in% existing_cols) {
    candidate <- paste0("info_", candidate)
  }
  cli::cli_warn(
    "INFO field {.val {key}} collides with an existing {.cls gvf} column; \\
     storing as {.val {candidate}}."
  )
  candidate
}

.empty_info_col <- function(htype) {
  if (identical(htype, "Flag"))    return(logical())
  if (identical(htype, "Integer")) return(integer())
  if (identical(htype, "Float"))   return(numeric())
  character()
}

.coerce_info_column <- function(vals, header_type = NA_character_) {
  non_na <- vals[!is.na(vals)]

  if (identical(header_type, "Integer")) {
    if (length(non_na) == 0L) return(rep(NA_integer_, length(vals)))
    if (all(grepl("^-?[0-9]+$", non_na))) return(.to_integer_or_numeric(vals))
    return(vals)
  }

  if (identical(header_type, "Float")) {
    if (length(non_na) == 0L) return(rep(NA_real_, length(vals)))
    if (all(.is_numeric_string(non_na) | grepl("^(?:[+-]?Inf|NaN)$", non_na))) {
      return(as.numeric(vals))
    }
    return(vals)
  }

  if (header_type %in% c("String", "Character")) {
    return(vals)
  }

  if (length(non_na) == 0L) return(vals)
  if (all(grepl("^-?(?:0|[1-9][0-9]*)$", non_na))) {
    return(.to_integer_or_numeric(vals))
  }
  if (all(.is_numeric_string(non_na))) {
    return(as.numeric(vals))
  }
  vals
}

.to_integer_or_numeric <- function(vals) {
  parsed <- suppressWarnings(as.integer(vals))
  if (!any(is.na(parsed) & !is.na(vals))) return(parsed)
  as.numeric(vals)
}

.is_numeric_string <- function(x) {
  grepl(
    "^-?(?:(?:0|[1-9][0-9]*)(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?$",
    x
  )
}

.pivot_samples <- function(out, df, sample_names_all, keep_samples) {
  if (!is.null(keep_samples))
    sample_names_all <- intersect(sample_names_all, keep_samples)
  if (length(sample_names_all) == 0) return(out)

  rows <- lapply(sample_names_all, function(sname) {
    s_col <- df[[sname]]
    present <- .gt_has_alt(s_col)
    sub <- out[present, , drop = FALSE]
    # A scalar assignment to an *existing* column of a 0-row data.frame
    # errors in base R ("replacement has 1 row, data has 0"); explicit
    # rep() avoids relying on scalar recycling into a possibly-empty target.
    sub$sample <- rep(sname, nrow(sub))
    sub
  })
  do.call(rbind, rows)
}

# A sample "carries" a variant only if its GT contains at least one
# non-reference allele index. A genotype call is a whole-string match
# against c("./.", ".") (or NA), which misses the common case of a
# homozygous-reference call ("0/0") -- that is a called, non-missing
# genotype, but not an alternate allele, and must not be pivoted in as
# present. FORMAT fields beyond GT (e.g. "0/1:10,5:15:40" for
# "GT:AD:DP:GQ") are handled by only reading the first colon-separated
# subfield.
.gt_has_alt <- function(sample_col) {
  gt <- sub(":.*$", "", sample_col)
  alleles <- strsplit(gt, "[/|]")
  vapply(alleles, function(a) {
    a <- a[a != "." & a != "" & !is.na(a)]
    if (length(a) == 0) return(FALSE)
    any(a != "0")
  }, logical(1))
}
