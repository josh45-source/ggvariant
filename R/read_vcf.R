#' Read a VCF file into a tidy variant data frame
#'
#' Parses a standard VCF (v4.x) file and returns a tidy `data.frame` (a
#' `gvf` object) that all `ggvariant` plotting functions accept. For users
#' who already have variant data in a plain `data.frame` or `tibble`, see
#' [coerce_variants()].
#'
#' @param path Path to a `.vcf` or `.vcf.gz` file.
#' @param samples Character vector of sample names to retain. `NULL` (default)
#'   keeps all samples. Names that are not in the VCF header are an error.
#' @param pass_only Logical. If `TRUE` (default), only variants with `FILTER`
#'   equal to `"PASS"` or `"."` are retained.
#' @param info_fields Character vector of INFO field IDs to expand into columns
#'   of the returned `gvf` object, or `"all"` to expand all INFO fields present
#'   in the file. `NULL` (default) adds no extra INFO columns (`ANN`, `CSQ` and
#'   `BCSQ` annotations are still parsed into `gene` and `consequence`). At
#'   multi-allelic sites, fields declared `Number=A` in the header (such as
#'   `AF`) are split so that each row holds the value for its own ALT allele.
#' @param annotation Which annotation to use when an allele has several, for
#'   example one per transcript: `"first"` (default) takes the first one listed,
#'   `"most_severe"` the one whose consequence ranks highest in Ensembl's order
#'   of severity. `gene`, `consequence`, `protein_pos` and `transcript` all come
#'   from the chosen annotation.
#'
#' @return A `gvf` (genomic variant frame) — a `data.frame` with columns:
#'   \describe{
#'     \item{chrom}{Chromosome (character)}
#'     \item{pos}{Position (integer)}
#'     \item{ref}{Reference allele}
#'     \item{alt}{Alternate allele (multi-allelic sites are split into rows)}
#'     \item{qual}{QUAL score (numeric)}
#'     \item{filter}{FILTER field}
#'     \item{sample}{Sample carrying the allele (NA if the VCF has no samples,
#'       or the record has no GT field to say which samples carry it)}
#'     \item{consequence}{Variant consequence if an ANN, CSQ or BCSQ INFO field
#'       is present}
#'     \item{gene}{Gene symbol if an ANN, CSQ or BCSQ INFO field is present}
#'     \item{protein_pos}{Position of the first affected amino acid. Only
#'       present if the annotations of the file contain protein positions}
#'     \item{transcript}{Transcript (or other feature) that the annotation
#'       refers to. Only present if the annotations of the file name one}
#'   }
#'   Additional columns are appended when `info_fields` is non-`NULL`.
#'
#' @details
#' **Multi-allelic sites** are split into one row per ALT allele. A sample is
#' attached to a row only if its genotype contains that specific allele.
#'
#' **Annotations** are read from SnpEff (`ANN`), VEP (`CSQ`) or `bcftools csq`
#' (`BCSQ`), in that order if a record has more than one. The order of the
#' subfields is read from the `##INFO` header line, falling back to each tool's
#' default. Each row takes an annotation of its own ALT allele; `annotation`
#' decides which one if there are several.
#'
#' The short consequence names in `BCSQ` are converted to the terms that VEP and
#' SnpEff use, such as `missense_variant`. `bcftools csq` often lists
#' `splice_region` before the coding consequence of the same variant, so
#' `annotation = "most_severe"` is usually the better choice for its files. It
#' can also record which consequence applies to each haplotype of a sample; this
#' is not used.
#'
#' **Protein positions** are counted along the transcript of the chosen
#' annotation, so they can only be compared between variants annotated on the
#' same `transcript`. See `position` in [plot_lollipop()].
#'
#' **Records without genotypes.** Some callers (e.g. Strelka somatic calls)
#' write sample columns without a `GT` field. Those records do not say which
#' samples carry the variant, so they are kept once with `sample = NA` and a
#' warning is given.
#'
#' Records with no alternate allele (`ALT` of `"."`) are dropped.
#'
#' @examples
#' vcf_file <- system.file("extdata", "example.vcf", package = "ggvariant")
#' variants <- read_vcf(vcf_file)
#' head(variants)
#'
#' # Use the most severe annotation of each variant
#' variants <- read_vcf(vcf_file, annotation = "most_severe")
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
#' Danecek P, McCarthy SA (2017). BCFtools/csq: haplotype-aware variant
#' consequences. *Bioinformatics*, 33(13), 2037-2039.
#' \doi{10.1093/bioinformatics/btx100}
#'
#' @family ggvariant input
#' @seealso [coerce_variants()], [plot_lollipop()], [plot_consequence_summary()]
#' @export
read_vcf <- function(path,
                     samples    = NULL,
                     pass_only  = TRUE,
                     info_fields = NULL,
                     annotation  = c("first", "most_severe")) {

  annotation  <- match.arg(annotation)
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
  .check_samples(samples, sample_names_all, "VCF")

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

  if ("INFO" %in% colnames(df)) df$.annotation <- .follow_bcsq_links(df)

  # Apply PASS filter
  if (pass_only) {
    keep <- df$FILTER %in% c("PASS", ".", "")
    n_removed <- sum(!keep)
    df <- df[keep, , drop = FALSE]
    if (n_removed > 0)
      cli::cli_inform("Removed {n_removed} non-PASS variant{?s}.")
  }

  # Records with no alternate allele are reference calls, not variants
  no_alt <- df$ALT %in% c(".", "")
  if (any(no_alt)) {
    df <- df[!no_alt, , drop = FALSE]
    cli::cli_inform("Removed {sum(no_alt)} record{?s} with no ALT allele.")
  }

  if (nrow(df) == 0L) {
    cli::cli_warn("No variant records left after filtering.")
    out <- .empty_gvf()
    if (!is.null(info_fields)) {
      out <- .expand_info_fields(out, character(), info_fields, info_types)
    }
    return(out)
  }

  # Split multi-allelic ALT into separate rows
  split  <- .split_multiallelic(df)
  df     <- split$df
  allele <- split$allele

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
    out <- .parse_ann_csq(out, df$.annotation, header_lines, allele,
                          split$site_alt, choose = annotation)
    if (!is.null(info_fields)) {
      out <- .expand_info_fields(
        out, df$INFO, info_fields, info_types,
        per_allele = .per_allele_info(header_lines), allele = allele
      )
    }
  }

  # Pivot samples (if FORMAT/GT columns present)
  if (length(sample_names_all) > 0) {
    out <- .pivot_samples(out, df, sample_names_all, samples, allele)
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
#'   e.g. `"Missense_Mutation"`. If `NULL`, or if there is no
#'   `"consequence"` column, consequence is inferred from REF/ALT lengths.
#' @param gene Column name containing gene symbol (default `"gene"`).
#' @param sample Column name containing sample identifier (default `"sample"`).
#'
#' @details
#' The default `consequence`, `gene` and `sample` columns are optional. A name
#' that you give explicitly must exist in `x`.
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
  consequence <- .check_col(consequence, required = !missing(consequence))
  gene        <- .check_col(gene,        required = !missing(gene))
  sample      <- .check_col(sample,      required = !missing(sample))

  # Factors would otherwise be read as their integer codes
  for (col in c(chrom, pos, ref, alt, consequence, gene, sample))
    if (is.factor(x[[col]])) x[[col]] <- as.character(x[[col]])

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

.check_samples <- function(samples, available, format) {
  if (is.null(samples)) return(invisible())
  unknown <- setdiff(samples, available)
  if (length(unknown) == 0L) return(invisible())
  cli::cli_abort(c(
    "{.arg samples} not found in the {format}: {.val {unknown}}.",
    "i" = if (length(available))
      "Samples in this file: {.val {available}}."
    else
      "This file has no sample columns."
  ))
}

# One row per ALT allele, in file order. `allele` is the 1-based index of the
# row's allele within the original ALT field, which is the number genotypes
# use to refer to it; `site_alt` is that original ALT field.
.split_multiallelic <- function(df) {
  alts <- strsplit(df$ALT, ",", fixed = TRUE)
  n    <- lengths(alts)
  site_alt <- rep.int(df$ALT, n)
  if (any(n > 1L)) {
    df     <- df[rep.int(seq_len(nrow(df)), n), , drop = FALSE]
    df$ALT <- unlist(alts, use.names = FALSE)
  }
  rownames(df) <- NULL
  list(df = df, allele = sequence(n), site_alt = site_alt)
}

.infer_consequence <- function(ref, alt) {
  ref_len <- ifelse(ref == "-", 0L, nchar(ref))
  alt_len <- ifelse(alt == "-", 0L, nchar(alt))
  out <- ifelse(ref_len == 1 & alt_len == 1, "SNV",
    ifelse(ref_len > alt_len, "deletion",
      ifelse(alt_len > ref_len, "insertion", "MNV")))
  # Symbolic alleles, breakends and "*" are not sequence, so their length says
  # nothing about the variant type.
  non_seq <- !is.na(alt) & grepl("[^A-Za-z-]", alt)
  out[non_seq] <- "Other"
  out[non_seq & grepl("^<DEL[:>]", alt)] <- "deletion"
  out[non_seq & grepl("^<(INS|DUP)[:>]", alt)] <- "insertion"
  out
}

# Value of the k-th "|"-separated subfield (NA if absent or empty).
.pipe_field <- function(x, k) {
  out <- rep(NA_character_, length(x))
  if (is.na(k)) return(out)
  pattern <- sprintf("^(?:[^|]*\\|){%d}([^|]*).*$", k - 1L)
  hit <- !is.na(x) & grepl(pattern, x, perl = TRUE)
  out[hit] <- sub(pattern, "\\1", x[hit], perl = TRUE)
  out[!is.na(out) & !nzchar(out)] <- NA_character_
  out
}

# Positions of the subfields we need, read from the tag's ##INFO description
# ("... Format: Allele|Consequence|..." for VEP, "... 'Allele | Annotation |
# ...'" for SnpEff). Files without a usable description get the tools' default
# order. Only bcftools has a `dna_change`.
.ann_layout <- function(tag, header_lines = character()) {
  layout <- list(allele = 1L, consequence = 2L, impact = 3L, gene = 4L,
                 allele_num = NA_integer_, dna_change = NA_integer_,
                 transcript = 7L, protein_pos = if (tag == "ANN") 14L else 15L)
  if (tag == "BCSQ")
    layout <- list(allele = NA_integer_, consequence = 1L, impact = NA_integer_,
                   gene = 2L, allele_num = NA_integer_, dna_change = 7L,
                   transcript = 3L, protein_pos = 6L)
  line <- grep(paste0("^##INFO=<ID=", tag, ","), header_lines, value = TRUE)
  if (length(line) == 0L) return(layout)
  desc   <- sub('^.*Description="(.*)".*$', "\\1", line[length(line)])
  # The field list is the text after the last ":" that precedes the first "|"
  before <- sub("\\|.*$", "", desc)
  if (identical(before, desc)) return(layout)
  first  <- sub("^.*:", "", before)
  fields <- strsplit(paste0(first, substr(desc, nchar(before) + 1L, nchar(desc))),
                     "|", fixed = TRUE)[[1]]
  fields <- tolower(gsub("[^A-Za-z0-9_]", "", fields))
  find <- function(...) {
    hit <- match(c(...), fields)
    hit[!is.na(hit)][1]
  }
  layout$allele      <- find("allele")
  layout$consequence <- find("consequence", "annotation", "effect")
  layout$gene        <- find("symbol", "gene_name", "gene")
  layout$impact      <- find("impact", "annotation_impact")
  layout$allele_num  <- find("allele_num")
  # VEP, SnpEff ("AA.pos / AA.length") and bcftools names
  layout$transcript  <- find("feature", "feature_id", "transcript")
  layout$protein_pos <- find("protein_position", "aaposaalength",
                             "amino_acid_change")
  if (tag == "BCSQ") layout$dna_change <- 7L
  layout
}

# VEP writes the allele of an indel without the first base when every allele at
# the site shares that base ("-" if nothing is left).
.vep_allele <- function(ref, alt, site_alt) {
  same_first <- function(r, a) {
    a <- a[a != "*"]
    all(substr(a, 1L, 1L) == substr(r, 1L, 1L)) && any(nchar(a) != nchar(r))
  }
  trim <- unlist(Map(same_first, ref, strsplit(site_alt, ",", fixed = TRUE)),
                 use.names = FALSE)
  trim[is.na(trim)] <- FALSE
  trim <- trim & alt != "*"
  out  <- alt
  out[trim] <- substr(alt[trim], 2L, nchar(alt[trim]))
  out[trim & !nzchar(out)] <- "-"
  out
}

# Fills in gene and consequence from the first of ANN, CSQ and BCSQ that each
# record has, and adds protein_pos and transcript if any record has them. `choose` is "first" or "most_severe".
.parse_ann_csq <- function(out, info_vec, header_lines = character(),
                           allele   = rep(1L, length(info_vec)),
                           site_alt = out$alt, choose = "first") {
  todo        <- !is.na(info_vec)
  protein_pos <- rep(NA_integer_, length(info_vec))
  transcript  <- rep(NA_character_, length(info_vec))
  for (tag in c("ANN", "CSQ", "BCSQ")) {
    # Anchored to the start of an INFO key, so that "CSQ" does not match "BCSQ"
    pattern <- paste0("^(?:.*;)?", tag, "=([^;]*).*$")
    r <- which(todo & grepl(pattern, info_vec, perl = TRUE))
    if (length(r) == 0L) next
    todo[r] <- FALSE

    layout <- .ann_layout(tag, header_lines)
    picked <- .pick_annotation(
      sub(pattern, "\\1", info_vec[r], perl = TRUE), layout,
      out[r, , drop = FALSE], allele[r], site_alt[r], choose
    )
    csq  <- .pipe_field(picked, layout$consequence)
    if (tag == "BCSQ") csq <- .bcsq_to_so(csq)
    gene <- .pipe_field(picked, layout$gene)
    out$consequence[r] <- ifelse(is.na(csq), out$consequence[r], csq)
    out$gene[r]        <- ifelse(is.na(out$gene[r]), gene, out$gene[r])
    protein_pos[r]     <- .first_residue(.pipe_field(picked, layout$protein_pos))
    transcript[r]      <- .pipe_field(picked, layout$transcript)
  }
  if (any(!is.na(protein_pos))) out$protein_pos <- protein_pos
  if (any(!is.na(transcript)))  out$transcript  <- transcript
  out
}

# First residue number in "175", "175/393" (position/length), "175-176",
# "?-176" or bcftools' "175R>175H". NA if there is none.
.first_residue <- function(x) {
  x   <- sub("/.*$", "", x)
  out <- rep(NA_integer_, length(x))
  hit <- grepl("[0-9]", x)
  out[hit] <- suppressWarnings(
    as.integer(sub("^[^0-9]*([0-9]+).*$", "\\1", x[hit]))
  )
  out[!is.na(out) & out < 1L] <- NA_integer_
  out
}

# For each record, one annotation that belongs to the row's ALT allele: the
# first listed, or the most severe. At a site with a single ALT every
# annotation belongs to it, so they all qualify when none names the allele. At
# a multi-allelic site there is no safe guess, and NA is returned.
.pick_annotation <- function(vals, layout, variants, allele, site_alt, choose) {
  entries <- strsplit(vals, ",", fixed = TRUE)
  row     <- rep.int(seq_along(entries), lengths(entries))
  entries <- unlist(entries, use.names = FALSE)

  priority <- if (choose == "most_severe") .severity(entries, layout) else
    rep(0L, length(entries))
  by_priority <- order(priority)   # stable: ties stay in file order
  best_where <- function(hit) {
    candidates <- by_priority[which(hit[by_priority])]
    candidates[match(seq_along(vals), row[candidates])]
  }
  pick <- rep(NA_integer_, length(vals))
  try_match <- function(hit) ifelse(is.na(pick), best_where(hit), pick)

  if (!is.na(layout$dna_change)) {
    # Only a multi-allelic site needs matching. There, a consequence with no DNA
    # change is safe to use only if it depends on the position alone.
    multi <- grepl(",", site_alt, fixed = TRUE)[row]
    dna   <- .pipe_field(entries, layout$dna_change)
    named <- .dna_change_has(dna, paste0(variants$pos, variants$ref, ">",
                                         variants$alt)[row])
    pick  <- try_match(multi & named)
    by_position <- .pipe_field(entries, layout$consequence) %in%
      c("5_prime_utr", "3_prime_utr", "non_coding", "intron")
    pick  <- try_match(multi & is.na(dna) & by_position)
  } else if (!is.null(variants$alt)) {
    pick <- try_match(.pipe_field(entries, layout$allele_num) == allele[row])
    ann_allele <- .pipe_field(entries, layout$allele)
    pick <- try_match(ann_allele == variants$alt[row])
    pick <- try_match(
      ann_allele == .vep_allele(variants$ref, variants$alt, site_alt)[row]
    )
  }
  if (is.null(site_alt)) site_alt <- rep("", length(vals))
  pick <- try_match(!grepl(",", site_alt, fixed = TRUE)[row])
  entries[pick]
}

# Sequence Ontology consequence terms from most to least severe, in the order
# of Ensembl's table of calculated consequences:
# https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html
# SnpEff's more specific inframe terms sit beside their general ones.
.consequence_severity <- c(
  "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
  "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
  "transcript_amplification", "feature_elongation", "feature_truncation",
  "inframe_insertion", "disruptive_inframe_insertion",
  "conservative_inframe_insertion", "inframe_deletion",
  "disruptive_inframe_deletion", "conservative_inframe_deletion",
  "missense_variant", "protein_altering_variant", "inframe_altering",
  "splice_donor_5th_base_variant", "splice_region_variant",
  "splice_donor_region_variant", "splice_polypyrimidine_tract_variant",
  "incomplete_terminal_codon_variant", "start_retained_variant",
  "stop_retained_variant", "synonymous_variant", "coding_sequence_variant",
  "mature_miRNA_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
  "non_coding_transcript_exon_variant", "intron_variant",
  "NMD_transcript_variant", "non_coding_transcript_variant",
  "coding_transcript_variant", "upstream_gene_variant",
  "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification",
  "TF_binding_site_variant", "regulatory_region_ablation",
  "regulatory_region_amplification", "regulatory_region_variant",
  "intergenic_variant", "sequence_variant"
)

# Severity rank of each annotation (1 = most severe), taken from its worst
# "&"-joined term. Terms outside the table rank just below the known terms of
# the same IMPACT, or last if there is no IMPACT.
.severity <- function(entries, layout) {
  csq <- .pipe_field(entries, layout$consequence)
  if (!is.na(layout$dna_change)) csq <- .bcsq_to_so(csq)
  last_of_impact <- match(
    c(HIGH = "feature_truncation", MODERATE = "inframe_altering",
      LOW = "synonymous_variant", MODIFIER = "sequence_variant"),
    .consequence_severity
  )
  impact   <- .pipe_field(entries, layout$impact)
  fallback <- last_of_impact[match(impact, c("HIGH", "MODERATE", "LOW", "MODIFIER"))]
  fallback <- ifelse(is.na(fallback), length(.consequence_severity) + 1, fallback + 0.5)

  keys <- unique(csq)
  rank <- vapply(strsplit(keys, "&", fixed = TRUE), function(terms) {
    r <- match(terms, .consequence_severity)
    if (all(is.na(r))) NA_integer_ else min(r, na.rm = TRUE)
  }, integer(1))
  rank <- rank[match(csq, keys)]
  ifelse(is.na(rank), fallback, rank)
}

# ── bcftools csq ──────────────────────────────────────────────────────────────

# bcftools uses short names; "*" marks a consequence downstream of a stop.
.bcsq_to_so <- function(x) {
  keys  <- unique(x)
  terms <- c(
    "synonymous" = "synonymous_variant", "missense" = "missense_variant",
    "frameshift" = "frameshift_variant",
    "splice_acceptor" = "splice_acceptor_variant",
    "splice_donor" = "splice_donor_variant",
    "splice_region" = "splice_region_variant",
    "stop_retained" = "stop_retained_variant",
    "start_retained" = "start_retained_variant",
    "5_prime_utr" = "5_prime_UTR_variant", "3_prime_utr" = "3_prime_UTR_variant",
    "non_coding" = "non_coding_transcript_variant",
    "intron" = "intron_variant", "coding_sequence" = "coding_sequence_variant"
  )
  so <- vapply(strsplit(sub("^\\*", "", keys), "&", fixed = TRUE), function(k) {
    paste(ifelse(k %in% names(terms), terms[k], k), collapse = "&")
  }, character(1))
  so[is.na(keys)] <- NA_character_
  so[match(x, keys)]
}

# Does each DNA change, e.g. "107G>A+108T>A", include the given one?
.dna_change_has <- function(dna, change) {
  hit    <- !is.na(dna) & dna == change
  joined <- which(!hit & grepl("+", dna, fixed = TRUE))
  hit[joined] <- as.logical(mapply(
    `%in%`, change[joined], strsplit(dna[joined], "+", fixed = TRUE)
  ))
  hit
}

# A consequence shared by several records is written out at one of them, and the
# others hold only "@<position>". Returns INFO with each such link replaced by
# the entries at that position that include one of the record's own alleles.
# Needs every record of the file, so it runs before any are filtered out.
.follow_bcsq_links <- function(df) {
  info    <- df$INFO
  pattern <- "^(?:.*;)?BCSQ=([^;]*).*$"
  has     <- which(grepl(pattern, info, perl = TRUE))
  values  <- sub(pattern, "\\1", info[has], perl = TRUE)
  if (!any(grepl("@", values, fixed = TRUE))) return(info)

  entries <- strsplit(values, ",", fixed = TRUE)
  row     <- rep.int(has, lengths(entries))
  entries <- unlist(entries, use.names = FALSE)
  is_link <- grepl("^@[0-9]+$", entries)
  dna     <- .pipe_field(entries, 7L)

  target  <- paste(df$CHROM[row], sub("@", "", entries, fixed = TRUE))
  full    <- split(which(!is_link & !is.na(dna)),
                   paste(df$CHROM[row], df$POS[row])[!is_link & !is.na(dna)])
  changes <- Map(function(pos, ref, alt) paste0(pos, ref, ">", alt),
                 df$POS[row[is_link]], df$REF[row[is_link]],
                 strsplit(df$ALT[row[is_link]], ",", fixed = TRUE))
  entries[is_link] <- unlist(Map(function(at, own) {
    named <- vapply(strsplit(dna[at], "+", fixed = TRUE),
                    function(d) any(own %in% d), logical(1))
    paste(unique(entries[at][named]), collapse = ",")
  }, full[target[is_link]], changes), use.names = FALSE)

  keep   <- nzchar(entries)
  linked <- vapply(split(entries[keep], factor(row[keep], levels = has)),
                   paste, character(1), collapse = ",")
  changed <- has %in% row[is_link]
  rest <- gsub("(^|;)BCSQ=[^;]*", "", info[has[changed]])
  info[has[changed]] <- paste0(rest, ";BCSQ=", linked[changed])
  info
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

# IDs of INFO fields holding one value per ALT allele (Number=A).
.per_allele_info <- function(header_lines) {
  info <- header_lines[grepl("^##INFO=<", header_lines)]
  if (length(info) == 0L) return(character(0))
  stripped <- gsub('"([^"\\\\]|\\\\.)*"', '""', info, perl = TRUE)
  ids <- .extract_header_attr(stripped, "ID")
  ids[.extract_header_attr(stripped, "Number") %in% "A"]
}

.expand_info_fields <- function(out, info_vec, info_fields,
                                info_types = character(0),
                                per_allele = character(0), allele = NULL) {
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
        if (k %in% per_allele && !is.null(allele)) {
          v <- .nth_value(v, allele[r])
        }
        v[v == "." | !nzchar(v)] <- NA_character_
        col[r] <- v
      }
      col <- .coerce_info_column(col, htype)
    }

    out[[col_name]] <- col
  }

  out
}

# The i-th value of a comma-separated list. Lists shorter than expected are
# returned whole rather than guessed at.
.nth_value <- function(x, i) {
  parts <- strsplit(x, ",", fixed = TRUE)
  ok    <- !is.na(x) & lengths(parts) >= i
  x[ok] <- mapply(`[`, parts[ok], i[ok])
  x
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

.pivot_samples <- function(out, df, sample_names_all, keep_samples,
                           allele = rep(1L, nrow(df))) {
  if (!is.null(keep_samples))
    sample_names_all <- intersect(sample_names_all, keep_samples)
  if (length(sample_names_all) == 0) return(out)

  gt_pos <- .gt_position(df$FORMAT, nrow(df))
  has_gt <- !is.na(gt_pos)
  if (!all(has_gt)) {
    cli::cli_warn(c(
      "{sum(!has_gt)} variant{?s} {?has/have} no {.field GT} (genotype) field.",
      "i" = "Which samples carry {cli::qty(sum(!has_gt))}{?it/them} is unknown, \\
             so {.field sample} is {.val {NA}} there."
    ))
  }

  rows <- lapply(sample_names_all, function(sname) {
    present <- has_gt
    present[has_gt] <- .gt_has_alt(
      .format_field(df[[sname]][has_gt], gt_pos[has_gt]), allele[has_gt]
    )
    sub <- out[present, , drop = FALSE]
    # A scalar assignment to an *existing* column of a 0-row data.frame
    # errors in base R ("replacement has 1 row, data has 0"); explicit
    # rep() avoids relying on scalar recycling into a possibly-empty target.
    sub$sample <- rep(sname, nrow(sub))
    sub
  })
  out <- do.call(rbind, c(rows, list(out[!has_gt, , drop = FALSE])))
  rownames(out) <- NULL
  out
}

# Position of GT within each record's FORMAT (NA if it has none).
.gt_position <- function(format, n) {
  if (is.null(format)) return(rep(NA_integer_, n))
  keys <- unique(format)
  pos  <- vapply(strsplit(keys, ":", fixed = TRUE),
                 function(k) match("GT", k), integer(1))
  pos[match(format, keys)]
}

# The pos-th ":"-separated value of each sample entry.
.format_field <- function(x, pos) {
  if (all(pos == 1L)) return(sub(":.*$", "", x))
  mapply(`[`, strsplit(x, ":", fixed = TRUE), pos, USE.NAMES = FALSE)
}

# A sample "carries" a row's variant only if its GT contains that row's allele
# index: at a multi-allelic site, "0/1" carries the first ALT and not the
# second. With no `allele`, any non-reference allele counts. A genotype call is
# not a whole-string match against c("./.", ".") (or NA), which misses the
# common case of a homozygous-reference call ("0/0") -- that is a called,
# non-missing genotype, but not an alternate allele, and must not be pivoted in
# as present. Values beyond GT (e.g. "0/1:10,5:15:40" for "GT:AD:DP:GQ") are
# ignored.
.gt_has_alt <- function(gt, allele = NULL) {
  gt <- sub(":.*$", "", gt)
  if (is.null(allele)) return(grepl("(^|[/|])0*[1-9][0-9]*([/|]|$)", gt))
  keys <- unique(data.frame(gt = gt, allele = allele, stringsAsFactors = FALSE))
  hit  <- mapply(function(g, a) as.character(a) %in% g,
                 strsplit(keys$gt, "[/|]"), keys$allele)
  hit  <- as.logical(hit)
  hit[match(paste(gt, allele), paste(keys$gt, keys$allele))]
}
