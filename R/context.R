# ── Trinucleotide context (96-class SBS spectrum) ─────────────────────────────

# All 96 classes in COSMIC order: substitution, then flanking bases.
.sbs96_classes <- function() {
  bases <- c("A", "C", "G", "T")
  subst <- names(.spectrum_palette())
  out <- expand.grid(three = bases, five = bases, subst = subst,
                     stringsAsFactors = FALSE)
  out$trinuc <- paste0(out$five, substr(out$subst, 1L, 1L), out$three)
  out[c("subst", "trinuc")]
}

# Adds the classes that no variant falls in, so that all 96 bars have a place.
.complete_sbs96 <- function(counts) {
  classes <- .sbs96_classes()
  grid <- if ("sample" %in% colnames(counts))
    merge(data.frame(sample = unique(counts$sample)), classes) else classes
  id   <- function(d) paste(d$sample, d$subst, d$trinuc, sep = "\r")
  n    <- counts$n[match(id(grid), id(counts))]
  grid$n <- ifelse(is.na(n), 0L, n)
  grid
}

.reverse_complement3 <- function(x) {
  flip <- function(i) unname(.complement(substr(x, i, i)))
  paste0(flip(3L), flip(2L), flip(1L))
}

# The three bases around each SNV, written with the pyrimidine (C or T) in the
# middle to match .classify_substitution(). NA where unknown. `snvs` has
# upper-case A/C/G/T in `ref`.
.snv_trinucleotide <- function(snvs, genome = NULL) {
  if (is.null(genome)) {
    raw <- .context_column(snvs)
  } else {
    raw <- .genome_trinucleotide(snvs, genome)
  }
  raw[!grepl("^[ACGT]{3}$", raw)] <- NA_character_

  # A purine in the middle means the context is on the other strand
  purine <- !is.na(raw) & substr(raw, 2L, 2L) %in% c("A", "G")
  raw[purine] <- .reverse_complement3(raw[purine])
  raw
}

# From a `context` column: an odd number of bases with the variant in the
# middle, such as "ACG" or the 11 bases of a GDC MAF.
.context_column <- function(snvs) {
  col <- match("context", tolower(colnames(snvs)))
  if (is.na(col))
    cli::cli_abort(c(
      "The 96-class spectrum needs the bases next to each variant.",
      "i" = "Add a {.field context} column (such as {.val ACG}), or give the \\
             reference genome in {.arg genome}."
    ))
  x   <- toupper(as.character(snvs[[col]]))
  mid <- (nchar(x) + 1L) / 2
  odd <- !is.na(x) & nchar(x) >= 3L & nchar(x) %% 2L == 1L
  out <- rep(NA_character_, length(x))
  out[odd] <- substr(x[odd], mid[odd] - 1L, mid[odd] + 1L)

  # The middle base is the reference allele, on either strand
  middle <- substr(out, 2L, 2L)
  .check_ref_match(
    out, middle == snvs$ref | middle == .complement(snvs$ref),
    "the middle base of {.field context}",
    "The context must be centred on the variant."
  )
}

.genome_trinucleotide <- function(snvs, genome) {
  missing <- setdiff(c("chrom", "pos"), colnames(snvs))
  if (length(missing))
    cli::cli_abort(
      "{.arg genome} needs the position of each variant. Missing: {.val {missing}}."
    )
  genome <- .resolve_genome(genome)
  seqs   <- .match_chromosomes(unique(as.character(snvs$chrom)), names(genome))
  out    <- rep(NA_character_, nrow(snvs))

  for (chrom in names(seqs)) {
    rows <- which(snvs$chrom == chrom & !is.na(snvs$pos))
    sequence <- as.character(genome[[seqs[[chrom]]]])
    pos <- snvs$pos[rows]
    out[rows] <- toupper(substring(sequence, pos - 1, pos + 1))
  }
  out[!is.na(out) & nchar(out) != 3L] <- NA_character_

  .check_ref_match(
    out, substr(out, 2L, 2L) == snvs$ref, "the reference genome",
    "Check that {.arg genome} is the build the variants were called on."
  )
}

# Contexts that contradict `ref` become NA. If most of them do, something is
# wrong with all of them (such as another genome build), so that is an error.
.check_ref_match <- function(context, matches, what, hint) {
  wrong <- !is.na(context) & !(matches %in% TRUE)
  if (!any(wrong)) return(context)
  known   <- sum(!is.na(context))
  problem <- paste0("{sum(wrong)} of {known} reference allele{?s} ",
                    "{cli::qty(sum(wrong))}{?does/do} not match ", what, ".")
  if (sum(wrong) > known / 2) cli::cli_abort(c(problem, "i" = hint))
  cli::cli_warn(c(problem, "i" = hint))
  context[wrong] <- NA_character_
  context
}

# A named set of sequences, such as a BSgenome. A single string is the name of an
# installed genome package; those export the genome under their own name.
.resolve_genome <- function(genome) {
  if (is.character(genome) && length(genome) == 1L && is.null(names(genome))) {
    if (!requireNamespace(genome, quietly = TRUE))
      cli::cli_abort(c(
        "Genome package {.pkg {genome}} is not installed.",
        "i" = "Genome packages have names like \\
               {.val BSgenome.Hsapiens.UCSC.hg38}, and are installed with \\
               {.code BiocManager::install()}."
      ))
    genome <- getExportedValue(genome, genome)
  }
  if (is.null(names(genome)))
    cli::cli_abort(
      "{.arg genome} must be a {.cls BSgenome}, the name of an installed \\
       genome package, or a named set of sequences."
    )
  genome
}

# Sequence name for each chromosome, allowing for "1" vs "chr1" and "MT" vs
# "chrM". Chromosomes that the genome lacks are left out.
.match_chromosomes <- function(chroms, available) {
  chroms <- chroms[!is.na(chroms)]
  key <- function(x) sub("^MT$", "M", toupper(sub("^chr", "", x, ignore.case = TRUE)))
  hit <- match(chroms, available)
  hit <- ifelse(is.na(hit), match(key(chroms), key(available)), hit)
  if (all(is.na(hit)))
    cli::cli_abort(c(
      "None of the chromosomes are in {.arg genome}.",
      "i" = "Variants: {.val {utils::head(chroms, 3)}}. \\
             Genome: {.val {utils::head(available, 3)}}."
    ))
  stats::setNames(available[hit], chroms)[!is.na(hit)]
}
