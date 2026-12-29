drawn <- function(p) {
  d <- p$data[p$data$n > 0, ]
  d <- d[order(d$subst, d$trinuc), ]
  stats::setNames(d$n, paste(d$subst, d$trinuc))
}
genome <- c(chr1 = "TTACGTTGCAAN", chr2 = "acgtacgt")

test_that("all 96 classes are drawn, in COSMIC order", {
  snv <- data.frame(ref = "C", alt = "T", context = "ACG")
  p   <- plot_variant_spectrum(snv, context = TRUE)
  expect_equal(nrow(p$data), 96L)
  expect_equal(anyDuplicated(p$data[c("subst", "trinuc")]), 0L)
  expect_equal(p$data$trinuc[c(1, 2, 5, 49)], c("ACA", "ACC", "CCA", "ATA"))
  expect_equal(drawn(p), c("C>T ACG" = 1))
  expect_equal(sum(p$data$freq), 1)
  expect_no_warning(ggplot2::ggplot_build(p))
})

test_that("both strands of the same mutation fall in one class", {
  # ACG>ATG on one strand is CGT>CAT on the other
  snvs <- data.frame(ref = c("C", "G"), alt = c("T", "A"),
                     context = c("ACG", "CGT"))
  expect_equal(drawn(plot_variant_spectrum(snvs, context = TRUE)),
               c("C>T ACG" = 2))
  # A context that is already written from the pyrimidine strand
  flipped <- data.frame(ref = "G", alt = "A", context = "ACG")
  expect_equal(drawn(plot_variant_spectrum(flipped, context = TRUE)),
               c("C>T ACG" = 1))
})

test_that("longer and lower-case contexts use the middle three bases", {
  snvs <- data.frame(ref = "T", alt = "G", CONTEXT = c("aaaacTagggg", "CTA"))
  expect_equal(drawn(plot_variant_spectrum(snvs, context = TRUE)),
               c("T>G CTA" = 2))
})

test_that("contexts that cannot be used are excluded and reported", {
  snvs <- data.frame(ref = "C", alt = "T",
                     context = c("ACG", "ACG", "NCG", "AC", "", NA))
  expect_message(p <- plot_variant_spectrum(snvs, context = TRUE),
                 "Excluded 4 SNVs without a usable context")
  expect_equal(sum(p$data$n), 2)
  expect_error(
    suppressMessages(plot_variant_spectrum(snvs[3:6, ], context = TRUE)),
    "unknown for all SNVs"
  )
  expect_error(plot_variant_spectrum(snvs[1:2], context = TRUE),
               "needs the bases next to")
})

test_that("a genome gives the context, with or without the chr prefix", {
  snvs <- data.frame(chrom = c("chr1", "1", "2"), pos = c(4, 5, 2),
                     ref = c("C", "G", "C"), alt = c("T", "A", "A"))
  p <- plot_variant_spectrum(snvs, genome = genome)
  expect_equal(drawn(p), c("C>A ACG" = 1, "C>T ACG" = 2))
  # The genome is used even if there is a context column
  snvs$context <- "TCT"
  expect_equal(drawn(plot_variant_spectrum(snvs, genome = genome)), drawn(p))
})

test_that("variants at the ends, next to N or off the genome are excluded", {
  snvs <- data.frame(chrom = c("chr1", "chr1", "chr1", "chr1", "chrZ"),
                     pos = c(4, 1, 11, 99, 5), ref = c("C", "T", "A", "C", "C"),
                     alt = "G")
  expect_message(p <- plot_variant_spectrum(snvs, genome = genome),
                 "Excluded 4 SNVs")
  expect_equal(sum(p$data$n), 1)
  expect_error(plot_variant_spectrum(snvs[5, ], genome = genome),
               "None of the chromosomes")
})

test_that("reference alleles that contradict the genome are not plotted", {
  snvs <- data.frame(chrom = "chr1", pos = c(4, 5, 9), ref = c("C", "G", "G"),
                     alt = "T")
  suppressMessages(
    expect_warning(p <- plot_variant_spectrum(snvs, genome = genome),
                   "1 of 3 reference alleles does not match")
  )
  expect_equal(sum(p$data$n), 2)
  snvs$pos <- snvs$pos + 1
  expect_error(plot_variant_spectrum(snvs, genome = genome), "build")
})

test_that("a context centred on the wrong base is refused", {
  snvs <- data.frame(ref = "C", alt = "T", context = "CTA")
  expect_error(plot_variant_spectrum(snvs, context = TRUE), "centred")
})

test_that("samples are faceted and normalised separately", {
  snvs <- data.frame(ref = "C", alt = c("T", "T", "A"), context = "ACG",
                     sample = c("S1", "S1", "S2"))
  p <- plot_variant_spectrum(snvs, context = TRUE, facet_by_sample = TRUE)
  expect_equal(nrow(p$data), 192L)
  expect_equal(as.numeric(tapply(p$data$freq, p$data$sample, sum)), c(1, 1))
  expect_no_warning(ggplot2::ggplot_build(p))
})

test_that("an unusable genome is refused", {
  snv <- data.frame(chrom = "chr1", pos = 4, ref = "C", alt = "T")
  expect_error(plot_variant_spectrum(snv, genome = c("ACG", "TTT")), "must be a")
  expect_error(plot_variant_spectrum(snv[3:4], genome = genome), "position")
  expect_error(plot_variant_spectrum(snv, genome = "no.such.genome"),
               "not installed")
})

test_that("a Bioconductor sequence set can be used", {
  skip_if_not_installed("Biostrings")
  snvs <- data.frame(chrom = c("1", "2"), pos = c(4, 2), ref = "C", alt = "T")
  set  <- Biostrings::DNAStringSet(genome)
  expect_equal(drawn(plot_variant_spectrum(snvs, genome = set)),
               c("C>T ACG" = 2))
})

test_that("read_maf keeps the context for the spectrum", {
  path <- tempfile(fileext = ".maf")
  writeLines(c(
    paste(c("Hugo_Symbol", "Chromosome", "Start_Position",
            "Variant_Classification", "Reference_Allele", "Tumor_Seq_Allele2",
            "Tumor_Sample_Barcode", "CONTEXT"), collapse = "\t"),
    "TP53\tchr17\t100\tSilent\tG\tA\tS1\tAAAACGTAAAA"
  ), path)
  v <- suppressMessages(read_maf(path))
  expect_equal(v$context, "AAAACGTAAAA")
  expect_equal(drawn(plot_variant_spectrum(v, context = TRUE)),
               c("C>T ACG" = 1))
})

test_that("96-class spectrum snapshot is stable", {
  skip_if_not_installed("vdiffr")
  classes <- .sbs96_classes()
  snvs <- data.frame(ref = substr(classes$subst, 1, 1),
                     alt = substr(classes$subst, 3, 3),
                     context = classes$trinuc)
  snvs <- snvs[rep(seq_len(96), rep(1:8, 12)), ]
  vdiffr::expect_doppelganger("variant-spectrum-96",
                              plot_variant_spectrum(snvs, context = TRUE))
})
