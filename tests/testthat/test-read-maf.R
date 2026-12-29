example_maf <- system.file("extdata", "example.maf", package = "ggvariant")

local_maf <- function(..., cols = NULL, before = NULL) {
  base <- list(Hugo_Symbol = "TP53", Chromosome = "17", Start_Position = "100",
               Variant_Classification = "Missense_Mutation",
               Reference_Allele = "C", Tumor_Seq_Allele1 = "C",
               Tumor_Seq_Allele2 = "T", Tumor_Sample_Barcode = "S1")
  maf  <- as.data.frame(utils::modifyList(base, list(...)), optional = TRUE)
  if (!is.null(cols)) names(maf) <- cols(names(maf))
  path <- tempfile(fileext = ".maf")
  writeLines(c(before, paste(names(maf), collapse = "\t"),
               do.call(paste, c(maf, sep = "\t"))), path)
  path
}
maf_quietly <- function(...) suppressMessages(read_maf(...))

test_that("read_maf reads the bundled example", {
  v <- maf_quietly(example_maf)
  expect_s3_class(v, "gvf")
  expect_named(v, c("chrom", "pos", "ref", "alt", "consequence", "gene",
                    "sample", "protein_pos"))
  expect_equal(nrow(v), 16L)
  expect_equal(v$chrom[1], "17")
  expect_identical(v$pos[1], 7578406L)
  expect_identical(v$protein_pos[1:2], c(175L, 545L))
  expect_true("-" %in% v$ref && "-" %in% v$alt)
})

test_that("a gzipped MAF gives the same result", {
  gz  <- tempfile(fileext = ".maf.gz")
  con <- gzfile(gz, "w")
  writeLines(readLines(example_maf), con)
  close(con)
  expect_identical(maf_quietly(gz), maf_quietly(example_maf))
})

test_that("column names match regardless of case, after comment lines", {
  v <- maf_quietly(local_maf(cols = tolower, before = c("#version 2.4", "# x")))
  expect_equal(v$gene, "TP53")
  expect_equal(v$alt, "T")
})

test_that("quotes and # inside values are kept, and empty values are NA", {
  v <- maf_quietly(
    local_maf(Variant_Classification = c("3'UTR", "5'Flank", ""),
              Note = c("a \"b", "c # d", "")),
    extra_cols = "Note"
  )
  expect_equal(v$consequence, c("3'UTR", "5'Flank", NA))
  expect_equal(v$Note, c("a \"b", "c # d", NA))
})

test_that("the allele that differs from the reference is used", {
  path <- local_maf(Tumor_Seq_Allele1 = c("C", "T", "G", "C"),
                    Tumor_Seq_Allele2 = c("T", "C", "", "C"))
  expect_message(v <- read_maf(path), "Removed 1 row with no variant allele")
  expect_equal(v$alt, c("T", "T", "G"))
})

test_that("unnamed genes are not treated as a gene", {
  v <- maf_quietly(local_maf(Hugo_Symbol = c("Unknown", "TP53")))
  expect_equal(v$gene, c(NA, "TP53"))
})

test_that("only PASS variants are kept unless asked otherwise", {
  path <- local_maf(FILTER = c("PASS", ".", "", "common_variant"))
  expect_message(v <- read_maf(path), "Removed 1 non-PASS variant")
  expect_equal(nrow(v), 3L)
  expect_equal(maf_quietly(path, pass_only = FALSE)$filter,
               c("PASS", ".", NA, "common_variant"))
})

test_that("protein positions are read from every usual spelling", {
  change <- c("p.R175H", "p.WQ288fs", "p.599_600insDFREYEY", "p.-770fs",
              "p.X125_splice", "p.*394Kext*?", "ENSP00000269305.4:p.Arg273His",
              "R175H", "e7-1", "p.?", "NULL", "")
  want <- c(175L, 288L, 599L, 770L, 125L, 394L, 273L, 175L, NA, NA, NA, NA)
  expect_identical(maf_quietly(local_maf(HGVSp_Short = change))$protein_pos, want)
  # Protein_position is preferred
  v <- maf_quietly(local_maf(Protein_position = c("10/393", "-/393", ""),
                             Protein_Change = c("p.R11H", "p.R12H", "")))
  expect_identical(v$protein_pos, c(10L, 12L, NA))
})

test_that("extra columns are kept on request, numbers as numbers", {
  path <- local_maf(t_depth = c("10", "20"), Center = c("A", "B"),
                    Only_T = "T", Transcript_ID = c("ENST1", ""))
  v <- maf_quietly(path, extra_cols = c("T_DEPTH", "Center", "Only_T"))
  expect_identical(v$t_depth, c(10, 20))
  expect_equal(v$Center, c("A", "B"))
  expect_equal(v$Only_T, c("T", "T"))
  expect_equal(v$transcript, c("ENST1", NA))
  expect_true(all(c("t_depth", "Center", "Only_T", "Tumor_Seq_Allele1") %in%
                    names(maf_quietly(path, extra_cols = "all"))))
  expect_error(read_maf(path, extra_cols = "nope"), "nope")
})

test_that("samples can be selected, and unknown ones are refused", {
  v <- maf_quietly(example_maf, samples = "PATIENT_S01")
  expect_equal(unique(v$sample), "PATIENT_S01")
  expect_error(read_maf(example_maf, samples = "nobody"), "not found in the MAF")
})

test_that("unusable files give a clear error", {
  expect_error(read_maf("no-such-file.maf"), "File not found")
  vcf <- system.file("extdata", "example.vcf", package = "ggvariant")
  expect_error(read_maf(vcf), "Hugo_Symbol|has no column names")
  expect_error(read_maf(local_maf(Start_Position = "abc")), "not a number")
  ragged <- local_maf()
  cat("TP53\t17\n", file = ragged, append = TRUE)
  expect_error(read_maf(ragged), "data row 2")
})

test_that("a MAF with no rows gives an empty gvf and a warning", {
  path <- local_maf()
  writeLines(readLines(path)[1], path)
  expect_warning(v <- maf_quietly(path), "No variants")
  expect_s3_class(v, "gvf")
  expect_equal(nrow(v), 0L)
})

test_that("every plot accepts a MAF", {
  v <- maf_quietly(example_maf)
  expect_no_warning({
    plots <- suppressMessages(list(
      plot_lollipop(v, gene = "TP53", position = "protein"),
      plot_consequence_summary(v), plot_variant_spectrum(v),
      plot_oncoprint(v), plot_tmb(v)
    ))
    for (p in plots) ggplot2::ggplot_build(p)
  })
})
