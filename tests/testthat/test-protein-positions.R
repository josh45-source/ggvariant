annotated <- function(info, header = NULL, pos = seq_along(info), alt = "A") {
  path <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2", header,
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
               paste("1", pos, ".", "G", alt, ".", "PASS", info, sep = "\t")),
             path)
  suppressMessages(read_vcf(path))
}
layer_x <- function(p, i = 2L) ggplot2::ggplot_build(p)$data[[i]]$x

# ── Reading ───────────────────────────────────────────────────────────────────

test_that("SnpEff positions are read with or without a header", {
  # From the examples that come with SnpEff
  info <- paste0(
    "ANN=A|stop_gained|HIGH|NOC2L|ENSG00000188976|transcript|ENST00000327044|",
    "protein_coding|7/19|c.706C>T|p.Gln236*|756/2790|706/2250|236/749||,",
    "A|downstream_gene_variant|MODIFIER|NOC2L|ENSG00000188976|transcript|",
    "ENST00000487214|processed_transcript||n.*865C>T|||||351|"
  )
  header <- paste0(
    "##INFO=<ID=ANN,Number=.,Type=String,Description=\"Functional annotations: ",
    "'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | ",
    "Feature_Type | Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p | ",
    "cDNA.pos / cDNA.length | CDS.pos / CDS.length | AA.pos / AA.length | ",
    "Distance | ERRORS / WARNINGS / INFO' \">"
  )
  for (h in list(NULL, header)) {
    v <- annotated(info, h)
    expect_identical(v$protein_pos, 236L)
    expect_identical(v$transcript, "ENST00000327044")
  }
})

test_that("VEP positions are read by name, including ranges and lengths", {
  header <- paste0("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"",
                   "Consequence annotations from Ensembl VEP. Format: ",
                   "Allele|Consequence|SYMBOL|Feature|Protein_position\">")
  at <- c("175", "175/393", "175-176", "?-176", "175-?", "", "-")
  v  <- annotated(paste0("CSQ=A|missense_variant|TP53|ENST1|", at), header)
  expect_identical(v$protein_pos, c(175L, 175L, 175L, 176L, 175L, NA, NA))
  expect_identical(v$transcript, rep("ENST1", 7))
})

test_that("bcftools positions come from the amino acid change", {
  v <- annotated(paste0("BCSQ=", c(
    "missense|XYZ|ENST1|protein_coding|+|12V>12I|1G>A",
    "synonymous|XYZ|ENST1|protein_coding|+|13Y|2G>A",
    "intron|XYZ||protein_coding"
  )))
  expect_identical(v$protein_pos, c(12L, 13L, NA))
  expect_identical(v$transcript, c("ENST1", "ENST1", NA))
})

test_that("the position belongs to the chosen annotation and allele", {
  header <- paste0("##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: ",
                   "Allele|Consequence|SYMBOL|Feature|Protein_position\">")
  info <- paste0("CSQ=T|missense_variant|G|ENST1|10,A|intron_variant|G|ENST2|,",
                 "A|stop_gained|G|ENST3|30")
  path_first <- annotated(info, header, alt = "A,T")
  expect_identical(path_first$protein_pos, c(NA, 10L))
  expect_identical(path_first$transcript, c("ENST2", "ENST1"))
})

test_that("files without protein positions keep the same columns as before", {
  v <- annotated("ANN=A|missense_variant|MODERATE|TP53")
  expect_named(v, c("chrom", "pos", "ref", "alt", "qual", "filter",
                    "consequence", "gene", "sample"))
})

# ── Plotting ──────────────────────────────────────────────────────────────────

tp53 <- data.frame(
  gene = "TP53", pos = c(7578406, 7578212, 7577538, 7577200),
  protein_pos = c(175, 213, 248, NA),
  consequence = c("missense_variant", "stop_gained", "missense_variant",
                  "intron_variant")
)

test_that("position = 'protein' draws amino acid positions", {
  expect_message(p <- plot_lollipop(tp53, position = "protein"),
                 "Left out 1 variant with no protein position")
  expect_setequal(layer_x(p), c(175, 213, 248))
  expect_equal(p$labels$x, "Amino acid position")
  # Drawn from 0 up to the last variant when the length is not known
  backbone <- ggplot2::ggplot_build(p)$data[[3]]
  expect_equal(c(backbone$xmin, backbone$xmax), c(0, 248))
})

test_that("genomic positions stay the default", {
  p <- plot_lollipop(tp53)
  expect_setequal(layer_x(p), tp53$pos)
  expect_equal(p$labels$x, "Genomic position")
})

test_that("protein positions, domains and length share one axis", {
  domains <- data.frame(name = "Tetramerization", start = 323, end = 356)
  p <- suppressMessages(
    plot_lollipop(tp53, position = "protein", domains = domains)
  )
  expect_length(p$layers, 5L)
  expect_equal(ggplot2::ggplot_build(p)$data[[3]]$xmax, 356)
  p <- suppressMessages(plot_lollipop(tp53, position = "protein",
                                      domains = domains, protein_length = 393))
  expect_equal(ggplot2::ggplot_build(p)$data[[3]]$xmax, 393)
})

test_that("a `pos` column is not needed for protein positions", {
  expect_no_error(suppressMessages(
    plot_lollipop(tp53[, c("gene", "protein_pos", "consequence")],
                  position = "protein")
  ))
})

test_that("mixed transcripts are pointed out, within the plotted gene only", {
  mixed <- transform(tp53, transcript = c("T1", "T2", "T1", "T3"))
  expect_warning(suppressMessages(plot_lollipop(mixed, position = "protein")),
                 "2 transcripts")
  other <- rbind(transform(tp53, transcript = "T1"),
                 transform(tp53, transcript = "T2", gene = "EGFR"))
  expect_no_warning(suppressMessages(
    plot_lollipop(other, gene = "TP53", position = "protein")
  ))
})

test_that("missing or unusable protein positions give a clear error", {
  expect_error(plot_lollipop(tp53[-3], position = "protein"), "protein_pos")
  expect_error(plot_lollipop(tp53[4, ], position = "protein"), "None of the")
  expect_error(
    plot_lollipop(transform(tp53, protein_pos = "p.R175H"), position = "protein"),
    "must be numeric"
  )
})
