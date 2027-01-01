vcf_path <- system.file("extdata", "example.vcf", package = "ggvariant")

test_that("plot_consequence_summary group_by = 'gene' shows top_n genes", {
  skip_if(!nzchar(vcf_path))
  vf <- read_vcf(vcf_path)
  p <- plot_consequence_summary(vf, group_by = "gene", top_n = 3)
  expect_s3_class(p, "ggplot")
  expect_length(levels(p$data$gene), 3L)
})

test_that("gene summary title reflects the genes actually shown", {
  df <- data.frame(gene = c("BRCA2", "TP53", "TP53", NA),
                   consequence = c("stop_gained", "missense_variant",
                                   "stop_gained", "missense_variant"))
  p <- plot_consequence_summary(df, group_by = "gene", top_n = 10)
  expect_equal(p$labels$title, "Top 2 mutated genes")
  expect_length(levels(p$data$gene), 2L)
  expect_equal(sum(p$data$n), 3L)

  df$sample <- c("S1", "S2", "S2", "S2")
  p <- plot_consequence_summary(df, group_by = "gene", samples = "S2")
  expect_equal(p$labels$title, "Top 1 mutated gene")
  expect_equal(levels(p$data$gene), "TP53")

  p <- plot_consequence_summary(df, group_by = "gene", top_n = 1)
  expect_equal(p$labels$title, "Top 1 mutated gene")
  expect_equal(levels(p$data$gene), "TP53")
})

test_that("gene summary is horizontal regardless of flip", {
  df <- data.frame(gene = c("BRCA2", "TP53"),
                   consequence = c("stop_gained", "missense_variant"))
  horizontal <- plot_consequence_summary(df, group_by = "gene", flip = FALSE)
  flipped <- plot_consequence_summary(df, group_by = "gene", flip = TRUE)
  expect_s3_class(horizontal$coordinates, "CoordFlip")
  expect_s3_class(flipped$coordinates, "CoordFlip")
  expect_equal(horizontal$data, flipped$data)
})

test_that("plot_consequence_summary group_by = 'gene' errors with no gene column", {
  df <- data.frame(pos = 1:3, ref = "A", alt = "T", consequence = "SNV")
  expect_error(
    plot_consequence_summary(df, group_by = "gene"),
    regexp = "No.*gene.*column"
  )
})

test_that("plot_consequence_summary supports position = 'fill'", {
  skip_if(!nzchar(vcf_path))
  vf <- read_vcf(vcf_path)
  p <- plot_consequence_summary(vf, position = "fill")
  expect_equal(p$labels$y, "Proportion")
})

test_that("plot_consequence_summary supports position = 'dodge'", {
  skip_if(!nzchar(vcf_path))
  vf <- read_vcf(vcf_path)
  p <- plot_consequence_summary(vf, position = "dodge")
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_s3_class(built$plot$layers[[1]]$position, "PositionDodge")
})

test_that("plot_consequence_summary applies the samples filter", {
  skip_if(!nzchar(vcf_path))
  vf <- read_vcf(vcf_path)
  p <- plot_consequence_summary(vf, samples = "TUMOR_S1")
  expect_equal(levels(droplevels(p$data$sample)), "TUMOR_S1")
})

test_that("plot_consequence_summary flip = TRUE flips coordinates", {
  skip_if(!nzchar(vcf_path))
  vf <- read_vcf(vcf_path)
  p <- plot_consequence_summary(vf, flip = TRUE)
  expect_s3_class(p$coordinates, "CoordFlip")
})

test_that("plot_consequence_summary accepts a custom palette", {
  skip_if(!nzchar(vcf_path))
  vf <- read_vcf(vcf_path)
  pal <- c(missense_variant = "#111111", frameshift_variant = "#222222",
           stop_gained = "#333333", synonymous_variant = "#444444",
           splice_site_variant = "#555555")
  p <- plot_consequence_summary(vf, palette = pal)
  built <- ggplot2::ggplot_build(p)
  expect_true(all(built$data[[1]]$fill %in% pal))
})

test_that("plot_consequence_summary snapshot is stable", {
  skip_if(!nzchar(vcf_path))
  testthat::skip_if_not_installed("vdiffr")
  vf <- read_vcf(vcf_path)
  vdiffr::expect_doppelganger(
    "consequence-summary-default", plot_consequence_summary(vf)
  )
})
