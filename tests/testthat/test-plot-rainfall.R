snvs <- function(chrom, pos, ref = "C", alt = "T", ...) {
  data.frame(chrom = chrom, pos = pos, ref = ref, alt = alt, ...)
}

test_that("distances are to the previous mutation on the same chromosome", {
  p <- plot_rainfall(snvs(c("chr1", "chr2", "chr1", "chr1", "chr2"),
                          c(1000, 50, 100, 400, 80)))
  expect_equal(p$data$chrom, c("chr1", "chr1", "chr2"))
  expect_equal(p$data$pos, c(400, 1000, 80))
  expect_equal(p$data$distance, c(300, 600, 30))
  # chr2 starts where chr1 ends
  expect_equal(p$data$x, c(400, 1000, 1080))
  expect_no_warning(ggplot2::ggplot_build(p))
})

test_that("changes at one position share a distance, and copies count once", {
  p <- plot_rainfall(snvs("1", c(10, 30, 30, 30, 70),
                          alt = c("T", "T", "A", "A", "T")))
  expect_equal(p$data$distance, c(20, 20, 40))
  expect_true(all(p$data$distance > 0))
})

test_that("chromosomes are in genome order", {
  expect_equal(.chrom_order(c("chrX", "chr10", "chrM", "chr2", "chrY", "chrUn")),
               c("chr2", "chr10", "chrX", "chrY", "chrM", "chrUn"))
  p <- plot_rainfall(snvs(rep(c("X", "10", "2"), each = 2), c(1, 5)))
  expect_equal(unique(p$data$chrom), c("2", "10", "X"))
  p <- plot_rainfall(snvs(factor(rep(c("X", "2"), each = 2)), c(1, 5)))
  expect_equal(unique(p$data$chrom), c("2", "X"))
})

test_that("substitutions are coloured by class, and indels are left out", {
  df <- snvs("1", c(10, 20, 30, 40), ref = c("C", "G", "t", "CA"),
             alt = c("T", "A", "g", "C"))
  expect_message(p <- plot_rainfall(df), "Excluded 1 non-SNV record")
  expect_equal(as.character(p$data$subst), c("C>T", "T>G"))
  custom <- plot_rainfall(df[1:3, ], palette = c("C>T" = "#123456", "T>G" = "red"))
  expect_equal(ggplot2::ggplot_build(custom)$data[[2]]$colour, c("#123456", "red"))
})

test_that("one sample is plotted, by default the one with most variants", {
  df <- snvs("1", c(10, 20, 35, 11, 12), sample = c("A", "A", "A", "B", "B"))
  expect_message(p <- plot_rainfall(df), "most variants: \"A\"")
  expect_equal(p$data$distance, c(10, 15))
  expect_equal(p$labels$title, "A")
  expect_equal(plot_rainfall(df, sample = "B")$data$distance, 1)
  expect_error(plot_rainfall(df, sample = c("A", "B")), "single sample")
  expect_error(plot_rainfall(df, sample = "Z"), "No samples remaining")
})

test_that("data without distances gives a clear error", {
  expect_error(plot_rainfall(snvs(c("1", "2"), 5)), "no distances|no.*distances")
  expect_error(plot_rainfall(data.frame(pos = 1)), "chrom")
})

test_that("long genomes do not overflow", {
  p <- plot_rainfall(snvs(rep(as.character(1:22), each = 2),
                          rep(c(1L, 240000000L), 22)))
  expect_equal(max(p$data$x), 22 * 240000000)
})

test_that("an interactive rainfall plot has readable tooltips", {
  skip_if_not_installed("plotly")
  p <- plot_rainfall(snvs("chr1", c(1000, 2500)), interactive = TRUE)
  expect_s3_class(p, "plotly")
  text <- unlist(lapply(p$x$data, `[[`, "text"))
  expect_true(any(grepl("chr1:2,500<br>Change: C>T<br>Distance: 1,500 bp", text,
                        fixed = TRUE)))
})

test_that("plot_rainfall snapshot is stable", {
  skip_if_not_installed("vdiffr")
  df <- snvs(rep(c("chr1", "chr2", "chrX"), each = 12),
             rep(cumsum(c(5e6, 2e6, 9e5, 100, 40, 300, 25, 3e6, 7e5, 4e6, 60, 1e6)), 3),
             alt = c("A", "G", "T"))
  vdiffr::expect_doppelganger("rainfall-default", plot_rainfall(df))
})
