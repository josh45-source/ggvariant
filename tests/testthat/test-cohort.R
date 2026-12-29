df <- data.frame(
  gene        = c("TP53", "TP53", "KRAS"),
  sample      = c("S1", "S2", "S2"),
  consequence = "missense_variant"
)

test_that("plot_oncoprint shows cohort samples with no variants, last", {
  p <- plot_oncoprint(df, cohort = c("S0", "S1", "S2", "S3"))
  expect_equal(levels(p$data$sample), c("S2", "S1", "S0", "S3"))
  expect_true(all(is.na(p$data$label[p$data$sample %in% c("S0", "S3")])))
  # Their columns are on the axis, and drawn in the background colour
  expect_equal(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels(),
               c("S2", "S1", "S0", "S3"))
  tiles <- ggplot2::layer_data(p, 1)
  expect_equal(unique(tiles$fill[is.na(p$data$label)]), "grey92")
})

test_that("unaltered cells have no legend entry", {
  p <- plot_oncoprint(df)
  built <- ggplot2::ggplot_build(p)
  fill  <- built$plot$scales$get_scales("fill")
  expect_equal(as.vector(fill$get_labels()), "missense_variant")
})

test_that("plot_tmb shows cohort samples with no variants as zero", {
  d <- plot_tmb(df, cohort = c("S1", "S2", "S3"))$data
  expect_equal(d$tmb[match(c("S1", "S2", "S3"), d$sample)], c(1, 2, 0))
  d <- plot_tmb(df, cohort = c("S1", "S2", "S3"), mb_size = 2)$data
  expect_equal(d$tmb[match(c("S1", "S2", "S3"), d$sample)], c(0.5, 1, 0))
})

test_that("without cohort, only samples with variants are shown", {
  expect_setequal(levels(plot_oncoprint(df)$data$sample), c("S1", "S2"))
  expect_setequal(as.character(plot_tmb(df)$data$sample), c("S1", "S2"))
})

test_that("samples can select a cohort sample with no variants", {
  cohort <- c("S1", "S2", "S3")
  expect_no_warning({
    p1 <- plot_oncoprint(df, samples = c("S1", "S3"), cohort = cohort)
    p2 <- plot_tmb(df, samples = c("S1", "S3"), cohort = cohort)
  })
  expect_setequal(levels(p1$data$sample), c("S1", "S3"))
  expect_setequal(as.character(p2$data$sample), c("S1", "S3"))
})

test_that("a sample missing from cohort is kept, with a warning", {
  expect_warning(p <- plot_tmb(df, cohort = c("S1", "S3")), "S2")
  expect_setequal(as.character(p$data$sample), c("S1", "S2", "S3"))
})

test_that("cohort accepts factors, duplicates and missing values", {
  d <- plot_tmb(df, cohort = factor(c("S1", "S2", "S3", "S3", NA)))$data
  expect_setequal(as.character(d$sample), c("S1", "S2", "S3"))
})

test_that("sample_order can place a cohort sample with no variants", {
  p <- plot_tmb(df, cohort = c("S1", "S2", "S3"),
                sample_order = c("S3", "S1", "S2"))
  expect_equal(levels(p$data$sample), c("S3", "S1", "S2"))
})
