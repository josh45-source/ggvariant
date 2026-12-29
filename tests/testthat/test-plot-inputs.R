variants_df <- function(consequence, ..., gene = "G1", sample = "S1") {
  n <- length(consequence)
  data.frame(chrom = "chr1", pos = seq_len(n), ref = "C", alt = "T",
             gene = gene, sample = sample, consequence = consequence, ...)
}
dot_colours <- function(p) ggplot2::layer_data(p, 2)$colour

# ── plot_lollipop() ──────────────────────────────────────────────────────────

test_that("colouring by sample gives each sample its own colour by default", {
  df <- variants_df(rep("missense_variant", 3), sample = c("S1", "S2", "S3"))
  expect_no_warning(cols <- dot_colours(plot_lollipop(df, color_by = "sample")))
  expect_length(unique(cols), 3L)
  expect_false("grey50" %in% cols)
})

test_that("a numeric colour column is treated as categories", {
  df <- variants_df(rep("missense_variant", 2), cluster = c(1, 2))
  expect_length(unique(dot_colours(plot_lollipop(df, color_by = "cluster"))), 2L)
})

test_that("lollipop consequences use the shared labels", {
  df <- variants_df(c("Missense_Mutation", "something_new", NA))
  p  <- plot_lollipop(df)
  expect_equal(p$data$.colour, c("missense_variant", "Other", "Unknown"))
  expect_equal(dot_colours(p),
               unname(gv_palette()[c("missense_variant", "Other", "Unknown")]))
})

test_that("genomic lollipops fill the axis instead of starting at zero", {
  df <- variants_df(rep("missense_variant", 2))
  df$pos <- c(7577120, 7579472)
  limits <- plot_lollipop(df)$scales$get_scales("x")$limits
  expect_gt(diff(range(df$pos)) / diff(limits), 0.8)
})

test_that("domains on another scale are left out with a warning", {
  df <- variants_df("missense_variant")
  df$pos <- 7577120
  domains <- data.frame(name = "DBD", start = 102, end = 292)
  expect_warning(p <- plot_lollipop(df, domains = domains), "do not overlap")
  expect_length(p$layers, 3L)
})

test_that("domains without protein_length are drawn when they do overlap", {
  df <- variants_df(rep("missense_variant", 2))
  df$pos <- c(150, 200)
  domains <- data.frame(name = "DBD", start = 102, end = 292)
  p <- plot_lollipop(df, domains = domains)
  expect_length(p$layers, 5L)
  limits <- p$scales$get_scales("x")$limits
  expect_lt(limits[1], 102)
  expect_gt(limits[2], 292)
})

test_that("the documented minimum columns are enough", {
  expect_s3_class(
    plot_lollipop(data.frame(pos = 1, consequence = "missense_variant")), "ggplot"
  )
  expect_s3_class(plot_tmb(data.frame(sample = c("a", "b"))), "ggplot")
})

test_that("legend titles survive replacing the colour scale", {
  df <- variants_df(c("missense_variant", "stop_gained"))
  expect_equal(plot_lollipop(df)$labels$colour, "Consequence")
  expect_equal(plot_lollipop(df, color_by = "sample")$labels$colour, "Sample")
  expect_equal(plot_oncoprint(df)$labels$fill, "Consequence")
  expect_equal(plot_consequence_summary(df)$labels$fill, "Consequence")
})

# ── Consequence labels ───────────────────────────────────────────────────────

test_that("compound consequences use their first, most severe term", {
  std <- ggvariant:::.standardise_consequence
  expect_equal(std("missense_variant&splice_region_variant"), "missense_variant")
  expect_equal(std("unheard_of&missense_variant"), "Other")
})

test_that("essential splice variants have their own colours", {
  expect_true(all(c("splice_donor_variant", "splice_acceptor_variant") %in%
                    names(gv_palette())))
})

test_that("the oncoprint shows MAF frameshifts as frameshifts", {
  df <- variants_df(c("Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation"),
                    gene = c("G1", "G2", "G3"))
  d <- plot_oncoprint(df)$data
  expect_equal(d$label[match(c("G1", "G2", "G3"), d$gene)],
               c("frameshift_variant", "frameshift_variant", "stop_gained"))
})

test_that("a mutated cell with no consequence is not shown as unmutated", {
  expect_equal(plot_oncoprint(variants_df(NA_character_))$data$label, "Unknown")
})

test_that("a palette keyed by MAF terms applies to MAF data", {
  pal <- c(Missense_Mutation = "#112233", Custom_Class = "#445566")
  df  <- variants_df(c("Missense_Mutation", "Custom_Class"), gene = c("G1", "G2"))
  expect_setequal(
    dot_colours(plot_lollipop(df[names(df) != "gene"], palette = pal)), pal
  )
  expect_setequal(
    ggplot2::layer_data(plot_consequence_summary(df, palette = pal))$fill, pal
  )
  expect_setequal(plot_oncoprint(df, palette = pal)$data$label, names(pal))
})

# ── plot_consequence_summary() ───────────────────────────────────────────────

test_that("labels that merge are counted as one bar", {
  df <- variants_df(c("Missense_Mutation", "missense_variant", "missense_variant",
                      "odd_one", "odd_two", "odd_two"))
  p <- plot_consequence_summary(df, position = "dodge")
  expect_equal(nrow(p$data), 2L)
  expect_equal(ggplot2::layer_data(p)$ymax, c(3, 3))
})

test_that("variants with no consequence are counted as Unknown", {
  p <- plot_consequence_summary(variants_df(c("missense_variant", NA, NA)))
  expect_equal(p$data$n[p$data$consequence == "Unknown"], 2L)
})

test_that("consequences are inferred when a plain data frame has none", {
  p <- plot_consequence_summary(data.frame(ref = c("C", "CA"), alt = c("T", "C")))
  expect_setequal(p$data$consequence, c("SNV", "deletion"))
  expect_error(plot_consequence_summary(data.frame(pos = 1)), "consequence")
})

# ── Factors, samples and spectrum ────────────────────────────────────────────

test_that("factor columns give the same plots as character columns", {
  chr <- variants_df(
    c("Frame_Shift_Del", "Nonsense_Mutation", "Missense_Mutation", "In_Frame_Del"),
    gene = paste0("G", 1:4)
  )
  fct <- as.data.frame(lapply(chr, function(x) if (is.character(x)) factor(x) else x))
  expect_equal(plot_oncoprint(fct)$data, plot_oncoprint(chr)$data)
  expect_equal(coerce_variants(fct), coerce_variants(chr))
  # A gvf whose column was turned into a factor afterwards
  vf <- coerce_variants(chr)
  vf$consequence <- factor(vf$consequence)
  expect_equal(plot_oncoprint(vf)$data, plot_oncoprint(chr)$data)
})

test_that("coerce_variants reads a factor position by its label", {
  df <- data.frame(chrom = "1", pos = factor("500"), ref = "C", alt = "T")
  expect_equal(coerce_variants(df)$pos, 500L)
})

test_that("coerce_variants errors on a mistyped optional column", {
  df <- variants_df("missense_variant")
  expect_error(coerce_variants(df, consequence = "typo"), "typo")
  expect_error(coerce_variants(df, gene = "typo"), "typo")
  expect_error(coerce_variants(df, sample = "typo"), "typo")
  expect_equal(coerce_variants(df, consequence = NULL)$consequence, "SNV")
})

test_that("unknown samples give a clear error, or a warning if others match", {
  df <- variants_df(rep("missense_variant", 2), sample = c("S1", "S2"))
  expect_error(plot_consequence_summary(df, samples = "zz"), "No samples remaining")
  expect_error(plot_variant_spectrum(df, sample = "zz"), "No samples remaining")
  expect_warning(plot_consequence_summary(df, samples = c("S1", "zz")), "zz")
  expect_warning(plot_oncoprint(df, samples = c("S1", "zz")), "zz")
  expect_warning(plot_tmb(df, samples = c("S1", "zz")), "zz")
})

test_that("variants with no sample are reported, not silently dropped", {
  df <- variants_df(rep("missense_variant", 3), sample = c("S1", "S2", NA))
  expect_message(plot_tmb(df), "Left out 1 variant")
  expect_message(plot_consequence_summary(df), "Left out 1 variant")
})

test_that("the spectrum counts only real base substitutions", {
  df <- data.frame(ref = c("C", "c", "A", "C", "N"), alt = c("T", "t", "-", "*", "A"))
  expect_message(p <- plot_variant_spectrum(df), "Excluded 3")
  expect_equal(as.character(p$data$subst), "C>T")
  expect_equal(p$data$freq, 1)
})

test_that("the spectrum always shows all six classes", {
  p <- plot_variant_spectrum(data.frame(ref = "C", alt = "T"))
  expect_equal(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels(),
               c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"))
})
