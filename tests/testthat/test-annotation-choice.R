annotated_vcf <- function(info, alt = "T", ref = "C", pos = 100, header = NULL,
                          filter = "PASS") {
  path <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2", header,
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
               paste("1", pos, ".", ref, alt, ".", filter, info, sep = "\t")),
             path)
  path
}
read_quietly <- function(...) suppressMessages(read_vcf(...))

# ── Most severe annotation ────────────────────────────────────────────────────

test_that("the first annotation is the default, the most severe is optional", {
  vcf <- annotated_vcf(paste0("CSQ=T|intron_variant|MODIFIER|AAA,",
                              "T|missense_variant|MODERATE|BBB,",
                              "T|stop_gained|HIGH|CCC,",
                              "T|stop_gained|HIGH|DDD"))
  first <- read_quietly(vcf)
  expect_equal(c(first$gene, first$consequence), c("AAA", "intron_variant"))

  # Ties go to the one listed first
  worst <- read_quietly(vcf, annotation = "most_severe")
  expect_equal(c(worst$gene, worst$consequence), c("CCC", "stop_gained"))
})

test_that("the most severe annotation is chosen within the row's own allele", {
  vcf <- annotated_vcf(paste0("ANN=T|synonymous_variant|LOW|AAA,",
                              "G|stop_gained|HIGH|BBB,",
                              "T|missense_variant|MODERATE|CCC"), alt = "T,G")
  v <- read_quietly(vcf, annotation = "most_severe")
  expect_equal(v$consequence, c("missense_variant", "stop_gained"))
  expect_equal(v$gene, c("CCC", "BBB"))
})

test_that("joined terms rank by their worst term", {
  vcf <- annotated_vcf(paste0("ANN=T|missense_variant|MODERATE|AAA,",
                              "T|intron_variant&splice_donor_variant|HIGH|BBB"))
  expect_equal(read_quietly(vcf, annotation = "most_severe")$gene, "BBB")
})

test_that("unlisted terms rank by IMPACT, or last without it", {
  vcf <- annotated_vcf(c(
    "ANN=T|missense_variant|MODERATE|AAA,T|exon_loss_variant|HIGH|BBB",
    "ANN=T|made_up||AAA,T|intergenic_variant|MODIFIER|BBB"
  ), pos = c(100, 200))
  expect_equal(read_quietly(vcf, annotation = "most_severe")$gene,
               c("BBB", "BBB"))
})

test_that("an unknown choice is refused", {
  expect_error(read_vcf(annotated_vcf("."), annotation = "worst"), "should be one of")
})

# ── bcftools csq ──────────────────────────────────────────────────────────────
# Records below are output of bcftools 1.19 on its own csq test data.

splice    <- "splice_region|XYZ|ENST1|protein_coding"
two_bases <- "missense|XYZ|ENST1|protein_coding|+|3R>3Q|107G>A+108T>A"

test_that("BCSQ gives gene and consequence in the usual terms", {
  vcf <- annotated_vcf(paste0("BCSQ=", c(
    "5_prime_utr|XYZ|ENST1|protein_coding",
    "*frameshift|XYZ|ENST1|protein_coding|+|12YVRT>12SYV|160TA>T",
    "stop_gained&frameshift|ABC|ENST2|protein_coding|-|11VVRTY>11*|105AC>A",
    "non_coding|mir-007||lincRNA"
  )), pos = 1:4)
  v <- read_quietly(vcf)
  expect_equal(v$consequence, c("5_prime_UTR_variant", "frameshift_variant",
                                "stop_gained&frameshift_variant",
                                "non_coding_transcript_variant"))
  expect_equal(v$gene, c("XYZ", "XYZ", "ABC", "mir-007"))
})

test_that("a BCSQ link takes the consequence written at the other record", {
  vcf <- annotated_vcf(
    paste0("BCSQ=", c(two_bases, paste0("@107,", splice), paste0(splice, ",@107"))),
    ref = c("G", "T", "T"), alt = "A", pos = c(107, 108, 108)
  )
  expect_equal(read_quietly(vcf)$consequence,
               c("missense_variant", "missense_variant", "splice_region_variant"))
  expect_equal(read_quietly(vcf, annotation = "most_severe")$consequence,
               rep("missense_variant", 3))
})

test_that("a BCSQ link works when the other record is filtered out", {
  vcf <- annotated_vcf(paste0("BCSQ=", c(two_bases, "@107")),
                       ref = c("G", "T"), alt = "A", pos = c(107, 108),
                       filter = c("LowQual", "PASS"))
  v <- read_quietly(vcf)
  expect_equal(v$pos, 108L)
  expect_equal(v$consequence, "missense_variant")
})

test_that("a BCSQ link that leads nowhere falls back to the variant type", {
  for (other in c("synonymous|XYZ|ENST1|protein_coding|+|3R|107G>A", splice)) {
    vcf <- annotated_vcf(paste0("BCSQ=", c(other, "@107", "@999")),
                         ref = c("G", "T", "T"), alt = "A", pos = c(107, 108, 109))
    v <- read_quietly(vcf)
    expect_equal(v$consequence[2:3], c("SNV", "SNV"))
    expect_equal(v$gene, c("XYZ", NA, NA))
  }
})

test_that("BCSQ at a multi-allelic site is matched by DNA change", {
  vcf <- annotated_vcf(paste0(
    "BCSQ=missense|XYZ|ENST1|protein_coding|+|2V>2L|103G>C,",
    "stop_gained|XYZ|ENST1|protein_coding|+|2V>2*|103G>A"
  ), ref = "G", alt = "A,C,T", pos = 103)
  v <- read_quietly(vcf)
  expect_equal(v$consequence, c("stop_gained", "missense_variant", "SNV"))
  expect_equal(v$gene, c("XYZ", "XYZ", NA))
})

test_that("BCSQ without a DNA change is shared by alleles only if positional", {
  vcf <- annotated_vcf(
    c("BCSQ=intron|XYZ||protein_coding",
      "BCSQ=splice_acceptor|XYZ|ENST1|protein_coding"),
    ref = "G", alt = "A,C", pos = c(10, 20)
  )
  expect_equal(read_quietly(vcf)$consequence,
               c("intron_variant", "intron_variant", "SNV", "SNV"))
})

test_that("following BCSQ links leaves the requested INFO columns unchanged", {
  vcf <- annotated_vcf(paste0("DP=5;BCSQ=", c(two_bases, "@107"), ";AF=0.5"),
                       ref = c("G", "T"), alt = "A", pos = c(107, 108))
  v <- read_quietly(vcf, info_fields = "BCSQ")
  expect_equal(v$BCSQ, c(two_bases, "@107"))
})

test_that("ANN and CSQ are used before BCSQ", {
  vcf <- annotated_vcf(paste0("BCSQ=", splice, ";CSQ=T|missense_variant|MODERATE|AAA"))
  expect_equal(read_quietly(vcf)$gene, "AAA")
})
