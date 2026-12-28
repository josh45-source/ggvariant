test_that("read_vcf expands named INFO fields with header types", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total read depth">',
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP membership">',
    '##INFO=<ID=STR,Number=1,Type=String,Description="String with ID=X,Type=Integer">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tT\t50\tPASS\tDP=45;AF=0.25;DB;STR=123",
    "chr1\t200\t.\tG\tC\t60\tPASS\tDP=.;AF=0.5;STR=abc",
    "chr1\t300\t.\tC\tA\t70\tPASS\t."
  ), tmp)
  on.exit(unlink(tmp))

  vf <- read_vcf(tmp, info_fields = c("DP", "AF", "DB", "STR"))
  expect_s3_class(vf, "gvf")
  expect_identical(vf$DP, c(45L, NA_integer_, NA_integer_))
  expect_equal(vf$AF, c(0.25, 0.5, NA_real_))
  expect_identical(vf$DB, c(TRUE, FALSE, FALSE))
  expect_identical(vf$STR, c("123", "abc", NA_character_))
})

test_that("read_vcf expands all INFO fields via info_fields = 'all'", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tT\t50\tPASS\tDP=30;AF=0.4;SOMATIC",
    "chr1\t200\t.\tG\tC\t60\tPASS\tDP=12;NOTE=ok"
  ), tmp)
  on.exit(unlink(tmp))

  vf <- read_vcf(tmp, info_fields = "all")
  expect_true(all(c("DP", "SOMATIC", "AF", "NOTE") %in% colnames(vf)))
  expect_identical(vf$DP, c(30L, 12L))
  expect_identical(vf$SOMATIC, c(TRUE, FALSE))
  expect_equal(vf$AF, c(0.4, NA_real_))
  expect_identical(vf$NOTE, c(NA_character_, "ok"))
})

test_that("read_vcf avoids prefix collisions and T/F or leading-zero traps", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tT\t50\tPASS\tMAX_DP=99;DP4=10,20,30,40;AA=T;CODE=007",
    "chr1\t200\t.\tG\tC\t60\tPASS\tDP=15;AA=F;CODE=008"
  ), tmp)
  on.exit(unlink(tmp))

  vf <- read_vcf(tmp, info_fields = c("DP", "DP4", "AA", "CODE"))
  expect_identical(vf$DP, c(NA_integer_, 15L))
  expect_identical(vf$DP4, c("10,20,30,40", NA_character_))
  expect_identical(vf$AA, c("T", "F"))
  expect_identical(vf$CODE, c("007", "008"))
})

test_that("read_vcf carries expanded INFO fields across samples and multi-allelic rows", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
    "chr1\t100\t.\tA\tT\t50\tPASS\tDP=20;AF=0.3\tGT\t0/1\t0/0",
    "chr1\t200\t.\tG\tA,C\t60\tPASS\tDP=40;AF=0.1,0.2\tGT\t0/0\t1/2"
  ), tmp)
  on.exit(unlink(tmp))

  vf <- read_vcf(tmp, info_fields = c("DP", "AF"))
  expect_equal(nrow(vf), 3L)
  expect_identical(vf$sample, c("S1", "S2", "S2"))
  expect_identical(vf$DP, c(20L, 40L, 40L))
  # AF is declared Number=A, so each row gets the value of its own allele
  expect_equal(vf$AF, c(0.3, 0.1, 0.2))
})

test_that("read_vcf handles absent fields, core column collisions, and empty VCFs", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    '##INFO=<ID=UNUSED_FLAG,Number=0,Type=Flag,Description="Unused flag">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tT\t50\tPASS\tgene=TP53"
  ), tmp)
  on.exit(unlink(tmp))

  expect_warning(
    vf <- read_vcf(tmp, info_fields = c("MISSING", "UNUSED_FLAG", "gene")),
    regexp = "collides"
  )
  expect_identical(vf$MISSING, NA_character_)
  expect_identical(vf$UNUSED_FLAG, FALSE)
  expect_true(is.na(vf$gene))
  expect_identical(vf$info_gene, "TP53")

  tmp_empty <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
  ), tmp_empty)
  on.exit(unlink(tmp_empty), add = TRUE)

  expect_warning(
    vf_empty <- read_vcf(tmp_empty, info_fields = c("DP", "NOTE")),
    regexp = "no variant records"
  )
  expect_equal(nrow(vf_empty), 0L)
  expect_true(all(c("DP", "NOTE") %in% colnames(vf_empty)))
  expect_type(vf_empty$DP, "integer")
  expect_type(vf_empty$NOTE, "character")
})
