test_that("read_vcf errors clearly on a nonexistent path", {
  expect_error(read_vcf("does_not_exist_at_all.vcf"), regexp = "File not found")
})

test_that("read_vcf errors clearly when the #CHROM header is missing", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "chr1\t100\t.\tA\tT\t50\tPASS\t."
  ), tmp)
  on.exit(unlink(tmp))
  expect_error(read_vcf(tmp), regexp = "no.*#CHROM.*header")
})

test_that("read_vcf errors clearly on a data line with the wrong field count", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tT\t50\tPASS\t.",
    "chr1\t200\t.\tA\tT\t50\tPASS"
  ), tmp)
  on.exit(unlink(tmp))
  expect_error(read_vcf(tmp), regexp = "wrong number of tab-separated fields")
})

test_that("read_vcf returns an empty gvf for a header-only VCF", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
  ), tmp)
  on.exit(unlink(tmp))
  expect_warning(vf <- read_vcf(tmp), regexp = "no variant records")
  expect_s3_class(vf, "gvf")
  expect_equal(nrow(vf), 0L)
})

test_that("read_vcf reads a gzipped VCF", {
  tmp <- tempfile(fileext = ".vcf.gz")
  con <- gzfile(tmp, "w")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tT\t50\tPASS\tANN=T|missense_variant|MODERATE|TP53"
  ), con)
  close(con)
  on.exit(unlink(tmp))
  vf <- read_vcf(tmp)
  expect_equal(nrow(vf), 1L)
  expect_equal(vf$gene, "TP53")
})

test_that("read_vcf handles a VCF with no ANN/CSQ INFO field", {
  tmp <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tT\t50\tPASS\tDP=45"
  ), tmp)
  on.exit(unlink(tmp))
  vf <- read_vcf(tmp)
  expect_equal(nrow(vf), 1L)
  expect_true(is.na(vf$gene))
  expect_equal(vf$consequence, "SNV")
})

# bgzip writes a file as several gzip blocks, usually with the header alone in
# the first one. Appending with gzfile() gives the same structure.
test_that("files made of several gzip blocks are read completely", {
  write_blocks <- function(lines, n_header) {
    path <- tempfile(fileext = ".gz")
    con <- gzfile(path, "w")
    writeLines(lines[seq_len(n_header)], con)
    close(con)
    con <- gzfile(path, "a")
    writeLines(lines[-seq_len(n_header)], con)
    close(con)
    path
  }
  vcf <- system.file("extdata", "example.vcf", package = "ggvariant")
  maf <- system.file("extdata", "example.maf", package = "ggvariant")
  vcf_lines <- readLines(vcf)
  vcf_gz <- write_blocks(vcf_lines, sum(startsWith(vcf_lines, "#")))
  maf_gz <- write_blocks(readLines(maf), 5L)
  on.exit(unlink(c(vcf_gz, maf_gz)))

  expect_identical(suppressMessages(read_vcf(vcf_gz)),
                   suppressMessages(read_vcf(vcf)))
  expect_identical(suppressMessages(read_maf(maf_gz)),
                   suppressMessages(read_maf(maf)))
})
