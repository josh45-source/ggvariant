# Writes a one-off VCF to the session's temporary directory. Each record is c(REF, ALT, FILTER, INFO, FORMAT, <samples>).
local_vcf <- function(records, samples = "S1", header = character()) {
  path <- tempfile(fileext = ".vcf")
  body <- vapply(seq_along(records), function(i) {
    r <- records[[i]]
    paste(c("chr1", i * 100L, ".", r[1:2], "50", r[3:length(r)]), collapse = "\t")
  }, "")
  cols <- c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
            "FORMAT", samples)
  writeLines(c("##fileformat=VCFv4.2", header, paste(cols, collapse = "\t"), body),
             path)
  path
}
carriers <- function(vf) sort(paste0(vf$sample, ":", vf$alt))

test_that("samples at a multi-allelic site only get the alleles they carry", {
  vcf <- local_vcf(
    list(c("C", "A,T", "PASS", ".", "GT", "0/1", "0/2", "1|2", "0/0", "./.")),
    samples = paste0("S", 1:5)
  )
  vf <- read_vcf(vcf)
  expect_equal(carriers(vf), c("S1:A", "S2:T", "S3:A", "S3:T"))
})

test_that("splitting a multi-allelic site keeps records in file order", {
  vcf <- local_vcf(list(
    c("C", "A,T", "PASS", ".", "GT", "1/2"),
    c("G", "C", "PASS", ".", "GT", "0/1")
  ))
  expect_equal(read_vcf(vcf)$pos, c(100L, 100L, 200L))
})

test_that("allele index 10 is not confused with allele 1", {
  expect_false(ggvariant:::.gt_has_alt("0/10", 1L))
  expect_true(ggvariant:::.gt_has_alt("0/10", 10L))
})

test_that("each ALT allele gets its own annotation", {
  vcf <- local_vcf(list(c(
    "C", "A,T", "PASS",
    "ANN=T|stop_gained|HIGH|G1,A|missense_variant|MODERATE|G1", "GT", "1/2"
  )))
  vf <- read_vcf(vcf)
  expect_equal(vf$consequence[vf$alt == "A"], "missense_variant")
  expect_equal(vf$consequence[vf$alt == "T"], "stop_gained")
})

test_that("VEP's trimmed indel alleles are matched", {
  vcf <- local_vcf(list(c(
    "CA", "C,CAA", "PASS",
    "CSQ=AA|inframe_insertion|MODERATE|G1,-|frameshift_variant|HIGH|G1",
    "GT", "1/2"
  )))
  vf <- read_vcf(vcf)
  expect_equal(vf$consequence[vf$alt == "C"], "frameshift_variant")
  expect_equal(vf$consequence[vf$alt == "CAA"], "inframe_insertion")
})

test_that("an allele with no annotation at a multi-allelic site is not guessed", {
  vcf <- local_vcf(list(
    c("C", "A,T", "PASS", "ANN=T|stop_gained|HIGH|G1", "GT", "1/2")
  ))
  vf <- read_vcf(vcf)
  expect_equal(vf$consequence[vf$alt == "A"], "SNV")
  expect_true(is.na(vf$gene[vf$alt == "A"]))
})

test_that("CSQ field order is read from the header", {
  vcf <- local_vcf(
    list(c("C", "T", "PASS", "CSQ=TP53|ENSG1|missense_variant|T", "GT", "0/1")),
    header = paste0(
      '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations ',
      'from Ensembl VEP. Format: SYMBOL|Gene|Consequence|Allele">'
    )
  )
  vf <- read_vcf(vcf)
  expect_equal(vf$gene, "TP53")
  expect_equal(vf$consequence, "missense_variant")
})

test_that("ALLELE_NUM is used to match annotations when VEP provides it", {
  vcf <- local_vcf(
    list(c("C", "A,T", "PASS",
           "CSQ=x|stop_gained|G2|2,x|missense_variant|G1|1", "GT", "1/2")),
    header = paste0('##INFO=<ID=CSQ,Number=.,Type=String,Description="',
                    'Format: Allele|Consequence|SYMBOL|ALLELE_NUM">')
  )
  vf <- read_vcf(vcf)
  expect_equal(vf$gene[order(vf$alt)], c("G1", "G2"))
})

test_that("the real SnpEff header layout is understood", {
  header <- paste0(
    "##INFO=<ID=ANN,Number=.,Type=String,Description=\"Functional annotations: ",
    "'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID' \">"
  )
  layout <- ggvariant:::.ann_layout("ANN", header)
  expect_equal(layout$allele, 1L)
  expect_equal(layout$consequence, 2L)
  expect_equal(layout$gene, 4L)
})

test_that("bcftools BCSQ is read with its own layout, not as CSQ", {
  vcf <- local_vcf(list(
    c("C", "T", "PASS", "BCSQ=missense|TP53|ENST1|protein_coding", "GT", "0/1")
  ))
  vf <- read_vcf(vcf)
  expect_equal(vf$consequence, "missense_variant")
  expect_equal(vf$gene, "TP53")
})

test_that("an empty gene symbol becomes NA", {
  vcf <- local_vcf(list(
    c("C", "T", "PASS", "CSQ=T|intergenic_variant|MODIFIER||||", "GT", "0/1")
  ))
  vf <- read_vcf(vcf)
  expect_true(is.na(vf$gene))
  expect_equal(vf$consequence, "intergenic_variant")
})

test_that("records without GT are kept once, unassigned, with a warning", {
  vcf <- local_vcf(
    list(c("C", "T", "PASS", ".", "DP:AU", "35:0,0", "40:9,9")),
    samples = c("NORMAL", "TUMOR")
  )
  expect_warning(vf <- read_vcf(vcf), regexp = "no GT")
  expect_equal(nrow(vf), 1L)
  expect_true(is.na(vf$sample))
})

test_that("files mixing records with and without GT are handled per record", {
  vcf <- local_vcf(list(
    c("C", "T", "PASS", ".", "GT:DP", "0/1:9"),
    c("G", "A", "PASS", ".", "DP", "9")
  ))
  expect_warning(vf <- read_vcf(vcf), regexp = "no GT")
  expect_equal(vf$sample, c("S1", NA))
})

test_that("GT is found when it is not the first FORMAT field", {
  vcf <- local_vcf(
    list(c("C", "T", "PASS", ".", "DP:GT", "35:0/0", "40:0/1")),
    samples = c("S1", "S2")
  )
  expect_equal(read_vcf(vcf)$sample, "S2")
})

test_that("an unknown sample name is an error", {
  vcf <- local_vcf(list(c("C", "T", "PASS", ".", "GT", "0/1")))
  expect_error(read_vcf(vcf, samples = c("S1", "TYPO")), regexp = "TYPO")
  expect_equal(nrow(read_vcf(vcf, samples = "S1")), 1L)
})

test_that("a file whose records all fail the filter gives an empty gvf", {
  vcf <- local_vcf(list(c("C", "T", "LowQual", ".", "GT", "0/1")))
  expect_warning(vf <- read_vcf(vcf), regexp = "after filtering")
  expect_s3_class(vf, "gvf")
  expect_equal(nrow(vf), 0L)
})

test_that("records without an ALT allele are dropped", {
  vcf <- local_vcf(list(
    c("C", ".", "PASS", ".", "GT", "0/0"),
    c("C", "T", "PASS", ".", "GT", "0/1")
  ))
  expect_equal(read_vcf(vcf)$pos, 200L)
})

test_that(".infer_consequence handles symbolic and placeholder alleles", {
  infer <- ggvariant:::.infer_consequence
  expect_equal(
    infer("C", c("<DEL>", "<DUP:TANDEM>", "*", "C[chr2:5[", "T")),
    c("deletion", "insertion", "Other", "Other", "SNV")
  )
  expect_equal(infer(c("A", "-", "-"), c("-", "T", "TT")),
               c("deletion", "insertion", "insertion"))
})
