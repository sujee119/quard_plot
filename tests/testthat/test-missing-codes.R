# Non-standard missing genotype codes (version 2.0.1) ---------------------------

qp_write_vcf <- function(gt_rows, ids = paste0("v", seq_along(gt_rows)), pos = seq_along(gt_rows) * 100,
                         ref = "A", alt = "G") {
  n_s <- length(gt_rows[[1]])
  f <- tempfile(fileext = ".vcf")
  body <- vapply(seq_along(gt_rows), function(i) {
    paste(c("chr1", pos[i], ids[i], ref, alt, ".", "PASS", ".", "GT", gt_rows[[i]]), collapse = "\t")
  }, "")
  writeLines(c("##fileformat=VCFv4.2",
               paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                       paste0("s", seq_len(n_s))), collapse = "\t"),
               body), f)
  f
}

test_that("alleles that are not whole numbers are missing, not ALT", {
  gt <- matrix(c("NA/NA", "0/NA", "NA|1", "./.", ".", "0/0", "0/1", "1/1", "1|0"), nrow = 1)
  conv <- quardplot:::.gt_to_dosage(gt)
  expect_equal(as.vector(conv$dosage), c(NA, NA, NA, NA, NA, 0, 1, 2, 1))
  expect_equal(conv$n_nonstandard, 3)
  # an R NA cell (fread reads a bare "NA" as NA) is missing too
  expect_true(is.na(quardplot:::.gt_to_dosage(matrix(NA_character_))$dosage[1, 1]))
})

test_that("read_vcf sets NA/NA, 0/NA and NA|1 to missing with one warning", {
  f <- qp_write_vcf(list(c("NA/NA", "0/NA", "NA|1", "./.", ".", "0/0"),
                         c("0/0", "0/1", "1/1", "1/NA", "0/0", "1/1")))
  expect_warning(g <- read_vcf(f, verbose = FALSE),
                 "4 genotype calls used a non-standard missing code \\(e.g. NA\\) and were set to missing")
  expect_equal(g$dosage[1, ], rep(c(NA, 0), c(5, 1)))
  expect_equal(g$dosage[2, ], c(0, 1, 2, NA, 0, 2))
  expect_equal(g$n_nonstandard, 4)
  # standard files: no warning
  f2 <- qp_write_vcf(list(c("0/0", "./.", "1/1"), c("0|1", ".|.", "1|1")))
  expect_no_warning(read_vcf(f2, verbose = FALSE))
})

test_that("NA codes no longer change allele frequencies or LD", {
  set.seed(1)
  a <- sample(c("0/0", "1/1"), 60, replace = TRUE)
  b <- ifelse(runif(60) < 0.9, a, ifelse(a == "0/0", "1/1", "0/0"))
  a_na <- a
  a_na[1:6] <- "NA/NA"
  a_dot <- a
  a_dot[1:6] <- "./."
  g_na <- suppressWarnings(read_vcf(qp_write_vcf(list(a_na, b)), verbose = FALSE))
  g_dot <- read_vcf(qp_write_vcf(list(a_dot, b)), verbose = FALSE)
  expect_identical(g_na$dosage, g_dot$dosage)
  expect_equal(unname(calc_ld(g_na)), unname(calc_ld(g_dot)))
})

test_that("HapMap missing codes (N, NN, --, 00, NA) are missing", {
  f <- tempfile(fileext = ".hmp.txt")
  hdr <- c("rs#", "alleles", "chrom", "pos", "strand", "assembly#", "center", "protLSID", "assayLSID",
           "panelLSID", "QCcode", paste0("s", 1:9))
  row <- c("m1", "A/G", "1", "100", "+", rep("NA", 6), "AA", "GG", "AG", "R", "N", "NN", "--", "00", "NA")
  writeLines(c(paste(hdr, collapse = "\t"), paste(row, collapse = "\t")), f)
  g <- read_hapmap(f, verbose = FALSE)
  expect_equal(as.vector(g$dosage), c(0, 2, 1, 1, NA, NA, NA, NA, NA))
})
