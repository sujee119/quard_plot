# Matching GWAS SNPs to genotyped variants (version 2.0.1) ----------------------

qp_info <- function(id, pos, ref = "A", alt = "G", chr = "1") {
  data.frame(id = id, chr = chr, pos = pos, ref = ref, alt = alt, stringsAsFactors = FALSE)
}

test_that("SNPs are matched by ID first, then by chromosome + position", {
  gw <- read_gwas(data.frame(SNP = c("s1", "s2", "s3", "s4"), CHR = 1, BP = c(100, 200, 300, 400),
                             P = c(0.1, 0.2, 0.3, 0.4)), verbose = FALSE)
  # s1: same ID and position; rs9: other ID at the position of s3;
  # "1:400": no ID in the VCF, position of s4; s2 is genotyped at another position
  info <- qp_info(c("s1", "s2", "rs9", "1:400", "x5"), c(100, 250, 300, 400, 500))
  m <- match_gwas_genotypes(gw, info)
  expect_equal(m$snp, c("s1", "s2", "s3", "s4", NA))
  expect_equal(m$how, c("id", "id", "position", "position", NA))
  expect_equal(m$ambiguous, c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(unname(m$counts[c("by_id", "by_position", "ambiguous", "different_id", "unmatched")]),
               c(2, 2, 1, 1, 1))
})

test_that("a P value is never joined to the genotypes of another variant at the same position", {
  # Two GWAS SNPs at position 600: read_gwas() keeps the smaller P value (sB).
  gw <- read_gwas(data.frame(SNP = c("sA", "sB", "s7"), CHR = 1, BP = c(600, 600, 700),
                             P = c(0.01, 1e-5, 0.5)), verbose = FALSE)
  expect_equal(gw$snp, c("sB", "s7"))
  expect_equal(attr(gw, "dup_positions"), "1 600")
  # The genotype file also has two records at 600, sA first.
  g <- as_genotypes(rbind(c(0, 0, 2, 2, 0, 2), c(2, 2, 0, 0, 2, 2), c(0, 2, 0, 2, 0, 2)), chr = 1,
                    pos = c(600, 600, 700), id = c("sA", "sB", "s7"))
  q_old <- genotype_qc(g, min_maf = 0, verbose = FALSE)
  expect_equal(q_old$info$id, c("sA", "s7"))      # first record (version 2.0.0 rule)
  q <- genotype_qc(g, min_maf = 0, prefer_ids = gw$snp, verbose = FALSE)
  expect_equal(q$info$id, c("sB", "s7"))          # the record of the GWAS SNP
  expect_equal(q$dup, list(positions = 1L, by_id = 1L, not_first = 1L))
  expect_equal(q$dosage[1, ], c(2, 2, 0, 0, 2, 2))
  m <- match_gwas_genotypes(gw, q$info)
  expect_equal(m$snp, c("sB", "s7"))
  expect_equal(m$how, c("id", "id"))
  # with the 2.0.0 rule the record sA is left; matched to sB only by position
  # (the fallback), and this match is flagged as ambiguous (duplicated position, other ID)
  m_old <- match_gwas_genotypes(gw, q_old$info, gwas_dup_positions = attr(gw, "dup_positions"))
  expect_equal(m_old$snp, c("sB", "s7"))
  expect_equal(m_old$how, c("position", "id"))
  expect_equal(m_old$ambiguous, c(TRUE, FALSE))
  expect_equal(m_old$counts[["different_id"]], 1)
})

test_that("no ID match at a duplicated position keeps the first record", {
  g <- as_genotypes(rbind(c(0, 2, 0, 2), c(2, 0, 2, 0)), chr = 1, pos = c(50, 50), id = c("a", "b"))
  q <- genotype_qc(g, min_maf = 0, prefer_ids = c("zzz"), verbose = FALSE)
  expect_equal(q$info$id, "a")
  expect_equal(q$dup, list(positions = 1L, by_id = 0L, not_first = 0L))
})

test_that("alleles are compared when the GWAS file has allele columns", {
  gw <- read_gwas(data.frame(SNP = c("s1", "s2", "s3", "s4"), CHR = 1, BP = c(100, 200, 300, 400),
                             P = 0.5, A1 = c("G", "C", "T", NA), A2 = c("A", "A", "C", NA)),
                  verbose = FALSE)
  expect_true(all(c("a1", "a2") %in% names(gw)))
  info <- qp_info(c("s1", "1:200", "1:300", "1:400"), c(100, 200, 300, 400))  # all REF A, ALT G
  m <- match_gwas_genotypes(gw, info)
  # s1 agrees; s2 (A/C) disagrees with A/G; s3 (T/C) is A/G on the other strand; s4 has no alleles
  expect_equal(m$snp, c("s1", NA, "s3", "s4"))
  expect_equal(m$counts[["allele_mismatch"]], 1)
  # an ID match with disagreeing alleles is not matched by position instead
  info2 <- qp_info("s2", 200)
  expect_true(is.na(match_gwas_genotypes(gw, info2)$snp))
})

test_that("quard_plot reports the matching in the README", {
  ex <- qp_example()
  on.exit(set_species(NULL, verbose = FALSE))
  set_species("rice", verbose = FALSE)
  out <- file.path(tempdir(), "qp_test_match")
  res <- quard_plot(ex$gwas, ex$gff, ex$vcf, chr = ex$chr, pos = ex$pos, panels = "none",
                    output = file.path(out, "locus.pdf"), verbose = FALSE)
  rd <- readLines(res$files[["readme"]])
  expect_true(any(grepl("^SNP matching: +[0-9]+ genotyped variant\\(s\\) matched to GWAS SNPs: [0-9]+ by SNP ID", rd)))
  expect_true(any(grepl("^Duplicated positions:", rd)))
  expect_true(all(res$genotypes$info$match %in% c("id", "position", NA)))
  # every matched variant's GWAS SNP has the same position (simulated data are consistent)
  gw <- read_gwas(ex$gwas, verbose = FALSE)
  i <- which(!is.na(res$genotypes$info$gwas_snp))
  expect_equal(res$genotypes$info$pos[i], gw$pos[match(res$genotypes$info$gwas_snp[i], gw$snp)])
})
