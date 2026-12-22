# Two-locus haplotype frequencies: the global maximum-likelihood solution is
# found also when the likelihood has two maxima (many double heterozygotes).

test_that("rice pair with 115 double heterozygotes matches PLINK 1.9", {
  # Two SNPs on rice chromosome 7 (Task 1c of the quardplot paper revision).
  # PLINK 1.9 --r2 dprime: R2 = 0.109329, DP = 1. quardplot <= 2.0.1 before the
  # fix (EM from an even split of the double heterozygotes) gave r2 0.0512 and
  # D' 0.6285, a lower local maximum of the likelihood.
  g <- suppressWarnings(read_vcf(test_path("fixtures", "em_pair_chr7.vcf"), verbose = FALSE))
  expect_equal(nrow(g$info), 2L)
  expect_equal(ncol(g$dosage), 588L)
  r2 <- calc_ld(g, method = "haplotype")
  dp <- calc_ld(g, stat = "dprime")
  expect_equal(r2[1, 2], 0.109329, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(dp[1, 2], 1, tolerance = 1e-4, ignore_attr = TRUE)
  X <- t(g$dosage)
  k <- quardplot:::.hap_counts_from_geno(X[, 1, drop = FALSE], X[, 2, drop = FALSE])
  expect_equal(as.numeric(k$dh), 115)
})

# brute-force maximum of the two-locus likelihood over the feasible range of p11
grid_max <- function(K11, K10, K01, K00, DH) {
  N <- K11 + K10 + K01 + K00 + 2 * DH
  pA <- (K11 + K10 + DH) / N
  pB <- (K11 + K01 + DH) / N
  lo <- max(0, pA + pB - 1)
  hi <- min(pA, pB)
  f <- function(x) quardplot:::.hap_loglik(x, K11, K10, K01, K00, DH, pA, pB)
  xs <- seq(lo, hi, length.out = 20001)
  ll <- f(xs)
  i <- which.max(ll)
  o <- stats::optimize(f, c(xs[max(1, i - 1)], xs[min(length(xs), i + 1)]), maximum = TRUE, tol = 1e-12)
  if (f(lo) > o$objective) o <- list(maximum = lo, objective = f(lo))
  if (f(hi) > o$objective) o <- list(maximum = hi, objective = f(hi))
  c(p11 = o$maximum, ll = o$objective)
}

test_that("synthetic pairs with many double heterozygotes reach the global maximum", {
  cases <- list(c(5, 468, 0, 425, 115), c(493, 4, 447, 0, 89), c(489, 5, 430, 0, 105),
                c(200, 180, 170, 210, 240), c(40, 300, 280, 30, 150), c(0, 250, 250, 0, 100),
                c(60, 70, 50, 60, 300), c(954, 117, 71, 0, 11), c(63, 754, 0, 255, 41))
  for (cs in cases) {
    k <- list(k11 = cs[1], k10 = cs[2], k01 = cs[3], k00 = cs[4], dh = cs[5])
    h <- quardplot:::.em_haplo(k)
    ref <- grid_max(cs[1], cs[2], cs[3], cs[4], cs[5])
    N <- sum(cs[1:4]) + 2 * cs[5]
    pA <- (cs[1] + cs[2] + cs[5]) / N
    pB <- (cs[1] + cs[3] + cs[5]) / N
    ll <- quardplot:::.hap_loglik(h$p11, cs[1], cs[2], cs[3], cs[4], cs[5], pA, pB)
    expect_gte(ll, ref[["ll"]] - 1e-8)
    expect_equal(h$p11, ref[["p11"]], tolerance = 1e-5)
    expect_equal(h$p11 + h$p10 + h$p01 + h$p00, 1, tolerance = 1e-12)
    expect_true(all(c(h$p11, h$p10, h$p01, h$p00) >= -1e-12))
  }
})

test_that("a synthetic genotype pair with two likelihood maxima gives the higher one via calc_ld", {
  # 564 samples: 115 double heterozygotes, the rest (almost all) homozygous; written as a VCF
  set.seed(3)
  a <- c(rep(1, 115), rep(2, 2), rep(2, 1), rep(2, 234), rep(0, 212))
  b <- c(rep(1, 115), rep(2, 2), rep(1, 1), rep(0, 234), rep(0, 212))
  gt <- function(v) c("0/0", "0/1", "1/1")[v + 1]
  f <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
               paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                       sprintf("S%03d", seq_along(a))), collapse = "\t"),
               paste(c("chr1", 100, "snpA", "A", "G", ".", "PASS", ".", "GT", gt(a)), collapse = "\t"),
               paste(c("chr1", 900, "snpB", "C", "T", ".", "PASS", ".", "GT", gt(b)), collapse = "\t")), f)
  g <- read_vcf(f, verbose = FALSE)
  X <- t(g$dosage)
  k <- quardplot:::.hap_counts_from_geno(X[, 1, drop = FALSE], X[, 2, drop = FALSE])
  cs <- c(k$k11, k$k10, k$k01, k$k00, k$dh)
  ref <- grid_max(cs[1], cs[2], cs[3], cs[4], cs[5])
  N <- sum(cs[1:4]) + 2 * cs[5]
  pA <- (cs[1] + cs[2] + cs[5]) / N
  pB <- (cs[1] + cs[3] + cs[5]) / N
  # the likelihood really has two maxima: the even-start EM solution is a lower one
  x_even <- (cs[1] + cs[5] / 2) / N
  for (i in 1:5000) {
    th <- x_even * (1 - pA - pB + x_even) / (x_even * (1 - pA - pB + x_even) + (pA - x_even) * (pB - x_even))
    x_even <- (cs[1] + cs[5] * th) / N
  }
  ll <- function(x) quardplot:::.hap_loglik(x, cs[1], cs[2], cs[3], cs[4], cs[5], pA, pB)
  expect_gt(ref[["ll"]] - ll(x_even), 0.1)
  h <- quardplot:::.em_haplo(k)
  expect_equal(as.numeric(h$p11), ref[["p11"]], tolerance = 1e-5)
  D <- ref[["p11"]] - pA * pB
  r2_ref <- D^2 / (pA * (1 - pA) * pB * (1 - pB))
  expect_equal(calc_ld(g, method = "haplotype")[1, 2], r2_ref, tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("pairs without double heterozygotes keep the counted frequencies; matrices work", {
  k <- list(k11 = matrix(c(10, 4, 4, 10), 2), k10 = matrix(c(0, 6, 6, 0), 2),
            k01 = matrix(c(0, 2, 2, 0), 2), k00 = matrix(c(10, 8, 8, 10), 2), dh = matrix(c(0, 3, 3, 0), 2))
  h <- quardplot:::.em_haplo(k)
  expect_equal(dim(h$p11), c(2L, 2L))
  expect_equal(h$p11[1, 1], 0.5)
  expect_equal(h$p00[1, 1], 0.5)
  one <- quardplot:::.em_haplo(list(k11 = 4, k10 = 6, k01 = 2, k00 = 8, dh = 3))
  expect_equal(h$p11[1, 2], one$p11)
  expect_equal(h$p11[2, 1], one$p11)
})
