# Matching GWAS SNPs to genotyped variants ------------------------------------

# Do the GWAS alleles (a1, a2; either may be NA) agree with REF/ALT of the
# genotype record? Both strands are accepted. NA = nothing to compare.
.alleles_agree <- function(a1, a2, ref, alt) {
  comp <- function(x) chartr("ACGT", "TGCA", x)
  vapply(seq_along(ref), function(i) {
    g <- toupper(c(ref[i], unlist(strsplit(alt[i] %||% NA_character_, ",", fixed = TRUE))))
    g <- g[!is.na(g) & nzchar(g) & g != "."]
    w <- toupper(c(a1[i], a2[i]))
    w <- w[!is.na(w)]
    if (!length(g) || !length(w)) return(NA)
    all(w %in% g) || all(comp(w) %in% g)
  }, NA)
}

#' Match GWAS SNPs to genotyped variants
#'
#' Used by [quard_plot()] to find, for each genotyped variant, the GWAS SNP
#' it belongs to. A variant is matched **by SNP ID** when its ID (the VCF
#' `ID` or HapMap `rs#` column) is a SNP name of the GWAS file; otherwise
#' **by chromosome and position**. Each GWAS SNP is matched to at most one
#' variant, and a GWAS SNP matched by ID is never matched again by position.
#' When the GWAS file has allele columns (see [read_gwas()]) and the genotype
#' file has REF/ALT alleles, a pair whose alleles disagree (on either strand)
#' is not matched.
#'
#' A position match is called **ambiguous** when, in the input files, the
#' position carried more than one GWAS row (only the smallest P value is
#' kept by [read_gwas()]) or more than one genotype record (see
#' `prefer_ids` in [genotype_qc()]), or when the genotype record has its own
#' ID that differs from the GWAS SNP name.
#'
#' @param gwas GWAS rows ([read_gwas()] output, or a data frame with `snp`,
#'   `chr`, `pos` and optionally `a1`, `a2`).
#' @param info Variant table of a `qp_geno` object (`id`, `chr`, `pos`,
#'   optionally `ref`, `alt`).
#' @param gwas_dup_positions,geno_dup_positions Optional `"chr pos"` keys of
#'   positions that were duplicated in the GWAS and genotype input.
#' @return A list: `snp` (the GWAS SNP of each variant, `NA` if none),
#'   `how` (`"id"`, `"position"` or `NA`), `ambiguous` (logical) and
#'   `counts`, a named vector: `by_id`, `by_position`, `ambiguous`,
#'   `different_id`, `allele_mismatch`, `unmatched`.
#' @export
match_gwas_genotypes <- function(gwas, info, gwas_dup_positions = NULL, geno_dup_positions = NULL) {
  n <- nrow(info)
  gkey <- paste(gwas$chr, gwas$pos)
  vkey <- paste(info$chr, info$pos)
  has_al <- any(c("a1", "a2") %in% names(gwas))
  ga1 <- if ("a1" %in% names(gwas)) gwas$a1 else rep(NA_character_, nrow(gwas))
  ga2 <- if ("a2" %in% names(gwas)) gwas$a2 else rep(NA_character_, nrow(gwas))
  ref <- if (!is.null(info$ref)) info$ref else rep(NA_character_, n)
  alt <- if (!is.null(info$alt)) info$alt else rep(NA_character_, n)
  agree <- function(v, j) {
    if (!has_al || !length(v)) return(rep(TRUE, length(v)))
    a <- .alleles_agree(ga1[j], ga2[j], ref[v], alt[v])
    is.na(a) | a
  }
  m <- rep(NA_integer_, n)
  how <- rep(NA_character_, n)
  n_mis <- 0L

  # 1. by ID (same chromosome)
  j <- match(info$id, gwas$snp)
  j[!is.na(j) & gwas$chr[pmax(j, 1L)] != info$chr] <- NA_integer_
  v <- which(!is.na(j))
  ok <- agree(v, j[v])
  n_mis <- n_mis + sum(!ok)
  v <- v[ok]
  m[v] <- j[v]
  how[v] <- "id"

  # 2. by chromosome + position, for GWAS SNPs not yet used
  v <- which(is.na(m) & !(info$id %in% gwas$snp))
  j <- match(vkey[v], gkey)
  j[j %in% m] <- NA_integer_
  sel <- !is.na(j)
  v <- v[sel]
  j <- j[sel]
  dupj <- duplicated(j)
  v <- v[!dupj]
  j <- j[!dupj]
  ok <- agree(v, j)
  n_mis <- n_mis + sum(!ok)
  m[v[ok]] <- j[ok]
  how[v[ok]] <- "position"

  pos_m <- which(how %in% "position")
  real_id <- !(info$id %in% c(".", "", NA)) & info$id != paste0(info$chr, ":", info$pos)
  diff_id <- rep(FALSE, n)
  diff_id[pos_m] <- real_id[pos_m] & info$id[pos_m] != gwas$snp[m[pos_m]]
  amb <- rep(FALSE, n)
  amb[pos_m] <- vkey[pos_m] %in% c(gwas_dup_positions, geno_dup_positions) | diff_id[pos_m]
  list(snp = gwas$snp[m], how = how, ambiguous = amb,
       counts = c(by_id = sum(how %in% "id"), by_position = length(pos_m), ambiguous = sum(amb),
                  different_id = sum(diff_id), allele_mismatch = n_mis, unmatched = sum(is.na(m))))
}
