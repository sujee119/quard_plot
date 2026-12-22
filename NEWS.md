# quardplot 2.0.1

Bug fixes; no change for VCF files with standard missing calls (`./.`) and
GWAS and genotype files without duplicated positions.

* **Haplotype-based LD (`method = "haplotype"`, `stat = "dprime"`) now uses
  the global maximum-likelihood haplotype frequencies.** Version 2.0.0 ran the
  EM algorithm from one starting point (double heterozygotes split evenly
  between the two phases). For SNP pairs with many double heterozygotes the
  two-locus likelihood can have two maxima, and the EM could stop at the
  lower one; pairs with D' close to 1 could also stop before full
  convergence. The frequencies are now found exactly, as in PLINK 1.9: every
  stationary point of the likelihood is a root of a cubic equation, and the
  real root with the highest likelihood is kept. In the rice data of the
  paper, this changed 10 of 3.15 million SNP pairs by more than 0.001 (up to
  0.058 in r2 and 0.48 in D'); all now agree with PLINK 1.9. Genotype-based
  r2 (the default) is unchanged. LD blocks use these frequencies only for the
  sign of D; the block test in the paper's regions gave identical blocks.
  New test with two rice SNPs (`tests/testthat/fixtures/em_pair_chr7.vcf`).

* **Non-standard missing genotype codes.** In VCF files, an allele that is
  not a whole number (for example `NA/NA`, `0/NA` or `NA|1`, written by some
  conversion scripts) is now read as missing. Version 2.0.0 knew only `.` as
  missing and counted such alleles as ALT, so `NA/NA` became homozygous ALT
  and `0/NA` heterozygous. `read_vcf()` now gives one warning with the number
  of such calls, and the README of `quard_plot()` reports it. The HapMap
  reader was already correct (`N`, `NN`, `--`, `00` and `NA` are missing); this
  is now tested.
* **GWAS SNPs are matched to genotyped variants by SNP ID** when the IDs
  agree, and otherwise by chromosome and position (version 2.0.0 matched by
  position only). Each GWAS SNP is matched to at most one variant. When the
  GWAS file has allele columns (`A1`/`A2`, `allele1`/`allele0`,
  `effect_allele`/`other_allele`, `ALT`/`REF`), which `read_gwas()` now keeps,
  a pair whose alleles disagree on both strands is not matched. New exported
  function `match_gwas_genotypes()`. The same rule is used for LD read from a
  PLINK file (`ld_file`) and for the variant track of `plot_gene_structure()`.
* **Duplicated positions in the genotype file**: `genotype_qc()` has a new
  argument `prefer_ids`; at a position with several records the record whose
  ID is the GWAS SNP is kept (otherwise the first, as before). `quard_plot()`
  uses the GWAS SNP names, so the P value and the genotypes of a SNP always
  come from the same variant.
* The README written by `quard_plot()` has new lines "SNP matching" (SNPs
  matched by ID, by position, ambiguous position matches, allele
  disagreements), "Duplicated positions" and, when relevant, "Missing codes".
  `read_gwas()` keeps the positions that had duplicated rows in the attribute
  `dup_positions`.
* **More realistic benchmark data** (`inst/benchmark/benchmark_quardplot.R`;
  the package functions are unchanged). Inside each simulated haplotype
  block, the 6 founder haplotypes now follow a genealogy (each variant is
  carried by one founder or one clade of a random tree of the founders),
  and the 2% random heterozygous calls were removed (the samples are inbred
  lines); the 2% missing calls, the seeds, the sample sizes and the settings
  are unchanged. Before, the founder haplotypes were independent random 0/1
  patterns and the random heterozygous calls acted like genotyping errors:
  both lowered D' inside the simulated blocks, more so with more samples,
  so the default benchmark runs found LD blocks of only 2-14 variants. The
  simulated inbred data of the PLINK comparison (`compare_plink.R`) come
  from the same function.

# quardplot 2.0.0

First release as an R package. Version 1.0.0 was the single script
`quard_plot.r` evaluated in the first submission of the paper; the main
function keeps its name, `quard_plot()`, and still accepts the argument names
of that script.

## Compared with the 1.0.0 script

* **Installable R package** with a help page for every function, a vignette,
  a step-by-step guide (`quard_guide()`), simulated example data
  (`simulate_example_data()`), automated tests and a command-line interface
  (`quard_cli()`).
* **LD is calculated within R as in PLINK 1.9**: genotype-based r2 as
  `--r2`, and haplotype-based r2 and D' (EM algorithm) as `--r2 dprime`.
  Missing calls stay missing, and variants are filtered by minor allele
  frequency (0.05) and missing rate (0.2) before LD is calculated.
* **No PLINK block file is needed**: LD blocks are found from the genotypes
  with the method of Gabriel et al. (as PLINK 1.9 `--blocks`); a PLINK
  `.blocks.det` file can still be given, as can a window or exact
  coordinates.
* **Any species without editing the code**: `set_species()` gives the
  chromosome lengths of rice, Arabidopsis, tomato, human and mouse genomes,
  or they are read from a FASTA index, the genome FASTA, GFF3 or VCF headers.
  Chromosome names such as `Chr1`, `chr01` and `1` are matched automatically.
* **Choose panels and tables**: `panels` selects the figure panels, `tables`
  the gene list, the SNP table (P value, r2 with the lead SNP, nearest gene
  and location in exon, intron, promoter, ...) and the LD table, written as
  CSV or one Excel file (`table_format = "xlsx"`).
* **Journal-ready figure**: 180 mm wide with 8-point text, vector PDF kept
  small by thinning overlapping Manhattan points, colour-blind-safe colours
  that keep their order in grey, and SNPs without LD data drawn as crosses.
* **Significance line**: Bonferroni by default, or any P or -log10 P value,
  plus an optional suggestive line.
* **Input files**: GWAS results of GAPIT, TASSEL, PLINK, GEMMA and rMVP are
  read without changes; GFF3 or GTF; VCF (plain, bgzip-compressed, optionally
  tabix-indexed) or HapMap. `check_inputs()` checks the files before
  plotting, and error messages say what to fix (including Git LFS
  placeholder files).
* **Extra tools**: gene lists for any regions (`get_genes()`), single-gene
  plots with SNPs (`plot_gene_structure()`), HapMap to VCF conversion
  (`hapmap_to_vcf()`), chromosome maps of SNP and indel density
  (`plot_karyotype()`) and trees of the samples with their names
  (`hapmap_tree()`).
* **Reproducibility**: the benchmark and the PLINK comparison of the paper
  can be repeated with the scripts in `inst/benchmark`, and every run of
  `quard_plot()` writes a README with the package and R versions and the
  settings used.
