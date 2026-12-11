# gent_genomewide() and mugent_genomewide() setwd() into the LD directory while
# they run; they must put the caller's working directory back afterwards.
# The row-count checks also guard against mugent_genomewide() silently skipping
# every gene (it once referenced an undefined `ngenes`).

# Two genes on chromosome `chrom` from the bundled index, with a 6-SNP synthetic LD matrix each.
make_genomewide_fixture <- function(pops = "EUR", chrom = 1) {
  data(EnsemblHg19GenePos, envir = environment())
  # data.frame, not data.table: inside DT[...] `chr` would mean the column
  index <- as.data.frame(EnsemblHg19GenePos)
  g <- index[index$chr == chrom, ][1:2, ]
  root <- tempfile("gent_wd_")
  gwas <- list()
  set.seed(1)
  for (pop in pops) {
    dir.create(file.path(root, pop, paste0("chr", chrom)), recursive = TRUE)
    rows <- list()
    for (k in 1:2) {
      m <- 6
      rs <- paste0("rs", k, 1:m)
      ld <- 0.5^abs(outer(1:m, 1:m, "-"))
      rownames(ld) <- colnames(ld) <- paste0(rs, "_A")
      saveRDS(ld, file.path(root, pop, paste0("chr", chrom), paste0(g$symbol[k], ".Rds")))
      rows[[k]] <- data.frame(
        rsid = rs, chr = chrom,
        position = round(seq(g$start[k], g$end[k], length.out = m)),
        effect_allele = "A", z = rnorm(m) + 2, se = 0.01, w = 1
      )
    }
    gwas[[pop]] <- do.call(rbind, rows)
  }
  list(root = root, gwas = gwas)
}

test_that("gent_genomewide() restores the working directory", {
  fx <- make_genomewide_fixture("EUR")
  before <- getwd()
  res <- gent_genomewide(
    fx$gwas$EUR, KbWindow = 20, ld_population = "EUR", ld_directory = fx$root,
    snp = "rsid", chromosome = "chr", position = "position",
    effect_allele = "effect_allele", z_statistic = "z", verbose = FALSE
  )
  expect_equal(getwd(), before)
  expect_equal(nrow(res$result), 2)
})

test_that("mugent_genomewide() restores the working directory", {
  fx <- make_genomewide_fixture(c("EUR", "AFR"))
  before <- getwd()
  cols <- function(x) list(EUR = x, AFR = x)
  res <- mugent_genomewide(
    gwas_list = fx$gwas, ld_population_list = list(EUR = "EUR", AFR = "AFR"),
    ld_directory = fx$root, KbWindow = 20,
    snp_list = cols("rsid"), chromosome_list = cols("chr"), position_list = cols("position"),
    effect_allele_list = cols("effect_allele"), z_statistic_list = cols("z"), verbose = FALSE
  )
  expect_equal(getwd(), before)
  expect_equal(nrow(res$MuGenT), 2)
})

test_that("wgent_genomewide() restores the working directory and uses the right chromosome", {
  # Only chromosome 2 is present, so looking up chromosome 1 by loop index would find nothing.
  fx <- make_genomewide_fixture("EUR", chrom = 2)
  gw <- fx$gwas$EUR
  gw$beta <- gw$z * gw$se
  before <- getwd()
  res <- wgent_genomewide(
    gw, snp_weights = "w", KbWindow = 20, ld_population = "EUR", ld_directory = fx$root,
    snp = "rsid", chromosome = "chr", position = "position", effect_allele = "effect_allele",
    effect_size = "beta", standard_error = "se", verbose = FALSE
  )
  expect_equal(getwd(), before)
  expect_equal(nrow(res$result), 2)
})
