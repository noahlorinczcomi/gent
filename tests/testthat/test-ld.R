# ld() shells out to PLINK 1.9; these tests skip when it is not on the PATH.

skip_if_no_plink <- function() {
  if (!nzchar(Sys.which("plink"))) skip("plink not found on PATH")
}

# Simulate a small PLINK reference panel (snp0 .. snp{m-1}) in a fresh temp dir.
make_ref <- function(n = 200, m = 8) {
  dir <- tempfile("gent_ldref_")
  dir.create(dir)
  ref <- file.path(dir, "ref")
  system2("plink", c("--dummy", n, m, "0.0", "--make-bed", "--out", shQuote(ref)),
          stdout = FALSE, stderr = FALSE)
  system2("plink", c("--bfile", shQuote(ref), "--recode", "A", "--out", shQuote(ref)),
          stdout = FALSE, stderr = FALSE)
  raw <- utils::read.table(paste0(ref, ".raw"), header = TRUE, check.names = FALSE)
  dosage <- as.matrix(raw[, -(1:6)])
  colnames(dosage) <- sub("_.*$", "", colnames(dosage))
  bim <- utils::read.table(paste0(ref, ".bim"), col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
  list(dir = dir, ref = ref, dosage = dosage, bim = bim)
}

test_that("ld() returns PLINK correlations in the user's order, dropping missing SNPs", {
  skip_if_no_plink()
  r <- make_ref()
  rs <- c("snp5", "not_in_ref", "snp1", "snp3")
  ea <- r$bim$a1[match(rs, r$bim$rsid)]
  ea[is.na(ea)] <- "A"
  out <- ld(rs, ea, ld_ref_file = r$ref, writeable_directory = r$dir, verbose = FALSE)

  expected_order <- c("snp5", "snp1", "snp3")
  expect_equal(rownames(out$ld), expected_order)
  expect_equal(colnames(out$ld), expected_order)
  expect_equal(unname(out$ld), unname(stats::cor(r$dosage[, expected_order])), tolerance = 1e-4)
  expect_equal(out$signmat, c(1, 1, 1))
})

test_that("ld() flags effect alleles that do not match the reference A1", {
  skip_if_no_plink()
  r <- make_ref()
  rs <- c("snp2", "snp4")
  a1 <- r$bim$a1[match(rs, r$bim$rsid)]
  a2 <- r$bim$a2[match(rs, r$bim$rsid)]
  out <- ld(rs, c(a1[1], a2[2]), ld_ref_file = r$ref, writeable_directory = r$dir, verbose = FALSE)
  expect_equal(out$signmat, c(1, -1))
})

test_that("ld() with need_bim = FALSE still names and orders the matrix correctly", {
  skip_if_no_plink()
  r <- make_ref()
  rs <- c("snp6", "snp0", "snp2")
  out <- ld(rs, NULL, ld_ref_file = r$ref, writeable_directory = r$dir, need_bim = FALSE, verbose = FALSE)
  expect_equal(rownames(out$ld), rs)
  expect_equal(unname(out$ld), unname(stats::cor(r$dosage[, rs])), tolerance = 1e-4)
  expect_equal(out$signmat, c(1, 1, 1))
})

test_that("ld() removes only its own temp files and leaves the working directory alone", {
  skip_if_no_plink()
  r <- make_ref()
  sentinel <- file.path(r$dir, "keep_me.txt")
  writeLines("do not delete", sentinel)
  before_files <- sort(list.files(r$dir))
  before_wd <- getwd()

  ld(c("snp0", "snp1"), r$bim$a1[1:2], ld_ref_file = r$ref,
     writeable_directory = r$dir, verbose = FALSE)

  expect_true(file.exists(sentinel))
  expect_equal(sort(list.files(r$dir)), before_files)
  expect_equal(getwd(), before_wd)
})
