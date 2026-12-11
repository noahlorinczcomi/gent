# Load the gent package from the repository checkout. load_all() uses the
# package's own NAMESPACE, imports and data/, so the CLI always runs exactly
# the same code as the installed package.
load_gent <- function(gent_root) {
  suppressPackageStartupMessages(
    pkgload::load_all(gent_root, quiet = TRUE, helpers = FALSE, export_all = FALSE)
  )
  invisible(NULL)
}

read_gwas <- function(path) {
  as.data.frame(data.table::fread(path, data.table = FALSE))
}

split_csv_arg <- function(x) {
  trimws(strsplit(x, ",")[[1]])
}

write_results <- function(results, out_path, test_type) {
  if (test_type == "gent") {
    write.csv(results$result, out_path, row.names = FALSE, quote = FALSE)
    message("Results written to: ", out_path)
  } else {
    base_path <- sub("\\.csv$", "", out_path, ignore.case = TRUE)
    for (nm in names(results)) {
      fp <- paste0(base_path, "_", nm, ".csv")
      write.csv(results[[nm]], fp, row.names = FALSE, quote = FALSE)
      message("Results written to: ", fp)
    }
  }
}
