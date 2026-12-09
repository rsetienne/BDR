# The log density of the base-R forward pass against PyTorch, on the 20 test networks of every member of the given model folders.
#   Rscript check_r_vs_torch.R models_species models_population
suppressMessages(library(BDR))
for (d in commandArgs(TRUE)) {
  mx <- 0
  for (k in list.files(d, "^member[0-9]+$", full.names = TRUE)) {
    m <- BDR:::bdr_nn_read_member(k); X <- as.matrix(read.table(file.path(k, "test_x.txt"))); Z <- as.matrix(read.table(file.path(k, "test_z.txt"))); lt <- scan(file.path(k, "test_logp_torch.txt"), quiet = TRUE)
    mx <- max(mx, max(abs(BDR:::bdr_nn_logp(m, X, Z) - lt)))
  }
  cat(sprintf("%-28s largest difference of the log density, R against PyTorch: %.2e\n", d, mx))
}
