# Reproducible benchmark for the MCMC-related functions of BTYDplus.
#
# Usage (from the package root):
#   Rscript data-raw/bench.R                       # uses the installed BTYDplus
#   BTYDPLUS_LIB=/path/to/lib Rscript data-raw/bench.R out.csv
#
# Set BTYDPLUS_LIB to benchmark a specific installation (e.g. an older version
# installed via `R CMD INSTALL -l /path/to/lib .`). Set BTYDPLUS_PROFILE=1 to
# additionally write Rprof summaries for each benchmarked call.
#
# This directory is excluded from the package build via .Rbuildignore.

lib <- Sys.getenv("BTYDPLUS_LIB", "")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(BTYDplus))
args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args) >= 1) args[1] else NULL
reps <- as.integer(Sys.getenv("BTYDPLUS_REPS", "3"))
do_profile <- Sys.getenv("BTYDPLUS_PROFILE", "0") == "1"

cat("BTYDplus", as.character(packageVersion("BTYDplus")), "from",
    dirname(system.file(package = "BTYDplus")), "\n")

n <- 1000
mcmc <- 1000
burnin <- 200
thin <- 10

set.seed(1)
pnbd_cbs <- pnbd.GenerateData(n, T.cal = 52, T.star = 52,
                              params = list(r = 0.9, alpha = 10, s = 0.8, beta = 12))$cbs
pggg_cbs <- pggg.GenerateData(n, T.cal = 52, T.star = 52,
                              params = list(r = 0.9, alpha = 10, s = 0.8, beta = 12, t = 4, gamma = 2))$cbs
abe_params <- list(beta = matrix(c(0.18, -2.5, 0.5, -0.3, -0.2, 0.8), byrow = TRUE, ncol = 2),
                   gamma = matrix(c(0.05, 0.1, 0.1, 0.2), ncol = 2))
abe_cbs <- abe.GenerateData(n, T.cal = 52, T.star = 52, params = abe_params)$cbs
init_pnbd <- list(r = 0.9, alpha = 10, s = 0.8, beta = 12)
init_pggg <- list(t = 4, gamma = 2, r = 0.9, alpha = 10, s = 0.8, beta = 12)

timings <- list()
bench <- function(name, expr) {
  expr <- substitute(expr)
  env <- parent.frame()
  if (do_profile) {
    prof <- tempfile(fileext = ".out")
    Rprof(prof, interval = 0.005)
    eval(expr, env)
    Rprof(NULL)
    cat("\n--- Rprof:", name, "---\n")
    print(head(summaryRprof(prof)$by.self, 8))
  }
  secs <- vapply(seq_len(reps), function(i) {
    set.seed(i)
    invisible(capture.output(t <- system.time(res <- eval(expr, env))[["elapsed"]]))
    t
  }, numeric(1))
  cat(sprintf("%-45s median %8.3fs  (min %.3f, max %.3f)\n", name, median(secs), min(secs), max(secs)))
  timings[[name]] <<- data.frame(fn = name, median = median(secs), min = min(secs), max = max(secs))
  invisible(NULL)
}

run <- function(f, ...) {
  out <- NULL
  invisible(capture.output(out <- f(...)))
  out
}

set.seed(1)
pnbd_draws <- run(pnbd.mcmc.DrawParameters, pnbd_cbs, mcmc = mcmc, burnin = burnin, thin = thin,
                  chains = 1, mc.cores = 1, param_init = init_pnbd)
pggg_draws <- run(pggg.mcmc.DrawParameters, pggg_cbs, mcmc = mcmc, burnin = burnin, thin = thin,
                  chains = 1, mc.cores = 1, param_init = init_pggg)

bench("pnbd.mcmc.DrawParameters (1 chain)",
      pnbd.mcmc.DrawParameters(pnbd_cbs, mcmc = mcmc, burnin = burnin, thin = thin,
                               chains = 1, mc.cores = 1, param_init = init_pnbd))
bench("pggg.mcmc.DrawParameters (1 chain)",
      pggg.mcmc.DrawParameters(pggg_cbs, mcmc = mcmc, burnin = burnin, thin = thin,
                               chains = 1, mc.cores = 1, param_init = init_pggg))
bench("abe.mcmc.DrawParameters (1 chain)",
      abe.mcmc.DrawParameters(abe_cbs, c("covariate_1", "covariate_2"), mcmc = mcmc, burnin = burnin,
                              thin = thin, chains = 1, mc.cores = 1))
bench("pnbd.mcmc.DrawParameters (2 chains, 2 cores)",
      pnbd.mcmc.DrawParameters(pnbd_cbs, mcmc = mcmc, burnin = burnin, thin = thin,
                               chains = 2, mc.cores = 2, param_init = init_pnbd))
bench("mcmc.DrawFutureTransactions (Pareto/NBD)",
      mcmc.DrawFutureTransactions(pnbd_cbs, pnbd_draws))
bench("mcmc.DrawFutureTransactions (Pareto/GGG)",
      mcmc.DrawFutureTransactions(pggg_cbs, pggg_draws))
bench("mcmc.ExpectedCumulativeTransactions",
      mcmc.ExpectedCumulativeTransactions(pnbd_draws, T.cal = pnbd_cbs$T.cal, T.tot = 104,
                                          n.periods.final = 104, sample_size = 10000))

res <- do.call(rbind, timings)
rownames(res) <- NULL
if (!is.null(out_file)) write.csv(res, out_file, row.names = FALSE)
