context("regressions for GitHub issues")

test_that("PlotFrequencyInCalibration handles empty frequency bins (#72)", {
  # nobody has 2, 4, 6 or 7 repeat transactions
  cbs <- data.frame(x = c(0, 0, 1, 1, 3, 5, 5, 9), t.x = c(0, 0, 1, 2, 3, 4, 5, 6), T.cal = 10)
  params <- c(k = 1, r = 1, alpha = 1, a = 1, b = 1)
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(mat <- mbgcnbd.PlotFrequencyInCalibration(params, cbs, censor = 7))
  expect_equal(unname(mat[1, ]), c(2, 2, 0, 1, 0, 2, 0, 1))
  expect_equal(sum(mat[1, ]), nrow(cbs))
})

test_that("MCMC samplers accept trace = 0 (#44)", {
  set.seed(1)
  cbs <- pnbd.GenerateData(100, 32, 32, list(r = 1, alpha = 1, s = 1, beta = 1))$cbs
  init <- list(r = 1, alpha = 1, s = 1, beta = 1)
  out <- capture.output(
    draws <- pnbd.mcmc.DrawParameters(cbs, mcmc = 5, burnin = 0, thin = 1, chains = 1,
                                      mc.cores = 1, param_init = init, trace = 0))
  expect_false(any(grepl("step:", out)))
  expect_true(coda::is.mcmc.list(draws$level_2))
  out <- capture.output(
    draws <- pggg.mcmc.DrawParameters(cbs, mcmc = 5, burnin = 0, thin = 1, chains = 1, mc.cores = 1,
                                      param_init = c(list(t = 1, gamma = 1), init), trace = 0))
  expect_false(any(grepl("step:", out)))
  out <- capture.output(
    draws <- abe.mcmc.DrawParameters(cbs, mcmc = 5, burnin = 0, thin = 1, chains = 1, mc.cores = 1, trace = 0))
  expect_false(any(grepl("step:", out)))
})

test_that("elog2cbs accepts tibbles without warnings (#63)", {
  skip_if_not_installed("tibble")
  elog <- tibble::tibble(cust = c(1, 1, 1, 2, 3), date = Sys.Date() + c(0, 14, 28, 7, 24))
  expect_silent(cbs <- elog2cbs(elog))
  expect_equal(cbs, elog2cbs(as.data.frame(elog)))
})
