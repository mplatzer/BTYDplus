test_that("failed MCMC chains raise an informative error (#76)", {
  ok_chain <- list(level_1 = list(), level_2 = coda::mcmc(matrix(1:4, ncol = 2)))
  err_chain <- try(stop("cannot allocate vector of size 1.2 Gb"), silent = TRUE)
  expect_true(BTYDplus:::check_mcmc_chains(list(ok_chain, ok_chain)))
  # chain killed by OS -> mclapply returns NULL
  expect_error(BTYDplus:::check_mcmc_chains(list(ok_chain, NULL)),
               "chain\\(s\\) 2 of 2 failed without returning a result.*mc.cores")
  # error within chain -> mclapply returns try-error
  expect_error(BTYDplus:::check_mcmc_chains(list(err_chain, ok_chain, err_chain)),
               "chain\\(s\\) 1, 3 of 3 failed with error: cannot allocate vector of size 1.2 Gb")
  expect_error(BTYDplus:::check_mcmc_chains(list(err_chain)), "thin")
})

test_that("Pareto/GGG MCMC does not fail for small datasets with mostly zero repeaters (#61)", {
  skip_on_cran()
  # 31 customers from issue #61, used to fail with "slice_sample_cpp loop did not finish"
  cbs <- data.frame(
    x = c(0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 4, 0, 0, 0, 1, 0, 0, 0),
    t.x = c(0, 0, 0, 0, 141 / 7, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2 / 7, 0, 0, 118 / 7, 108 / 7, 0, 0, 0, 0,
            65 / 7, 0, 0, 0, 113 / 7, 0, 0, 0),
    litt = c(0, 0, 0, 0, 3.00284974132285, 0, 0, 0, 0, 0, 0, 1.09861228866811, 0, 0, -1.25276296849537, 0, 0,
             2.82477447541035, 2.73622107806891, 0, 0, 0, 0, 2.06327660482648, 0, 0, 0, 2.78147766965703,
             0, 0, 0),
    T.cal = c(167, 170, 156, 147, 151, 170, 149, 160, 168, 156, 167, 148, 164, 172, 171, 172, 171, 155,
              157, 170, 149, 162, 164, 160, 144, 146, 144, 157, 164, 157, 167) / 7)
  set.seed(1)
  out <- capture.output(suppressWarnings(
    draws <- pggg.mcmc.DrawParameters(cbs, mcmc = 500, burnin = 500, thin = 50, chains = 1, mc.cores = 1)))
  expect_true(coda::is.mcmc.list(draws$level_2))
  expect_true(all(is.finite(as.matrix(draws$level_2))))
  expect_true(all(as.matrix(draws$level_2) > 0))
})

test_that("bias.corr argument of (M)BG/CNBD-k ConditionalExpectedTransactions (#73)", {
  set.seed(1)
  params <- c(k = 3, r = 0.85, alpha = 1.45, a = 0.79, b = 2.42)
  cbs <- mbgcnbd.GenerateData(200, 32, 32, params)$cbs
  for (fn in list(mbgcnbd.ConditionalExpectedTransactions, bgcnbd.ConditionalExpectedTransactions)) {
    auto <- fn(params, 32, cbs$x, cbs$t.x, cbs$T.cal)
    on <- fn(params, 32, cbs$x, cbs$t.x, cbs$T.cal, bias.corr = TRUE)
    off <- fn(params, 32, cbs$x, cbs$t.x, cbs$T.cal, bias.corr = FALSE)
    # >= 100 customers: correction is applied automatically
    expect_equal(auto, on)
    expect_false(isTRUE(all.equal(on, off)))
    # correction is a common scaling factor
    expect_equal(on / off, rep(on[1] / off[1], nrow(cbs)))
    # < 100 customers: no automatic correction, but it can be forced
    sub <- cbs[1:50, ]
    expect_equal(fn(params, 32, sub$x, sub$t.x, sub$T.cal), off[1:50])
    expect_false(isTRUE(all.equal(fn(params, 32, sub$x, sub$t.x, sub$T.cal, bias.corr = TRUE), off[1:50])))
    # single customer
    expect_equal(fn(params, 32, 2, 10, 32, bias.corr = FALSE), fn(params, 32, 2, 10, 32))
  }
  # forced correction matches the exact unconditional expectation of the cohort
  on <- mbgcnbd.ConditionalExpectedTransactions(params, 32, cbs$x, cbs$t.x, cbs$T.cal, bias.corr = TRUE)
  expect_equal(sum(on), sum(mbgcnbd.Expectation(params, cbs$T.cal + 32) - mbgcnbd.Expectation(params, cbs$T.cal)))
  # no correction for k = 1
  params1 <- c(k = 1, params[-1])
  expect_equal(mbgcnbd.ConditionalExpectedTransactions(params1, 32, cbs$x, cbs$t.x, cbs$T.cal, bias.corr = TRUE),
               mbgcnbd.ConditionalExpectedTransactions(params1, 32, cbs$x, cbs$t.x, cbs$T.cal, bias.corr = FALSE))
  expect_error(mbgcnbd.ConditionalExpectedTransactions(params, 32, 1, 10, 32, bias.corr = NA), "bias.corr")
  expect_error(mbgcnbd.ConditionalExpectedTransactions(params, 32, 1, 10, 32, bias.corr = "yes"), "bias.corr")
})

test_that("2-dim slice sampling of gamma parameters matches a Metropolis reference", {
  skip_on_cran()
  set.seed(1)
  data <- rgamma(50, shape = 0.6, rate = 2)
  hyper <- c(1e-3, 1e-3, 1e-3, 1e-3)
  log_post <- function(lx) {
    sh <- exp(lx[1])
    ra <- exp(lx[2])
    length(data) * (sh * log(ra) - lgamma(sh)) + (sh - 1) * sum(log(data)) - ra * sum(data) +
      (hyper[1] - 1) * log(sh) - sh * hyper[2] + (hyper[3] - 1) * log(ra) - ra * hyper[4] +
      lx[1] + lx[2]  # log-Jacobian, as we sample on the log scale
  }
  # reference: random-walk Metropolis on log scale
  n <- 5e4
  cur <- c(0, 0)
  lp_cur <- log_post(cur)
  ref <- matrix(NA_real_, n, 2)
  for (i in 1:n) {
    prop <- cur + rnorm(2, 0, 0.3)
    lp_prop <- log_post(prop)
    if (log(runif(1)) < lp_prop - lp_cur) {
      cur <- prop
      lp_cur <- lp_prop
    }
    ref[i, ] <- cur
  }
  ref <- ref[-(1:5e3), ]
  # slice sampler, one step per call
  x <- c(1, 1)
  draws <- matrix(NA_real_, 1e4, 2)
  for (i in 1:1e4) {
    x <- BTYDplus:::slice_sample_gamma_parameters(data, x, hyper, steps = 1, w = 0.1)
    draws[i, ] <- log(x)
  }
  draws <- draws[-(1:1e3), ]
  expect_equal(colMeans(draws), colMeans(ref), tolerance = 0.05, scale = 1)
  expect_equal(apply(draws, 2, sd), apply(ref, 2, sd), tolerance = 0.05, scale = 1)
})

test_that("gamma parameter sampling accounts for the log-scale Jacobian", {
  skip_on_cran()
  # without data, the posterior equals the prior: shape ~ Gamma(2, 1), rate ~ Gamma(3, 2)
  set.seed(1)
  hyper <- c(2, 1, 3, 2)
  x <- c(1, 1)
  draws <- matrix(NA_real_, 2e4, 2)
  for (i in 1:2e4) {
    x <- BTYDplus:::slice_sample_gamma_parameters(numeric(0), x, hyper, steps = 1, w = 0.5)
    draws[i, ] <- x
  }
  draws <- draws[-(1:1e3), ]
  expect_equal(colMeans(draws), c(2 / 1, 3 / 2), tolerance = 0.05)
  expect_equal(apply(draws, 2, var), c(2 / 1^2, 3 / 2^2), tolerance = 0.15)
})
