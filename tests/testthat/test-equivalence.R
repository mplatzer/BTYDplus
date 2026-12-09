# These tests guard the performance-oriented rewrites (C++ ports, vectorization)
# against changing results. Where the RNG stream is consumed in the same order
# as before, results are compared (near-)exactly; otherwise they are compared
# in distribution on fixed seeds.

test_that("slice samplers reproduce reference draws of the former implementation", {
  # reference values were generated with the former Rcpp-vector based
  # `slice_sample_cpp`, using the very same calls and seed: BTYDplus 1.2.0 for
  # the univariate samplers, and the version including the fixes of #85 (step
  # out from current values of all coordinates) and #88 (log-Jacobian in the
  # posterior) for the bivariate `gamma` case
  ns <- asNamespace("BTYDplus")
  set.seed(42)
  n <- 6
  x <- c(0, 1, 3, 5, 10, 2)
  tx <- c(0, 5, 20, 30, 45, 10)
  Tcal <- rep(52, n)
  litt <- c(0, 0.5, 2, 3, 6, 1)
  k <- c(1, 2, 3, 1.5, 4, 0.8)
  lam <- c(0.05, 0.1, 0.2, 0.15, 0.3, 0.12)
  mu <- c(0.02, 0.05, 0.01, 0.03, 0.02, 0.1)
  tau <- tx + 1
  out <- list(
    k = ns$pggg_slice_sample("k", x, tx, Tcal, litt, k, lam, mu, tau, 4, 2, 0.9, 10, 0.8, 12),
    lambda = ns$pggg_slice_sample("lambda", x, tx, Tcal, litt, k, lam, mu, tau, 4, 2, 0.9, 10, 0.8, 12),
    tau = ns$pggg_slice_sample("tau", x, tx, Tcal, litt, k, lam, mu, tau, 4, 2, 0.9, 10, 0.8, 12),
    gamma = ns$slice_sample_gamma_parameters(c(0.5, 1.2, 0.3, 2.2, 0.9), c(1, 1), rep(1e-3, 4), steps = 20, w = 0.1),
    palive = ns$pggg_palive(x, tx, Tcal, k, lam, mu))
  ref <- list(
    k = c(2.00305017388289, 2.08932594373268, 1.34461119028671,
          1.22927842710426, 0.645687127422375, 1.48421067026507),
    lambda = c(0.0288069301966276, 0.155274673464847, 0.101365153004381,
               0.172795898761846, 0.155026355751774, 0.0610335561980574),
    tau = c(3.31944538557022, 11.2473457799462, 23.0950595194483,
            31.3065208437767, 47.1487593417987, 14.3906187866912),
    gamma = c(2.74902665302296, 2.65107789009475),
    palive = c(0.0862160750376818, 0.000229177144799333, 1.41841981790945e-05,
               0.0559192934981284, 0.306829954763365, 0.000376047961722378))
  expect_equal(out, ref, tolerance = 1e-8)
  expect_error(ns$pggg_slice_sample("foo", x, tx, Tcal, litt, k, lam, mu, tau, 4, 2, 0.9, 10, 0.8, 12))
})

test_that("pnbd_draw_level_1_cpp matches the former R implementation", {
  # former R implementation of the individual-level Gibbs step of Pareto/NBD (HB)
  pnbd_draw_level_1_r <- function(level_1, x, tx, Tcal, r, alpha, s, beta) {
    N <- length(x)
    tau <- level_1["tau", ]
    lambda <- rgamma(n = N, shape = r + x, rate = alpha + pmin(tau, Tcal))
    lambda[lambda == 0 | log(lambda) < -30] <- exp(-30)
    mu <- rgamma(n = N, shape = s + 1, rate = beta + tau)
    mu[mu == 0 | log(mu) < -30] <- exp(-30)
    mu_lam <- mu + lambda
    t_diff <- Tcal - tx
    p_alive <- 1 / (1 + (mu / mu_lam) * (exp(mu_lam * t_diff) - 1))
    alive <- p_alive > runif(n = N)
    tau <- numeric(N)
    if (any(alive)) {
      tau[alive] <- Tcal[alive] + rexp(sum(alive), mu[alive])
    }
    if (any(!alive)) {
      mu_lam_tx <- pmin(700, mu_lam[!alive] * tx[!alive])
      mu_lam_Tcal <- pmin(700, mu_lam[!alive] * Tcal[!alive])
      rand <- runif(n = sum(!alive))
      tau[!alive] <- -log( (1 - rand) * exp(-mu_lam_tx) + rand * exp(-mu_lam_Tcal)) / mu_lam[!alive]
    }
    level_1["lambda", ] <- lambda
    level_1["mu", ] <- mu
    level_1["tau", ] <- tau
    level_1["z", ] <- as.numeric(tau > Tcal)
    level_1
  }

  set.seed(1)
  cbs <- pnbd.GenerateData(500, round(runif(500, 20, 52)), 52, list(r = 0.9, alpha = 10, s = 0.8, beta = 12))$cbs
  level_1 <- rbind(lambda = rgamma(500, 1, 10), mu = rgamma(500, 1, 12),
                   tau = cbs$t.x + rexp(500, 0.1), z = 0)
  for (i in 1:5) {
    set.seed(i)
    new <- BTYDplus:::pnbd_draw_level_1_cpp(level_1, cbs$x, cbs$t.x, cbs$T.cal, 0.9, 10, 0.8, 12)
    set.seed(i)
    old <- pnbd_draw_level_1_r(level_1, cbs$x, cbs$t.x, cbs$T.cal, 0.9, 10, 0.8, 12)
    expect_equal(unname(new), unname(old), tolerance = 1e-10)
    level_1[] <- old
  }
  # input matrix is not modified in place
  before <- level_1 + 0
  invisible(BTYDplus:::pnbd_draw_level_1_cpp(level_1, cbs$x, cbs$t.x, cbs$T.cal, 0.9, 10, 0.8, 12))
  expect_identical(level_1, before)
})

test_that("mcmc.DrawFutureTransactions is distributionally equivalent to former R implementation", {
  # former (pure R) implementation
  draw_future_transactions_r <- function(cal.cbs, draws, T.star) {
    nr_of_draws <- coda::niter(draws$level_2) * coda::nchain(draws$level_2)
    nr_of_cust <- length(draws$level_1)
    parameters <- coda::varnames(draws$level_1[[1]])
    x.stars <- array(NA_real_, dim = c(nr_of_draws, nr_of_cust))
    if (length(T.star) == 1) T.star <- rep(T.star, nr_of_cust)
    draw_left_truncated_gamma <- function(lower, k, lambda) {
      rand <- runif(1, pgamma(lower, k, k * lambda), 1)
      qgamma(rand, k, k * lambda)
    }
    for (cust in 1:nrow(cal.cbs)) {
      Tcal <- cal.cbs$T.cal[cust]
      Tstar <- T.star[cust]
      tx <- cal.cbs$t.x[cust]
      taus <- drop(as.matrix(draws$level_1[[cust]][, "tau"]))
      ks <- if ("k" %in% parameters) drop(as.matrix(draws$level_1[[cust]][, "k"])) else rep(1, length(taus))
      lambdas <- drop(as.matrix(draws$level_1[[cust]][, "lambda"]))
      alive <- (taus > Tcal)
      for (draw in which(alive)) {
        itts <- draw_left_truncated_gamma(Tcal - tx, ks[draw], lambdas[draw])
        minT <- pmin(Tcal + Tstar - tx, taus[draw] - tx)
        nr_of_itt_draws <- pmax(10, round(minT * lambdas[draw]))
        itts <- c(itts, rgamma(nr_of_itt_draws * 2, shape = ks[draw], rate = ks[draw] * lambdas[draw]))
        if (sum(itts) < minT)
          itts <- c(itts, rgamma(nr_of_itt_draws * 4, shape = ks[draw], rate = ks[draw] * lambdas[draw]))
        if (sum(itts) < minT)
          itts <- c(itts, rgamma(nr_of_itt_draws * 800, shape = ks[draw], rate = ks[draw] * lambdas[draw]))
        x.stars[draw, cust] <- sum(cumsum(itts) < minT)
      }
      if (any(!alive)) x.stars[!alive, cust] <- 0
    }
    x.stars
  }

  set.seed(1)
  n <- 200
  params <- list(r = 0.9, alpha = 10, s = 0.8, beta = 12, t = 4, gamma = 2)
  cbs <- pggg.GenerateData(n, round(runif(n, 26, 52)), 52, params)$cbs
  invisible(capture.output(
    draws <- pggg.mcmc.DrawParameters(cbs, mcmc = 100, burnin = 20, thin = 2, chains = 1, mc.cores = 1,
                                      param_init = list(t = 4, gamma = 2, r = 0.9, alpha = 10, s = 0.8, beta = 12))))

  reps <- 20
  set.seed(2)
  new <- replicate(reps, mcmc.DrawFutureTransactions(cbs, draws, T.star = 52))
  set.seed(2)
  old <- replicate(reps, draw_future_transactions_r(cbs, draws, T.star = 52))
  expect_equal(dim(new), dim(old))
  expect_true(all(new >= 0 & new == round(new)))
  # zero whenever customer is churned in the respective parameter draw, in both
  churned <- BTYDplus:::mcmc.level1.matrix(draws, "tau") <= matrix(cbs$T.cal, nrow = 50, ncol = n, byrow = TRUE)
  expect_true(any(churned))
  expect_true(all(new[as.vector(churned)] == 0))
  expect_true(all(old[as.vector(churned)] == 0))
  # same per-customer means
  m_new <- apply(new, 2, mean)
  m_old <- apply(old, 2, mean)
  expect_gt(cor(m_new, m_old), 0.99)
  expect_equal(sum(m_new), sum(m_old), tolerance = 0.02)
  # same distribution of per-draw totals
  tot_new <- as.vector(apply(new, c(1, 3), sum))
  tot_old <- as.vector(apply(old, c(1, 3), sum))
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  expect_equal(quantile(tot_new, probs), quantile(tot_old, probs), tolerance = 0.03)
  # same distribution of individual counts
  expect_equal(mean(new == 0), mean(old == 0), tolerance = 0.02)
  expect_equal(quantile(new[new > 0], probs), quantile(old[old > 0], probs), tolerance = 0.1)

  # sample_size resamples from the parameter draws
  set.seed(3)
  ss <- mcmc.DrawFutureTransactions(cbs, draws, T.star = 52, sample_size = 2000)
  expect_equal(dim(ss), c(2000, n))
  expect_equal(sum(apply(ss, 2, mean)), sum(m_old), tolerance = 0.03)
  # varying T.star
  expect_equal(dim(mcmc.DrawFutureTransactions(cbs, draws, T.star = rep(c(10, 20), length.out = n))),
               c(50, n))
})

test_that("mcmc.ExpectedCumulativeTransactions matches former O(n^2) implementation", {
  # former implementation of the counting step
  count_r <- function(elog_t, sample_size, intervals, cust.birth.periods) {
    elog <- data.table::data.table(t = elog_t)
    data.table::setkey(elog, t)
    sapply(intervals, function(interval) {
      if (interval <= min(cust.birth.periods))
        return(0)
      t <- interval - cust.birth.periods[cust.birth.periods < interval]
      uEs <- sapply(unique(t), function(ut) elog[t < ut, .N] / sample_size)
      names(uEs) <- unique(t)
      sum(uEs[as.character(t)])
    })
  }

  set.seed(1)
  n <- 300
  cbs <- pnbd.GenerateData(n, round(runif(n, 20, 52)), 52, list(r = 0.9, alpha = 10, s = 0.8, beta = 12))$cbs
  invisible(capture.output(
    draws <- pnbd.mcmc.DrawParameters(cbs, mcmc = 100, burnin = 20, thin = 10, chains = 1, mc.cores = 1,
                                      param_init = list(r = 0.9, alpha = 10, s = 0.8, beta = 12))))
  sample_size <- 2000
  T.tot <- 104
  n.periods <- 52
  set.seed(5)
  new <- mcmc.ExpectedCumulativeTransactions(draws, T.cal = cbs$T.cal, T.tot = T.tot,
                                             n.periods.final = n.periods, sample_size = sample_size)
  # regenerate the very same simulated event log as inside the function
  set.seed(5)
  cohort_draws <- as.matrix(draws$level_2)
  elog <- data.table::rbindlist(lapply(seq_len(nrow(cohort_draws)), function(i) {
    m <- ceiling(sample_size / nrow(cohort_draws))
    elog <- data.table::setDT(pggg.GenerateData(n = m, T.cal = T.tot, T.star = 0, params = as.list(cohort_draws[i, ]))$elog)
    elog[t > 0]
  }))
  intervals <- seq(T.tot / n.periods, T.tot, length.out = n.periods)
  old <- count_r(elog$t, sample_size, intervals, max(cbs$T.cal) - cbs$T.cal)
  expect_equal(new, old, tolerance = 1e-12)
})

test_that("chains can be run on a PSOCK cluster, reproducibly", {
  skip_on_cran()
  skip_if_not(nzchar(system.file(package = "BTYDplus")), "BTYDplus is not installed")
  set.seed(1)
  cbs <- pnbd.GenerateData(50, 52, 52, list(r = 0.9, alpha = 10, s = 0.8, beta = 12))$cbs
  old <- options(BTYDplus.parallel = "psock")
  on.exit(options(old))
  run <- function() {
    invisible(capture.output(
      draws <- pnbd.mcmc.DrawParameters(cbs, mcmc = 20, burnin = 0, thin = 1, chains = 2, mc.cores = 2,
                                        param_init = list(r = 0.9, alpha = 10, s = 0.8, beta = 12))))
    draws
  }
  set.seed(2)
  d1 <- run()
  set.seed(2)
  d2 <- run()
  expect_identical(d1, d2)
  expect_equal(coda::nchain(d1$level_2), 2)
  expect_equal(length(d1$level_1), 50)
  expect_false(identical(as.matrix(d1$level_2[[1]]), as.matrix(d1$level_2[[2]])))
})
