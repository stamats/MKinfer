test_that("perm.t.test one-sample multiplies each column by its observation magnitude", {
  x <- c(1, 2, 4, 8)
  res <- suppressMessages(perm.t.test(x, conf.type = "all", permStat = TRUE))

  expect_true(all(is.finite(res$perm.statistic)))
  expect_true(all(is.finite(res$perm.conf.int)))

  ## Compute expected distribution from all 2^4 sign-flip vectors applied column-wise
  d <- abs(x - mean(x))
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(x))))
  signed_rows <- sweep(signs, 2L, d, "*")
  row_means <- rowMeans(signed_rows)
  row_stderr <- sqrt(rowSums((signed_rows - row_means)^2) / (length(x) - 1) / length(x))
  expected_tstat <- row_means / row_stderr
  expected_eff <- row_means + mean(x)

  expect_equal(res$perm.stderr, mean(row_stderr), tolerance = 1e-12)
  expect_equal(sort(res$perm.statistic), sort(expected_tstat), tolerance = 1e-12)
  expect_equal(
    unname(res$perm.conf.int["perc", ]),
    unname(quantile(expected_eff, c(0.025, 0.975))),
    tolerance = 1e-12
  )
})

test_that("perm.t.test one-sample is invariant to observation order under exact enumeration", {
  x1 <- c(1, 2, 4)
  x2 <- c(1, 4, 2)
  res1 <- suppressMessages(perm.t.test(x1, conf.type = "all", permStat = TRUE))
  res2 <- suppressMessages(perm.t.test(x2, conf.type = "all", permStat = TRUE))

  expect_equal(res1$perm.p.value, res2$perm.p.value)
  expect_equal(res1$perm.stderr, res2$perm.stderr, tolerance = 1e-12)
  expect_equal(res1$perm.conf.int, res2$perm.conf.int, tolerance = 1e-12)
  expect_equal(sort(res1$perm.statistic), sort(res2$perm.statistic), tolerance = 1e-12)
})

test_that("perm.t.test paired test matches one-sample test on differences", {
  x <- c(2, 4, 7, 15)
  y <- c(1, 2, 3, 7)

  res_paired <- suppressMessages(
    perm.t.test(x, y, paired = TRUE, conf.type = "all", permStat = TRUE)
  )
  res_diff <- suppressMessages(
    perm.t.test(x - y, conf.type = "all", permStat = TRUE)
  )

  expect_true(all(is.finite(res_paired$perm.statistic)))
  expect_equal(res_paired$perm.p.value, res_diff$perm.p.value)
  expect_equal(res_paired$perm.stderr, res_diff$perm.stderr, tolerance = 1e-12)
  expect_equal(res_paired$perm.conf.int, res_diff$perm.conf.int, tolerance = 1e-12)
  expect_equal(sort(res_paired$perm.statistic), sort(res_diff$perm.statistic), tolerance = 1e-12)
})

test_that("perm.t.test Monte-Carlo sampling works when R is a multiple of sample size", {
  set.seed(42)
  x <- c(1, 2, 4, 8, 16, 32)
  res <- perm.t.test(x, R = 60, conf.type = "all", permStat = TRUE)

  expect_equal(res$R.true, 60)
  expect_true(all(is.finite(res$perm.statistic)))
  expect_true(all(is.finite(res$perm.conf.int)))
})

test_that("perm.t.test handles R = 1 without dropping matrix dimensions", {
  set.seed(123)
  res <- perm.t.test(c(1, 2, 4, 8), R = 1, conf.type = "perc", permStat = TRUE)

  expect_equal(res$R.true, 1)
  expect_length(res$perm.statistic, 1)
  expect_true(is.finite(res$perm.statistic))
})

test_that("perm.t.test two-sample tests run cleanly", {
  res_perm <- suppressMessages(perm.t.test(1:3, 2:5, useCombn = FALSE))
  res_combn <- suppressMessages(perm.t.test(1:3, 2:5, useCombn = TRUE))

  expect_true(is.finite(res_perm$perm.p.value))
  expect_true(is.finite(res_combn$perm.p.value))
})
