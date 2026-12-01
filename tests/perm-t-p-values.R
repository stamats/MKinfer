library(MKinfer)

set.seed(1)
mc_zero <- perm.t.test(
  5:8,
  1:4,
  alternative = "greater",
  R = 9,
  permStat = TRUE
)
mc_zero_extreme <- sum(mc_zero$perm.statistic >= unname(mc_zero$statistic))
stopifnot(mc_zero_extreme == 0L)
stopifnot(mc_zero$perm.p.value == (mc_zero_extreme + 1) / (mc_zero$R.true + 1))
stopifnot(mc_zero$p.min)

set.seed(94)
mc_one <- perm.t.test(
  c(1, 2, 3, 10),
  c(2, 3, 4, 5),
  alternative = "greater",
  R = 9,
  permStat = TRUE
)
mc_one_extreme <- sum(mc_one$perm.statistic >= unname(mc_one$statistic))
stopifnot(mc_one_extreme == 1L)
stopifnot(mc_one$perm.p.value == (mc_one_extreme + 1) / (mc_one$R.true + 1))
stopifnot(!mc_one$p.min)
stopifnot(any(grepl("permutation p-value =", capture.output(print(mc_one)))))

set.seed(94)
mc_two_sided <- perm.t.test(
  c(1, 2, 3, 10),
  c(2, 3, 4, 5),
  alternative = "two.sided",
  symmetric = FALSE,
  R = 9,
  permStat = TRUE
)
mc_two_sided_lower <- sum(mc_two_sided$perm.statistic <= unname(mc_two_sided$statistic))
mc_two_sided_upper <- sum(mc_two_sided$perm.statistic > unname(mc_two_sided$statistic))
expected_two_sided <- min(
  1,
  2 * min(mc_two_sided_lower + 1, mc_two_sided_upper + 1) /
    (mc_two_sided$R.true + 1)
)
stopifnot(isTRUE(all.equal(mc_two_sided$perm.p.value, expected_two_sided)))

exact <- perm.t.test(
  5:7,
  1:3,
  alternative = "greater",
  R = 20,
  useCombn = TRUE,
  permStat = TRUE
)
exact_extreme <- sum(exact$perm.statistic >= unname(exact$statistic))
stopifnot(exact$R.true == 20L)
stopifnot(isTRUE(attr(exact, "permutations.exhaustive")))
stopifnot(exact$perm.p.value == exact_extreme / exact$R.true)
stopifnot(!exact$p.min)
stopifnot(any(grepl("(Exact) permutation p-value =", capture.output(print(exact)), fixed = TRUE)))
