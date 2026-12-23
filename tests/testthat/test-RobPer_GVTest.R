test_that("RobPer_GVTest returns the expected object", {
  skip_if_not_installed("rrcov")

  data(crabs, package = "MASS")
  vars <- c("FL", "RW", "CL", "CW", "BD")
  keep <- paste0(crabs$sp, crabs$sex) %in% c("BM", "BF", "OM")
  x <- as.matrix(crabs[keep, vars])
  group <- paste0(crabs$sp[keep], crabs$sex[keep])

  fit <- RobPer_GVTest(
    x = x,
    group = group,
    B = 19,
    alpha = 0.75,
    seed = 20260927
  )

  expect_s3_class(fit, "RobPer_GVTest")
  expect_s3_class(fit, "MVTests")
  expect_true(is.numeric(fit$statistic))
  expect_true(is.numeric(fit$p.value))
  expect_length(fit$permutation.statistics, 19)
  expect_equal(fit$successful + fit$failed, 19)
  expect_true(fit$successful > 0)
})

test_that("RobPer_GVTest is reproducible for a fixed seed", {
  skip_if_not_installed("rrcov")

  set.seed(11)
  x <- rbind(
    matrix(rnorm(60), nrow = 20, ncol = 3),
    matrix(rnorm(60), nrow = 20, ncol = 3)
  )
  group <- rep(c("A", "B"), each = 20)

  fit1 <- RobPer_GVTest(x, group, B = 19, seed = 101)
  fit2 <- RobPer_GVTest(x, group, B = 19, seed = 101)

  expect_equal(fit1$statistic, fit2$statistic)
  expect_equal(fit1$p.value, fit2$p.value)
  expect_equal(fit1$permutation.statistics,
               fit2$permutation.statistics)
})

test_that("RobPer_GVTest validates the number of groups", {
  skip_if_not_installed("rrcov")

  x <- matrix(rnorm(60), nrow = 20, ncol = 3)
  expect_error(
    RobPer_GVTest(x, rep("A", 20), B = 9),
    "At least two groups are required"
  )
})

two_groups <- function(outliers = 0) {
  set.seed(5)
  x <- matrix(rnorm(120), 60, 2)
  if (outliers > 0) x[seq_len(outliers), ] <- x[seq_len(outliers), ] + 10
  list(x = x, group = rep(c("A", "B"), each = 30))
}
quick <- function(...) {
  RobPer_GVTest(..., B = 19, B.cut = 199, nsamp = 50, seed = 7)
}

test_that("separated outliers are counted but stay in the analysis", {
  d <- two_groups(4)
  fit <- quick(d$x, d$group)
  expect_equal(fit$count, c(A = 4, B = 0))
  expect_equal(fit$distant$A, 1:4)
  expect_equal(fit$group.sizes, c(30, 30))
  expect_true(all(is.finite(fit$cutoff)))
  expect_equal(fit$p.value,
               (1 + sum(fit$permutation.statistics >= fit$statistic)) / 20)
  expect_output(print(fit), "counted, not removed")
})

test_that("the count changes only the scalar factors", {
  d <- two_groups(4)
  a <- d$x[1:30, ]
  set.seed(1)
  usual <- MVTests:::gv_mcd(a, Inf, 0.75, 500)
  set.seed(1)
  adjusted <- MVTests:::gv_mcd(a, 40, 0.75, 500)
  expect_equal(usual$count, 0)
  expect_equal(adjusted$count, 4)
  expect_lt(adjusted$tau, usual$tau)
  expect_equal(adjusted$d2, usual$d2)
})

test_that("without counted rows the scatter is the usual reweighted MCD", {
  d <- two_groups(4)
  a <- d$x[1:30, ]
  set.seed(1)
  own <- MVTests:::gv_mcd(a, Inf, 0.75, 500)
  set.seed(1)
  ref <- robustbase::covMcd(a, alpha = 0.75, nsamp = 500)
  expect_lt(sum(ref$mcd.wt), 30)
  expect_equal(own$cov, unname(ref$cov), ignore_attr = TRUE)
  expect_equal(own$center, unname(ref$center), ignore_attr = TRUE)
})

test_that("distant rows refer to the rows of the original data", {
  d <- two_groups(4)
  x <- rbind(c(NA, 1), d$x)
  fit <- quick(x, c("A", d$group))
  expect_equal(fit$distant$A, 2:5)
  expect_error(quick(x, c("A", d$group), na.rm = FALSE), "Missing values")
})

test_that("the statistic is invariant to location and volume-preserving maps", {
  d <- two_groups(4)
  y <- d$x
  A <- matrix(c(2, 1, 0, 0.5), 2)
  y[31:60, ] <- sweep(y[31:60, ] %*% t(A), 2, c(5, -3), "+")
  expect_equal(quick(d$x, d$group)$statistic, quick(y, d$group)$statistic)
})

test_that("the companion test and the pairwise comparisons are returned", {
  d <- two_groups()
  d$group <- rep(c("A", "B", "C"), each = 20)
  fit <- quick(d$x, d$group, companion = TRUE, conf.level = 0.9)
  expect_equal(fit$pairs$pair, c("A/B", "A/C", "B/C"))
  expect_true(all(fit$pairs$lower < fit$pairs$log.ratio &
                    fit$pairs$log.ratio < fit$pairs$upper))
  expect_equal(fit$pairs$log.ratio[1], unname(fit$log.gv[1] - fit$log.gv[2]))
  expect_true(fit$p.companion > 0 && fit$p.companion <= 1)
  expect_output(print(summary(fit)), "simultaneous 90% intervals")
  expect_equal(fit$p.value, quick(d$x, d$group)$p.value)
})

test_that("results do not depend on the number of cores", {
  skip_on_os("windows")
  skip_on_cran()
  d <- two_groups(4)
  one <- quick(d$x, d$group, companion = TRUE)
  two <- quick(d$x, d$group, companion = TRUE, cores = 2)
  one$call <- two$call <- NULL
  expect_identical(one, two)
})

test_that("a failed fit to the data gives a p-value of 1", {
  d <- two_groups()
  d$x[1:30, 2] <- d$x[1:30, 1]
  expect_warning(fit <- quick(d$x, d$group), "p-value is set to 1")
  expect_equal(fit$p.value, 1)
  expect_output(print(summary(fit)), "p-value: 1")
})

test_that("a cutoff that cannot be estimated is reported", {
  d <- two_groups(4)
  expect_warning(
    fit <- RobPer_GVTest(d$x, d$group, B = 9, B.cut = 19, nsamp = 50, seed = 1),
    "too small"
  )
  expect_equal(unname(fit$count), c(0, 0))
})

test_that("adjust = FALSE gives the test with the usual factor", {
  d <- two_groups(4)
  fit <- RobPer_GVTest(d$x, d$group, B = 19, seed = 7, adjust = FALSE)
  expect_null(fit$count)
  expect_equal(fit$successful + fit$failed, 19)
  expect_error(RobPer_GVTest(d$x, d$group, adjust = FALSE, companion = TRUE),
               "requires")
})

test_that("invalid settings are rejected", {
  d <- two_groups()
  expect_error(quick(d$x, d$group, delta = 0), "between 0 and 1")
  expect_error(quick(d$x, d$group, alpha = 0.4), "interval")
  expect_error(quick(d$x[c(1:4, 31:60), ], d$group[c(1:4, 31:60)]),
               "2p \\+ 1")
})

test_that("full coverage uses all rows and counts none", {
  d <- two_groups()
  fit <- quick(d$x, d$group, alpha = 1)
  expect_true(is.finite(fit$statistic))
  expect_equal(unname(fit$count), c(0, 0))
  expect_equal(fit$failed, 0)
})

test_that("a single variable is rejected", {
  d <- two_groups()
  expect_error(quick(d$x[, 1, drop = FALSE], d$group), "two variables")
})
