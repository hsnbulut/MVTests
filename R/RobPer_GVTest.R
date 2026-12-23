#' Robust permutation test for equality of generalized variances
#'
#' Tests \eqn{H_0: |\Sigma_1| = \cdots = |\Sigma_k|} with a single-stage
#' permutation test based on the reweighted minimum covariance determinant
#' (MCD) estimator. The consistency factor of the MCD is computed separately
#' for each group, and again in every permuted group, from the number of
#' distant rows. No observation is deleted.
#'
#' @param x A numeric matrix or data frame. Rows are observations and columns
#'   are variables.
#' @param group A vector identifying the population or group of each row.
#' @param B Integer number of permutations. The default is 999. With
#'   \code{companion = TRUE} it is also the number of Monte Carlo draws.
#' @param alpha Numeric MCD coverage fraction in \code{[0.5, 1]}. The default is
#'   0.75. This is not the significance level of the test.
#' @param seed Optional integer random seed.
#' @param na.rm Logical; if \code{TRUE}, rows containing missing values are removed.
#'   If \code{FALSE}, missing values produce an error.
#' @param adjust Logical; if \code{TRUE} (default), the consistency factor is
#'   adjusted to the number of distant rows. \code{FALSE} gives the test of
#'   MVTests 2.3.6 and earlier, which uses the usual fixed factor.
#' @param delta Family-wise level of the simulated cutoff beyond which a row
#'   is counted as distant. The default is 0.01.
#' @param B.cut Integer number of Gaussian samples used to simulate the
#'   cutoff. It must be at least \eqn{k/\delta - 1}{k/delta - 1}; otherwise the
#'   cutoff is infinite and no row can be counted.
#' @param nsamp Number of random starting subsets of FastMCD.
#' @param companion Logical; if \code{TRUE}, the Monte Carlo version of the test
#'   for Gaussian data and simultaneous pairwise comparisons are added.
#' @param conf.level Simultaneous confidence level of the pairwise intervals.
#' @param cores Number of processor cores. Results do not depend on it. Values
#'   above 1 are not available on Windows.
#'
#' @return An object of class \code{RobPer_GVTest}, \code{MVTests}, and \code{list} with the
#'   following components:
#'   \item{statistic}{Observed value of the statistic.}
#'   \item{p.value}{Permutation p-value.}
#'   \item{successful, failed}{Numbers of permutations with and without a
#'     valid MCD fit in every group. If the fit to the data fails, no
#'     permutation is run and \code{failed} is \code{NA}.}
#'   \item{permutation.statistics}{The \code{B} permuted statistics; \code{NA} marks a
#'     failed fit.}
#'   \item{B, alpha, adjust, group.sizes, group.levels, p, k, method,
#'     data.name, call}{Settings and description of the analysis.}
#'
#'   With \code{adjust = TRUE} also:
#'   \item{count}{Number of distant rows used in the factor of each group,
#'     at most \eqn{n_i - h_i}.}
#'   \item{distant}{Row numbers in \code{x} of the distant rows, by group. They are
#'     reported only; all of them stay in the analysis.}
#'   \item{cutoff}{Simulated cutoff for the squared robust distances.}
#'   \item{log.gv}{Logarithms of the robust generalized variances.}
#'   \item{delta, B.cut, nsamp}{Settings of the adjustment.}
#'
#'   With \code{companion = TRUE} also:
#'   \item{p.companion}{P-value of the Monte Carlo test.}
#'   \item{pairs}{Data frame with the estimated log ratio of generalized
#'     variances of each pair of groups, its simultaneous confidence limits
#'     and the adjusted p-value.}
#'   \item{conf.level}{Simultaneous confidence level.}
#'
#' @details
#' For each group the usual reweighted MCD is computed first. The rows whose
#' squared robust distance exceeds a simulated cutoff are counted; the cutoff
#' is the upper \eqn{\delta/k}{delta/k} quantile of the largest squared distance
#' in a Gaussian sample of the same size. If \eqn{m_i} rows are counted, the
#' raw MCD subset of \eqn{h_i} rows is kept, but its consistency factor is
#' computed for the coverage \eqn{h_i/(n_i - m_i)} instead of
#' \eqn{h_i/n_i}, and the reweighting step is repeated for all \eqn{n_i} rows.
#' With \eqn{\tau_i = p^{-1} \log |\tilde C_i|}{tau_i = log|C_i| / p} for the
#' resulting scatter matrix, the statistic is
#' \deqn{T = p \{ n \log ( n^{-1} \sum_i n_i e^{\tau_i} ) -
#'   \sum_i n_i \tau_i \}.}{T = p (n log(sum(n_i exp(tau_i)) / n) -
#'   sum(n_i tau_i)).}
#'
#' For the permutation distribution every group is centred and multiplied by
#' the inverse symmetric square root of its shape matrix, which has determinant
#' one. The rows are pooled and allocated at random to groups of the original
#' sizes, and all steps, including the count, are repeated. The p-value is
#' \deqn{(1 + \#\{b : T^{(b)} \ge T\})/(B + 1).}{(1 + #{b : T_b >= T})/(B + 1).}
#' A failed fit in a permuted data set counts against rejection, and a failed
#' fit to the observed data gives a p-value of 1 with a warning.
#'
#' The permutation test is not exact; its justification is asymptotic, for
#' Gaussian regular rows and well separated contaminated rows. It is not
#' protected against contaminated rows close to the regular data or at their
#' centre, nor against more than \eqn{n_i - h_i} contaminated rows in a group.
#' A count equal to \eqn{n_i - h_i} indicates that the coverage may be too
#' large. The coverage should be fixed before the test is carried out.
#'
#' With \code{companion = TRUE} the same statistic is also compared with \code{B}
#' simulated standard normal data sets. This test and the pairwise procedure
#' have exact finite-sample error control for uncontaminated Gaussian data,
#' but they are not reliable for data with heavier tails.
#'
#' With \code{adjust = FALSE} the usual factor is used, failed permutations are left
#' out of the p-value, and the arguments after \code{adjust} are not used. That test
#' rejects too often when the fractions of outliers differ between groups.
#'
#' @references
#' Rousseeuw, P. J. and Van Driessen, K. (1999). A fast algorithm for the
#' minimum covariance determinant estimator. \emph{Technometrics}, 41,
#' 212--223.
#'
#' Pison, G., Van Aelst, S. and Willems, G. (2002). Small sample corrections
#' for LTS and MCD. \emph{Metrika}, 55, 111--123.
#'
#' @examples
#' set.seed(1)
#' x <- rbind(matrix(rnorm(80), 40, 2), matrix(rnorm(80), 40, 2))
#' x[1:4, ] <- x[1:4, ] + 10
#' g <- rep(c("A", "B"), each = 40)
#' # B, B.cut and nsamp are small here only to limit the running time
#' fit <- RobPer_GVTest(x, g, B = 19, B.cut = 199, nsamp = 50, seed = 123)
#' fit
#' fit$distant
#' \donttest{
#' data(crabs, package = "MASS")
#' sp <- paste0(crabs$sp, crabs$sex)
#' keep <- sp %in% c("BM", "BF", "OM")
#' fit <- RobPer_GVTest(crabs[keep, c("FL", "RW", "CL", "CW", "BD")], sp[keep],
#'                      B = 199, B.cut = 399, companion = TRUE, seed = 123)
#' summary(fit)
#' }
#'
#' @export
RobPer_GVTest <- function(x, group, B = 999, alpha = 0.75,
                          seed = NULL, na.rm = TRUE, adjust = TRUE,
                          delta = 0.01, B.cut = 1999, nsamp = 500,
                          companion = FALSE, conf.level = 0.95, cores = 1L) {
  data.name <- deparse1(substitute(x))
  call <- match.call()

  if (!is.matrix(x) && !is.data.frame(x)) {
    stop("'x' must be a numeric matrix or data frame.", call. = FALSE)
  }
  x <- as.matrix(x)
  if (!is.numeric(x)) {
    stop("All columns of 'x' must be numeric.", call. = FALSE)
  }
  if (length(group) != nrow(x)) {
    stop("'group' must have one entry for each row of 'x'.", call. = FALSE)
  }
  if (anyNA(group)) {
    stop("'group' must not contain missing values.", call. = FALSE)
  }
  if (!is.null(seed)) {
    if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed)) {
      stop("'seed' must be a single finite numeric value.", call. = FALSE)
    }
    set.seed(seed)
  }
  if (length(B) != 1L || !is.finite(B) || B < 1 || B != as.integer(B)) {
    stop("'B' must be a positive integer.", call. = FALSE)
  }
  B <- as.integer(B)
  if (length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 0.5 || alpha > 1) {
    stop("'alpha' must be in the interval [0.5, 1].", call. = FALSE)
  }

  is_flag <- function(z) is.logical(z) && length(z) == 1L && !is.na(z)
  if (!is_flag(adjust) || !is_flag(companion)) {
    stop("'adjust' and 'companion' must be TRUE or FALSE.", call. = FALSE)
  }
  if (companion && !adjust) {
    stop("'companion = TRUE' requires 'adjust = TRUE'.", call. = FALSE)
  }

  row.id <- seq_len(nrow(x))
  complete <- stats::complete.cases(x)
  if (any(!complete)) {
    if (!isTRUE(na.rm)) {
      stop("Missing values are present in 'x'.", call. = FALSE)
    }
    x <- x[complete, , drop = FALSE]
    group <- group[complete]
    row.id <- row.id[complete]
  }
  if (nrow(x) == 0L) {
    stop("No complete observations remain.", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    stop("'x' must not contain infinite values.", call. = FALSE)
  }

  group <- droplevels(factor(group))
  n_i <- tabulate(group)
  p <- ncol(x)
  k <- length(n_i)
  if (k < 2L) {
    stop("At least two groups are required.", call. = FALSE)
  }

  if (adjust) {
    in_unit <- function(z) {
      is.numeric(z) && length(z) == 1L && is.finite(z) && z > 0 && z < 1
    }
    is_count <- function(z) {
      is.numeric(z) && length(z) == 1L && is.finite(z) && z >= 1 &&
        z == round(z)
    }
    if (!in_unit(delta) || !in_unit(conf.level)) {
      stop("'delta' and 'conf.level' must be between 0 and 1.", call. = FALSE)
    }
    if (!is_count(B.cut) || !is_count(nsamp) || !is_count(cores)) {
      stop("'B.cut', 'nsamp' and 'cores' must be positive integers.",
           call. = FALSE)
    }
    if (p < 2L) {
      stop("At least two variables are required.", call. = FALSE)
    }
    if (any(n_i < 2 * p + 1)) {
      stop("Each group must contain at least 2p + 1 observations.",
           call. = FALSE)
    }
    if (cores > 1 && .Platform$OS.type == "windows") {
      warning("'cores' is set to 1 on Windows.", call. = FALSE)
      cores <- 1L
    }
    fit <- gv_adjusted(x, group, row.id, B, alpha, delta, B.cut, nsamp,
                       companion, conf.level, cores)
    method <- paste("Permutation test for equality of generalized variances",
                    "with count-adjusted MCD")
  } else {
    if (any(n_i <= p)) {
      stop("Each group must contain more observations than variables.",
           call. = FALSE)
    }
    fit <- gv_unadjusted(x, group, B, alpha)
    method <- "MCD permutation test for equality of generalized variances"
  }

  result <- c(
    fit[c("statistic", "p.value")],
    list(method = method, data.name = data.name, B = B, alpha = alpha,
         adjust = adjust),
    fit[setdiff(names(fit), c("statistic", "p.value"))],
    list(group.sizes = n_i, group.levels = levels(group), p = p, k = k,
         call = call)
  )
  class(result) <- c("RobPer_GVTest", "MVTests", "list")
  result
}

# Test with the count-adjusted MCD. The random number scheme is the one of
# gv_perm_test() in https://github.com/hsnbulut/RobGVEquality, so that both
# functions give the same results for the same seed and settings.
gv_adjusted <- function(x, group, row.id, B, gamma, delta, B.cut, nsamp,
                        companion, conf.level, cores) {
  p <- ncol(x)
  rows <- split(seq_len(nrow(x)), group)
  k <- length(rows)
  n <- lengths(rows)
  N <- sum(n)
  scale_stat <- function(tau) {
    tau <- matrix(tau, ncol = k)
    d <- tau - tau[, 1]
    as.numeric(p * (N * log((exp(d) %*% n) / N) - d %*% n))
  }
  fit_tau <- function(z, cutoff) {
    f <- gv_mcd(z, cutoff, gamma, nsamp)
    if (is.null(f)) NA_real_ else f$tau
  }
  normal_sample <- function(m) matrix(stats::rnorm(m * p), m)

  # One seed per task: results do not depend on the number of cores.
  seeds <- matrix(
    sample.int(.Machine$integer.max, (2 * k + 2) * max(B, B.cut)),
    ncol = 2 * k + 2
  )
  replicate_task <- function(R, column, f) {
    old <- get(".Random.seed", globalenv())
    on.exit(assign(".Random.seed", old, globalenv()))
    out <- parallel::mclapply(seq_len(R), function(b) {
      set.seed(seeds[b, column])
      f()
    }, mc.cores = cores)
    if (!all(vapply(out, is.numeric, TRUE))) {
      stop("A parallel worker failed; try 'cores = 1'.", call. = FALSE)
    }
    unlist(out)
  }

  # Cutoffs, one for each distinct group size
  sizes <- unique(n)
  rank <- ceiling((1 - delta / k) * (B.cut + 1))
  if (rank > B.cut) {
    warning("'B.cut' is too small for 'delta': the cutoff is infinite and ",
            "no row is counted as distant.", call. = FALSE)
  }
  cutoff <- vapply(seq_along(sizes), function(j) {
    d <- replicate_task(B.cut, j, function() {
      f <- gv_mcd(normal_sample(sizes[j]), Inf, gamma, nsamp)
      if (is.null(f)) Inf else max(f$d2)
    })
    if (rank > B.cut) Inf else sort(d)[rank]
  }, 0)
  cutoff <- cutoff[match(n, sizes)]

  set.seed(seeds[1, 2 * k + 2])
  fits <- lapply(seq_len(k), function(i) {
    gv_mcd(x[rows[[i]], , drop = FALSE], cutoff[i], gamma, nsamp)
  })
  named <- function(z) stats::setNames(z, names(rows))
  settings <- list(cutoff = named(cutoff), delta = delta, B.cut = B.cut,
                   nsamp = nsamp)
  if (any(vapply(fits, is.null, TRUE))) {
    warning("The MCD fit to the data failed; the p-value is set to 1.",
            call. = FALSE)
    return(c(list(statistic = NA_real_, p.value = 1, successful = 0L,
                  failed = NA_integer_,
                  permutation.statistics = rep(NA_real_, B)), settings))
  }
  tau <- vapply(fits, `[[`, 0, "tau")
  observed <- scale_stat(tau)

  # Remove location and shape; the determinant of every group is retained.
  pooled <- do.call(rbind, lapply(seq_len(k), function(i) {
    e <- eigen(fits[[i]]$cov / exp(tau[i]), symmetric = TRUE)
    sweep(x[rows[[i]], , drop = FALSE], 2, fits[[i]]$center) %*%
      e$vectors %*% (t(e$vectors) / sqrt(e$values))
  }))
  label <- rep(seq_len(k), n)
  permuted <- replicate_task(B, 2 * k + 1, function() {
    l <- label[sample.int(N)]
    t <- vapply(seq_len(k), function(i) {
      fit_tau(pooled[l == i, , drop = FALSE], cutoff[i])
    }, 0)
    if (anyNA(t)) NA_real_ else scale_stat(t)
  })
  # A failed fit counts against rejection.
  exceed <- function(reference, value) {
    (1 + sum(is.na(reference) | reference >= value)) / (B + 1)
  }

  out <- c(
    list(statistic = observed, p.value = exceed(permuted, observed),
         successful = sum(!is.na(permuted)), failed = sum(is.na(permuted)),
         permutation.statistics = permuted,
         count = named(vapply(fits, `[[`, 0, "count")),
         distant = named(lapply(seq_len(k), function(i) {
           row.id[rows[[i]][fits[[i]]$d2 > cutoff[i]]]
         })),
         log.gv = named(p * tau)),
    settings
  )

  if (companion) {
    ref <- vapply(seq_len(k), function(i) {
      replicate_task(B, k + i, function() fit_tau(normal_sample(n[i]),
                                                  cutoff[i]))
    }, numeric(B))
    ref <- matrix(ref, ncol = k)
    out$p.companion <- exceed(scale_stat(ref), observed)

    pr <- t(utils::combn(k, 2))
    s <- sqrt(1 / n[pr[, 1]] + 1 / n[pr[, 2]])
    est <- p * (tau[pr[, 1]] - tau[pr[, 2]])
    dif <- p * (ref[, pr[, 1], drop = FALSE] - ref[, pr[, 2], drop = FALSE])
    largest <- apply(abs(dif) / rep(s, each = B), 1, max)
    largest[is.na(largest)] <- Inf
    r <- ceiling(conf.level * (B + 1))
    q <- if (r > B) Inf else sort(largest)[r]
    out$pairs <- data.frame(
      pair = paste(names(rows)[pr[, 1]], names(rows)[pr[, 2]], sep = "/"),
      log.ratio = est, lower = est - q * s, upper = est + q * s,
      p.adj = vapply(abs(est) / s, function(z) exceed(largest, z), 0),
      row.names = NULL
    )
    out$conf.level <- conf.level
  }
  out
}

# Reweighted MCD whose factors are computed for m - count rows, where count is
# the number of rows beyond the cutoff in the usual fit. The raw subset is kept
# and no row is removed. Returns NULL if a fit fails.
gv_mcd <- function(x, cutoff, gamma, nsamp) {
  m <- nrow(x)
  p <- ncol(x)
  h <- as.integer(robustbase::h.alpha.n(gamma, m, p))
  qw <- stats::qchisq(0.975, p)
  spd_chol <- function(S) tryCatch(chol(S), error = function(e) NULL)
  distance <- function(center, R) {
    colSums(backsolve(R, t(x) - center, transpose = TRUE)^2)
  }

  if (h == m) {
    # covMcd() returns no subset if all rows are selected
    raw <- x
  } else {
    f <- tryCatch(
      suppressWarnings(robustbase::covMcd(x, alpha = gamma, nsamp = nsamp,
                                          names = FALSE)),
      error = function(e) NULL
    )
    if (is.null(f) || !is.null(f$singularity)) return(NULL)
    raw <- x[sort(f$best), , drop = FALSE]
  }
  R0 <- spd_chol(stats::cov(raw))
  if (is.null(R0)) return(NULL)
  d0 <- distance(colMeans(raw), R0)

  reweight <- function(m0) {
    cf <- gv_mcd_factors(m, m0, h, p, gamma)
    kept <- x[d0 / cf[1] <= qw, , drop = FALSE]
    S <- stats::cov(kept) * cf[2]
    R <- spd_chol(S)
    if (is.null(R)) return(NULL)
    list(center = colMeans(kept), cov = S, R = R,
         tau = 2 * sum(log(diag(R))) / p)
  }
  fit <- reweight(m)
  if (is.null(fit)) return(NULL)
  d2 <- distance(fit$center, fit$R)
  count <- min(m - h, sum(d2 > cutoff))
  if (count > 0) fit <- reweight(m - count)
  if (is.null(fit)) return(NULL)
  c(fit, list(count = count, d2 = d2))
}

# Factors of the raw and of the reweighted scatter when m0 of the m rows are
# treated as regular: asymptotic consistency times small-sample correction.
gv_mcd_factors <- function(m, m0, h, p, gamma) {
  g <- h / m0
  beta <- if (g >= 1) 1 else {
    stats::pchisq(stats::qchisq(g, p), p + 2) / g
  }
  # Coverage whose subset size at m0 rows is h
  a <- if (m0 == m) gamma else {
    u <- (m0 + p + 1L) %/% 2L
    if (m0 <= u) 1 else {
      min(1, max(0.5, (h - 2 * u + m0) / (2 * (m0 - u))))
    }
  }
  c(robustbase::.MCDcnp2(p, m0, a) / beta,
    robustbase::.MCDcnp2.rew(p, m0, a) * 0.975 /
      stats::pchisq(stats::qchisq(0.975, p), p + 2))
}

# Test with the usual, fixed consistency factor (MVTests 2.3.6 and earlier)
gv_unadjusted <- function(x, group, B, alpha) {
  n_i <- tabulate(group)
  p <- ncol(x)
  k <- length(n_i)

  logdet_spd <- function(S) {
    S <- (S + t(S)) / 2
    R <- tryCatch(chol(S), error = function(e) NULL)
    if (is.null(R)) return(NA_real_)
    2 * sum(log(diag(R)))
  }

  mcd_fit <- function(X) {
    fit <- rrcov::CovMcd(X, alpha = alpha)
    S <- (fit@cov + t(fit@cov)) / 2
    ld <- logdet_spd(S)
    if (!is.finite(ld)) {
      stop("MCD scatter is not positive definite.", call. = FALSE)
    }
    a <- exp(ld / ncol(X))
    list(center = as.numeric(fit@center), scatter = S,
         a = a, shape = S / a)
  }

  matrix_inv_sqrt <- function(S) {
    ee <- eigen((S + t(S)) / 2, symmetric = TRUE)
    if (any(!is.finite(ee$values)) || any(ee$values <= 0)) {
      stop("Shape matrix is not positive definite.", call. = FALSE)
    }
    ee$vectors %*% diag(1 / sqrt(ee$values), nrow = length(ee$values)) %*%
      t(ee$vectors)
  }

  gv_statistic <- function(scatter_list, sizes) {
    log_a <- vapply(scatter_list, function(S) {
      logdet_spd(S) / p
    }, numeric(1))
    if (any(!is.finite(log_a))) return(NA_real_)
    a <- exp(log_a)
    n <- sum(sizes)
    p * (n * log(sum(sizes * a) / n) - sum(sizes * log(a)))
  }

  x_list <- lapply(seq_len(k), function(i) {
    x[group == levels(group)[i], , drop = FALSE]
  })
  fits <- lapply(x_list, mcd_fit)

  # Remove group-specific shape/orientation while retaining robust scale.
  shape_adjusted <- lapply(seq_len(k), function(i) {
    fit <- fits[[i]]
    z <- sweep(x_list[[i]], 2, fit$center, "-")
    z %*% matrix_inv_sqrt(fit$shape)
  })

  # Refit transformed groups so the observed and permuted statistics share
  # exactly the same computational pipeline.
  adjusted_fits <- lapply(shape_adjusted, mcd_fit)
  T_obs <- gv_statistic(
    lapply(adjusted_fits, function(z) z$scatter), n_i
  )
  if (!is.finite(T_obs)) {
    stop("The observed robust statistic could not be computed.",
         call. = FALSE)
  }

  pooled <- do.call(rbind, shape_adjusted)
  T_perm <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    permuted <- pooled[sample.int(nrow(pooled)), , drop = FALSE]
    start <- 1L
    perm_groups <- lapply(n_i, function(size) {
      idx <- start:(start + size - 1L)
      start <<- start + size
      permuted[idx, , drop = FALSE]
    })
    perm_fits <- tryCatch(lapply(perm_groups, mcd_fit),
                          error = function(e) NULL)
    if (!is.null(perm_fits)) {
      T_perm[b] <- gv_statistic(
        lapply(perm_fits, function(z) z$scatter), n_i
      )
    }
  }

  ok <- is.finite(T_perm)
  if (!any(ok)) {
    stop("All MCD permutation fits failed.", call. = FALSE)
  }

  list(
    statistic = T_obs,
    p.value = (1 + sum(T_perm[ok] >= T_obs)) / (1 + sum(ok)),
    successful = sum(ok),
    failed = sum(!ok),
    permutation.statistics = T_perm
  )
}

#' @export
print.RobPer_GVTest <- function(x, ...) {
  cat("\n", x$method, "\n", sep = "")
  cat("Statistic:", format(x$statistic, digits = 6), "\n")
  cat("Permutation p-value:", format(x$p.value, digits = 6), "\n")
  cat("Groups:", x$k, " Variables:", x$p, "\n")
  cat("Successful permutations:", x$successful,
      " Failed:", x$failed, "\n")
  if (!is.null(x$count)) {
    cat("Distant rows (counted, not removed): ",
        paste0(names(x$count), " = ", x$count, collapse = ", "), "\n",
        sep = "")
  }
  if (!is.null(x$p.companion)) {
    cat("Monte Carlo p-value (Gaussian data):",
        format(x$p.companion, digits = 6), "\n")
  }
  invisible(x)
}

#' @export
summary.RobPer_GVTest <- function(object, ...) {
  class(object) <- c("summary.RobPer_GVTest", "list")
  object
}

#' @export
print.summary.RobPer_GVTest <- function(x, ...) {
  print.RobPer_GVTest(x, ...)
  if (!is.null(x$log.gv)) {
    cat("\nGroups:\n")
    print(data.frame(n = x$group.sizes, distant = x$count,
                     cutoff = x$cutoff, log.gv = x$log.gv,
                     row.names = x$group.levels), digits = 4)
  }
  if (!is.null(x$pairs)) {
    cat("\nPairwise log ratios of generalized variances (Gaussian data),\n",
        "simultaneous ", format(100 * x$conf.level), "% intervals:\n",
        sep = "")
    print(x$pairs, digits = 4, row.names = FALSE)
  }
  invisible(x)
}
