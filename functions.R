# Functions for the analysis in
# "Component-specific variable selection in restaurant survival analysis
#  using penalized finite-mixture accelerated failure-time models"
#
# Every function expects an analysis data frame `input` with
#   Operating.duration  : observed operating duration in days
#   Event.indicator     : 1 = closed, 0 = right censored
#   Restaurant.category : factor whose first level is the reference category
# and the numeric covariates. No other columns should be present.

library(fmrs)
library(dplyr)


#' Build the covariate matrix for the mixture models
#'
#' Creates indicator variables for Restaurant.category (first level as the
#' reference category) and standardizes the numeric covariates to mean 0 and
#' standard deviation 1. The category indicators are kept as 0/1, so their
#' coefficients compare each category with the reference category.
#'
#' @param input Analysis data frame (see top of file).
#' @return Numeric covariate matrix without an intercept column.
design_matrix <- function(input) {
  x <- model.matrix(~ . - Operating.duration - Event.indicator, data = input)[, -1, drop = FALSE]
  scale(x)
}


#' Fit a penalized finite mixture of log-normal AFT models
#'
#' Fits the unpenalized mixture from `n_rep` random starts and keeps the fit
#' with the largest log-likelihood. Starting from that fit, component-wise
#' tuning parameters are selected with fmrs.tunsel() and the penalized model
#' is fitted with fmrs.varsel(). Covariates are built with design_matrix().
#'
#' @param input     Analysis data frame (see top of file).
#' @param nclust    Number of mixture components K.
#' @param penalty   Penalty passed to fmrs: "scad", "lasso", "adplasso", "mcp" or "sica".
#' @param seed      Random seed for the initial values.
#' @param n_rep     Number of random starts for the unpenalized fit.
#' @param max_retry Maximum number of rounds for refitting starts that return NA.
#' @return An fmrsfit object returned by fmrs.varsel().
fit_fmrs <- function(input, nclust, penalty, seed, n_rep = 10, max_retry = 20) {
  set.seed(seed)

  y <- input$Operating.duration
  delta <- input$Event.indicator
  x <- design_matrix(input)

  D <- ncol(x)
  K <- nclust

  pick <- function(v, fun = max) {
    idx <- which(v == fun(v, na.rm = TRUE))
    if (length(idx) > 1) sample(idx, 1) else idx
  }

  fit_mle <- function() {
    fmrs.mle(y = y, x = x, delta = delta, nComp = K, disFamily = "lnorm",
             initCoeff = rnorm(K * (D + 1)),
             initDispersion = rep(1, K),
             initmixProp = rep(1 / K, K),
             nIterEM = 400)
  }

  result_mle <- vector("list", n_rep)
  loglik <- rep(NA, n_rep)
  for (i in seq_len(n_rep)) {
    result_mle[[i]] <- fit_mle()
    loglik[i] <- result_mle[[i]]@logLik
  }

  tries <- 0
  while (any(is.na(loglik)) && tries < max_retry) {
    for (i in which(is.na(loglik))) {
      result_mle[[i]] <- fit_mle()
      loglik[i] <- result_mle[[i]]@logLik
    }
    tries <- tries + 1
  }
  if (all(is.na(loglik))) stop("All MLE fits returned NA log-likelihoods.")

  best_mle <- result_mle[[pick(loglik, max)]]

  res_lam <- fmrs.tunsel(y = y, x = x, delta = delta, nComp = K, disFamily = "lnorm",
                         initCoeff = c(coefficients(best_mle)),
                         initDispersion = dispersion(best_mle),
                         initmixProp = mixProp(best_mle),
                         penFamily = penalty, LambMin = 0.01, LambMax = 1,
                         nIterEM = 400)

  fmrs.varsel(y = y, x = x, delta = delta, nComp = K, disFamily = "lnorm",
              initCoeff = c(coefficients(best_mle)),
              initDispersion = dispersion(best_mle),
              initmixProp = mixProp(best_mle),
              penFamily = penalty,
              lambPen = slot(res_lam, "lambPen"),
              nIterEM = 5000)
}


#' Bootstrap the mixture model with a fixed active set
#'
#' Draws bootstrap samples stratified by Restaurant.category, rebuilds the
#' covariate matrix with design_matrix() within each sample, and refits the mixture
#' with fmrs.mle(), holding the active set of `fit` fixed and starting from
#' its estimates. Samples whose fit fails or returns NaN intercepts are
#' discarded and redrawn until `B` valid samples are obtained.
#' Call set.seed() beforehand for reproducible results.
#'
#' @param input   Analysis data frame (see top of file).
#' @param nclust  Number of mixture components K.
#' @param fit     fmrsfit object from fmrs.mle() fitted with a fixed active set;
#'                supplies the initial values and the active set.
#' @param B       Number of valid bootstrap samples.
#' @param verbose Print progress for each attempt.
#' @return A list of length `B` of (p + 1) x K coefficient matrices.
bootstrap_fmrs <- function(input, nclust, fit, B = 500, verbose = TRUE) {
  boot_coefs <- list()
  n_valid <- 0
  n_attempt <- 0

  while (n_valid < B) {
    n_attempt <- n_attempt + 1
    if (verbose) {
      cat("Valid bootstrap sample:", n_valid + 1, "(total attempts:", n_attempt, ")\n")
    }

    boot_data <- input |>
      group_by(Restaurant.category) |>
      slice_sample(prop = 1, replace = TRUE) |>
      ungroup() |>
      as.data.frame()

    y <- boot_data$Operating.duration
    delta <- boot_data$Event.indicator
    x <- design_matrix(boot_data)

    boot_model <- tryCatch(
      fmrs.mle(y = y, x = x, delta = delta, nComp = nclust, disFamily = "lnorm",
               initCoeff = fit@coefficients,
               initDispersion = fit@dispersion,
               initmixProp = fit@mixProp,
               activeset = fit@activeset),
      error = function(e) {
        if (verbose) cat("  -> Fit failed; drawing a new sample.\n")
        NULL
      }
    )

    if (!is.null(boot_model) && !any(is.nan(boot_model@coefficients[1, ]))) {
      n_valid <- n_valid + 1
      boot_coefs[[n_valid]] <- coefficients(boot_model)
    }
  }

  if (verbose) {
    cat("\nValid bootstrap samples:", n_valid, "(in", n_attempt, "attempts)\n")
  }
  boot_coefs
}


#' Format estimates with 95% percentile bootstrap intervals
#'
#' @param fit       fmrsfit object from fmrs.mle() fitted with a fixed active set.
#'                  Its coefficients are reported, and its activeset slot marks
#'                  the coefficients that were estimated.
#' @param boot_list Output of bootstrap_fmrs().
#' @param digits    Number of decimal places.
#' @return Character matrix of "estimate [lower, upper]", with "-" for
#'         coefficients constrained to zero.
bootstrap_table <- function(fit, boot_list, digits = 4) {
  arr <- simplify2array(boot_list)
  est <- fit@coefficients
  lo  <- apply(arr, c(1, 2), quantile, 0.025)
  hi  <- apply(arr, c(1, 2), quantile, 0.975)

  f   <- function(v) formatC(v, format = "f", digits = digits)
  out <- matrix(paste0(f(est), " [", f(lo), ", ", f(hi), "]"),
                nrow = nrow(est), dimnames = dimnames(est))

  active <- fit@activeset != 0
  stopifnot(identical(dim(active), dim(out)))
  out[!active] <- "-"
  out
}


#' Compare posterior-assigned components by one-way ANOVA
#'
#' Assigns each restaurant to the component with the largest posterior
#' membership probability and tests operating duration and each numeric
#' covariate for differences in means across components. p-values are
#' adjusted with the Holm method over these variables.
#'
#' @param fit   fmrsfit object providing the posterior membership probabilities.
#' @param input Analysis data frame used to fit `fit`, in the same row order.
#' @return Data frame with component means on the original scale, F statistics,
#'         raw p-values and Holm-adjusted p-values.
compare_components <- function(fit, input) {
  cluster <- factor(max.col(weights(fit), ties.method = "first"))

  vars <- setdiff(names(input), c("Event.indicator", "Restaurant.category"))
  df <- data.frame(input[vars], cluster = cluster)

  means <- aggregate(df[vars], by = list(cluster = df$cluster), FUN = mean, na.rm = TRUE)
  mean_tab <- as.data.frame(t(means[-1]))
  colnames(mean_tab) <- paste0("mean_C", means$cluster)

  anova_res <- t(sapply(vars, function(v) {
    s <- summary(aov(reformulate("cluster", response = v), data = df))[[1]]
    c(F = s[["F value"]][1], p_raw = s[["Pr(>F)"]][1])
  }))

  result <- data.frame(variable = vars, mean_tab, anova_res, row.names = NULL)
  result$p_holm <- p.adjust(result$p_raw, method = "holm")
  result
}
