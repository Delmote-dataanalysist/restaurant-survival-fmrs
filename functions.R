library(fmrs)
library(dplyr)

design_matrix <- function(input) {
  x <- model.matrix(~ . - Operating.duration - Event.indicator, data = input)[, -1, drop = FALSE]
  scale(x)
}


back_transform <- function(coef_mat) {
  j <- cat_idx + 1                                         # row 1 is the intercept
  
  coef_mat[j, ] <- sweep(coef_mat[j, , drop = FALSE], 1, scales[cat_idx], "/")
  coef_mat[1, ] <- coef_mat[1, ] -
    colSums(sweep(coef_mat[j, , drop = FALSE], 1, centers[cat_idx], "*"))
  coef_mat
}


fit_fmrs <- function(input, nclust, penalty, seed, n_rep = 10, max_retry = 20) {
  set.seed(seed)
  cat("Start :", nclust, "Cluster + ", penalty, "\n")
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


bootstrap_table <- function(fit, boot_list, digits = 4, transform = identity) {
  arr <- simplify2array(lapply(boot_list, transform))
  est <- transform(fit@coefficients)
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
