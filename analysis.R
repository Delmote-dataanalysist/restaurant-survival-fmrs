# Reproduces Tables 1 and 3-8 and Figures 1-2 of
# "Component-specific variable selection in restaurant survival analysis
#  using penalized finite-mixture accelerated failure-time models"
#
# Run from the repository root. fmrs is distributed through Bioconductor:
#   install.packages("BiocManager")
#   BiocManager::install("fmrs")

library(survival)
source("R/functions.R")


# Settings ---------------------------------------------------------------------

data_path  <- "data/Restaurant Data.csv"
seed_scad  <- 940302387   # Table 4: SCAD
seed_other <- 652295475   # Table 4: LASSO, adaptive LASSO, MCP, SICA
seed_boot  <- 940302387   # Table 5: bootstrap
n_boot     <- 500
K          <- 3           # selected mixture order

dir.create("results", showWarnings = FALSE)

categories <- c("Light meal", "Bar", "Foreign food", "Cafe and dessert", "Korean food")

var_labels <- c(
  Operating.duration                  = "Operating duration (days)",
  Business.size                       = "Business size",
  Sales                               = "Sales",
  Income                              = "Income",
  Consumption                         = "Consumption",
  Residential.population              = "Residential population",
  Workplace.population                = "Workplace population",
  Transient.population                = "Transient population",
  Adolescents                         = "Adolescents",
  Young.adults                        = "Young adults",
  Middle.aged.adults                  = "Middle-aged adults",
  Older.adults                        = "Older adults",
  Number.of.bus.stops                 = "Bus stops",
  Number.of.subway.stations           = "Subway stations",
  Number.of.parking.facilities        = "Parking facilities",
  Number.of.entertainment.facilities  = "Entertainment facilities",
  Number.of.theaters                  = "Theaters",
  Number.of.sports.related.businesses = "Sports-related businesses",
  Number.of.arts.related.businesses   = "Arts-related businesses"
)


# Data -------------------------------------------------------------------------

dat <- read.csv(data_path)
dat$Restaurant.category <- factor(dat$Restaurant.category, levels = categories)

stopifnot(
  setequal(names(dat), c(names(var_labels), "Event.indicator", "Restaurant.category")),
  all(dat$Event.indicator %in% c(0, 1)),
  !anyNA(dat$Restaurant.category)
)

y     <- dat$Operating.duration
delta <- dat$Event.indicator


# Table 1: Restaurant composition and observed closure status ------------------

table1 <- dat |>
  group_by(Restaurant.category) |>
  summarise(Total  = n(),
            Active = sum(Event.indicator == 0),
            Closed = sum(Event.indicator == 1)) |>
  mutate(Restaurant.category = as.character(Restaurant.category))
table1 <- bind_rows(table1,
                    summarise(table1, Restaurant.category = "Total",
                              across(c(Total, Active, Closed), sum)))
table1$`Closed (%)` <- sprintf("%.2f", table1$Closed / table1$Total * 100)
print(table1)


# Table 3: Cox proportional hazards regression ---------------------------------

cox_fit  <- coxph(Surv(Operating.duration, Event.indicator) ~ ., data = dat)
cox_coef <- summary(cox_fit)$coefficients
cox_term <- rownames(cox_coef)

table3 <- data.frame(
  Covariate = ifelse(startsWith(cox_term, "Restaurant.category"),
                     sub("^Restaurant.category", "", cox_term),
                     var_labels[cox_term]),
  Estimate  = cox_coef[, "coef"],
  SE        = cox_coef[, "se(coef)"],
  HR        = cox_coef[, "exp(coef)"],
  p_value   = cox_coef[, "Pr(>|z|)"],
  row.names = NULL
)
table3_order <- c("Business size", categories[-1], unname(var_labels[3:19]))
table3 <- table3[match(table3_order, table3$Covariate), ]
print(table3, digits = 4, row.names = FALSE)

# Global test of the proportional hazards assumption (Section 5.1)
print(cox.zph(cox_fit)$table["GLOBAL", ])


# Table 4: BIC for candidate mixture orders under five penalties ---------------
grid <- rbind(
  expand.grid(seed = seed_scad, penalty = "scad", K = 1:5,
              stringsAsFactors = FALSE),
  expand.grid(seed = seed_other, penalty = c("lasso", "adplasso", "mcp", "sica"), K = 1:5,
              stringsAsFactors = FALSE)
)

fits   <- vector("list", nrow(grid))
table4 <- matrix(NA, nrow = 5, ncol = 5,
                 dimnames = list(paste0("K = ", 1:5),
                                 c("scad", "lasso", "adplasso", "mcp", "sica")))


for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  fits[[i]] <- fit_fmrs(dat, nclust = g$K, penalty = g$penalty, seed = g$seed)
  table4[g$K, g$penalty] <- fits[[i]]@BIC
}
print(round(table4, 2))


# Table 5: SCAD estimates with 95% bootstrap confidence intervals --------------

fit_scad <- fits[[which(grid$penalty == "scad" & grid$K == K)]]

fit_refit <- fmrs.mle(y = y, x = design_matrix(dat), delta = delta,
                      nComp = K, disFamily = "lnorm",
                      initCoeff = c(coefficients(fit_scad)),
                      initDispersion = dispersion(fit_scad),
                      initmixProp = mixProp(fit_scad),
                      activeset = rbind(rep(1, K), fit_scad@selectedset))

set.seed(seed_boot)
boot_coefs <- bootstrap_fmrs(dat, nclust = K, fit = fit_refit, B = n_boot)

# Means and standard deviations used by back_transform() to report the
# intercepts and category coefficients on the 0/1 scale
X <- design_matrix(dat)
centers <- attr(X, "scaled:center")
scales  <- attr(X, "scaled:scale")
cat_idx <- grep("^Restaurant\\.category", colnames(X))   # positions of the category indicators

table5 <- bootstrap_table(fit_refit, boot_coefs, digits = 4, transform = back_transform)
print(noquote(table5))

# Time ratios of the selected covariates (Section 5.2)
time_ratio <- exp(back_transform(coefficients(fit_refit)))
time_ratio[fit_refit@activeset == 0] <- NA
time_ratio <- time_ratio[-1, , drop = FALSE]
print(round(time_ratio[rowSums(!is.na(time_ratio)) > 0, , drop = FALSE], 4))


# Table 6: Descriptive characteristics by assigned component -------------------

cluster <- max.col(weights(fit_refit), ties.method = "first")

table6 <- rbind(
  "Number of restaurants"         = sprintf("%d", as.integer(table(cluster))),
  "Assigned proportion (%)"       = sprintf("%.2f", as.numeric(prop.table(table(cluster))) * 100),
  "Closed"                        = sprintf("%d", as.integer(tapply(delta, cluster, sum))),
  "Active"                        = sprintf("%d", as.integer(tapply(1 - delta, cluster, sum))),
  "Observed closure (%)"          = sprintf("%.2f", tapply(delta, cluster, mean) * 100),
  "Mean observed duration (days)" = sprintf("%.2f", tapply(y, cluster, mean))
)
colnames(table6) <- paste("Component", 1:K)
print(noquote(table6))

# Table 7: Component means with Holm-adjusted ANOVA p-values -------------------

table7 <- compare_components(fit_refit, dat)
table7 <- table7[match(names(var_labels), table7$variable), ]
table7$variable <- unname(var_labels[table7$variable])

table7_print <- table7
num <- sapply(table7_print, is.numeric)
table7_print[num] <- lapply(table7_print[num], function(v) sprintf("%.2f", v))
table7_print[c("p_raw", "p_holm")] <- lapply(table7[c("p_raw", "p_holm")],
                                            function(v) sprintf("%.4f", v))
print(table7_print, row.names = FALSE)


# Table 8: Restaurant category composition by assigned component (%) -----------

table8 <- prop.table(table(dat$Restaurant.category, cluster), margin = 2) * 100
colnames(table8) <- paste("Component", 1:K)
print(round(table8, 2))


# Figure 1: Kaplan-Meier curves by assigned component --------------------------

col_cluster <- c("#009E73", "#2066AE", "#D55E00")
km <- survfit(Surv(y, delta) ~ factor(cluster))

par(mfrow = c(1, 1), mar = c(4.5, 4.5, 2.5, 1), oma = c(0, 0, 0, 0))
plot(km, col = col_cluster, lwd = 2, conf.int = FALSE, mark.time = FALSE,
     xlim = c(0, 1650), ylim = c(0, 1), xaxt = "n",
     xlab = "Operating duration", ylab = "Survival probability")
axis(1, at = c(0, 400, 800, 1200, 1600))
legend("bottomleft", paste("Component", 1:K), col = col_cluster, lwd = 2, bty = "n")


# Figure 2: Kaplan-Meier curves by restaurant category within each component ---

col_food <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")

layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(5, 1))
par(mar = c(4, 4, 2.5, 0.8))

for (k in 1:K) {
  plot(NA, xlim = c(0, 1650), ylim = c(0, 1), xaxt = "n",
       xlab = "Operating duration", ylab = "Survival probability",
       main = paste("Component", k))
  axis(1, at = c(0, 400, 800, 1200, 1600))

  for (j in seq_along(categories)) {
    idx <- cluster == k & dat$Restaurant.category == categories[j]
    lines(survfit(Surv(y[idx], delta[idx]) ~ 1), col = col_food[j], lwd = 2,
          conf.int = FALSE, mark.time = FALSE)
  }
}

par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", categories, col = col_food, lwd = 2, ncol = 5, bty = "n", cex = 1.2)
layout(1)


# Session information ----------------------------------------------------------

# writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")

