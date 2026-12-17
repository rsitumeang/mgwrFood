# OLS, GWR and MGWR functions (projects 02 and 03)

suppressPackageStartupMessages({
  library(GWmodel); library(sp); library(lmtest); library(car)
})

quiet <- function(expr) {
  con <- file(nullfile(), open = "w")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) })
  suppressWarnings(eval.parent(substitute(expr)))
}

KERNELS <- expand.grid(kernel = c("gaussian", "bisquare", "tricube"),
                       adaptive = c(FALSE, TRUE), stringsAsFactors = FALSE)
KERNELS$label <- paste(ifelse(KERNELS$adaptive, "Adaptive", "Fixed"),
                       tools::toTitleCase(KERNELS$kernel))

as_spdf <- function(df, lon = "lon", lat = "lat") {
  SpatialPointsDataFrame(coords = as.matrix(df[, c(lon, lat)]), data = df)
}

describe_vars <- function(df, vars) {
  vars <- unname(vars)
  df |>
    pivot_longer(all_of(vars), names_to = "variable") |>
    group_by(variable) |>
    summarise(min = min(value), max = max(value), mean = mean(value),
              sd = sd(value), cv_pct = 100 * sd(value) / mean(value),
              .groups = "drop") |>
    mutate(variable = factor(variable, vars)) |> arrange(variable)
}

ols_diagnostics <- function(formula, df, listw) {
  m <- lm(formula, data = df)
  sw <- shapiro.test(residuals(m))
  bp <- bptest(m)
  mi <- lm.morantest(m, listw, zero.policy = TRUE)
  list(
    model = m,
    vif = vif(m),
    tests = data.frame(
      test = c("Shapiro-Wilk (normality)", "Breusch-Pagan (heterogeneity)",
               "Moran's I on OLS residuals"),
      statistic = c(sw$statistic, bp$statistic, mi$estimate[1]),
      p_value = c(sw$p.value, bp$p.value, mi$p.value)),
    fit = data.frame(model = "OLS", r2 = summary(m)$r.squared,
                     aicc = AIC(m) + 2 * (length(coef(m)) + 1) *
                       (length(coef(m)) + 2) / (nobs(m) - length(coef(m)) - 2),
                     aic = AIC(m)))
}

gwr_all_kernels <- function(formula, spdf) {
  lapply(seq_len(nrow(KERNELS)), function(i) {
    k <- KERNELS[i, ]
    quiet(bw <- bw.gwr(formula, data = spdf, approach = "CV",
                       kernel = k$kernel, adaptive = k$adaptive,
                       longlat = FALSE))
    fit <- gwr.basic(formula, data = spdf, bw = bw, kernel = k$kernel,
                     adaptive = k$adaptive, longlat = FALSE)
    list(kernel = k$label, bw = bw, fit = fit,
         r2 = fit$GW.diagnostic$gw.R2, aicc = fit$GW.diagnostic$AICc,
         aic = fit$GW.diagnostic$AIC)
  })
}

mgwr_all_kernels <- function(formula, spdf, max_iter = 200) {
  n_x <- length(all.vars(formula)) - 1
  lapply(seq_len(nrow(KERNELS)), function(i) {
    k <- KERNELS[i, ]
    quiet(fit <- gwr.multiscale(formula, data = spdf, kernel = k$kernel,
                                adaptive = k$adaptive, criterion = "dCVR",
                                max.iterations = max_iter, longlat = FALSE,
                                verbose = FALSE, hatmatrix = TRUE,
                                predictor.centered = rep(TRUE, n_x)))
    list(kernel = k$label, bw = fit$GW.arguments$bws, fit = fit,
         r2 = fit$GW.diagnostic$R2.val, aicc = fit$GW.diagnostic$AICc,
         aic = fit$GW.diagnostic$AIC)
  })
}

best_by <- function(res, criterion = "aic") {
  res[[which.min(sapply(res, `[[`, criterion))]]
}

kernel_table <- function(res, model) {
  data.frame(model = model,
             kernel = sapply(res, `[[`, "kernel"),
             r2 = sapply(res, `[[`, "r2"),
             aicc = sapply(res, `[[`, "aicc"),
             aic = sapply(res, `[[`, "aic"),
             bandwidth = sapply(res, function(r)
               paste(round(r$bw, 3), collapse = " / ")))
}

local_results <- function(fit, ids, xvars, t_crit) {
  sdf <- as.data.frame(fit$SDF)
  beta <- sdf[, c("Intercept", xvars)]
  tv <- sdf[, paste0(c("Intercept", xvars), "_TV")]
  sig <- abs(as.matrix(tv[, paste0(xvars, "_TV")])) > t_crit
  sig[is.na(sig)] <- FALSE
  sig_set <- apply(sig, 1, function(s)
    if (any(s)) paste(names(xvars)[s], collapse = ", ") else "none")
  list(beta = data.frame(id = ids, beta),
       tval = data.frame(id = ids, tv),
       groups = data.frame(id = ids, significant = sig_set),
       n_sig = colSums(sig))
}

fit_scatter <- function(y, fitted_list, title) {
  df <- bind_rows(lapply(names(fitted_list), function(m)
    data.frame(model = m, observed = y, fitted = fitted_list[[m]])))
  df$model <- factor(df$model, names(fitted_list))
  ggplot(df, aes(observed, fitted)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(alpha = .7) + facet_wrap(~model) +
    labs(title = title, x = "Observed", y = "Fitted") + theme_paper()
}
