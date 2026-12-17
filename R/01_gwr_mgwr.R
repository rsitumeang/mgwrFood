# GWR and MGWR food security Papua 2023

source("R/helpers.R")
source("R/gwr_mgwr_functions.R")

out_tab <- "output/tables"
out_fig <- "output/figures"

d <- read_excel("data/raw/food_security_papua_2023_29regencies.xlsx") |>
  rename(district = KABUPATEN, lon = u, lat = v) |>
  mutate(district = std_name(district)) |>
  as.data.frame()
write.csv(d, "data/food_security_papua_2023.csv",
          row.names = FALSE)

xvars <- c(X1 = "RLS", X2 = "JUMLAH_FASKES", X3 = "JUMLAH_GURU",
           X4 = "AIR_MINUM", X5 = "LISTRIK", X6 = "GINI_RASIO",
           X7 = "SANITASI")
f <- reformulate(unname(xvars), "Y")

# descriptive statistics
say("1. Descriptive statistics")
desc <- describe_vars(d, c("Y", xvars))
print(desc)
save_table(desc, file.path(out_tab, "T01_descriptive_statistics.csv"))
save_plot(point_map(d, "Y", "Food Security Index 2023", label = TRUE),
          file.path(out_fig, "F01_food_security_map.png"), 8, 6.5)

# OLS and classical assumptions
say("2. OLS and assumption tests")
lw <- make_weights(d$lon, d$lat, "knn", k = 4)
ols <- ols_diagnostics(f, d, lw)
print(summary(ols$model)$coefficients)
print(ols$vif)
print(ols$tests, row.names = FALSE)
save_table(data.frame(term = rownames(summary(ols$model)$coefficients),
                      summary(ols$model)$coefficients, check.names = FALSE),
           file.path(out_tab, "T02_ols_coefficients.csv"))
save_table(data.frame(variable = names(ols$vif), vif = ols$vif),
           file.path(out_tab, "T03_vif.csv"))
save_table(ols$tests, file.path(out_tab, "T04_assumption_tests.csv"))

# GWR and MGWR for six kernels
say("3. Kernel comparison (this takes a minute or two)")
spdf <- as_spdf(d)
gwr_res <- gwr_all_kernels(f, spdf)
mgwr_res <- mgwr_all_kernels(f, spdf)
ktab <- rbind(kernel_table(gwr_res, "GWR"), kernel_table(mgwr_res, "MGWR"))
print(ktab, row.names = FALSE)
save_table(ktab, file.path(out_tab, "T05_kernel_comparison.csv"))

best_gwr <- best_by(gwr_res, "aic")
best_mgwr <- best_by(mgwr_res, "aic")
cat("Best GWR kernel :", best_gwr$kernel, "\nBest MGWR kernel:",
    best_mgwr$kernel, "\n")

# bandwidths
bw_tab <- data.frame(
  model = c(paste("MGWR", best_mgwr$kernel), paste("GWR", best_gwr$kernel)),
  rbind(setNames(best_mgwr$bw, c("Intercept", names(xvars))),
        setNames(rep(best_gwr$bw, length(xvars) + 1),
                 c("Intercept", names(xvars)))), check.names = FALSE)
print(bw_tab, row.names = FALSE)
save_table(bw_tab, file.path(out_tab, "T06_bandwidths.csv"))

# model comparison
say("5. OLS vs GWR vs MGWR")
cmp <- rbind(ols$fit[, c("model", "r2", "aicc", "aic")],
             data.frame(model = "GWR", r2 = best_gwr$r2, aicc = best_gwr$aicc,
                        aic = best_gwr$aic),
             data.frame(model = "MGWR", r2 = best_mgwr$r2,
                        aicc = best_mgwr$aicc, aic = best_mgwr$aic))
print(cmp, row.names = FALSE)
save_table(cmp, file.path(out_tab, "T07_model_comparison.csv"))
save_plot(fit_scatter(d$Y, list(OLS = fitted(ols$model),
                                GWR = best_gwr$fit$SDF$yhat,
                                MGWR = best_mgwr$fit$SDF$yhat),
                      "Observed vs fitted Food Security Index"),
          file.path(out_fig, "F02_observed_vs_fitted.png"), 10, 4)

# local significance and groups
say("6. Significant factors per regency")
# t table used in the manuscript
t_crit <- qt(0.975, df = 25)
loc_gwr <- local_results(best_gwr$fit, d$district, xvars, t_crit)
loc_mgwr <- local_results(best_mgwr$fit, d$district, xvars, t_crit)
cat("Critical t:", round(t_crit, 4), "\n")
cat("GWR groups :", n_distinct(loc_gwr$groups$significant), "\n")
cat("MGWR groups:", n_distinct(loc_mgwr$groups$significant), "\n")
cat("Number of regencies where each factor is significant (MGWR):\n")
print(loc_mgwr$n_sig)

groups <- loc_mgwr$groups |> rename(district = id) |>
  group_by(significant) |>
  summarise(regencies = paste(sort(district), collapse = ", "),
            n = n(), .groups = "drop") |> arrange(desc(n))
print(groups, n = Inf)
save_table(loc_gwr$beta, file.path(out_tab, "T08_gwr_local_coefficients.csv"))
save_table(loc_gwr$tval, file.path(out_tab, "T09_gwr_local_t_values.csv"))
save_table(loc_mgwr$beta, file.path(out_tab, "T10_mgwr_local_coefficients.csv"))
save_table(loc_mgwr$tval, file.path(out_tab, "T11_mgwr_local_t_values.csv"))
save_table(groups, file.path(out_tab, "T12_mgwr_significance_groups.csv"))

cmap <- loc_mgwr$beta |> rename(district = id) |>
  left_join(d[, c("district", "lon", "lat")], by = "district") |>
  pivot_longer(all_of(unname(xvars)), names_to = "variable",
               values_to = "beta") |>
  group_by(variable) |> mutate(beta_std = as.numeric(scale(beta))) |>
  ungroup()
p <- ggplot(cmap, aes(lon, lat, colour = beta_std)) + geom_point(size = 3) +
  scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") +
  facet_wrap(~variable, ncol = 4) + coord_quickmap() +
  labs(title = paste("MGWR local coefficients -", best_mgwr$kernel),
       subtitle = "Standardised within each variable for comparison",
       colour = "z(beta)", x = NULL, y = NULL) + theme_paper()
save_plot(p, file.path(out_fig, "F03_mgwr_local_coefficients.png"), 11, 6.5)

gmap <- loc_mgwr$groups |> rename(district = id) |>
  left_join(d[, c("district", "lon", "lat")], by = "district")
p <- point_map(gmap, "significant", "MGWR: significant factors per regency",
               label = TRUE, discrete = TRUE) +
  guides(colour = guide_legend(ncol = 2))
save_plot(p, file.path(out_fig, "F04_mgwr_significance_groups.png"), 10, 7.5)

cat("\nDone. Tables in", out_tab, "| figures in", out_fig, "\n")
