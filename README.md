# Food security in Papua Province with GWR and MGWR

**Author:** Radian Januari Situmeang, Department of Statistics, Universitas Cenderawasih, Jayapura, Indonesia · [Google Scholar](https://scholar.google.com/citations?hl=en&user=RFzm3UQAAAAJ)

**Manuscript.** Arsani, J. R., Akasian, D. J. N., Buleuw, Z. R., &
Situmeang, R. J. *Analisis faktor ketahanan pangan di Papua melalui
pendekatan Geographically Weighted Regression dan Multiscale Geographically
Weighted Regression* (PKM-AI student research, supervised by R. J. Situmeang).

## Question

Which factors drive the Food Security Index in each regency of Papua, and
does every factor work at the same spatial scale? GWR uses one bandwidth for
all variables. MGWR lets each variable have its own bandwidth: a large
bandwidth means a near-global effect, a small one a local effect.

## Data

29 regencies/cities of Papua Province, 2023 (`data/food_security_papua_2023.csv`).

| | Variable |
|---|---|
| Y | Food Security Index (IKP, National Food Agency) |
| X1 | Mean years of schooling (RLS) |
| X2 | Number of health facilities |
| X3 | Number of junior-high teachers |
| X4 | Access to safe drinking water (%) |
| X5 | Households without PLN electricity (%) |
| X6 | Gini ratio |
| X7 | Access to adequate sanitation (%) |

All data are real (BPS, Badan Pangan Nasional, Ministry of Education).

## Pipeline (`R/01_gwr_mgwr.R`, functions in `R/gwr_mgwr_functions.R`)

1. Descriptive statistics with coefficient of variation.
2. OLS; VIF, Shapiro–Wilk, Breusch–Pagan, Moran's I of residuals.
3. GWR and MGWR (`GWmodel`) with six kernels: fixed/adaptive × Gaussian,
   bisquare, tricube. GWR bandwidth by CV; MGWR by back-fitting.
4. Best kernel by lowest AIC (the manuscript's rule).
5. OLS vs GWR vs MGWR: R², AIC, AICc, observed-vs-fitted plots.
6. Local t-tests and groups of regencies with the same significant factors.

## Results: manuscript vs re-run

| | Manuscript | Re-run |
|---|---|---|
| OLS | R² 78.33 %, AIC 237.225 | **R² 78.33 %, AIC 237.225** |
| GWR fixed Gaussian / tricube / bisquare | AIC 219.880 / 218.568 / 217.128 | **219.880 / 218.567 / 217.128** |
| MGWR fixed tricube (best) | R² 88.84 %, AIC 212.530 | R² 88.77 %, AIC 212.671 |
| MGWR bandwidths X1, X2, others | 2.654, 6.492, 8.96 | **2.654, 6.492, 8.96** |
| Regencies where factor is significant (MGWR) | Gini 25, RLS 24, water 22, sanitation 19 | Gini 25, RLS 24, water 22, sanitation 18 |
| Number of MGWR groups | 17 | 18 |

Two points differ. (a) With GWR, the adaptive bisquare kernel gives AIC
216.51 here (manuscript 219.50), so it becomes the lowest-AIC GWR; the
manuscript's choice, fixed bisquare, is reproduced exactly. (b) GWmodel
centres the predictors in MGWR by default; this is what reproduces the
published bandwidths.

The critical t value is 2.0595 (`qt(0.975, 25)`), the value in the
manuscript's worksheet.

## How to run

Open the `.Rproj` file in RStudio (so the working directory is the repository
root), or use a terminal in the repository root:

```bash
Rscript R/install_packages.R   # once
Rscript run_all.R              # full analysis
```

Tables are written to `output/tables/` and figures to `output/figures/`.
They are already included, so the results can be read without running
anything. Random steps use fixed seeds, so every run gives the same numbers.
Tested with R 4.3.3; package versions are in `sessionInfo.txt`.

## Repository structure

```
R/
  01_gwr_mgwr.R          full analysis
  gwr_mgwr_functions.R   OLS, GWR and MGWR functions
  helpers.R              shared functions
data/
  raw/                   original spreadsheet
  food_security_papua_2023.csv
output/tables, output/figures
```

## Related repositories

* *gwpr-poverty-papua*: GWPR of poverty in Papua Province, 2017–2022
* *mgwr-poverty-indonesia*: GWR and MGWR of poverty in Indonesia's 38 provinces, 2024
* *imputation-spatial-panel-food-security-papua*: Imputation (MICE, KNN, MissForest) and spatial panel models of food security, Papua Island 2020–2024
* *spatial-regression-knn-food-security-papua*: SAR, SEM, SDM, SDEM, SAC and SLX with KNN weights, Papua Island 2023

## License

Code: MIT (see `LICENSE`). Data: public statistics from BPS (Statistics
Indonesia) and Badan Pangan Nasional; please cite the original sources.
