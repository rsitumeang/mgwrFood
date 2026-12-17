# install required packages

pkgs <- c("readxl", "dplyr", "tidyr", "ggplot2", "scales", "sf", "sp", "spdep", "GWmodel", "lmtest", "car")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
