# Detectable within-genotype Pearson correlation (two-sided alpha = 0.05, power = 0.80),
# Fisher r-to-z approximation (Supplementary File 2).

detectable_r <- function(n, alpha = 0.05, power = 0.80) {
  tanh((qnorm(1 - alpha / 2) + qnorm(power)) / sqrt(n - 3))
}

groups <- data.frame(
  cohort = rep(c("ROSMAP", "MSBB"), each = 3),
  genotype = rep(c("E2E3", "E3E3", "E3E4"), times = 2),
  n = c(11, 93, 70, 10, 62, 50)
)
groups$detectable_r <- round(detectable_r(groups$n), 3)
print(groups)
