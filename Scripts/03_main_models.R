# ============================================================================
# 03_main_models.R
# Cohort-specific linear mixed models (v3.2.0)
#
# Fixes and additions relative to v3.1.0
#   * BLUPs are expressed on the across-year scale: the marginal mean
#     (intercept + mean of the year effects, i.e. mean(fixef["(Intercept)"] +
#     c(0, fixef[-1]))) is added to each genotype effect. v3.1.0 added only
#     the intercept, which is the reference-year mean. In the installed
#     emmeans (2.0.4) with lme4 2.0.6 the reference grid does not expose the
#     random genotype factor, so the marginal mean is computed from the
#     fixed effects directly and checked against the grand mean of the data.
#   * Each BLUP carries a conditional standard error and a 95% prediction
#     interval from ranef(condVar = TRUE).
#   * Variance components are accompanied by the ratio V_GY / V_G and by
#     likelihood-ratio tests for every random term.
#   * Trait correlations are given for BLUPs and for entry means, each with
#     a 95% confidence interval.
#
# Usage
#   Rscript 03_main_models.R --data <zenodo_dir> --results <results_dir> --log <file>
# ============================================================================

suppressPackageStartupMessages({
  library(lme4); library(lmerTest)
})

# ---- arguments -------------------------------------------------------------
a <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- which(a == flag)
  if (length(i) && length(a) > i) return(a[i + 1])
  default
}
data_dir <- get_arg("--data", "data")
res_dir  <- get_arg("--results", "results")
log_file <- get_arg("--log")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
if (!is.null(log_file)) {
  dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
  con <- file(log_file, open = "wt", encoding = "UTF-8")
  sink(con, split = TRUE); sink(con, type = "message")
}
cat("R:", R.version.string, " lme4:", as.character(packageVersion("lme4")),
    " lmerTest:", as.character(packageVersion("lmerTest")), "\n")

d <- read.csv(file.path(data_dir, "03_clean_plot_year_wide.csv"), stringsAsFactors = FALSE)
d$year_f   <- factor(d$calendar_year)
d$plot     <- factor(d$plot)
d$genotype <- factor(d$genotype_ID)
TRAITS  <- c("SummerPH", "FW", "DW")
COHORTS <- c("2001-established", "2002-established")

cat("Plot x year rows:", nrow(d), " genotypes:", nlevels(droplevels(d$genotype)), "\n")
print(table(cohort = d$cohort, calendar_year = d$calendar_year))

fit_model <- function(dd, trait, REML = TRUE, terms = c("genotype", "genotype:year_f", "plot")) {
  re <- character(0)
  if ("genotype" %in% terms)        re <- c(re, "(1|genotype)")
  if ("genotype:year_f" %in% terms) re <- c(re, "(1|genotype:year_f)")
  if ("plot" %in% terms)            re <- c(re, "(1|plot)")
  rhs <- paste(re, collapse = " + ")
  f <- as.formula(paste0(trait, " ~ year_f + ", rhs))
  lme4::lmer(f, data = dd, REML = REML, control = lmerControl(calc.derivs = FALSE))
}

vc_of <- function(m) {
  vc <- as.data.frame(VarCorr(m))
  get <- function(g) { v <- vc$vcov[vc$grp == g]; if (length(v)) v[1] else NA_real_ }
  c(V_G = get("genotype"), V_GY = get("genotype:year_f"), V_plot = get("plot"), V_e = sigma(m)^2)
}

# ============================================================================
# 1. Variance components, G x Y ratio, likelihood-ratio tests
# ============================================================================
var_rows <- list()
for (coh in COHORTS) {
  for (trait in TRAITS) {
    dd <- d[d$cohort == coh & !is.na(d[[trait]]), ]
    dd$genotype <- droplevels(dd$genotype); dd$year_f <- droplevels(dd$year_f)
    m <- fit_model(dd, trait)
    v <- vc_of(m)
    v[is.na(v)] <- 0
    # likelihood-ratio tests (ML fits; boundary cases make them conservative)
    lrt <- function(drop) {
      red <- fit_model(dd, trait, REML = FALSE, terms = setdiff(c("genotype", "genotype:year_f", "plot"), drop))
      full <- fit_model(dd, trait, REML = FALSE)
      s <- anova(full, red, refit = FALSE)
      data.frame(chisq = s$Chisq[2], df = s$Df[2], p = s$`Pr(>Chisq)`[2])
    }
    l_gy <- lrt("genotype:year_f"); l_g <- lrt("genotype"); l_p <- lrt("plot")
    var_rows[[paste(coh, trait)]] <- data.frame(
      cohort = coh, trait = trait, n_obs = nrow(dd), n_genotypes = nlevels(dd$genotype),
      n_years = nlevels(dd$year_f),
      V_G = v["V_G"], V_GY = v["V_GY"], V_plot = v["V_plot"], V_e = v["V_e"],
      singular = isSingular(m),
      V_GY_over_V_G_pct = if (v["V_G"] > 0) 100 * v["V_GY"] / v["V_G"] else NA_real_,
      LRT_GY_chisq = l_gy$chisq, LRT_GY_df = l_gy$df, LRT_GY_p = l_gy$p,
      LRT_G_chisq = l_g$chisq, LRT_G_df = l_g$df, LRT_G_p = l_g$p,
      LRT_plot_chisq = l_p$chisq, LRT_plot_df = l_p$df, LRT_plot_p = l_p$p,
      stringsAsFactors = FALSE)
  }
}
var_tab <- do.call(rbind, var_rows); rownames(var_tab) <- NULL
write.csv(var_tab, file.path(res_dir, "variance_components_by_cohort.csv"), row.names = FALSE)
cat("\n=== Variance components and likelihood-ratio tests ===\n")
print(var_tab, digits = 4)

# ============================================================================
# 2. BLUPs on the across-year scale, with conditional SE and 95% PI
# ============================================================================
blup_rows <- list(); scale_rows <- list()
for (coh in COHORTS) {
  for (trait in TRAITS) {
    dd <- d[d$cohort == coh & !is.na(d[[trait]]), ]
    dd$genotype <- droplevels(dd$genotype); dd$year_f <- droplevels(dd$year_f)
    m <- fit_model(dd, trait)
    fe <- fixef(m)
    # mean over ALL years; the reference year contributes its effect of 0
    marginal_mean <- unname(fe["(Intercept)"] + mean(c(0, fe[-1])))
    ref_year_mean  <- unname(fe["(Intercept)"])                   # v3.1.0 scale (reference year)
    u   <- lme4::ranef(m, condVar = TRUE)$genotype           # data frame; postVar holds the conditional variances
    pv  <- attr(u, "postVar")                                # array 1 x 1 x n_genotypes
    rr  <- data.frame(var = rownames(u), condval = u[[1]], condsd = sqrt(as.vector(pv)),
                      stringsAsFactors = FALSE)
    blup_rows[[paste(coh, trait)]] <- data.frame(
      cohort = coh, trait = trait, genotype = as.character(rr$var),
      BLUP = marginal_mean + rr$condval,
      SE = rr$condsd,
      PI_low  = marginal_mean + rr$condval - 1.96 * rr$condsd,
      PI_high = marginal_mean + rr$condval + 1.96 * rr$condsd,
      stringsAsFactors = FALSE)
    scale_rows[[paste(coh, trait)]] <- data.frame(
      cohort = coh, trait = trait,
      marginal_mean_fixef = marginal_mean,
      grand_mean_data = mean(dd[[trait]]),
      mean_BLUP = mean(marginal_mean + rr$condval),
      v310_reference_year_mean = ref_year_mean,
      reference_year = levels(dd$year_f)[1],
      stringsAsFactors = FALSE)
  }
}
blup_tab <- do.call(rbind, blup_rows); rownames(blup_tab) <- NULL
blup_tab$rank <- ave(-blup_tab$BLUP, paste(blup_tab$cohort, blup_tab$trait), FUN = function(x) rank(x, ties.method = "min"))
write.csv(blup_tab, file.path(res_dir, "BLUP_final_by_cohort.csv"), row.names = FALSE)

scale_tab <- do.call(rbind, scale_rows); rownames(scale_tab) <- NULL
write.csv(scale_tab, file.path(res_dir, "BLUP_scale_check.csv"), row.names = FALSE)
cat("\n=== BLUP scale check ===\n")
print(scale_tab, digits = 4)

cat("\n=== Top five per cohort x trait (across-year BLUP scale) ===\n")
for (coh in COHORTS) for (trait in TRAITS) {
  s <- blup_tab[blup_tab$cohort == coh & blup_tab$trait == trait, ]
  s <- s[order(-s$BLUP), ][1:5, ]
  cat(sprintf("  %s %-9s: %s\n", coh, trait,
              paste(sprintf("%s (%.2f +/- %.2f)", s$genotype, s$BLUP, s$SE), collapse = ", ")))
}

# ============================================================================
# 3. Profile confidence interval for the 2002 FW genetic SD (boundary case)
# ============================================================================
cat("\n=== 2002 FW boundary model: profile CI ===\n")
dd <- d[d$cohort == "2002-established" & !is.na(d$FW), ]
dd$genotype <- droplevels(dd$genotype); dd$year_f <- droplevels(dd$year_f)
m_fw <- fit_model(dd, "FW")
ci <- tryCatch({
  cc <- as.data.frame(confint(m_fw, method = "profile", quiet = TRUE))
  data.frame(parameter = rownames(cc), lower = cc[[1]], upper = cc[[2]], stringsAsFactors = FALSE)
}, error = function(e) { cat("profile CI failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(ci)) {
  write.csv(ci, file.path(res_dir, "2002_FW_variance_boundary.csv"), row.names = FALSE)
  print(ci, digits = 4)
}

# ============================================================================
# 4. Trait correlations: BLUPs and entry means, each with 95% CI
# ============================================================================
z <- qnorm(0.975)
with_ci <- function(x, y) {
  ct <- cor.test(x, y)
  n <- length(x); rz <- unname(atanh(ct$estimate)); se <- 1 / sqrt(n - 3)
  c(r = unname(ct$estimate), p = unname(ct$p.value),
    low = unname(tanh(rz - z * se)), high = unname(tanh(rz + z * se)))
}
mean_na <- function(x) { v <- mean(x, na.rm = TRUE); if (is.finite(v)) v else NA_real_ }
em_tab <- aggregate(d[TRAITS], by = list(cohort = d$cohort, genotype = d$genotype_ID), FUN = mean_na)
pairs <- list(c("SummerPH", "FW"), c("SummerPH", "DW"), c("FW", "DW"))
cor_rows <- list()
for (coh in COHORTS) for (pr in pairs) {
  b <- blup_tab[blup_tab$cohort == coh, ]
  x  <- b[b$trait == pr[1], ]; y <- b[b$trait == pr[2], ]
  mg <- merge(x, y, by = "genotype", suffixes = c("_1", "_2"))
  e  <- em_tab[em_tab$cohort == coh, ]
  cb <- with_ci(mg$BLUP_1, mg$BLUP_2); ce <- with_ci(e[[pr[1]]], e[[pr[2]]])
  vg <- var_tab$V_G[var_tab$cohort == coh & var_tab$trait == pr[1]]
  vy <- var_tab$V_G[var_tab$cohort == coh & var_tab$trait == pr[2]]
  cor_rows[[paste(coh, pr[1], pr[2])]] <- data.frame(
    cohort = coh, trait1 = pr[1], trait2 = pr[2], n = nrow(mg),
    r_blup = cb["r"], p_blup = cb["p"], r_blup_CI_low = cb["low"], r_blup_CI_high = cb["high"],
    r_entry_mean = ce["r"], p_entry_mean = ce["p"], r_entry_mean_CI_low = ce["low"], r_entry_mean_CI_high = ce["high"],
    V_G_trait1 = vg, V_G_trait2 = vy,
    note = ifelse(min(vg, vy) < 1e-3, "genetic variance at the boundary for at least one trait; BLUP correlation reflects residual shrinkage, not genetic differentiation", ""),
    stringsAsFactors = FALSE)
}
cor_tab <- do.call(rbind, cor_rows); rownames(cor_tab) <- NULL
write.csv(cor_tab, file.path(res_dir, "BLUP_correlation_by_cohort.csv"), row.names = FALSE)
cat("\n=== Trait correlations (BLUP and entry mean) ===\n")
print(cor_tab, digits = 4)

# ============================================================================
# 5. Genotype x year means and same-stand-age summaries (figure input)
# ============================================================================
gxy <- aggregate(d[TRAITS], by = list(cohort = d$cohort, genotype = d$genotype_ID, calendar_year = d$calendar_year),
                 FUN = mean_na)
write.csv(gxy, file.path(res_dir, "genotype_year_entry_means.csv"), row.names = FALSE)

# mean over genotypes at a given stand age; SE across genotype means
gmean <- aggregate(d[TRAITS], by = list(cohort = d$cohort, stand_age = d$stand_age, genotype = d$genotype_ID),
                   FUN = mean_na)
ssa_rows <- list()
for (i in seq_len(nrow(gmean))) for (trait in TRAITS) {
  v <- gmean[[trait]][i]; if (!is.finite(v) || is.na(v)) next
  s <- gmean[gmean$cohort == gmean$cohort[i] & gmean$stand_age == gmean$stand_age[i], trait]
  s <- s[is.finite(s)]
  if (length(s) < 3) next
  se <- sd(s) / sqrt(length(s))
  ssa_rows[[length(ssa_rows) + 1]] <- data.frame(
    cohort = gmean$cohort[i], stand_age = gmean$stand_age[i],
    calendar_year = gmean$stand_age[i] + as.integer(substr(gmean$cohort[i], 1, 4)),
    trait = trait, mean = mean(s), SE = se, SD = sd(s), n_genotypes = length(s), stringsAsFactors = FALSE)
}
ssa <- unique(do.call(rbind, ssa_rows)); rownames(ssa) <- NULL
write.csv(ssa, file.path(res_dir, "same_stand_age_summary.csv"), row.names = FALSE)
cat("\n=== Same-stand-age means (+/- SE across genotypes) ===\n")
print(ssa, digits = 3)

cat("\nAll outputs written to:", res_dir, "\n")
if (!is.null(log_file)) { sink(type = "message"); sink(); close(con) }
