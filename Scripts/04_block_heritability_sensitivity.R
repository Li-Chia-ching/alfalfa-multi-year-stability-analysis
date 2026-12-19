# ============================================================================
# 04_block_heritability_sensitivity.R
# Sensitivity analyses for the cohort-specific models (v3.2.0)
#
#   A. Block (replicate) sensitivity. The field trial is an RCBD with three
#      replicates. The primary model carries a persistent plot effect but no
#      explicit block term. This script refits the model with (1|replicate)
#      and with (1|replicate) + (1|replicate:year_f) and compares variance
#      components and genotype rankings.
#   B. Broad-sense heritability on a genotype-mean basis by four routes:
#        H2_classic    VG / (VG + VGY/y + Ve/(y r))              (v3.1.0 formula)
#        H2_with_Vplot VG / (VG + VGY/y + Vplot/r + Ve/(y r))    (plot term included)
#        H2_Cullis     1 - mean PEV of BLUP differences / (2 VG)
#        H2_AR1        classic formula under an AR(1) residual model (nlme)
#   C. AIC comparison of residual structures (identity, compound symmetry,
#      AR(1)) for the response to the reviewer.
#
# Usage
#   Rscript 04_block_heritability_sensitivity.R --data <dir> --results <dir> --log <file>
# ============================================================================

suppressPackageStartupMessages({ library(lme4); library(nlme) })

a <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) { i <- which(a == flag); if (length(i) && length(a) > i) a[i + 1] else default }
data_dir <- get_arg("--data", "data"); res_dir <- get_arg("--results", "results"); log_file <- get_arg("--log")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
if (!is.null(log_file)) {
  dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
  con <- file(log_file, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE); sink(con, type = "message")
}
options(warn = -1)   # singular-fit messages are reported through isSingular()

d <- read.csv(file.path(data_dir, "03_clean_plot_year_wide.csv"), stringsAsFactors = FALSE)
d$year_f <- factor(d$calendar_year); d$plot <- factor(d$plot); d$genotype <- factor(d$genotype_ID)
d$replicate <- factor(d$replicate)
TRAITS <- c("SummerPH", "FW", "DW"); COHORTS <- c("2001-established", "2002-established")

# ---- design check: each plot must belong to exactly one replicate -------------
nest <- tapply(d$replicate, d$plot, function(x) length(unique(x)))
stopifnot(all(nest == 1))
cat("Design check: every plot maps to one replicate (", length(nest), "plots ); replicates per cohort:\n", sep = "")
print(table(cohort = d$cohort, replicate = d$replicate))

vc_of <- function(m) {
  vc <- as.data.frame(VarCorr(m)); g <- function(n) { v <- vc$vcov[vc$grp == n]; if (length(v)) v[1] else NA_real_ }
  c(V_G = g("genotype"), V_GY = g("genotype:year_f"), V_plot = g("plot"), V_replicate = g("replicate"),
    V_replicate_year = g("replicate:year_f"), V_e = sigma(m)^2)
}
h2_classic <- function(v, ny, r) v["V_G"] / (v["V_G"] + v["V_GY"] / ny + v["V_e"] / (ny * r))
h2_vplot  <- function(v, ny, r) v["V_G"] / (v["V_G"] + v["V_GY"] / ny + v["V_plot"] / r + v["V_e"] / (ny * r))
harm_r <- function(dd) { n <- table(dd$genotype, dd$year_f); 1 / mean(1 / as.vector(n)) }

fit <- function(f, dd) lmer(f, data = dd, REML = TRUE, control = lmerControl(calc.derivs = FALSE))

# ============================================================================
# A. Block sensitivity
# ============================================================================
F_PRIMARY <- "trait ~ year_f + (1|genotype) + (1|genotype:year_f) + (1|plot)"
F_BLOCK   <- "trait ~ year_f + (1|replicate) + (1|genotype) + (1|genotype:year_f) + (1|plot)"
F_BLOCK_Y <- "trait ~ year_f + (1|replicate) + (1|replicate:year_f) + (1|genotype) + (1|genotype:year_f) + (1|plot)"
blk_rows <- list()
for (coh in COHORTS) for (trait in TRAITS) {
  dd <- droplevels(d[d$cohort == coh & !is.na(d[[trait]]), ])
  ny <- nlevels(dd$year_f); r <- harm_r(dd)
  fits <- list(primary = F_PRIMARY, with_replicate = F_BLOCK, with_replicate_and_replicate_year = F_BLOCK_Y)
  ref_blup <- NULL
  for (nm in names(fits)) {
    m <- fit(as.formula(sub("^trait", trait, fits[[nm]])), dd)
    v <- vc_of(m); v[is.na(v)] <- 0
    g <- lme4::ranef(m)$genotype
    u <- setNames(g[[1]], rownames(g))
    if (is.null(ref_blup)) ref_blup <- u[names(u)]
    rho <- cor(u[names(ref_blup)], ref_blup, method = "spearman")
    # evidence for V_G > 0 in this model: LRT (ML fits) and profile 95% CI of the genetic SD
    red <- fit(as.formula(sub("^trait", trait, sub("\\(1\\|genotype\\) \\+ ", "", fits[[nm]]))), dd)
    m_ml <- update(m, REML = FALSE); red_ml <- update(red, REML = FALSE)
    s <- anova(m_ml, red_ml, refit = FALSE)
    th <- getME(m, "theta"); k <- which.min(abs(th^2 - v["V_G"]))
    ci <- tryCatch(confint(m, parm = paste0(".sig0", k), method = "profile", quiet = TRUE),
                   error = function(e) NULL)
    blk_rows[[paste(coh, trait, nm)]] <- data.frame(
      cohort = coh, trait = trait, model = nm, n_obs = nrow(dd), ny = ny, r_harmonic = r,
      V_G = v["V_G"], V_GY = v["V_GY"], V_plot = v["V_plot"],
      V_replicate = v["V_replicate"], V_replicate_year = v["V_replicate_year"], V_e = v["V_e"],
      H2_classic = h2_classic(v, ny, r), H2_with_Vplot = h2_vplot(v, ny, r),
      singular = isSingular(m), AIC = AIC(m), BIC = BIC(m),
      LRT_G_chisq = s$Chisq[2], LRT_G_p = s$`Pr(>Chisq)`[2],
      SD_G_profile_low = if (is.null(ci)) NA_real_ else ci[1], SD_G_profile_high = if (is.null(ci)) NA_real_ else ci[2],
      spearman_rank_vs_primary = unname(rho),
      max_abs_BLUP_change_vs_primary = max(abs(as.numeric(u[names(ref_blup)]) - as.numeric(ref_blup))),
      stringsAsFactors = FALSE)
  }
}
blk <- do.call(rbind, blk_rows); rownames(blk) <- NULL
base <- blk[blk$model == "primary", c("cohort", "trait", "AIC", "BIC", "V_G", "H2_classic")]
names(base) <- c("cohort", "trait", "AIC_primary", "BIC_primary", "V_G_primary", "H2_classic_primary")
blk <- merge(blk, base, by = c("cohort", "trait"), sort = FALSE)
blk$delta_AIC_vs_primary <- blk$AIC - blk$AIC_primary
blk$delta_BIC_vs_primary <- blk$BIC - blk$BIC_primary
blk$V_G_pct_change_vs_primary <- ifelse(blk$V_G_primary > 1e-6, 100 * (blk$V_G - blk$V_G_primary) / blk$V_G_primary, NA_real_)
blk <- blk[order(blk$cohort, blk$trait, match(blk$model, c("primary", "with_replicate", "with_replicate_and_replicate_year"))), ]
write.csv(blk, file.path(res_dir, "block_sensitivity_comparison.csv"), row.names = FALSE)
cat("\n=== A. Block sensitivity (variance components and H2 by model) ===\n")
print(blk[, c("cohort", "trait", "model", "V_G", "V_plot", "V_replicate", "V_replicate_year", "V_e",
              "H2_classic", "delta_AIC_vs_primary", "delta_BIC_vs_primary", "LRT_G_p",
              "SD_G_profile_low", "SD_G_profile_high", "spearman_rank_vs_primary")], digits = 3)

# ============================================================================
# B. Heritability by four routes
# ============================================================================
# Full conditional covariance of the genotype BLUPs. ranef() returns only the
# diagonal; the full matrix is recovered from the penalised-least-squares
# Cholesky factor L and the relative covariance factor Lambda:
#   Var(b | y) = sigma^2 * (Lambda L^-1)(Lambda L^-1)'
blup_pev <- function(m, account_fixed = TRUE) {
  # Prediction-error variance (PEV) of the genotype BLUPs from the mixed-model
  # equations. With D_g = V_G I, Z_g the genotype indicator columns and
  #   P = V^-1 - V^-1 X (X'V^-1X)^-1 X'V^-1   (marginal precision of the data)
  #   Var(u_hat) = D_g Z_g' P Z_g D_g   and   PEV = D_g - Var(u_hat).
  # (Henderson's result: Cov(u - u_hat, u_hat) = 0.)
  # account_fixed = FALSE uses P = V^-1, i.e. treats the fixed effects as known;
  # that variant coincides with the "postVar" of ranef(condVar = TRUE) and is
  # used only as the implementation check.
  vc <- as.data.frame(VarCorr(m))
  sizes <- vapply(m@flist, function(f) nlevels(f), integer(1))
  k <- which(names(m@flist) == "genotype"); if (length(k) != 1) stop("genotype term not found in flist")
  Z <- as.matrix(getME(m, "Z"))
  off <- c(0, cumsum(sizes)); D <- numeric(ncol(Z))
  for (j in seq_along(sizes)) {
    vj <- vc$vcov[vc$grp == names(m@flist)[j]][1]
    D[off[j] + seq_len(sizes[j])] <- ifelse(is.na(vj), 0, vj)
  }
  V <- tcrossprod(sweep(Z, 2, sqrt(D), "*")) + diag(sigma(m)^2, nrow(Z))
  P <- solve(V)
  if (account_fixed) {
    X <- getME(m, "X")
    P <- P - P %*% X %*% solve(crossprod(X, P %*% X), crossprod(X, P))
  }
  idx <- off[k] + seq_len(sizes[k]); Zg <- Z[, idx, drop = FALSE]
  Vg <- vc$vcov[vc$grp == "genotype"][1]
  list(pev = Vg * diag(length(idx)) - Vg^2 * crossprod(Zg, P %*% Zg), V_G = Vg, n = length(idx))
}
mean_pev_difference <- function(P) { n <- nrow(P); (n * sum(diag(P)) - sum(P)) / (n * (n - 1) / 2) }
cullis_h2 <- function(m) {
  bc <- blup_pev(m, account_fixed = TRUE)      # used for H2_Cullis
  bk <- blup_pev(m, account_fixed = FALSE)     # implementation check only
  condsd <- sqrt(attr(ranef(m, condVar = TRUE)$genotype, "postVar"))[1, 1, ]
  check <- max(abs(diag(bk$pev) - condsd^2))
  vbar <- mean_pev_difference(bc$pev); vbar_k <- mean_pev_difference(bk$pev)
  V_G <- bc$V_G
  list(H2 = 1 - vbar / (2 * V_G), vbar = vbar, H2_beta_known = 1 - vbar_k / (2 * V_G),
       V_G = V_G, check = check, n = bc$n)
}

# nlme fit with AR(1) residual correlation (as in v3.1.0)
fit_lme <- function(dd, trait, cor = c("none", "CS", "AR1")) {
  cor <- match.arg(cor)
  rnd <- list(genotype = pdBlocked(list(pdIdent(~1), pdIdent(~year_f - 1))), plot = ~1)
  ctrl <- lmeControl(opt = "optim", msMaxIter = 800, msMaxEval = 800, returnObject = TRUE)
  args <- list(as.formula(paste(trait, "~ year_f")), random = rnd, data = dd, method = "REML", control = ctrl)
  if (cor == "CS")  args$correlation <- corCompSymm(form = ~1 | genotype / plot)
  if (cor == "AR1") args$correlation <- corAR1(form = ~year_num | genotype / plot)
  do.call(lme, args)
}
lme_vc <- function(m) {
  vc <- as.matrix(VarCorr(m)); rn <- rownames(vc); ip <- which(rn == "(Intercept)")
  gy <- grep("^year_f", rn, value = TRUE)
  c(V_G = as.numeric(vc[ip[1], "Variance"]), V_plot = as.numeric(vc[ip[2], "Variance"]),
    V_GY = if (length(gy)) as.numeric(vc[gy[1], "Variance"]) else NA_real_, V_e = as.numeric(vc["Residual", "Variance"]))
}
rho_of <- function(m) if (is.null(m$modelStruct$corStruct)) NA_real_ else as.numeric(coef(m$modelStruct$corStruct, unconstrained = FALSE))[1]

h_rows <- list()
for (coh in COHORTS) for (trait in TRAITS) {
  dd <- droplevels(d[d$cohort == coh & !is.na(d[[trait]]), ])
  dd$year_num <- dd$calendar_year - 2001
  ny <- nlevels(dd$year_f); r <- harm_r(dd)
  m <- fit(as.formula(sub("^trait", trait, F_PRIMARY)), dd)
  v <- vc_of(m); v[is.na(v)] <- 0
  cul <- cullis_h2(m)
  ok_cul <- is.finite(cul$V_G) && cul$V_G > 1e-6
  l_id <- tryCatch(fit_lme(dd, trait, "none"), error = function(e) NULL)
  l_cs <- tryCatch(fit_lme(dd, trait, "CS"),   error = function(e) NULL)
  l_ar <- tryCatch(fit_lme(dd, trait, "AR1"),  error = function(e) NULL)
  v_ar <- if (!is.null(l_ar)) lme_vc(l_ar) else rep(NA_real_, 4)
  v_ar[is.na(v_ar)] <- 0
  H2c <- h2_classic(v, ny, r); H2p <- h2_vplot(v, ny, r); H2a <- h2_classic(v_ar, ny, r)
  h_rows[[paste(coh, trait)]] <- data.frame(
    cohort = coh, trait = trait, ny = ny, r_harmonic = r,
    V_G = v["V_G"], V_GY = v["V_GY"], V_plot = v["V_plot"], V_e = v["V_e"],
    H2_classic = H2c, H2_with_Vplot = H2p,
    H2_Cullis = if (ok_cul) cul$H2 else NA_real_,
    H2_Cullis_fixed_effects_known = if (ok_cul) cul$H2_beta_known else NA_real_,
    mean_PEV_difference = cul$vbar, cullis_covariance_check = cul$check,
    H2_AR1 = H2a, delta_H2_AR1_minus_classic = H2a - H2c,
    delta_H2_with_Vplot_minus_classic = H2p - H2c,
    rho_AR1 = if (is.null(l_ar)) NA_real_ else rho_of(l_ar),
    AIC_ID = if (is.null(l_id)) NA_real_ else AIC(l_id),
    AIC_CS = if (is.null(l_cs)) NA_real_ else AIC(l_cs),
    AIC_AR1 = if (is.null(l_ar)) NA_real_ else AIC(l_ar),
    V_G_AR1 = v_ar["V_G"], V_GY_AR1 = v_ar["V_GY"], V_e_AR1 = v_ar["V_e"],
    note = if (!ok_cul) "H2_Cullis undefined: V_G at the boundary (0/0)" else "",
    stringsAsFactors = FALSE)
}
h <- do.call(rbind, h_rows); rownames(h) <- NULL
h$delta_AIC_ID_minus_AR1 <- h$AIC_ID - h$AIC_AR1
h$delta_AIC_ID_minus_CS  <- h$AIC_ID - h$AIC_CS
write.csv(h, file.path(res_dir, "heritability_multi_method.csv"), row.names = FALSE)
cat("\n=== B. Heritability by four routes and residual-structure AIC ===\n")
print(h[, c("cohort", "trait", "H2_classic", "H2_with_Vplot", "H2_Cullis", "H2_AR1", "delta_H2_AR1_minus_classic",
            "delta_H2_with_Vplot_minus_classic", "rho_AR1", "delta_AIC_ID_minus_AR1", "delta_AIC_ID_minus_CS", "cullis_covariance_check")], digits = 3)
cat("\nCullis implementation check (max |PEV with fixed effects known - lme4 postVar|):", format(max(h$cullis_covariance_check), digits = 3), "\n")

cat("\nAll outputs written to:", res_dir, "\n")
if (!is.null(log_file)) { sink(type = "message"); sink(); close(con) }
