# MISTIC Visit-1 structural connectivity graph theory — manuscript analyses only.
# Derived from MISTIC_V1_SC_GT_plssex.R. Omits cognition batteries (digit span, TMT,
# Flanker), Visit-2 joins, cocor pathway tests, and unused exploratory figures.
#
# Contents: demographics, RPQ/PTA clinical models, global and regional strength/
# efficiency, Table 1 region–symptom tests, sex sensitivity, PLS (age+sex
# residualized), Figures 1–3.

library(haven)
library(readr)
library(dplyr)
library(tidyr)
library(effectsize)
library(pls)
library(RVAideMemoire)
library(ggplot2)
library(ggpubr)
library(patchwork)
select <- dplyr::select

rm(list = ls())

#### PATHS ####
behav_file <- "/media/neuro/C_BIRD/LivnyLab/Research/MISTIC/Group_Analyses/Behav/MISTIC_allvisits_behav.sav"
global_file <- "/media/neuro/C_BIRD/LivnyLab/Research/MISTIC/Group_Analyses/SC/MRtrix/V1/GT_data/84/GT_V1_SC_num/global_norm_V1_SC_num.csv"
local_spos_file <- "/media/neuro/C_BIRD/LivnyLab/Research/MISTIC/Group_Analyses/SC/MRtrix/V1/GT_data/84/GT_V1_SC_num/local_norm_V1_SC_num_spos.csv"
local_eff_file <- "/media/neuro/C_BIRD/LivnyLab/Research/MISTIC/Group_Analyses/SC/MRtrix/V1/GT_data/84/GT_V1_SC_num/local_norm_V1_SC_num_eff.csv"
fig_dir <- "/media/neuro/C_BIRD/LivnyLab/Research/MISTIC/Management/Manuscripts_MISTIC/SC_GT"
pls_export_dir <- fig_dir

#### DATA ####
mistic <- read_sav(behav_file)
norms_V1 <- read_csv(global_file, show_col_types = FALSE)
mistic$ID <- trimws(as.character(mistic$ID))
norms_V1$ID <- trimws(as.character(norms_V1$ID))

visit1 <- mistic %>%
  filter(TIME == 1) %>%
  left_join(norms_V1 %>% select(ID, eff, vpos, cc), by = "ID")

visit1$GROUP <- factor(visit1$GROUP, levels = c(0, 1), labels = c("control", "TBI"))
visit1$sex <- factor(visit1$sex, levels = c(1, 2), labels = c("male", "female"))
visit1$GROUP_numeric <- ifelse(visit1$GROUP == "TBI", 1, 0)

# Scanned sample: non-missing global strength
visit1_scanned <- visit1 %>% drop_na(vpos)
tbi_scanned <- visit1_scanned %>% filter(GROUP == "TBI")

cat("\n--- SCANNED SAMPLE ---\n")
cat("N =", nrow(visit1_scanned),
    " (HC", sum(visit1_scanned$GROUP == "control"),
    ", pTBI", sum(visit1_scanned$GROUP == "TBI"), ")\n")
print(table(visit1_scanned$GROUP, visit1_scanned$sex))

#### DEMOGRAPHICS (participant table) ####
cat("\n--- DEMOGRAPHICS: pTBI vs HC ---\n")
print(t.test(age ~ GROUP, data = visit1_scanned))
print(cohens_d(age ~ GROUP, data = visit1_scanned))
print(t.test(puberal_meanscore ~ GROUP, data = visit1_scanned))
print(chisq.test(table(visit1_scanned$GROUP, visit1_scanned$sex)))
print(cramers_v(table(visit1_scanned$GROUP, visit1_scanned$sex)))
print(chisq.test(table(visit1_scanned$GROUP, visit1_scanned$ADHD)))
print(cramers_v(table(visit1_scanned$GROUP, visit1_scanned$ADHD)))

cat("\n--- DAYS POST-INJURY (pTBI; Injury_GROUP_new: 1=mild, 2=moderate-severe) ---\n")
print(
  tbi_scanned %>%
    group_by(Injury_GROUP_new) %>%
    summarise(
      n = n(),
      mean_days = mean(days_from_injury, na.rm = TRUE),
      sd_days = sd(days_from_injury, na.rm = TRUE),
      min_days = min(days_from_injury, na.rm = TRUE),
      max_days = max(days_from_injury, na.rm = TRUE),
      .groups = "drop"
    )
)

cat("\n--- PTA (pTBI) ---\n")
cat("N with PTA:", sum(!is.na(tbi_scanned$PTA_days)), "\n")
cat("Median [IQR]:",
    median(tbi_scanned$PTA_days, na.rm = TRUE),
    quantile(tbi_scanned$PTA_days, c(0.25, 0.75), na.rm = TRUE), "\n")
cat("PTA = 0:", sum(tbi_scanned$PTA_days == 0, na.rm = TRUE), "\n")

#### CLINICAL OUTCOMES (RPQ) ####
cat("\n--- RPQ: group (age + sex) ---\n")
model_symp <- lm(symptoms ~ GROUP + age + sex, data = visit1_scanned)
print(anova(model_symp))
print(eta_squared(model_symp, partial = TRUE))

cat("\n--- RPQ ~ PTA within pTBI (age + sex) ---\n")
model_severity_symp <- lm(symptoms ~ PTA_days + age + sex, data = tbi_scanned)
print(summary(model_severity_symp))
print(eta_squared(model_severity_symp, partial = TRUE))

#### GLOBAL NETWORK ####
cat("\n--- Global strength: group ---\n")
model_vpos_group <- lm(vpos ~ GROUP + age + sex, data = visit1_scanned)
print(anova(model_vpos_group))
print(eta_squared(model_vpos_group, partial = TRUE))

cat("\n--- Global efficiency: group ---\n")
model_eff_group <- lm(eff ~ GROUP + age + sex, data = visit1_scanned)
print(anova(model_eff_group))
print(eta_squared(model_eff_group, partial = TRUE))

cat("\n--- Global clustering coefficient: group ---\n")
model_cc_group <- lm(cc ~ GROUP + age + sex, data = visit1_scanned)
print(anova(model_cc_group))
print(eta_squared(model_cc_group, partial = TRUE))

cat("\n--- Global strength ~ PTA (pTBI) ---\n")
model_vpos_severity <- lm(vpos ~ PTA_days + age + sex, data = tbi_scanned)
print(summary(model_vpos_severity))
print(eta_squared(model_vpos_severity, partial = TRUE))

cat("\n--- Global efficiency ~ PTA (pTBI) ---\n")
model_eff_severity <- lm(eff ~ PTA_days + age + sex, data = tbi_scanned)
print(summary(model_eff_severity))
print(eta_squared(model_eff_severity, partial = TRUE))

cat("\n--- Global metrics ~ symptoms (pTBI) ---\n")
print(summary(lm(symptoms ~ vpos + age + sex, data = tbi_scanned)))
print(summary(lm(symptoms ~ eff + age + sex, data = tbi_scanned)))

#### SEX SENSITIVITY (group × sex) ####
cat("\n--- Group × sex interactions (age covaried) ---\n")
run_group_sex <- function(y, data, label) {
  m_add <- lm(as.formula(paste0("`", y, "` ~ GROUP + sex + age")), data = data)
  m_int <- lm(as.formula(paste0("`", y, "` ~ GROUP * sex + age")), data = data)
  cmp <- anova(m_add, m_int)
  cat(label, ": F(", cmp$Df[2], ",", cmp$Res.Df[2], ") =",
      round(cmp$F[2], 3), ", p =", signif(cmp$`Pr(>F)`[2], 4), "\n")
}
run_group_sex("vpos", visit1_scanned, "Global strength")
run_group_sex("eff", visit1_scanned, "Global efficiency")

#### LOCAL NETWORK ####
local_spos <- read_csv(local_spos_file, show_col_types = FALSE)
local_eff <- read_csv(local_eff_file, show_col_types = FALSE)
local_spos$ID <- trimws(as.character(local_spos$ID))
local_eff$ID <- trimws(as.character(local_eff$ID))

local_spos_small <- local_spos %>% select(-any_of(c("TIME", "GROUP")))
local_eff_small <- local_eff %>% select(-any_of(c("TIME", "GROUP")))

data_local_spos <- left_join(visit1, local_spos_small, by = "ID")
data_local_eff <- left_join(visit1, local_eff_small, by = "ID")
data_local_spos_tbi <- data_local_spos %>% filter(GROUP == "TBI")
data_local_eff_tbi <- data_local_eff %>% filter(GROUP == "TBI")

region_vars <- setdiff(names(local_eff_small), "ID")

screen_group <- function(data, regions) {
  results <- data.frame(region = regions, p_GROUP = NA_real_, stringsAsFactors = FALSE)
  for (i in seq_along(regions)) {
    m <- lm(as.formula(paste0("`", regions[i], "` ~ GROUP + age + sex")), data = data)
    results$p_GROUP[i] <- anova(m)["GROUP", "Pr(>F)"]
  }
  results$p_GROUP_FDR <- p.adjust(results$p_GROUP, method = "fdr")
  results
}

screen_pta <- function(data, regions) {
  results <- data.frame(region = regions, p_PTA = NA_real_, stringsAsFactors = FALSE)
  for (i in seq_along(regions)) {
    m <- lm(as.formula(paste0("`", regions[i], "` ~ PTA_days + age + sex")), data = data)
    results$p_PTA[i] <- anova(m)["PTA_days", "Pr(>F)"]
  }
  results$p_PTA_FDR <- p.adjust(results$p_PTA, method = "fdr")
  results
}

partial_eta_rows <- function(data, regions, term) {
  out <- data.frame(region = regions, partial_eta_squared = NA_real_, stringsAsFactors = FALSE)
  for (i in seq_along(regions)) {
    m <- lm(as.formula(paste0("`", regions[i], "` ~ ", term, " + age + sex")), data = data)
    a <- anova(m)
    ss <- a[term, "Sum Sq"]
    ssr <- a["Residuals", "Sum Sq"]
    out$partial_eta_squared[i] <- ss / (ss + ssr)
  }
  out
}

cat("\n--- Local strength: group FDR ---\n")
results_str_group <- screen_group(data_local_spos, region_vars)
print(results_str_group[results_str_group$p_GROUP_FDR < 0.05, ])

cat("\n--- Local efficiency: group FDR ---\n")
results_eff_group <- screen_group(data_local_eff, region_vars)
print(results_eff_group[results_eff_group$p_GROUP_FDR < 0.05, ])

# Left frontal pole (efficiency): group effect
cat("\n--- Left frontal pole efficiency: group ---\n")
model_fp <- lm(`ctx-lh-frontalpole` ~ GROUP + age + sex, data = data_local_eff)
print(summary(model_fp)$coefficients)
print(anova(model_fp))
a_fp <- anova(model_fp)
cat("partial eta_p GROUP =",
    a_fp["GROUP", "Sum Sq"] / (a_fp["GROUP", "Sum Sq"] + a_fp["Residuals", "Sum Sq"]), "\n")
print(results_eff_group[results_eff_group$region == "ctx-lh-frontalpole", ])

cat("\n--- Left frontal pole efficiency ~ symptoms (pTBI) ---\n")
print(summary(lm(symptoms ~ `ctx-lh-frontalpole` + age + sex, data = data_local_eff_tbi)))

run_group_sex("ctx-lh-frontalpole", data_local_eff, "Left frontal pole efficiency")

cat("\n--- Local strength: PTA FDR (pTBI) ---\n")
results_str_pta <- screen_pta(data_local_spos_tbi, region_vars)
print(results_str_pta[results_str_pta$p_PTA_FDR < 0.05, ])
strength_regions <- results_str_pta$region[results_str_pta$p_PTA_FDR < 0.05]
if (length(strength_regions) == 0) {
  strength_regions <- c(
    "Left-Caudate", "Left-Hippocampus", "Right-Thalamus",
    "Right-Caudate", "Right-Hippocampus"
  )
}
print(partial_eta_rows(data_local_spos_tbi, strength_regions, "PTA_days"))

cat("\n--- Local efficiency: PTA FDR (pTBI) ---\n")
results_eff_pta <- screen_pta(data_local_eff_tbi, region_vars)
print(results_eff_pta[results_eff_pta$p_PTA_FDR < 0.05, ])
efficiency_regions <- results_eff_pta$region[results_eff_pta$p_PTA_FDR < 0.05]
if (length(efficiency_regions) == 0) {
  efficiency_regions <- c(
    "ctx-lh-medialorbitofrontal", "ctx-lh-parsorbitalis",
    "Left-Thalamus", "Left-Caudate", "Left-Hippocampus",
    "Right-Thalamus", "Right-Caudate", "Right-Hippocampus"
  )
}
print(partial_eta_rows(data_local_eff_tbi, efficiency_regions, "PTA_days"))

#### TABLE 1: PTA-surviving regions vs symptoms ####
test_regions_vs_symptoms <- function(regions, data) {
  results <- data.frame(
    region = regions,
    estimate = NA_real_,
    t_value = NA_real_,
    partial_eta_squared = NA_real_,
    p_symptoms = NA_real_,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(regions)) {
    m <- lm(as.formula(paste0("symptoms ~ `", regions[i], "` + age + sex")), data = data)
    cf <- summary(m)$coefficients
    a <- anova(m)
    results$estimate[i] <- cf[2, "Estimate"]
    results$t_value[i] <- cf[2, "t value"]
    results$partial_eta_squared[i] <- a[1, "Sum Sq"] / (a[1, "Sum Sq"] + a["Residuals", "Sum Sq"])
    results$p_symptoms[i] <- cf[2, "Pr(>|t|)"]
  }
  results$p_symptoms_FDR <- p.adjust(results$p_symptoms, method = "fdr")
  results
}

cat("\n--- Table 1 strength regions vs symptoms ---\n")
symptom_results_strength <- test_regions_vs_symptoms(strength_regions, data_local_spos_tbi)
print(symptom_results_strength)

cat("\n--- Table 1 efficiency regions vs symptoms ---\n")
symptom_results_efficiency <- test_regions_vs_symptoms(efficiency_regions, data_local_eff_tbi)
print(symptom_results_efficiency)

#### PLS ####
pls_ncomp <- 3
pls_nperm <- 1000
pls_nboot <- 1000
pls_cv_folds <- 10

residualize_matrix <- function(mat, age, sex) {
  mat <- as.matrix(mat)
  covars <- data.frame(age = age, sex = factor(sex))
  Z <- model.matrix(~ age + sex, data = covars)
  as.matrix(mat - Z %*% solve(crossprod(Z), crossprod(Z, mat)))
}

pls_vip <- function(fit, ncomp) {
  W <- loading.weights(fit)[, seq_len(ncomp), drop = FALSE]
  TT <- scores(fit)[, seq_len(ncomp), drop = FALSE]
  Q <- Yloadings(fit)[, seq_len(ncomp), drop = FALSE]
  ss_y <- colSums(TT^2) * colSums(Q^2)
  W_rel <- sweep(W, 2, sqrt(colSums(W^2)), "/")
  vip <- sqrt(nrow(W) * rowSums(sweep(W_rel^2, 2, ss_y, "*")) / sum(ss_y))
  names(vip) <- rownames(W)
  vip
}

pls_bootstrap_ratios <- function(X_raw, Y_raw, age, sex, region_names, w_ref, nboot) {
  n <- nrow(X_raw)
  boot_w <- matrix(NA_real_, nboot, length(region_names))
  b <- 1
  attempts <- 0
  while (b <= nboot && attempts < nboot * 20) {
    attempts <- attempts + 1
    idx <- sample.int(n, n, replace = TRUE)
    if (length(unique(sex[idx])) < 2) next
    w <- tryCatch({
      Xb <- residualize_matrix(X_raw[idx, , drop = FALSE], age[idx], sex[idx])
      Yb <- residualize_matrix(Y_raw[idx, , drop = FALSE], age[idx], sex[idx])
      colnames(Xb) <- region_names
      fitb <- plsr(Yb ~ Xb, ncomp = 1, scale = TRUE)
      as.numeric(loading.weights(fitb)[, 1])
    }, error = function(e) NULL)
    if (is.null(w) || any(!is.finite(w))) next
    if (cor(w, w_ref) < 0) w <- -w
    boot_w[b, ] <- w
    b <- b + 1
  }
  w_ref / apply(boot_w, 2, sd, na.rm = TRUE)
}

fit_adjusted_pls <- function(behav, region_file, y_vars, measure_label, model_label) {
  cat("\n=========================================================\n")
  cat("PLS:", measure_label, "|", model_label, "\n")
  cat("Y:", paste(y_vars, collapse = ", "), "| covariates residualized: age + sex\n")
  cat("=========================================================\n")

  region_data <- read_csv(region_file, show_col_types = FALSE)
  region_data$ID <- trimws(as.character(region_data$ID))
  region_data <- region_data %>% select(-any_of(c("TIME", "GROUP")))
  region_names <- setdiff(names(region_data), "ID")

  dat <- inner_join(behav, region_data, by = "ID") %>%
    drop_na(all_of(c(y_vars, "age", "sex", region_names)))

  X_raw <- as.matrix(dat[, region_names, drop = FALSE])
  Y_raw <- as.matrix(dat[, y_vars, drop = FALSE])
  colnames(X_raw) <- region_names
  colnames(Y_raw) <- y_vars

  X_res <- residualize_matrix(X_raw, dat$age, dat$sex)
  Y_res <- residualize_matrix(Y_raw, dat$age, dat$sex)
  colnames(X_res) <- region_names
  colnames(Y_res) <- y_vars

  fit <- plsr(Y_res ~ X_res, ncomp = pls_ncomp, validation = "CV", scale = TRUE)
  print(summary(fit))

  r2_val <- R2(fit, estimate = c("train", "CV"))$val
  comp_names <- dimnames(r2_val)$model
  comp_names <- comp_names[comp_names != "(Intercept)"]

  set.seed(123)
  perm <- MVA.test(
    X_res, Y_res,
    ncomp = pls_ncomp,
    kout = pls_cv_folds,
    nperm = pls_nperm,
    model = "PLSR",
    scale = TRUE,
    progress = TRUE
  )
  print(perm)

  response_levels <- dimnames(r2_val)$response
  variance_rows <- lapply(y_vars, function(response) {
    r2_name <- if (response %in% response_levels) response else response_levels
    q2_name <- if (length(y_vars) == 1) "Q2" else paste0("Q2.", response)
    p_val <- if (length(y_vars) == 1) unname(perm$p.value)[1] else unname(perm$p.value[response])
    data.frame(
      measure = measure_label,
      model = model_label,
      N = nrow(dat),
      response = response,
      component = seq_along(comp_names),
      R2_insample = as.numeric(r2_val["train", r2_name, comp_names]),
      R2_CV = as.numeric(r2_val["CV", r2_name, comp_names]),
      perm_Q2 = unname(perm$statistic[q2_name]),
      perm_p_FDR = p_val,
      stringsAsFactors = FALSE
    )
  })
  variance_rows <- do.call(rbind, variance_rows)

  vip <- pls_vip(fit, pls_ncomp)
  w_ref <- loading.weights(fit)[, 1]
  w_ref <- w_ref[region_names]
  set.seed(123)
  bsr <- pls_bootstrap_ratios(X_raw, Y_raw, dat$age, dat$sex, region_names, w_ref, pls_nboot)
  names(bsr) <- region_names

  region_rows <- data.frame(
    measure = measure_label,
    model = model_label,
    region = region_names,
    weight_comp1 = as.numeric(w_ref),
    vip = as.numeric(vip[region_names]),
    bootstrap_ratio = as.numeric(bsr[region_names]),
    stringsAsFactors = FALSE
  )
  region_rows$vip_above_1 <- region_rows$vip > 1
  region_rows$bsr_abs_above_2 <- abs(region_rows$bootstrap_ratio) > 2

  list(data = dat, fit = fit, vip = vip, variance = variance_rows, regions = region_rows)
}

visit1_pls_behav <- visit1_scanned

eff_m1 <- fit_adjusted_pls(
  visit1_pls_behav, local_eff_file,
  y_vars = c("symptoms", "GROUP_numeric"),
  measure_label = "efficiency", model_label = "model1_group"
)
eff_m2 <- fit_adjusted_pls(
  visit1_pls_behav %>% filter(GROUP == "TBI"), local_eff_file,
  y_vars = c("symptoms", "PTA_days"),
  measure_label = "efficiency", model_label = "model2_severity"
)
str_m1 <- fit_adjusted_pls(
  visit1_pls_behav, local_spos_file,
  y_vars = c("symptoms", "GROUP_numeric"),
  measure_label = "strength", model_label = "model1_group"
)
str_m2 <- fit_adjusted_pls(
  visit1_pls_behav %>% filter(GROUP == "TBI"), local_spos_file,
  y_vars = c("symptoms", "PTA_days"),
  measure_label = "strength", model_label = "model2_severity"
)
eff_m2_symptoms <- fit_adjusted_pls(
  visit1_pls_behav %>% filter(GROUP == "TBI"), local_eff_file,
  y_vars = "symptoms",
  measure_label = "efficiency", model_label = "model2_symptoms_only"
)

pls_data_v1_m1 <- eff_m1$data
pls_model_v1_m1 <- eff_m1$fit
pls_data_v1_m2 <- eff_m2$data
pls_model_v1_m2 <- eff_m2$fit

pls_m1_eff_p <- eff_m1$variance %>%
  filter(component == 1) %>%
  { setNames(.$perm_p_FDR, .$response) }
pls_m1_eff_q2 <- eff_m1$variance %>%
  filter(component == 1) %>%
  { setNames(.$perm_Q2, .$response) }

pls_variance_report <- rbind(
  eff_m1$variance, eff_m2$variance, str_m1$variance, str_m2$variance,
  eff_m2_symptoms$variance
)
pls_region_report <- rbind(
  eff_m1$regions, eff_m2$regions, str_m1$regions, str_m2$regions,
  eff_m2_symptoms$regions
)

dir.create(pls_export_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(pls_variance_report, file.path(pls_export_dir, "PLS_variance_report.csv"), row.names = FALSE)
write.csv(pls_region_report, file.path(pls_export_dir, "PLS_region_contributions.csv"), row.names = FALSE)

writeLines(c(
  "PLS exported by MISTIC_V1_SC_GT_clean.R",
  "Age and sex residualized from X and Y before PLS.",
  "MVA.test: cross-validated Q2, ncomp=3, 10-fold CV, 1000 permutations.",
  "Stable regions: VIP > 1 and |component-1 BSR| > 2 (1000 bootstraps).",
  "model2_symptoms_only: efficiency in pTBI with symptoms alone."
), file.path(pls_export_dir, "PLS_analysis_notes.txt"))

cat("\n--- PLS variance report ---\n")
print(pls_variance_report)

#### FIGURES ####
theme_set(theme_classic(base_size = 14) +
            theme(plot.title = element_text(face = "bold", hjust = 0.5)))
color_hc <- "#2A7B9B"
color_tbi <- "#7B2D8E"
my_comparisons <- list(c("control", "TBI"))

pls_data_v1_m1$PLS_Score <- as.numeric(pls_model_v1_m1$scores[, 1])
pls_data_v1_m2$PLS_Score <- as.numeric(pls_model_v1_m2$scores[, 1])

fmt_p <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
fmt_r <- function(r) sprintf("r = %.2f", r)
lab_group <- function(s) sprintf("F(%d,%d) = %.2f\n%s", s$df1, s$df2, s$F, fmt_p(s$p))
lab_scatter <- function(s) sprintf("%s\n%s", fmt_r(s$r), fmt_p(s$p))
stat_group <- function(y, data) {
  m <- lm(as.formula(paste0(y, " ~ GROUP + age + sex")), data = data)
  a <- anova(m)
  list(F = a["GROUP", "F value"], p = a["GROUP", "Pr(>F)"],
       df1 = a["GROUP", "Df"], df2 = a["Residuals", "Df"])
}
stat_pta <- function(y, data) {
  m <- lm(as.formula(paste0(y, " ~ PTA_days + age + sex")), data = data)
  cf <- summary(m)$coefficients
  list(t = cf["PTA_days", "t value"], p = cf["PTA_days", "Pr(>|t|)"],
       r = cor(data[[y]], data$PTA_days, use = "complete.obs"))
}
stat_sym <- function(x, data) {
  m <- lm(as.formula(paste0("symptoms ~ ", x, " + age + sex")), data = data)
  cf <- summary(m)$coefficients
  list(t = cf[2, "t value"], p = cf[2, "Pr(>|t|)"],
       r = cor(data[[x]], data$symptoms, use = "complete.obs"))
}

# Figure 1
plot_data_1a <- visit1_scanned %>%
  drop_na(GROUP, symptoms) %>%
  mutate(GROUP_label = factor(ifelse(GROUP == "TBI", "pTBI", "HC"), levels = c("HC", "pTBI")))
plot_data_1b <- tbi_scanned %>% drop_na(PTA_days, symptoms)
s1a <- stat_group("symptoms", visit1_scanned)
cf_pta_sym <- summary(lm(symptoms ~ PTA_days + age + sex, data = tbi_scanned))$coefficients
s1b <- list(
  t = cf_pta_sym["PTA_days", "t value"],
  p = cf_pta_sym["PTA_days", "Pr(>|t|)"],
  r = cor(tbi_scanned$PTA_days, tbi_scanned$symptoms, use = "complete.obs")
)

fig1a <- ggplot(plot_data_1a, aes(x = GROUP_label, y = symptoms, fill = GROUP_label)) +
  geom_violin(alpha = 0.6, trim = FALSE) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  scale_fill_manual(values = c("HC" = color_hc, "pTBI" = color_tbi), name = NULL) +
  labs(title = "A. Clinical Outcomes", x = "Cohort", y = "Clinical symptoms") +
  annotate("text", x = 1.5, y = max(plot_data_1a$symptoms, na.rm = TRUE) * 1.05,
           label = lab_group(s1a), size = 4, fontface = "italic") +
  theme(legend.position = "right")

fig1b <- ggplot(plot_data_1b, aes(x = PTA_days, y = symptoms)) +
  geom_point(color = color_tbi, size = 2.5, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black", fill = "grey70") +
  labs(title = "B. Dose-Response Outcomes", x = "PTA duration (days)", y = "Clinical symptoms") +
  annotate("text", x = Inf, y = Inf, label = lab_scatter(s1b),
           hjust = 1.1, vjust = 1.5, size = 4, fontface = "italic")

Figure_1 <- fig1a + fig1b + plot_layout(guides = "collect")
ggsave(file.path(fig_dir, "Figure_1_Clinical_Outcomes.png"),
       Figure_1, width = 11, height = 5, dpi = 300, bg = "white")

# Figure 2
s2a <- stat_group("vpos", visit1_scanned)
s2b <- stat_pta("vpos", tbi_scanned)
s2c <- stat_sym("vpos", tbi_scanned)
s2e_a <- stat_group("eff", visit1_scanned)
s2e_b <- stat_pta("eff", tbi_scanned)
s2e_c <- stat_sym("eff", tbi_scanned)

mk_group_panel <- function(data, y, ylab, title, s) {
  d <- data %>%
    drop_na(GROUP, all_of(y)) %>%
    mutate(GROUP_label = factor(ifelse(GROUP == "TBI", "pTBI", "HC"), levels = c("HC", "pTBI")))
  ggplot(d, aes(x = GROUP_label, y = .data[[y]], fill = GROUP_label)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.5) +
    scale_fill_manual(values = c("HC" = color_hc, "pTBI" = color_tbi), name = NULL) +
    labs(title = title, x = "Cohort", y = ylab) +
    annotate("text", x = 1.5, y = max(d[[y]], na.rm = TRUE) * 1.08,
             label = lab_group(s), size = 3.5, fontface = "italic") +
    theme(legend.position = "right")
}
mk_pta_panel <- function(data, y, ylab, title, s) {
  d <- data %>% drop_na(PTA_days, all_of(y))
  ggplot(d, aes(x = PTA_days, y = .data[[y]])) +
    geom_point(color = color_tbi, size = 2.5, alpha = 0.7) +
    geom_smooth(method = "lm", color = "black", se = TRUE) +
    labs(title = title, x = "PTA duration (days)", y = ylab) +
    annotate("text", x = Inf, y = Inf, label = lab_scatter(s),
             hjust = 1.1, vjust = 1.5, size = 3.5, fontface = "italic")
}
mk_sym_panel <- function(data, x, xlab, title, s) {
  d <- data %>% drop_na(symptoms, all_of(x))
  ggplot(d, aes(x = .data[[x]], y = symptoms)) +
    geom_point(color = color_tbi, size = 2.5, alpha = 0.7) +
    geom_smooth(method = "lm", color = "black", se = TRUE) +
    labs(title = title, x = xlab, y = "Clinical symptoms") +
    annotate("text", x = Inf, y = Inf, label = lab_scatter(s),
             hjust = 1.1, vjust = 1.5, size = 3.5, fontface = "italic")
}

fig2_strength <- (
  mk_group_panel(visit1_scanned, "vpos", "Global network strength", "A. Group difference", s2a) /
  mk_pta_panel(tbi_scanned, "vpos", "Global network strength", "B. PTA association", s2b) /
  mk_sym_panel(tbi_scanned, "vpos", "Global network strength", "C. Symptom association", s2c)
) + plot_annotation(title = "Strength",
                    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))

fig2_efficiency <- (
  mk_group_panel(visit1_scanned, "eff", "Global network efficiency", "A. Group difference", s2e_a) /
  mk_pta_panel(tbi_scanned, "eff", "Global network efficiency", "B. PTA association", s2e_b) /
  mk_sym_panel(tbi_scanned, "eff", "Global network efficiency", "C. Symptom association", s2e_c)
) + plot_annotation(title = "Efficiency",
                    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))

Figure_2 <- (fig2_strength | fig2_efficiency) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Global Network",
                  theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5)))
ggsave(file.path(fig_dir, "Figure_2_Global_Network.png"),
       Figure_2, width = 14, height = 12, dpi = 300, bg = "white")

# Figure 3
stable_regions <- eff_m1$regions %>%
  filter(vip_above_1, bsr_abs_above_2) %>%
  mutate(
    Region_label = region %>%
      gsub("^ctx-lh-", "L ", .) %>%
      gsub("^ctx-rh-", "R ", .) %>%
      gsub("^Left-", "L ", .) %>%
      gsub("^Right-", "R ", .) %>%
      gsub("-", " ", .)
  )

format_p_fdr <- function(p) sprintf("%.3f", floor(p * 1000 + 1e-12) / 1000)

fig3a <- ggplot(stable_regions, aes(
  x = reorder(Region_label, bootstrap_ratio),
  y = bootstrap_ratio,
  fill = bootstrap_ratio > 0
)) +
  geom_col() +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed") +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = color_tbi, "FALSE" = color_hc), guide = "none") +
  labs(title = "A. Stable efficiency regions", x = "", y = "Bootstrap ratio") +
  theme(axis.text.y = element_text(size = 8))

fig3b <- ggplot(pls_data_v1_m1, aes(x = GROUP, y = PLS_Score, fill = GROUP)) +
  geom_boxplot(alpha = 0.7) +
  scale_fill_manual(values = c(color_hc, color_tbi)) +
  labs(
    title = "B. Network Separation",
    subtitle = sprintf(
      "Group: Q2 = %.2f, p_FDR = %s",
      pls_m1_eff_q2[["GROUP_numeric"]],
      format_p_fdr(pls_m1_eff_p[["GROUP_numeric"]])
    ),
    x = "Cohort", y = "Multivariate Brain Score"
  ) +
  scale_x_discrete(labels = c("control" = "HC", "TBI" = "pTBI")) +
  stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.signif")

stable_region_names <- stable_regions$region
plot_data_combined <- pls_data_v1_m1 %>%
  rowwise() %>%
  mutate(Mean_Network_Efficiency = mean(c_across(all_of(stable_region_names)), na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(GROUP_label = ifelse(GROUP_numeric == 1, "pTBI", "HC"))

fig3c <- ggplot(plot_data_combined, aes(x = Mean_Network_Efficiency, y = symptoms, color = GROUP_label)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black", linewidth = 1.2, se = TRUE, alpha = 0.2) +
  scale_color_manual(values = c("HC" = color_hc, "pTBI" = color_tbi)) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 12, margin = margin(b = 15)),
    axis.title = element_text(face = "bold")
  ) +
  labs(
    title = "C. Efficiency pattern and symptom burden",
    subtitle = sprintf(
      "Symptoms: Q2 = %.2f, p_FDR = %s",
      pls_m1_eff_q2[["symptoms"]],
      format_p_fdr(pls_m1_eff_p[["symptoms"]])
    ),
    x = "Mean efficiency of stable regions",
    y = "Symptom burden"
  )

Figure_3 <- ((fig3a | fig3b) / fig3c) +
  plot_annotation(
    title = "Multivariate efficiency pattern",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )
ggsave(file.path(fig_dir, "Figure_3_PLS_efficiency_plssex.png"),
       Figure_3, width = 13, height = 11, dpi = 300, bg = "white")

cat("\n--- DONE: MISTIC_V1_SC_GT_clean.R ---\n")
