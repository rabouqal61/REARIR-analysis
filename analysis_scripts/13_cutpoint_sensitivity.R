# ============================================================
# 13_cutpoint_sensitivity.R - robustness of the piecewise infection effect
# (1) Adjusted cause-specific models A (ICU death) and B (discharge alive) with the
#     early/late split placed at 5, 7 (main), 10 and 14 days after infection onset.
# (2) Finer step function of the infection effect by time since onset
#     (days 0-2, 3-6, 7-13, >=14) to show the shape of the time-varying effect.
# Same population, covariates, country effects and centre-clustered robust SEs as 05_cox.R.
# Analysis added after SAP v1.0 (robustness of a modelling choice) - run from the package root.
# ============================================================
suppressPackageStartupMessages({library(survival); library(dplyr); library(ggplot2); library(patchwork)})
source(file.path("analysis_scripts", "00_setup.R"))
d <- haven::zap_labels(readRDS("bdd_anonymisee_reproduction.rds"))
an <- d %>% filter(!cc_ok, td_excl == 0) %>%
  mutate(age10 = age / 10, apache5 = apache2 / 5, t_horizon = pmin(dds, 28),
         evA = as.integer(as.numeric(evol_rea) == 2 & dds <= 28),
         evB = as.integer(as.numeric(evol_rea) == 1 & dds <= 28),
         D_inf = ifelse(ils_j28 == 1, delai_inf, 999),
         pays_lab = c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")[as.numeric(pays)])
stopifnot(nrow(an) == 2931)
covs <- "age10 + sexe + apache5 + charlson_sans_age + hospit_ant + ATB3Mois + chirurgie30j + proto_hygiene + pays_f"

split_at <- function(bounds) {
  cuts <- sort(unique(c(unlist(lapply(bounds, function(b) an$D_inf[an$D_inf <= 28] + b)), an$D_inf[an$D_inf <= 28])))
  cuts <- cuts[cuts > 0 & cuts < 28]
  L <- survSplit(Surv(t_horizon, evA) ~ ., data = an, cut = cuts, start = "tstart", end = "tstop", episode = "i")
  L$s <- ifelse(L$tstop >= L$D_inf, L$tstop - L$D_inf, NA)        # days since onset at end of interval
  L$pays_f <- relevel(factor(L$pays_lab), ref = "Tunisia")
  L
}
fit <- function(L, ev, terms) coxph(as.formula(paste0("Surv(tstart, tstop, ", ev, ") ~ ", terms, " + ", covs)),
                                    data = L, ties = "efron", cluster = centre, robust = TRUE)
est <- function(m, v, inverse = FALSE) {
  ci <- summary(m)$conf.int[v, c("exp(coef)", "lower .95", "upper .95")]
  p <- summary(m)$coefficients[v, grep("^Pr", colnames(summary(m)$coefficients))[1]]
  if (inverse) ci <- c(1 / ci[1], 1 / ci[3], 1 / ci[2])
  c(HR = unname(ci[1]), lo = unname(ci[2]), hi = unname(ci[3]), p = unname(p))
}

# (1) cut-point sensitivity
res <- do.call(rbind, lapply(c(5, 7, 10, 14), function(k) {
  L <- split_at(k)
  L$inf_early <- as.integer(!is.na(L$s) & L$s < k)
  L$inf_late  <- as.integer(!is.na(L$s) & L$s >= k)
  mA <- fit(L, "evA", "inf_early + inf_late"); mB <- fit(L, "evB", "inf_early + inf_late")
  rbind(data.frame(cut = k, model = "A", period = c("early", "late"),
                   rbind(est(mA, "inf_early"), est(mA, "inf_late"))),
        data.frame(cut = k, model = "B", period = c("early", "late"),
                   rbind(est(mB, "inf_early", TRUE), est(mB, "inf_late", TRUE))))
}))
res[, c("HR", "lo", "hi")] <- round(res[, c("HR", "lo", "hi")], 2); res$p <- signif(res$p, 2)
print(res)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
write.csv(res, "tables/supplementary/cox_cutpoint_sensitivity.csv", row.names = FALSE)

# (2) step function of the infection effect by time since onset
L <- split_at(c(3, 7, 14))
L$e1 <- as.integer(!is.na(L$s) & L$s < 3)
L$e2 <- as.integer(!is.na(L$s) & L$s >= 3 & L$s < 7)
L$e3 <- as.integer(!is.na(L$s) & L$s >= 7 & L$s < 14)
L$e4 <- as.integer(!is.na(L$s) & L$s >= 14)
mA <- fit(L, "evA", "e1 + e2 + e3 + e4"); mB <- fit(L, "evB", "e1 + e2 + e3 + e4")
win <- c("0-2", "3-6", "7-13", ">=14")
step <- rbind(data.frame(model = "A", window = win, t(sapply(paste0("e", 1:4), function(v) est(mA, v)))),
              data.frame(model = "B", window = win, t(sapply(paste0("e", 1:4), function(v) est(mB, v, TRUE)))))
step$window <- factor(step$window, levels = win)
print(step)
write.csv(step, "tables/supplementary/cox_step_by_time_since_onset.csv", row.names = FALSE)

# Figure S13 (Lancet typography: midline decimals, en dashes)
options(OutDec = "·")
lab_win <- c("0–2", "3–6", "7–13", "≥14")
step$wlab <- factor(lab_win[as.integer(step$window)], levels = lab_win)
pan <- function(df, ylab, col, ttl) {
  ggplot(df, aes(x = wlab, y = HR)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
    geom_pointrange(aes(ymin = lo, ymax = hi), colour = col, size = 0.4, linewidth = 0.7) +
    scale_y_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3), labels = c("0\u00b75", "0\u00b775", "1", "1\u00b75", "2", "3")) +
    labs(x = "Days since infection onset", y = ylab, title = ttl) +
    theme_classic(base_size = 10, base_family = "helvetica") +
    theme(axis.text = element_text(size = 8), axis.title = element_text(size = 9),
          plot.title = element_text(size = 9, face = "bold"),
          panel.border = element_rect(fill = NA, colour = "black"))
}
fig <- pan(step[step$model == "A", ], "Adjusted cause-specific hazard ratio\n(log scale)", "#009E73", "ICU death (model A)") |
  pan(step[step$model == "B", ], "Delay ratio, 1/aCSHR\n(log scale)", "#E69F00", "Discharge alive (model B)")
fig <- fig + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "helvetica"))
dir.create(FIG_S, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(FIG_S, "fig_infection_effect_by_time.pdf"), fig, width = 170, height = 75, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG_S, "fig_infection_effect_by_time.tiff"), fig, width = 170, height = 75, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw")
ggsave(file.path(FIG_S, "fig_infection_effect_by_time.png"), fig, width = 170, height = 75, units = "mm", dpi = 300,
       device = ragg::agg_png)
options(OutDec = ".")
cat("cut-point sensitivity and Figure S13 written\n")
