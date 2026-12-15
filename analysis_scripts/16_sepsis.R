# ============================================================
# 16_sepsis.R - REARIR : severe sepsis or septic shock at infection diagnosis
# (Sepsis-2 criteria; recorded only in infected patients).
# 1. Description among patients infected by day 28 (overall, by type of first
#    episode, by resistance profile, by region).
# 2. Unadjusted cumulative incidence of ICU death 28 days after onset by
#    sepsis status (Aalen-Johansen, discharge alive as competing event).
# 3. Sensitivity analysis (protocol deviation D22): among infected patients with a
#    defined resistance profile, cause-specific Cox model of ICU death from
#    onset (time reset), resistance profile (reference S), adjusted as model A,
#    without and with sepsis at diagnosis, on the same complete sample.
# Aggregated outputs only; run from the root of data_and_scripts/.
# ============================================================
PROJ <- getwd()
suppressPackageStartupMessages({ library(dplyr); library(survival) })
d <- haven::zap_labels(readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds")))
stopifnot(nrow(d) == 3045)
dir.create(file.path(PROJ, "tables", "supplementary"), recursive = TRUE, showWarnings = FALSE)

pays_lab <- c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")
an <- d %>% filter(!cc_ok, td_excl == 0) %>%
  mutate(age10 = age / 10, apache5 = apache2 / 5,
         pays_lab = pays_lab[as.numeric(pays)],
         region = ifelse(pays_lab %in% c("Algeria", "Morocco", "Tunisia"), "North Africa", "Sub-Saharan Africa"),
         pays_f = relevel(factor(pays_lab), ref = "Tunisia"))

pct <- function(x, n) sprintf("%d/%d (%.1f%%)", x, n, 100 * x / n)
out <- list()

# ---- 1. description (all 584 patients infected by day 28, full cohort) ----
inf_all <- d %>% filter(ils_j28 == 1) %>%
  mutate(pays_lab = pays_lab[as.numeric(pays)],
         region = ifelse(pays_lab %in% c("Algeria", "Morocco", "Tunisia"), "North Africa", "Sub-Saharan Africa"),
         type_ep = factor(pavm_bac_j28, 1:3, c("VAP", "BSI", "Both")),
         profil = factor(profil_res, 1:4, c("S", "MDR", "XDR-PDR", "Non-classable")))
k <- inf_all[!is.na(inf_all$sepsis_diag), ]
cat("Infected by day 28:", nrow(inf_all), "| sepsis recorded:", nrow(k),
    "| severe sepsis or septic shock:", pct(sum(k$sepsis_diag == 1), nrow(k)), "\n")
desc <- function(v) {
  tb <- table(k[[v]], k$sepsis_diag)
  p <- suppressWarnings(chisq.test(tb))$p.value
  if (any(suppressWarnings(chisq.test(tb))$expected < 5)) p <- fisher.test(tb, simulate.p.value = TRUE, B = 1e5)$p.value
  data.frame(variable = v, level = rownames(tb),
             sepsis = mapply(pct, tb[, "1"], rowSums(tb)), p = c(signif(p, 2), rep(NA, nrow(tb) - 1)))
}
set.seed(2024)
tab1 <- rbind(data.frame(variable = "All", level = "", sepsis = pct(sum(k$sepsis_diag == 1), nrow(k)), p = NA),
              desc("type_ep"), desc("profil"), desc("region"))
print(tab1, row.names = FALSE)
out$desc <- tab1

# ---- 2. unadjusted CIF of ICU death by sepsis status (analysis population) ----
inf <- an %>% filter(ils_j28 == 1) %>%
  mutate(t_post = pmax(dds - delai_inf, 0.5),
         st = ifelse(as.numeric(evol_rea) == 2 & t_post <= 28, 1, ifelse(t_post > 28, 0, 2)),
         profil = factor(profil_res, 1:4, c("S", "MDR", "XDR-PDR", "Non-classable")))
ik <- inf[!is.na(inf$sepsis_diag), ]
sf <- survfit(Surv(t_post, factor(st, 0:2)) ~ sepsis_diag, data = ik)
sm <- summary(sf, times = 28)
cif <- data.frame(sepsis = c("No", "Yes"), n = as.integer(table(ik$sepsis_diag)),
                  cif28 = sprintf("%.1f%% (%.1f-%.1f)", 100 * sm$pstate[, 2], 100 * sm$lower[, 2], 100 * sm$upper[, 2]))
cat("\nAnalysis population, infected:", nrow(inf), "| sepsis recorded:", nrow(ik), "\n"); print(cif, row.names = FALSE)
out$cif <- cif

# ---- 3. sensitivity: profile effect among infected, without / with sepsis ----
Xc <- "age10 + sexe + apache5 + charlson_sans_age + hospit_ant + ATB3Mois + chirurgie30j + proto_hygiene + pays_f"
ir <- inf %>% filter(!is.na(profil), profil != "Non-classable", !is.na(sepsis_diag)) %>%
  mutate(profil = droplevels(profil), evD = as.integer(st == 1), tt = pmin(t_post, 28))
cat("\nSensitivity sample (S, MDR, XDR-PDR, sepsis recorded):", nrow(ir), "| deaths:", sum(ir$evD), "\n")
f0 <- as.formula(paste("Surv(tt, evD) ~ profil +", Xc))
f1 <- as.formula(paste("Surv(tt, evD) ~ profil + sepsis_diag +", Xc))
m0 <- coxph(f0, data = ir, ties = "efron", cluster = centre, robust = TRUE)
m1 <- coxph(f1, data = ir, ties = "efron", cluster = centre, robust = TRUE)
ext <- function(m, model) {
  ci <- summary(m)$conf.int; co <- summary(m)$coefficients
  r <- grep("^profil|^sepsis", rownames(ci))
  data.frame(model = model, term = rownames(ci)[r],
             aCSHR = sprintf("%.2f (%.2f-%.2f)", ci[r, 1], ci[r, 3], ci[r, 4]),
             p = signif(co[r, ncol(co)], 2), row.names = NULL)
}
sens <- rbind(ext(m0, "Without sepsis"), ext(m1, "With sepsis at diagnosis"))
print(sens, row.names = FALSE)
out$sens <- sens
# contrast XDR-PDR vs MDR in both models
for (m in list(m0, m1)) {
  b <- coef(m); V <- vcov(m); L <- setNames(rep(0, length(b)), names(b))
  L["profilXDR-PDR"] <- 1; L["profilMDR"] <- -1
  est <- sum(L * b); se <- sqrt(as.numeric(t(L) %*% V %*% L))
  cat(sprintf("XDR-PDR vs MDR: %.2f (%.2f-%.2f), p=%.2g\n", exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se),
              2 * pnorm(-abs(est / se))))
}
saveRDS(out, file.path(PROJ, "tables", "supplementary", "sepsis_results.rds"))
