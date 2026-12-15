# ============================================================
# 15_descriptive_infections.R - descriptive items restored from the original study report (Draft 8):
# VAP among ventilated patients, single episodes, comorbidity, time to infection, infection types
# (appendix SR1). Run from the package root.
# ============================================================
suppressPackageStartupMessages(library(dplyr))
d <- haven::zap_labels(readRDS("bdd_anonymisee_reproduction.rds"))
cat("n =", nrow(d), "\n")
cat("\n-- VAP among ventilated > 48 h\n")
v <- d %>% filter(vm48h == 1)
cat("ventilated >48h:", nrow(v), sprintf("(%.1f%% of admissions)", 100 * nrow(v) / nrow(d)),
    "| with VAP:", sum(v$pavm == 1, na.rm = TRUE), sprintf("(%.1f%%)", 100 * mean(v$pavm == 1, na.rm = TRUE)), "\n")
pv <- d %>% filter(pavm == 1)
cat("VAP patients:", nrow(pv), "| single episode:", sum(pv$n_pavm == 1, na.rm = TRUE), sprintf("(%.1f%%)", 100 * mean(pv$n_pavm == 1, na.rm = TRUE)),
    "| episodes:", sum(pv$n_pavm, na.rm = TRUE), "\n")
cat("\n-- BSI type (patients with ICU-acquired BSI)\n")
b <- d %>% filter(bacteriemie == 1)
print(table(b$type_bacteriemie, useNA = "ifany")); print(round(100 * prop.table(table(b$type_bacteriemie)), 1))
cat("CLABSI patients:", sum(b$clabsi == 1, na.rm = TRUE), "\n")
cat("\n-- Comorbidity\n")
cat("Charlson (without age) >= 1:", sum(d$charlson_sans_age >= 1, na.rm = TRUE), sprintf("(%.1f%%)", 100 * mean(d$charlson_sans_age >= 1, na.rm = TRUE)),
    "| missing", sum(is.na(d$charlson_sans_age)), "\n")
cat("\n-- Time from hospital to ICU admission (days)\n")
h <- as.numeric(as.Date(d$date_ent_rea_d) - as.Date(d$date_ent_hop_d))
print(summary(h)); cat("median (IQR):", quantile(h, c(.5, .25, .75), na.rm = TRUE), "| missing", sum(is.na(h)), "\n")
cat("\n-- Infection by status (any, whole stay) and crude ICU mortality\n")
cat("infected whole stay:", sum(d$ils == 1, na.rm = TRUE), "| VAP only", sum(d$pavm == 1 & d$bacteriemie != 1, na.rm = TRUE),
    "| BSI only", sum(d$bacteriemie == 1 & d$pavm != 1, na.rm = TRUE), "| both", sum(d$pavm == 1 & d$bacteriemie == 1, na.rm = TRUE), "\n")
cat("crude ICU mortality infected (whole stay):", sprintf("%.1f%%", 100 * mean(d$evol_rea[d$ils == 1] == 2)),
    "| not infected:", sprintf("%.1f%%", 100 * mean(d$evol_rea[d$ils != 1] == 2)), "\n")
cat("time from ICU admission to first infection, median (IQR):", quantile(d$delai_rea_inf[d$ils == 1], c(.5, .25, .75), na.rm = TRUE), "\n")
cat("\n-- WHO criticality of first-episode pathogen\n")
print(table(d$who_group, useNA = "ifany"))
