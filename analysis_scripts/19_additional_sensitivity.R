# ============================================================
# 19_additional_sensitivity.R - REARIR : analyses complementaires (exploratoires, ajoutees
# apres le SAP v1.0)
#  (1) E-values de l'exces de mortalite a J28 chez les infectes (estimand E4) ;
#      supplement, Table S13 (vii)
#  (2) ajustement supplementaire sur le diagnostic d'admission (10 categories) ;
#      supplement, Table S13 (iv)
#  (3) Cox a exposition fixe ("ever infected") compare a l'exposition dependante du temps,
#      pour illustrer le biais de temps immortel
# Prerequis : 06_gcomp.R deja execute (tables/main/gcomp_results.csv et gcomp_curves.csv).
# A lancer depuis la racine du depot : Rscript analysis_scripts/19_additional_sensitivity.R
# ============================================================
suppressPackageStartupMessages({library(survival); library(dplyr)})
PROJ <- getwd()
OUT  <- file.path(PROJ, "tables", "supplementary")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

d <- haven::zap_labels(readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds")))
stopifnot(nrow(d) == 3045)

# ---------- (1) E-values (VanderWeele et Ding 2017) ----------
# Rapport des incidences cumulees de deces a J28 apres l'infection, scenario histoire naturelle
# versus infection evitee (g-computation, 06_gcomp.R) ; borne : incidence sous infection evitee
# + borne inferieure de l'IC 95 % de l'exces.
evalue <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
cur <- read.csv(file.path(PROJ, "tables", "main", "gcomp_curves.csv"))
res <- read.csv(file.path(PROJ, "tables", "main", "gcomp_results.csv"))
p_nh <- cur$value[cur$estimand == "E4_mortality" & cur$x == 28 & cur$scenario == "Natural history"]
p_ip <- cur$value[cur$estimand == "E4_mortality" & cur$x == 28 & cur$scenario == "Infection prevented"]
ci   <- res$CI95[grepl("^E4 Excess mortality", res$Estimand)]
lo   <- as.numeric(sub(" to .*", "", ci)) / 100
# rapports calcules sur les pourcentages publies (une decimale), comme dans le supplement
p_nh <- round(100 * p_nh, 1) / 100; p_ip <- round(100 * p_ip, 1) / 100
rr_pt <- p_nh / p_ip
rr_lo <- (p_ip + lo) / p_ip
ev <- data.frame(
  Quantity  = c(sprintf("Point estimate (%.1f%% vs %.1f%%)", 100 * p_nh, 100 * p_ip),
                "Lower confidence limit of the excess"),
  Risk_ratio = round(c(rr_pt, rr_lo), 2),
  E_value    = round(evalue(c(rr_pt, rr_lo)), 2))
print(ev, row.names = FALSE)
write.csv(ev, file.path(OUT, "evalues_E4.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---------- population et format d'intervalle identiques a 05_cox.R ----------
an <- d %>% filter(!cc_ok, td_excl == 0) %>%
  mutate(age10 = age / 10, apache5 = apache2 / 5, t_horizon = pmin(dds, 28),
         evA = as.integer(as.numeric(evol_rea) == 2 & dds <= 28),
         evB = as.integer(as.numeric(evol_rea) == 1 & dds <= 28),
         D_inf = ifelse(ils_j28 == 1, delai_inf, 999),
         inf0  = as.integer(ils_j28 == 1),
         pays_f = relevel(factor(c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger",
                                   "Senegal", "Tunisia")[as.numeric(pays)]), ref = "Tunisia"))
cov <- paste("age10 + sexe + apache5 + charlson_sans_age + hospit_ant + ATB3Mois +",
             "chirurgie30j + proto_hygiene + pays_f")
split_long <- function(a) {
  cuts <- sort(unique(c(a$D_inf[a$D_inf <= 21] + 7, a$D_inf[a$D_inf <= 28])))
  l <- survSplit(Surv(t_horizon, evA) ~ ., data = a, cut = cuts, start = "tstart", end = "tstop")
  l$infect    <- as.integer(l$tstop >= l$D_inf)
  l$inf_early <- as.integer(l$infect == 1 & (l$tstop - l$D_inf) < 7)
  l$inf_late  <- as.integer(l$infect == 1 & (l$tstop - l$D_inf) >= 7)
  l
}
fit <- function(lhs, rhs, dat) coxph(as.formula(paste(lhs, "~", rhs)), data = dat,
                                     ties = "efron", cluster = centre, robust = TRUE)
hr <- function(m, term, inverse = FALSE) {
  ci <- summary(m)$conf.int[term, c(1, 3, 4)]
  if (inverse) ci <- 1 / ci[c(1, 3, 2)]
  sprintf("%.2f (%.2f-%.2f)", ci[1], ci[2], ci[3])
}

# ---------- (2) ajustement supplementaire sur le diagnostic d'admission ----------
an_dx <- an %>% filter(!is.na(diagnostic1)) %>% mutate(dx_f = factor(diagnostic1))
long_dx <- split_long(an_dx)
rhs_dx <- paste("inf_early + inf_late +", cov, "+ dx_f")
mA_dx <- fit("Surv(tstart, tstop, evA)", rhs_dx, long_dx)
mB_dx <- fit("Surv(tstart, tstop, evB)", rhs_dx, long_dx)
dx <- data.frame(
  Model = c("A (ICU death), aCSHR", "B (discharge alive), 1/aCSHR (delay ratio)"),
  First_week  = c(hr(mA_dx, "inf_early"), hr(mB_dx, "inf_early", inverse = TRUE)),
  After_first_week = c(hr(mA_dx, "inf_late"), hr(mB_dx, "inf_late", inverse = TRUE)))
cat(sprintf("\nAdmission diagnosis adjustment: n = %d\n", nrow(an_dx)))
print(dx, row.names = FALSE)
write.csv(dx, file.path(OUT, "cox_admission_diagnosis.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---------- (3) exposition fixe versus exposition dependante du temps ----------
long <- split_long(an)
nv <- data.frame(
  Outcome = c("ICU death, aCSHR", "Discharge alive, aCSHR"),
  Fixed_exposure = c(hr(fit("Surv(t_horizon, evA)", paste("inf0 +", cov), an), "inf0"),
                     hr(fit("Surv(t_horizon, evB)", paste("inf0 +", cov), an), "inf0")),
  Time_dependent_single_coefficient =
    c(hr(fit("Surv(tstart, tstop, evA)", paste("infect +", cov), long), "infect"),
      hr(fit("Surv(tstart, tstop, evB)", paste("infect +", cov), long), "infect")))
cat(sprintf("\nFixed versus time-dependent exposure: n = %d, infected = %d\n", nrow(an), sum(an$inf0)))
print(nv, row.names = FALSE)
write.csv(nv, file.path(OUT, "cox_fixed_vs_time_dependent.csv"), row.names = FALSE, fileEncoding = "UTF-8")
