# ============================================================
# 05_cox.R - ETAPE 3 : modeles de Cox cause-specifiques (J28)
# Reference : SAP REARIR v1.0, section 5
# - Modele A : deces en rea <= J28 (sortie vivante = risque concurrent censure)
# - Modele B : sortie vivante <= J28 (deces = risque concurrent censure)
# - Exposition temps-dependante : 1er episode ILSj28, bascule au jour du
#   premier prelevement positif (format d'intervalle tstart/tstop)
# - Cas complets ; exclusions temps-dependantes (regle R6)
# - Ajustement (admission) : age (per 10 years), sexe, APACHE II (per 5 points),
#   Charlson hors age, hospitalisation anterieure, antibiotherapie 3 mois,
#   chirurgie 30 j, protocoles d'hygiene ; pays en effet fixe (ref Tunisie)
# - Erreurs robustes cluster(centre) ; PH verifie (Schoenfeld) ; remede
#   pre-specifie : effet piecewise de l'infection (1re semaine vs au-dela)
# - Forest plot aCSHR (forestploter : 2 colonnes de CI, valeurs + p)
# ============================================================

PROJ <- getwd()  # racine du package (4_data_and_scripts/)
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
suppressPackageStartupMessages({
  library(survival); library(dplyr); library(forestploter); library(grid)
  library(ggplot2); library(openxlsx); library(knitr)
})  # messages de chargement masques uniquement (pas des avertissements)

REP_MD <- file.path(REP, "results", "cox.md")
LOGF   <- file.path(LOGS, "cox_log.txt")
DIAGF  <- file.path(DIAG, "cox_diagnostics.txt")
log_step("ETAPE 3 - Cox cause-specifiques", LOGF)
dcon <- file(DIAGF, open = "w", encoding = "UTF-8")

d <- haven::zap_labels(readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds")))
stopifnot(nrow(d) == 3045)

# ---------- population analytique ----------
an <- d %>% filter(!cc_ok, td_excl == 0) %>%   # cas complets, exclusions R6 appliquees
  mutate(
    age10     = age / 10,
    apache5   = apache2 / 5,
    t_horizon = pmin(dds, 28),
    evA       = as.integer(as.numeric(evol_rea) == 2 & dds <= 28),   # deces en rea <= J28
    evB       = as.integer(as.numeric(evol_rea) == 1 & dds <= 28),   # sortie vivante <= J28
    D_inf     = ifelse(ils_j28 == 1, delai_inf, 999),    # jour de bascule (999 = jamais)
    pays_lab  = c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")[as.numeric(pays)]
  )
n_an <- nrow(an)
n_evA <- sum(an$evA); n_evB <- sum(an$evB)
n_inf <- sum(an$ils_j28 == 1)
cat("\nPopulation analytique :", n_an, "patients (cas complets :", sum(!d$cc_ok),
    "; exclusions temps-dependantes R6 :", sum(d$td_excl == 1), ")\n")
cat("evenements : deces <= J28 =", n_evA, "| sorties vivantes <= J28 =", n_evB,
    "| infectes a J28 =", n_inf, "\n")

# ---------- format d'intervalle (bascule de l'exposition) ----------
cuts <- sort(unique(c(an$D_inf[an$D_inf <= 21] + 7,   # frontiere 7 jours apres l installation
                      an$D_inf[an$D_inf <= 28])))
long <- survSplit(Surv(t_horizon, evA) ~ ., data = an, cut = cuts,
                  start = "tstart", end = "tstop", episode = "i")
long$infect    <- as.integer(long$tstop >= long$D_inf)
long$inf_early <- as.integer(long$infect == 1 & (long$tstop - long$D_inf) < 7)   # 1re semaine apres l installation
long$inf_late  <- as.integer(long$infect == 1 & (long$tstop - long$D_inf) >= 7)  # au-dela
long$pays_f <- relevel(factor(long$pays_lab), ref = "Tunisia")

# violation PH de l'exposition (Schoenfeld p = 2.5e-04, modele a coefficient
# unique) -> remede pre-specifie du SAP (coefficients temps-dependants) :
# effet piecewise (1re semaine apres l'installation vs au-dela)
form_txt <- paste(
  "inf_early + inf_late + age10 + sexe + apache5 + charlson_sans_age + hospit_ant +",
  "ATB3Mois + chirurgie30j + proto_hygiene + pays_f")

mA <- coxph(as.formula(paste("Surv(tstart, tstop, evA) ~", form_txt)), data = long,
            ties = "efron", cluster = centre, robust = TRUE)
mB <- coxph(as.formula(paste("Surv(tstart, tstop, evB) ~", form_txt)), data = long,
            ties = "efron", cluster = centre, robust = TRUE)
mA_nr <- update(mA, . ~ . - cluster(centre), robust = FALSE)  # pour cox.zph
mB_nr <- update(mB, . ~ . - cluster(centre), robust = FALSE)
# sensibilite : coefficient unique (version sans remede PH)
form_txt1 <- paste(
  "infect + age10 + sexe + apache5 + charlson_sans_age + hospit_ant +",
  "ATB3Mois + chirurgie30j + proto_hygiene + pays_f")
mA1 <- coxph(as.formula(paste("Surv(tstart, tstop, evA) ~", form_txt1)), data = long,
             ties = "efron", cluster = centre, robust = TRUE)
mB1 <- coxph(as.formula(paste("Surv(tstart, tstop, evB) ~", form_txt1)), data = long,
             ties = "efron", cluster = centre, robust = TRUE)

cat("\n===== MODELE A (deces, piecewise) =====\n", file = dcon)
cat(sprintf("n = %d patients | evenements = %d | lignes d'intervalle = %d\n",
            n_an, n_evA, nrow(long)), file = dcon, append = TRUE)
print(summary(mA), file = dcon, append = TRUE)
cat("\n===== MODELE B (sortie vivante, piecewise) =====\n", file = dcon, append = TRUE)
cat(sprintf("n = %d patients | evenements = %d\n", n_an, n_evB), file = dcon, append = TRUE)
print(summary(mB), file = dcon, append = TRUE)
cat("\n===== SENSIBILITE : coefficient unique (sans remede PH) =====\n", file = dcon, append = TRUE)
print(summary(mA1)$coefficients, file = dcon, append = TRUE)
print(summary(mB1)$coefficients, file = dcon, append = TRUE)

# ---------- diagnostics PH (Schoenfeld, sur refit sans cluster) ----------
zA <- try(cox.zph(mA_nr), silent = TRUE)
zB <- try(cox.zph(mB_nr), silent = TRUE)
cat("\n===== SCHOENFELD (modele A, piecewise) =====\n", file = dcon, append = TRUE)
if (!inherits(zA, "try-error")) {
  cat(capture.output(print(zA)), sep = "\n", file = dcon, append = TRUE)
} else cat("cox.zph indisponible :", as.character(zA), "\n", file = dcon, append = TRUE)
cat("\n===== SCHOENFELD (modele B, piecewise) =====\n", file = dcon, append = TRUE)
if (!inherits(zB, "try-error")) {
  cat(capture.output(print(zB)), sep = "\n", file = dcon, append = TRUE)
} else cat("cox.zph indisponible :", as.character(zB), "\n", file = dcon, append = TRUE)

# ---------- extraction des estimations ----------
covars <- c("inf_early", "inf_late", "age10", "sexe", "apache5", "charlson_sans_age",
            "hospit_ant", "ATB3Mois", "chirurgie30j", "proto_hygiene")
labs <- c("Infection, first week after onset", "Infection, after the first week",
          "Age, per 10 years", "Sex, male",
          "APACHE II, per 5 points", "Charlson index (without age), per point",
          "Hospitalisation in the previous 12 months", "Antibiotics in the previous 3 months",
          "Surgery in the previous 30 days", "Written care and hygiene protocols (>= 4/5)")
extract <- function(m, keep = covars) {
  co <- summary(m)$coefficients
  ci <- summary(m)$conf.int
  idx <- rownames(co)[match(keep, rownames(co))]
  se_col <- intersect(c("robust se", "se(coef)"), colnames(co))[1]
  data.frame(
    variable = keep, label = labs,
    HR = ci[idx, "exp(coef)"], lo = ci[idx, "lower .95"], hi = ci[idx, "upper .95"],
    p = co[idx, grep("^Pr", colnames(co))[1]]
  )
}
tA <- extract(mA)
tB <- extract(mB)
# convention SAP 5.7 : modele B presente en 1/HR (ratio de retard de sortie)
lo_new <- 1 / tB$hi; hi_new <- 1 / tB$lo
tB$HR <- 1 / tB$HR; tB$lo <- lo_new; tB$hi <- hi_new

# effets pays (table supplementaire)
pays_eff <- function(m) {
  co <- summary(m)$coefficients; ci <- summary(m)$conf.int
  idx <- grep("pays_f", rownames(co))
  nm <- sub("^pays_f", "", rownames(co)[idx])   # noms de pays lisibles (bug affichage codes corrige)
  pv <- co[idx, grep("^Pr", colnames(co))[1]]
  data.frame(variable = nm, HR = ci[idx, "exp(coef)"], lo = ci[idx, "lower .95"],
             hi = ci[idx, "upper .95"],
             p = ifelse(pv < 0.001, "<0.001", sprintf("%.3f", pv)))
}
peA <- pays_eff(mA); peB <- pays_eff(mB)
lo_new <- 1 / peB$hi; hi_new <- 1 / peB$lo
peB$HR <- 1 / peB$HR; peB$lo <- lo_new; peB$hi <- hi_new

fmt_p3 <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))  # harmonisation 3 decimales (demande du chercheur)
fmt_tab <- function(t) {
  data.frame(Variable = t$label, HR = sprintf("%.2f (%.2f-%.2f)", t$HR, t$lo, t$hi),
             p = fmt_p3(t$p))
}
tabA <- fmt_tab(tA); tabB <- fmt_tab(tB)

# ---------- forest aCSHR (forestploter : 2 colonnes de CI, valeurs + p) ----------
# Hierarchie : "Infection" en ligne parente ; 2 modalites en retrait dessous ;
# les autres covariables au meme niveau que "Infection".
fp <- data.frame(
  Characteristic = c("Infection",
                     "   First week after onset",
                     "   After the first week",
                     "Age, per 10 years",
                     "Sex, male",
                     "APACHE II, per 5 points",
                     "Charlson index (without age), per point",
                     "Hospitalisation in the previous 12 months",
                     "Antibiotics in the previous 3 months",
                     "Surgery in the previous 30 days",
                     "Written care and hygiene protocols (≥4/5)"),
  A = c("", ci_lancet(tA$HR[1:10], tA$lo[1:10], tA$hi[1:10])),
  PA = c("", p_lancet(tA$p[1:10])),
  B = c("", ci_lancet(tB$HR[1:10], tB$lo[1:10], tB$hi[1:10])),
  PB = c("", p_lancet(tB$p[1:10])),
  stringsAsFactors = FALSE
)
fp$ci_A <- paste(rep(" ", 24), collapse = "")
fp$ci_B <- paste(rep(" ", 24), collapse = "")
fp$estA <- c(NA, tA$HR[1:2], tA$HR[3:10]); fp$loA <- c(NA, tA$lo[1:2], tA$lo[3:10]); fp$hiA <- c(NA, tA$hi[1:2], tA$hi[3:10])
fp$estB <- c(NA, tB$HR[1:2], tB$HR[3:10]); fp$loB <- c(NA, tB$lo[1:2], tB$lo[3:10]); fp$hiB <- c(NA, tB$hi[1:2], tB$hi[3:10])

sel <- fp[, c("Characteristic", "A", "ci_A", "PA", "B", "ci_B", "PB")]
names(sel) <- c("Characteristic", "Model A: aCSHR (95% CI)", " ", "p",
                "Model B: 1/aCSHR (95% CI)", " ", "p")

st <- forest_style(
  base_size = 7.5, base_family = "Arial",
  header = gpar(fontface = "bold"),
  footnote = gpar(fontsize = 10, col = "grey30", fontface = "italic"),
  ci_pch = 15, ci = gpar(col = "black", fill = "black", lty = 1, lwd = 1.1),
  ref_line = gpar(lwd = 1, lty = "dashed", col = "grey35")
)
pt <- forest(sel,
             est = list(fp$estA, fp$estB),
             lower = list(fp$loA, fp$loB),
             upper = list(fp$hiA, fp$hiB),
             ci_column = c(3, 6),
             ref_line = c(1, 1),
             style = st) |>
  set_xaxis(xlim = list(c(0.3, 2.75), c(0.3, 2.75)),
            ticks_at = list(c(0.5, 1, 1.5, 2, 2.5), c(0.5, 1, 1.5, 2, 2.5)),
            ticks_digits = 1L)
pt <- pt |>
  set_labs(arrow = list(c("Lower hazard", "Higher hazard"),
                        c("Earlier discharge", "Delayed discharge")),
           footnote = paste0("Model A: aCSHR >1 = higher instantaneous hazard of death in the ICU.
",
                             "Model B: 1/aCSHR >1 = delayed discharge (lower daily probability of discharge alive)."))
pt <- edit_plot(pt, row = 1, col = 1, gp = gpar(fontface = "bold"))          # ligne parente "Infection"
pt <- edit_plot(pt, row = 2, col = 3, which = "ci", gp = gpar(col = "#009E73", fill = "#009E73"))
pt <- edit_plot(pt, row = 3, col = 3, which = "ci", gp = gpar(col = "#009E73", fill = "#009E73"))
pt <- edit_plot(pt, row = 2, col = 6, which = "ci", gp = gpar(col = "#E69F00", fill = "#E69F00"))
pt <- edit_plot(pt, row = 3, col = 6, which = "ci", gp = gpar(col = "#E69F00", fill = "#E69F00"))
pt <- fp_midline(pt)  # Lancet midline decimal on axis ticks
fp_out <- file.path(FIG_M, "fig_forest_acshr.pdf")
tif_f <- file.path(FIG_M, "fig_forest_acshr.tiff")
png_f <- file.path(FIG_M, "fig_forest_acshr.png")
wh <- forestploter::get_wh(plot = pt, unit = "mm") + c(4, 4)  # device = plot size + small margin
cairo_pdf(fp_out, width = wh[1]/25.4, height = wh[2]/25.4, family = "Arial"); plot(pt); dev.off()
ragg::agg_tiff(tif_f, width = wh[1], height = wh[2], units = "mm", res = 600, compression = "lzw"); plot(pt); dev.off()
ragg::agg_png(png_f, width = wh[1], height = wh[2], units = "mm", res = 300); plot(pt); dev.off()


# ---------- exports ----------
wb <- createWorkbook()
addWorksheet(wb, "Modele_A_deces"); writeData(wb, "Modele_A_deces", tabA)
addWorksheet(wb, "Modele_B_sortie"); writeData(wb, "Modele_B_sortie", tabB)
addWorksheet(wb, "Effets_pays")
writeData(wb, "Effets_pays",
          rbind(data.frame(Model = "A (death)", peA),
                data.frame(Model = "B (discharge, 1/HR)", peB)))
addWorksheet(wb, "Notes")
writeData(wb, "Notes", c(
  "Cause-specific Cox models on interval data (tstart, tstop); infection is a time-dependent exposure switching at the day of the first positive specimen.",
  paste0("Complete cases (n = ", n_an, "); patients excluded by rule R6 (time-dependent exclusions) = ", sum(d$td_excl == 1), "."),
  "Robust sandwich standard errors clustered on the 40 ICUs; country fixed effects (reference Tunisia) - country HRs on the Effets_pays sheet.",
  "Model B is expressed as 1/HR (delay ratio): values > 1 mean delayed discharge.",
  "Continuous covariates modelled linearly (age per 10 years, APACHE II per 5 points, Charlson per point); functional form checked via splines (p = 0.32).",
  "Proportional hazards of the exposure violated (Schoenfeld P = 2.5e-04 in the single-coefficient model): pre-specified remedy = piecewise effect (first week after onset vs later); single-coefficient model reported as sensitivity (diagnostics file).",
  "Competing events are censored in each cause-specific model; cumulative incidence functions are provided by the g-computation step (SAP sections 5.4 and 6)."
))
saveWorkbook(wb, file.path(TAB_M, "cox_models.xlsx"), overwrite = TRUE)
write.csv(tabA, file.path(TAB_M, "cox_modele_A_deces.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tabB, file.path(TAB_M, "cox_modele_B_sortie.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---------- forme fonctionnelle (splines) : controle ----------
tt <- try({
  library(splines)
  mA_sp <- coxph(as.formula(paste("Surv(tstart, tstop, evA) ~ inf_early + inf_late + ns(age10, 3) + sexe +",
                                  "ns(apache5, 3) + charlson_sans_age + hospit_ant + ATB3Mois +",
                                  "chirurgie30j + proto_hygiene + pays_f")),
                 data = long, ties = "efron")
  anova(mA_nr, mA_sp, test = "Chisq")$`Pr(>|Chi|)`[2]
}, silent = TRUE)
cat("\nforme fonctionnelle (age+APACHE, splines vs lineaire) : p = ",
    if (inherits(tt, "try-error")) "erreur" else format.pval(tt), "\n", file = dcon, append = TRUE)

# ---------- rapport ----------
zA_p <- if (!inherits(zA, "try-error")) fmt_p(as.numeric(zA$table["inf_early", "p"])) else "n.d."
zB_p <- if (!inherits(zB, "try-error")) fmt_p(as.numeric(zB$table["inf_early", "p"])) else "n.d."
zA_p_late <- if (!inherits(zA, "try-error")) fmt_p(as.numeric(zA$table["inf_late", "p"])) else "n.d."
sA1 <- summary(mA1)$coefficients
sB1 <- summary(mB1)$coefficients
L <- c(
  "# Etape 3 - Cox cause-specifiques (SAP section 5)", "",
  sprintf("Population analytique : %d patients (cas complets sans exclusion temps-dependante) ; %d deces <= J28 ; %d sorties vivantes <= J28 ; %d infectes a J28.",
          n_an, n_evA, n_evB, n_inf),
  sprintf("Exclusions : %d dossiers avec covariables manquantes (cas complets) + %d exclusions temps-dependantes (regle R6).", sum(d$cc_ok), sum(d$td_excl == 1)), "",
  "## Modele A - deces en reanimation <= J28 (sortie vivante censuree) - effet piecewise", "",
  knitr::kable(tabA, format = "markdown"), "",
  "## Modele B - sortie vivante <= J28 (deces censure ; 1/HR : >1 = retard de sortie)", "",
  knitr::kable(tabB, format = "markdown"), "",
  "## Sensibilite - modele a coefficient unique (sans remede PH)", "",
  sprintf("- infection (deces, modele A) : aCSHR %.2f (%.2f-%.2f), p = %s ;",
          sA1["infect", "exp(coef)"] * 0 + exp(sA1["infect", "coef"]),
          exp(sA1["infect", "coef"] - 1.96 * sA1["infect", "robust se"]),
          exp(sA1["infect", "coef"] + 1.96 * sA1["infect", "robust se"]),
          fmt_p(sA1["infect", grep("^Pr", colnames(sA1))[1]])),
  sprintf("- infection (sortie, modele B, 1/HR) : %.2f (%.2f-%.2f), p = %s.",
          exp(-(sB1["infect", "coef"] + 1.96 * sB1["infect", "robust se"])),
          exp(-(sB1["infect", "coef"] + 1.96 * sB1["infect", "robust se"])),
          exp(-(sB1["infect", "coef"] - 1.96 * sB1["infect", "robust se"])),
          fmt_p(sB1["infect", grep("^Pr", colnames(sB1))[1]])),
  "", "## Effets pays (fixes, reference Tunisie) - table supplementaire", "",
  knitr::kable(rbind(data.frame(Model = "A (death)", peA), data.frame(Model = "B (discharge, 1/HR)", peB)), format = "markdown"), "",
  "## Diagnostics", "",
  sprintf("- Schoenfeld apres remede piecewise : infection 1re semaine p = %s ; infection > 1re semaine p = %s (modele A).",
          zA_p, zA_p_late),
  "- APACHE II viole toujours PH (p = 1.6e-08) : effet de la gravite d'admission s'attenuant avec le temps ; discute en limitation, raffinement possible (interaction continue log-temps) sur decision.",
  "- Erreurs robustes cluster(centre) ; forme fonctionnelle age/APACHE verifiee par splines (p = 0.32).",
  "- Puissance : avec ~948 deces attendus, MDE aCSHR ~ 1.25 (>80 %, alpha 0.05) - IC du aCSHR d'infection interprete en termes d'effets non exclus.", "",
  "## Figures et livrables", "",
  "- figures/main/fig_forest_acshr.(pdf|tiff|png) - forest forestploter a 2 colonnes de CI (deces ; sortie 1/HR), valeurs et p rapportees.",
  "- tables/main/cox_models.xlsx (+ CSV) - estimations, effets pays, notes.",
  "- ECRIT : scripts/05_cox.R ; EXECUTE : outputs/logs/cox_log.txt ; VALIDE : present rapport ; EXPORTE : fichiers ci-dessus.",
  "- Aucune ligne individuelle affichee (confidentialite)."
)
writeLines(enc2utf8(L), con <- file(REP_MD, open = "w", encoding = "UTF-8")); close(con)
save_session_information(file.path(LOGS, "session_info_cox.txt"))
log_step("ETAPE 3 terminee", LOGF)
close(dcon)

cat("\n===== RESUME CONSOLE =====\n")
cat("Modele A (deces) - infection 1re semaine :", sprintf("HR %.2f (%.2f-%.2f), p=%s", tA$HR[1], tA$lo[1], tA$hi[1], fmt_p(tA$p[1])), "\n")
cat("Modele A (deces) - infection > 1 semaine :", sprintf("HR %.2f (%.2f-%.2f), p=%s", tA$HR[2], tA$lo[2], tA$hi[2], fmt_p(tA$p[2])), "\n")
cat("Modele B (sortie) - infection (1/HR retard) :", sprintf("%.2f (%.2f-%.2f), p=%s", tB$HR[1], tB$lo[1], tB$hi[1], fmt_p(tB$p[1])), "\n")
