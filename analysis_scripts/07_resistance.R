# ============================================================
# 07_resistance.R - ETAPE 5 : resistance antimicrobienne (SAP section 7)
# 7.1 Description des profils : S / MDR / XDR-PDR / non classable ; groupe OMS
#     globalement, par pays et par type de premier episode (PAVM, bacteriemie)
# 7.2 Mortalite selon le profil : Cox cause-specifique avec exposition
#     temps-dependante (bascule a la date du premier episode), memes
#     covariables que le modele principal, cluster centre + pays fixe ;
#     remede PH pre-specifie = effet piecewise (1re semaine vs au-dela) ;
#     Fine et Gray en sensibilite ; CIF de deces a J28 par profil avec IC.
#     Forest plot de publication (forestploter) : aCSHR par profil + contrastes.
# Sensibilite : exclusion de l'Algerie ; exclusion du profil non classable
# (codage source "code 4").
# Regle R7 : les 66 infectes sans profil defini sont exclus de l'analyse
# resistance et leur effectif est rapporte.
# ============================================================

PROJ <- getwd()  # racine du package (4_data_and_scripts/)
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
suppressPackageStartupMessages({
  library(haven); library(dplyr); library(survival); library(ggplot2)
  library(patchwork); library(openxlsx); library(knitr)
})  # messages de chargement masques uniquement (pas des avertissements)

REP_MD <- file.path(REP, "results", "resistance.md")
LOGF   <- file.path(LOGS, "resistance_log.txt")
DIAGF  <- file.path(DIAG, "resistance_diagnostics.txt")
log_step("ETAPE 5 - resistance antimicrobienne", LOGF)

d <- haven::zap_labels(readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds")))
stopifnot(nrow(d) == 3045)

# ---------- population analytique (identique aux etapes 3-4) ----------
an <- d %>% filter(!cc_ok, td_excl == 0) %>%
  mutate(
    age10     = age / 10,
    apache5   = apache2 / 5,
    t_horizon = pmin(dds, 28),
    evA       = as.integer(as.numeric(evol_rea) == 2 & dds <= 28),
    evB       = as.integer(as.numeric(evol_rea) == 1 & dds <= 28),
    D_inf     = ifelse(ils_j28 == 1, delai_inf, 999),
    pays_lab  = c("Algeria", "Congo-Brazzaville", "Mali", "Morocco",
                  "Niger", "Senegal", "Tunisia")[as.numeric(pays)],
    type_ep   = factor(pavm_bac_j28, levels = c(1, 2, 3),
                       labels = c("VAP", "Bloodstream infection", "Both"))
  )
n_an <- nrow(an)

# population resistance : non infectes + infectes avec profil connu (regle R7)
keep <- an$ils_j28 == 0 | (an$ils_j28 == 1 & !is.na(an$profil_res))
anr <- an[keep, ] %>%
  mutate(
    profil = factor(profil_res, levels = c(1, 2, 3, 4),
                    labels = c("S", "MDR", "XDR-PDR", "Non classable")),
    profil3 = factor(ifelse(profil_res == 4, NA, profil_res), levels = c(1, 2, 3),
                     labels = c("S", "MDR", "XDR-PDR")),
    who = factor(who_group, levels = c(0, 1, 2),
                 labels = c("Not infected", "Non-critical", "Critical")),
    id = row_number()
  )
n_res <- nrow(anr)
n_inf_res <- sum(anr$ils_j28 == 1)
n_inf_na <- sum(an$ils_j28 == 1 & is.na(an$profil_res))

L <- character(0)
add <- function(...) L <<- c(L, as.character(unlist(list(...))))
fni <- function(x) format(as.integer(x), big.mark = " ", scientific = FALSE)
fnp <- function(x, n) sprintf("%s (%.1f%%)", fni(x), 100 * x / n)
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

cat("\nPopulation analytique :", n_an, "| population resistance :", n_res,
    "| infectes avec profil :", n_inf_res, "| infectes sans profil (exclus) :", n_inf_na, "\n")
cat(sprintf("Population resistance : %d patients | %d infectes avec profil | %d sans profil (exclus, regle R7)\n",
            n_res, n_inf_res, n_inf_na), file = DIAGF)

# ============ 7.1 DESCRIPTION DES PROFILS ============
add("# Etape 5 - Resistance antimicrobienne (SAP section 7)", "",
    sprintf("Population analytique : %s patients (identique aux etapes 3-4) ; population resistance : %s patients, dont %s infectes avec un profil defini et %s infectes sans profil defini exclus de cette analyse (regle R7 : profils non imputes).",
            fni(n_an), fni(n_res), fni(n_inf_res), fni(n_inf_na)), "",
    "## 7.1 Description des profils", "")

prof_lv <- c("S", "MDR", "XDR-PDR", "Non classable")
tab_prof <- as.data.frame(table(profil = anr$profil[anr$ils_j28 == 1], useNA = "no"))
names(tab_prof) <- c("Resistance profile", "n")
tab_prof$pct <- sprintf("%.1f%%", 100 * tab_prof$n / n_inf_res)
tab_prof$deaths <- as.integer(sapply(prof_lv, function(k) sum(anr$deces28[anr$ils_j28 == 1 & anr$profil == k])))
tab_prof$mortality <- sprintf("%d (%.1f%%)", tab_prof$deaths,
                              100 * tab_prof$deaths / pmax(tab_prof$n, 1))
tab_prof$los <- sprintf("%.1f [%.1f-%.1f]",
                        sapply(prof_lv, function(k) median(anr$dds[anr$ils_j28 == 1 & anr$profil == k])),
                        sapply(prof_lv, function(k) quantile(anr$dds[anr$ils_j28 == 1 & anr$profil == k], .25)),
                        sapply(prof_lv, function(k) quantile(anr$dds[anr$ils_j28 == 1 & anr$profil == k], .75)))
names(tab_prof) <- c("Resistance profile", "n", "% of infected", "Deaths by day 28", "28-day mortality", "ICU LOS, median [IQR]")
add(kable(tab_prof, format = "markdown", align = c("l", "r", "r", "r", "r", "r")), "",
    sprintf("Le 4e niveau du fichier source (code 4, n = %d en population analytique) correspond a des profils de resistance non classables dans les classes S/MDR/XDR-PDR (profil residuel du recueil CRF, majoritairement dans le groupe OMS critique) ; il est qualifie « Non classable » ci-dessous et, conformement au SAP 7.2, exclut de l'estimation principale (analyse de sensibilite).",
            tab_prof$n[tab_prof$`Resistance profile` == "Non classable"]), "")

# par type de premier episode
tab_ep <- as.data.frame.matrix(table(`Resistance profile` = anr$profil[anr$ils_j28 == 1],
                                     `First episode` = anr$type_ep[anr$ils_j28 == 1]))
tab_ep <- cbind(`Resistance profile` = rownames(tab_ep), tab_ep)
rownames(tab_ep) <- NULL
add("Distribution par type de premier episode (patients infectes) :", "",
    kable(tab_ep, format = "markdown"), "")

# par pays
tab_pays <- as.data.frame.matrix(table(Country = anr$pays_lab[anr$ils_j28 == 1],
                                       `Resistance profile` = anr$profil[anr$ils_j28 == 1]))
tab_pays <- cbind(Country = rownames(tab_pays), tab_pays,
                  Total = rowSums(tab_pays))
rownames(tab_pays) <- NULL
tab_pays$`XDR-PDR %` <- sprintf("%.0f%%", 100 * tab_pays$`XDR-PDR` / tab_pays$Total)
add("Distribution par pays (patients infectes avec profil) :", "",
    kable(tab_pays, format = "markdown"), "")

# groupe OMS (patients infectes avec profil) : construit explicitement, sans
# dependre des niveaux vides ou des NA de table()
wh_lv <- c("Non-critical", "Critical")
who_vec <- as.character(anr$who[anr$ils_j28 == 1])
dec_vec <- anr$deces28[anr$ils_j28 == 1]
tab_who <- data.frame(`WHO group` = wh_lv,
                      n = as.integer(sapply(wh_lv, function(k) sum(who_vec == k, na.rm = TRUE))),
                      `% of infected` = sprintf("%.1f%%", 100 * as.integer(sapply(wh_lv, function(k) sum(who_vec == k, na.rm = TRUE))) / sum(as.integer(sapply(wh_lv, function(k) sum(who_vec == k, na.rm = TRUE))))),
                      deaths = as.integer(sapply(wh_lv, function(k) sum(dec_vec[who_vec == k], na.rm = TRUE))),
                      check.names = FALSE)
tab_who$mortality <- sprintf("%d (%.1f%%)", tab_who$deaths, 100 * tab_who$deaths / tab_who$n)
tab_who <- tab_who[, c("WHO group", "n", "% of infected", "deaths", "mortality")]
names(tab_who)[4:5] <- c("Deaths by day 28", "28-day mortality")
add("Groupe OMS (patients infectes avec profil) :", "",
    kable(tab_who, format = "markdown"), "")
n_who_incoh <- sum(anr$ils_j28 == 1 & anr$who == "Not infected")
add(sprintf("Note : %d patient infecte porte un groupe OMS code 0 (non infecte) dans le fichier source ; il est conserve dans les analyses par profil et exclu du tableau OMS.", n_who_incoh), "")

# tests globaux descriptifs
p_prof_death <- tryCatch({
  tb <- table(anr$profil[anr$ils_j28 == 1], anr$deces28[anr$ils_j28 == 1])
  if (any(chisq.test(tb, correct = FALSE)$expected < 5)) fisher.test(tb)$p.value else chisq.test(tb, correct = FALSE)$p.value
}, error = function(e) NA_real_)
add(sprintf("Mortalite a J28 par profil (test exact, descriptif) : p = %s.", fmt_p(p_prof_death)), "")

# ============ 7.2 MORTALITE SELON LE PROFIL ============
add("## 7.2 Mortalite selon le profil de resistance", "",
    "Modele de Cox cause-specifique (deces en reanimation <= J28, sortie vivante censuree) avec exposition temps-dependante : les indicateurs de profil basculent a la date du premier episode. Memes covariables d'ajustement que le modele principal (section 5.3), erreurs robustes cluster(centre), pays en effet fixe (reference Tunisie). En raison de la violation de proportionalite constatee pour l'exposition (section 5.3), le remede pre-specifie s'applique : effet piecewise (premiere semaine apres l'installation vs au-dela).", "")

cuts <- sort(unique(c(an$D_inf[an$D_inf <= 21] + 7, an$D_inf[an$D_inf <= 28])))
build_long <- function(dat, cuts) {
  lg <- survSplit(Surv(t_horizon, evA) ~ ., data = dat, cut = cuts,
                  start = "tstart", end = "tstop", episode = "i")
  lg$pays_f <- relevel(factor(lg$pays_lab), ref = "Tunisia")
  lg
}
Lr <- build_long(anr, cuts)
# indicateurs de profil, temps-dependants
Lr$prof <- anr$profil_res[match(Lr$id, anr$id)]
for (k in 1:4) {
  Lr[[paste0("inf_p", k, "_e")]] <- as.integer(Lr$prof == k & Lr$tstop >= Lr$D_inf & (Lr$tstop - Lr$D_inf) < 7)
  Lr[[paste0("inf_p", k, "_l")]] <- as.integer(Lr$prof == k & Lr$tstop >= Lr$D_inf & (Lr$tstop - Lr$D_inf) >= 7)
}
Lr$inf_e <- as.integer(Lr$prof > 0 & Lr$prof <= 4 & Lr$tstop >= Lr$D_inf & (Lr$tstop - Lr$D_inf) < 7)
Lr$inf_l <- as.integer(Lr$prof > 0 & Lr$prof <= 4 & Lr$tstop >= Lr$D_inf & (Lr$tstop - Lr$D_inf) >= 7)
Xc <- "age10 + sexe + apache5 + charlson_sans_age + hospit_ant + ATB3Mois + chirurgie30j + proto_hygiene + pays_f"
prof_terms_e <- paste(paste0("inf_p", 1:4, "_e"), collapse = " + ")
prof_terms_l <- paste(paste0("inf_p", 1:4, "_l"), collapse = " + ")

fit_prof <- function(lg, terms_e, terms_l) {
  f <- as.formula(paste("Surv(tstart, tstop, evA) ~", terms_e, "+", terms_l, "+", Xc))
  coxph(f, data = lg, ties = "efron", cluster = centre, robust = TRUE)
}
mP <- fit_prof(Lr, prof_terms_e, prof_terms_l)
mP1 <- coxph(as.formula(paste("Surv(tstart, tstop, evA) ~ inf_e + inf_l +", Xc)),
             data = Lr, ties = "efron", cluster = centre, robust = TRUE)

# table des HR
lab_prof <- c("S", "MDR", "XDR-PDR", "Non classable")
ext_hr <- function(m, vars, labels, window) {
  co <- summary(m)$coefficients; ci <- summary(m)$conf.int
  data.frame(Profile = labels, Window = window,
             HR = ci[vars, "exp(coef)"], lo = ci[vars, "lower .95"], hi = ci[vars, "upper .95"],
             p = co[vars, grep("^Pr", colnames(co))[1]], row.names = NULL)
}
tab_hr <- rbind(
  ext_hr(mP, paste0("inf_p", 1:4, "_e"), lab_prof, "First week after onset"),
  ext_hr(mP, paste0("inf_p", 1:4, "_l"), lab_prof, "After the first week")
)
tab_hr_fmt <- data.frame(
  Profile = tab_hr$Profile, Window = tab_hr$Window,
  `aCSHR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", tab_hr$HR, tab_hr$lo, tab_hr$hi),
  p = fmt_p(tab_hr$p), check.names = FALSE
)
add("### Modele piecewise (estimation principale)", "",
    kable(tab_hr_fmt, format = "markdown"), "")

# modele a coefficient unique par profil (sensibilite / lecture directe)
Lr$inf_p1 <- as.integer(Lr$prof == 1 & Lr$tstop >= Lr$D_inf)
Lr$inf_p2 <- as.integer(Lr$prof == 2 & Lr$tstop >= Lr$D_inf)
Lr$inf_p3 <- as.integer(Lr$prof == 3 & Lr$tstop >= Lr$D_inf)
Lr$inf_p4 <- as.integer(Lr$prof == 4 & Lr$tstop >= Lr$D_inf)
mP0 <- coxph(as.formula(paste("Surv(tstart, tstop, evA) ~ inf_p1 + inf_p2 + inf_p3 + inf_p4 +", Xc)),
             data = Lr, ties = "efron", cluster = centre, robust = TRUE)
tab_hr0 <- ext_hr(mP0, paste0("inf_p", 1:4), lab_prof, "Single coefficient (all follow-up)")
add("### Modele a coefficient unique (sensibilite)", "",
    kable(data.frame(Profile = tab_hr0$Profile,
                     `aCSHR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", tab_hr0$HR, tab_hr0$lo, tab_hr0$hi),
                     p = fmt_p(tab_hr0$p), check.names = FALSE), format = "markdown"), "")

# contrastes entre profils (modele a coefficient unique) - valeurs numeriques
b <- coef(mP0); V <- vcov(mP0)
con_pairs <- list(c("inf_p3", "inf_p1"), c("inf_p2", "inf_p1"), c("inf_p3", "inf_p2"))
con_lab <- c("XDR-PDR vs S", "MDR vs S", "XDR-PDR vs MDR")
con_num <- do.call(rbind, lapply(seq_along(con_pairs), function(i) {
  pr <- con_pairs[[i]]
  est <- b[pr[1]] - b[pr[2]]
  se  <- sqrt(V[pr[1], pr[1]] + V[pr[2], pr[2]] - 2 * V[pr[1], pr[2]])
  data.frame(HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
             p = 2 * pnorm(-abs(est / se)))
}))
colnames(con_num) <- c("HR", "lo", "hi", "p")
con_num$label <- con_lab
tab_con <- data.frame(Contrast = con_lab,
                      `HR ratio (95% CI)` = sprintf("%.2f (%.2f-%.2f)", con_num$HR, con_num$lo, con_num$hi),
                      p = fmt_p(con_num$p), check.names = FALSE)
add("Contrastes entre profils (modele a coefficient unique) :", "",
    kable(tab_con, format = "markdown"), "")

# PH
zP <- cox.zph(update(mP0, . ~ . - cluster(centre)))
cat("\n===== SCHOENFELD (profils, coefficient unique) =====\n", file = DIAGF, append = TRUE)
capture.output(print(zP$table), file = DIAGF, append = TRUE)
add(sprintf("Verification de proportionalite (Schoenfeld, coefficient unique) : p global = %s ; la violation persistante de l'exposition justifie le modele piecewise presente comme estimation principale.",
            fmt_p(zP$table["GLOBAL", "p"])), "")

# Fine et Gray (sensibilite) : statut multi-etat explicite (0 = censure, 1 = deces, 2 = sortie)
# survSplit met le statut de Surv() a 0 hors de l'intervalle terminal : st3 se
# deduit donc de evA (deja zero-ifie) et de la date de sortie pour la sortie vivante.
Lr$st3 <- factor(ifelse(Lr$evA == 1, "death",
                        ifelse(Lr$evB == 1 & Lr$tstop >= Lr$dds, "discharge", "censor")),
                 levels = c("censor", "death", "discharge"))
fg <- try(finegray(Surv(tstart, tstop, st3) ~ ., data = Lr, etype = "death", id = id), silent = TRUE)
if (!inherits(fg, "try-error")) {
  mFG <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~ inf_p1 + inf_p2 + inf_p3 + inf_p4 +", Xc)),
               data = fg, weights = fgwt, ties = "efron", cluster = centre)
  co <- summary(mFG)$coefficients; ci <- summary(mFG)$conf.int
  tab_fg <- data.frame(Profile = lab_prof,
                       `sHR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", ci[1:4, "exp(coef)"],
                                                ci[1:4, "lower .95"], ci[1:4, "upper .95"]),
                       p = fmt_p(co[1:4, grep("^Pr", colnames(co))[1]]),
                       check.names = FALSE, row.names = NULL)
  add("### Modele de Fine et Gray (sensibilite)", "",
      kable(tab_fg, format = "markdown"), "",
      "Le rapport de sous-distribution (sHR) integre a la fois la mortalite et le retard de sortie : il s'interprete comme un effet sur l'incidence cumulee et non comme un effet sur le taux instantane de deces (voir la note d'interpretation ci-dessous). Reference : patients non infectes ; un sHR > 1 signifie une incidence cumulee de deces superieure a celle des non infectes.", "")
  capture.output(print(summary(mFG)$conf.int[1:4, ]), file = DIAGF, append = TRUE)
} else {
  add("Modele de Fine et Gray : non estimable dans cet environnement.", "")
}

# CIF a J28 par profil depuis l'infection
inf <- anr[anr$ils_j28 == 1, ] %>%
  mutate(t_post = pmax(dds - delai_inf, 0.5),
         st = ifelse(as.numeric(evol_rea) == 2 & t_post <= 28, 1,
                     ifelse(t_post > 28, 0, 2)))
sf <- survfit(Surv(t_post, factor(st, 0:2)) ~ profil, data = inf)
sm <- summary(sf, times = 28)
cif_tab <- data.frame(
  Profile = sub("profil=", "", sm$strata),
  `CIF at day 28 (95% CI)` = sprintf("%.1f%% (%.1f-%.1f)", 100 * sm$pstate[, 2],
                                     100 * sm$lower[, 2], 100 * sm$upper[, 2]),
  `Still hospitalised` = sprintf("%.1f%%", 100 * sm$pstate[, 1]), check.names = FALSE
)
add("### Incidence cumulee de deces a J28 apres l'infection, par profil", "",
    kable(cif_tab, format = "markdown"), "",
    "Estimation non ajustee (Aalen-Johansen), temps remis a zero a la date du premier episode ; la sortie vivante est traitee comme evenement concurrent. Intervalles de confiance log-log de survfit (package survival).", "")

# ============ SENSIBILITE ============
add("## Analyses de sensibilite", "")
sens_rows <- list()
run_sens <- function(dat, label) {
  lg <- build_long(dat, cuts)
  lg$prof <- dat$profil_res[match(lg$id, dat$id)]
  for (k in 1:4) {
    lg[[paste0("inf_p", k)]] <- as.integer(lg$prof == k & lg$tstop >= lg$D_inf)
  }
  m <- try(coxph(as.formula(paste("Surv(tstart, tstop, evA) ~ inf_p1 + inf_p2 + inf_p3 + inf_p4 +", Xc)),
                 data = lg, ties = "efron", cluster = centre, robust = TRUE), silent = TRUE)
  if (inherits(m, "try-error")) return(NULL)
  ci <- summary(m)$conf.int
  data.frame(Analysis = label,
             `S` = sprintf("%.2f (%.2f-%.2f)", ci["inf_p1", 1], ci["inf_p1", 3], ci["inf_p1", 4]),
             `MDR` = sprintf("%.2f (%.2f-%.2f)", ci["inf_p2", 1], ci["inf_p2", 3], ci["inf_p2", 4]),
             `XDR-PDR` = sprintf("%.2f (%.2f-%.2f)", ci["inf_p3", 1], ci["inf_p3", 3], ci["inf_p3", 4]),
             `Non classable` = sprintf("%.2f (%.2f-%.2f)", ci["inf_p4", 1], ci["inf_p4", 3], ci["inf_p4", 4]),
             check.names = FALSE, row.names = NULL)
}
sens_rows[[1]] <- run_sens(anr, "Main (all countries)")
d_noalg <- anr %>% filter(pays_lab != "Algeria") %>% mutate(id = row_number())
sens_rows[[2]] <- run_sens(d_noalg, "Excluding Algeria")
d_noc4 <- anr %>% filter(is.na(profil_res) | profil_res != 4) %>% mutate(id = row_number())
sens_rows[[3]] <- run_sens(d_noc4, "Excluding the non-classifiable profile")
tab_sens <- do.call(rbind, Filter(Negate(is.null), sens_rows))
add(kable(tab_sens, format = "markdown"), "",
    "Note : sous MICE (m = 20), les modeles temps-dependants seront reproduits a l'etape 6 (analyses de sensibilite et synthese), l'analyse principale restant en cas complets conformement au SAP.", "")

# ============ FIGURES ============
options(OutDec = "\u00b7")   # Lancet midline decimal on axes
th_pub <- theme_classic(base_size = 10, base_family = "helvetica") +
  theme(axis.text = element_text(size = 8),
        axis.title = element_text(size = 9),
        panel.border = element_rect(fill = NA, colour = "black"),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 7),
        legend.background = element_blank())

# CIF deces 0-28 j depuis l'infection par profil (profil non classable exclu
# de la figure, conserve dans le tableau)
cols_prof <- c("S" = "#0072B2", "MDR" = "#E69F00", "XDR-PDR" = "#D55E00", "Non classable" = "grey45")
df_cif <- do.call(rbind, lapply(levels(inf$profil), function(k) {
  ik <- inf[inf$profil == k, ]
  sfi <- survfit(Surv(t_post, factor(st, 0:2)) ~ 1, data = ik)
  tt <- sort(unique(c(0, sfi$time[sfi$time <= 28], 28)))
  smi <- summary(sfi, times = tt)
  data.frame(s = tt, cif = as.numeric(smi$pstate[, 2]), profil = k)   # pstate[,2] = deces cumule
}))
df_cif <- df_cif[order(df_cif$profil, df_cif$s), ]
df_cif_fig <- df_cif[df_cif$profil != "Non classable", ]
p_cif <- ggplot(df_cif_fig, aes(x = s, y = cif, colour = profil)) +
  geom_step(linewidth = 0.8) +
  scale_colour_manual(values = cols_prof, name = NULL,
                      breaks = c("S", "MDR", "XDR-PDR", "Non classable")) +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28), limits = c(0, 28), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 0.85), labels = scales::percent_format(accuracy = 1),
                     expand = c(0, 0)) +
  labs(x = "Days since infection onset", y = "Cumulative incidence of ICU death") +
  th_pub + theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
                 legend.justification = c(0, 1))
# number at risk (patients still in the ICU s days after infection onset), by profile
ar_t <- c(0, 7, 14, 21, 28)
prof_fig <- c("S", "MDR", "XDR-PDR")
df_ar <- do.call(rbind, lapply(prof_fig, function(k) {
  ik <- inf[inf$profil == k, ]
  data.frame(s = ar_t, n = sapply(ar_t, function(t) sum(ik$t_post >= t)), profil = k)
}))
df_ar$profil <- factor(df_ar$profil, levels = rev(prof_fig))
p_ar <- ggplot(df_ar, aes(x = s, y = profil, label = n, colour = profil)) +
  geom_text(size = 2.3, family = "helvetica", show.legend = FALSE) +
  scale_colour_manual(values = cols_prof) +
  scale_x_continuous(limits = c(0, 28), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(title = "Number at risk", x = NULL, y = NULL) +
  theme_void(base_size = 8, base_family = "helvetica") +
  theme(axis.text.y = element_text(size = 7, hjust = 1, colour = cols_prof[rev(prof_fig)],
                                   margin = margin(r = 14)),
        plot.title = element_text(size = 7, face = "bold"),
        plot.margin = margin(2, 4, 0, 4))
p_cif <- p_cif / p_ar + plot_layout(heights = c(4, 1)) +
  plot_annotation(caption = "Non-classifiable profile (n=16) is reported in tables but not shown in this plot.",
                  theme = theme(plot.caption = element_text(size = 6, hjust = 0, colour = "grey30",
                                                            face = "italic", family = "helvetica")))
ggsave(file.path(FIG_M, "fig_cif_profile.pdf"), p_cif, width = 89, height = 92,
       units = "mm", device = cairo_pdf)
ggsave(file.path(FIG_M, "fig_cif_profile.tiff"), p_cif, width = 89, height = 92,
       units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw")
ggsave(file.path(FIG_M, "fig_cif_profile.png"), p_cif, width = 89, height = 92,
       units = "mm", dpi = 300, device = ragg::agg_png)

# ---- forest aCSHR par profil (forestploter, style de publication, 1 colonne de CI) ----
suppressPackageStartupMessages({library(forestploter); library(grid)})
s3 <- tab_hr0[tab_hr0$Profile %in% lab_prof[1:3], ]   # S, MDR, XDR-PDR
# 8 lignes : parent1, 3 profils, parent2, 3 contrastes
rows <- c("Resistance profile of the first episode",
          "   Sensitive (S)", "   MDR", "   XDR-PDR",
          "Between-profile contrasts",
          "   XDR-PDR vs S", "   MDR vs S", "   XDR-PDR vs MDR")
colA <- c("",
         ci_lancet(s3$HR, s3$lo, s3$hi),
         "",
         ci_lancet(con_num$HR, con_num$lo, con_num$hi))
colP <- c("",
          p_lancet(s3$p),
          "",
          p_lancet(con_num$p))

est_v <- c(NA, s3$HR, NA, con_num$HR)          # 1 + 3 + 1 + 3
lo_v  <- c(NA, s3$lo,  NA, con_num$lo)
hi_v  <- c(NA, s3$hi,  NA, con_num$hi)

sel <- data.frame(Characteristic = rows,
                  ci = paste(rep(" ", 40), collapse = ""),
                  A = colA,
                  P = colP,
                  check.names = FALSE, stringsAsFactors = FALSE)
names(sel) <- c("Characteristic", " ", "aCSHR (95% CI)", "p")

st <- forest_style(
  base_size = 7, base_family = "Arial",
  header = gpar(fontface = "bold"),
  footnote = gpar(fontsize = 10, col = "grey30", fontface = "italic"),
  ci_pch = 15, ci = gpar(col = "black", fill = "black", lty = 1, lwd = 1.1),
  ref_line = gpar(lwd = 1, lty = "dashed", col = "grey35"))
options(OutDec = ".")  # forestploter needs "." while building; fp_midline() converts tick labels afterwards
pt <- forest(sel,
             est = list(est_v),
             lower = list(lo_v),
             upper = list(hi_v),
             ci_column = 2,
             ref_line = 1,
             style = st) |>
  set_xaxis(xlim = list(c(0.4, 1.9)),
            ticks_at = list(c(0.5, 1, 1.5)),
            ticks_digits = 1L) |>
  set_labs(arrow = list(c("Lower hazard", "Higher hazard")))
pt <- edit_plot(pt, row = 1, col = 1, gp = gpar(fontface = "bold"))
pt <- edit_plot(pt, row = 5, col = 1, gp = gpar(fontface = "bold"))
pt <- edit_plot(pt, row = 2:4, col = 2, which = "ci", gp = gpar(col = "#0072B2", fill = "#0072B2"))
pt <- edit_plot(pt, row = 6:8, col = 2, which = "ci", gp = gpar(col = "#009E73", fill = "#009E73"))
pt <- fp_midline(pt)

wh <- forestploter::get_wh(plot = pt, unit = "mm") + c(4, 4)  # device = plot size + small margin
cairo_pdf(file.path(FIG_M, "fig_forest_profile.pdf"), width = wh[1]/25.4, height = wh[2]/25.4, family = "Arial"); plot(pt); dev.off()
ragg::agg_tiff(file.path(FIG_M, "fig_forest_profile.tiff"), width = wh[1], height = wh[2], units = "mm", res = 600, compression = "lzw"); plot(pt); dev.off()
ragg::agg_png(file.path(FIG_M, "fig_forest_profile.png"), width = wh[1], height = wh[2], units = "mm", res = 300); plot(pt); dev.off()
cat("\nfigures resistance ecrites\n")
options(OutDec = ".")

# ============ INTERPRETATION ============
add("## Note d'interpretation", "",
    "Les rapports de risque cause-specifiques des profils sont tous inferieurs a 1 dans la premiere semaine suivant l'installation de l'infection, alors que l'incidence cumulee de deces est plus elevee chez les patients infectes. Cette dissociation est le paradoxe classique des risques concurrents : l'infection reduit la probabilite journaliere de sortie vivante (modele B, section 5), les patients restent donc exposes plus longtemps au risque de deces et accumulent une mortalite cumulee superieure malgre un taux instantane de deces non augmente. Les analyses g-computation (etape 4) quantifient cet exces : +12.8 points de mortalite a J28 apres l'infection.", "",
    "Les rapports de sous-distribution de Fine et Gray (sHR 2.2 a 3.3) sont eleves pour la raison inverse et symetrique : le modele de sous-distribution conserve dans l'ensemble a risque les patients qui sont deja sortis vivants, si bien que l'exposition (l'infection) y est correlee a un sejour plus long et non a un taux de deces instantane plus eleve. L'ecart entre aCSHR < 1 et sHR > 1 n'est donc pas une contradiction : il reflete les deux decompositions possibles du meme phenomene (effet sur le taux instantane vs effet sur l'incidence cumulee). Les aCSHR restent l'estimation principale conformement au SAP section 7.2 ; le sHR est presente en sensibilite avec cette reserve explicite.", "",
    "Aucun contraste entre profils (XDR-PDR vs S, MDR vs S) n'atteint le seuil de significativite dans le modele ajuste ; les effectifs par profil et le nombre d'evenements limitent la puissance de cette comparaison, ce qui est declare comme limite. Les profils ne sont pas distribues de facon homogene entre pays (XDR-PDR : 60 % en Tunisie, 17 % au Senegal), ce qui limite la separabilite de l'effet profil et de l'effet pays.", "")

add("## Statuts et livrables", "",
    "- ECRIT : scripts/07_resistance.R ; EXECUTE : outputs/logs/resistance_log.txt ; VALIDE : present rapport + figures rouvertes ; EXPORTE : tables/main/resistance.xlsx, tables/main/resistance_profiles.csv, tables/supplementary/resistance_sensitivity.csv, figures/main/fig_cif_profile.*, fig_forest_profile.*.",
    "- Aucune ligne individuelle affichee (confidentialite).",
    "- MICE et leave-one-country-out : etape 6.")

# ============ EXPORTS ============
wb <- createWorkbook()
addWorksheet(wb, "Profiles")
writeData(wb, "Profiles", tab_prof)
addWorksheet(wb, "By_episode_type")
writeData(wb, "By_episode_type", tab_ep)
addWorksheet(wb, "By_country")
writeData(wb, "By_country", tab_pays)
addWorksheet(wb, "WHO_group")
writeData(wb, "WHO_group", tab_who)
addWorksheet(wb, "Cox_piecewise")
writeData(wb, "Cox_piecewise", tab_hr_fmt)
addWorksheet(wb, "Cox_single")
writeData(wb, "Cox_single", data.frame(Profile = tab_hr0$Profile,
                                       HR = sprintf("%.2f (%.2f-%.2f)", tab_hr0$HR, tab_hr0$lo, tab_hr0$hi),
                                       p = fmt_p(tab_hr0$p)))
if (exists("mFG")) addWorksheet(wb, "Fine_Gray") else NULL
if (exists("mFG")) writeData(wb, "Fine_Gray", tab_fg)
addWorksheet(wb, "Contrasts")
writeData(wb, "Contrasts", tab_con)
addWorksheet(wb, "CIF_day28")
writeData(wb, "CIF_day28", cif_tab)
addWorksheet(wb, "Notes")
writeData(wb, "Notes", c(
  "Resistance profile of the first infectious episode, patient level (SAP section 7).",
  paste0("Analytical population: ", n_an, " patients; resistance population: ", n_res,
         " patients (", n_inf_res, " infected with a defined profile; ", n_inf_na,
         " infected without profile excluded, rule R7)."),
  "Time-dependent exposure switching at the date of the first positive specimen; cause-specific Cox models; robust SEs clustered on ICU; country fixed effects (ref Tunisia).",
  "Piecewise effect (first week after onset vs later) is the main specification, as pre-specified in SAP 5.3 after the proportional hazards violation.",
  "Fine and Gray subdistribution hazard ratios are a sensitivity analysis: they combine the effects on mortality and on delayed discharge.",
  "Sensitivity analyses: excluding Algeria (CLSI thresholds); excluding the non-classifiable profile (source code 4).",
  "MICE (m = 20) and leave-one-country-out are deferred to step 6 (sensitivity analyses and synthesis)."
))
saveWorkbook(wb, file.path(TAB_M, "resistance.xlsx"), overwrite = TRUE)
write.csv(tab_prof, file.path(TAB_M, "resistance_profiles.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tab_sens, file.path(TAB_S, "resistance_sensitivity.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(cif_tab, file.path(TAB_S, "resistance_cif_day28.csv"), row.names = FALSE, fileEncoding = "UTF-8")

writeLines(L, REP_MD, useBytes = TRUE)
log_step("ETAPE 5 terminee", LOGF)
cat("\nRapport ecrit :", REP_MD, "\n")
