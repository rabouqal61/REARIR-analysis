# ============================================================
# 03_descriptive.R - ETAPE 1 : analyses descriptives
# Reference : SAP REARIR v1.0, section 3
# Table 1 (centres, n = 40) ; Table 2 (patients, par ILSj28) ;
# descriptif landmark J3 ; recidives ; delai et sepsis au diagnostic.
# Conventions : references/conventions.md (point decimal, SMD + p descriptives,
# lignes Missing, mediane [IQR] ou moyenne (SD) selon la distribution).
# ============================================================

PROJ <- getwd()  # racine du package (4_data_and_scripts/)
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
suppressPackageStartupMessages({
  library(haven); library(dplyr); library(knitr); library(openxlsx)
})  # messages de chargement masques uniquement (pas des avertissements)

REP_MD <- file.path(REP, "results", "descriptif.md")
LOGF   <- file.path(LOGS, "descriptif_log.txt")
log_step("ETAPE 1 - analyses descriptives", LOGF)

# helpers de renommage robuste aux accents (comme en preparation)
pick <- function(dd, pattern) {
  n <- names(dd); hit <- n[grepl(pattern, n)]
  if (length(hit) != 1) stop("pick('", pattern, "') -> [", paste(hit, collapse = " | "), "]")
  hit
}
ren <- function(dd, map) {
  for (pat in names(map)) {
    hit <- pick(dd, pat)
    if (hit != map[[pat]]) names(dd)[which(names(dd) == hit)] <- map[[pat]]
  }
  dd
}

d <- readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds"))
stopifnot(nrow(d) == 3045, sum(d$ils_j28 == 1) == 584, sum(d$deces28) == 945)

L <- character(0)
add <- function(...) L <<- c(L, as.character(unlist(list(...))))

# ---------- helpers de presentation (conventions du skill) ----------
fni <- function(x) format(as.integer(x), big.mark = " ", scientific = FALSE)
fnp <- function(x, n) sprintf("%d (%.1f%%)", x, 100 * x / n)
fmt_mIQR <- function(x, dg = 0) sprintf("%.*f [%.*f-%.*f]", dg, median(x, na.rm = TRUE), dg, quantile(x, .25, na.rm = TRUE), dg, quantile(x, .75, na.rm = TRUE))
fmt_mSD  <- function(x, dg = 1) sprintf("%.*f (%.*f)", dg, mean(x, na.rm = TRUE), dg, sd(x, na.rm = TRUE))
p_chiq <- function(x, g) {
  tb <- table(g, x, useNA = "no")
  if (nrow(tb) < 2 || ncol(tb) < 2) return(NA_real_)
  e <- suppressWarnings(chisq.test(tb, correct = FALSE)$expected)
  if (any(e < 5, na.rm = TRUE)) as.numeric(fisher.test(tb)$p.value) else as.numeric(chisq.test(tb, correct = FALSE)$p.value)
}

# ================= TABLE 2 : patients par statut infectieux J28 ==============
g <- factor(ifelse(d$ils_j28 == 1, "Infection J28", "No infection J28"), levels = c("No infection J28", "Infection J28"))
n_tot <- nrow(d); n0 <- sum(g == "No infection J28"); n1 <- sum(g == "Infection J28")

num_vars <- c("age", "apache2", "charlson_sans_age", "dds")
sym <- character(0)  # decision scientifique : age et scores de severite en mediane [IQR] (norme reanimation) ; supplant la regle d'asymetrie du skill
cat("\nVariables continues resumees en moyenne (SD) :", paste(sym, collapse = ", "),
    "| mediane [IQR] :", paste(setdiff(num_vars, sym), collapse = ", "), "\n")

t2 <- list()
row_num <- function(v, lab) {
  x <- d[[v]]
  if (v %in% sym) { s_tot <- fmt_mSD(x); s0 <- fmt_mSD(x[g == "No infection J28"]); s1 <- fmt_mSD(x[g == "Infection J28"]); stat <- "mean (SD)" }
  else            { s_tot <- fmt_mIQR(x); s0 <- fmt_mIQR(x[g == "No infection J28"]); s1 <- fmt_mIQR(x[g == "Infection J28"]); stat <- "median [IQR]" }
  p <- if (v %in% sym) t.test(x ~ g, var.equal = FALSE)$p.value else wilcox.test(x ~ g)$p.value
  data.frame(Variable = lab, Level = paste0(stat, " (", ifelse(v %in% sym, "Welch t", "Wilcoxon"), ")"),
             Overall = s_tot, NoInfection = s0, Infection = s1,
             Missing = sum(is.na(x)), p = fmt_p(p))
}
row_cat <- function(v, lab, levels_map = NULL) {
  x <- if (is.null(levels_map)) as.factor(d[[v]]) else factor(d[[v]], levels = levels_map[[1]], labels = levels_map[[2]])
  tb <- table(x, g, useNA = "no")
  p <- p_chiq(d[[v]], g)
  out <- data.frame(Variable = lab, Level = levels(droplevels(x)), Overall = "", NoInfection = "", Infection = "",
                    Missing = NA_integer_, p = fmt_p(p), stringsAsFactors = FALSE)
  out$Missing[1] <- sum(is.na(x))
  for (lv in levels(droplevels(x))) {
    i <- which(out$Level == lv)
    out$Overall[i] <- fnp(sum(x == lv, na.rm = TRUE), n_tot)
    out$NoInfection[i] <- fnp(sum(x == lv & g == "No infection J28", na.rm = TRUE), n0)
    out$Infection[i]   <- fnp(sum(x == lv & g == "Infection J28", na.rm = TRUE), n1)
  }
  # variable binaire 0/1 -> une seule ligne "Yes" (convention Table 1)
  if (nrow(out) == 2 && all(out$Level %in% c("0", "1"))) {
    out <- out[out$Level == "1", ]; out$Level <- "Yes"
  }
  out$Missing[is.na(out$Missing)] <- ""
  out
}
t2 <- rbind(
  row_num("age", "Age, years"),
  row_cat("sexe", "Sex, male"),
  row_num("apache2", "APACHE II score"),
  row_num("charlson_sans_age", "Charlson comorbidity index (without age)"),
  row_cat("hospit_ant", "Hospitalisation in the previous 12 months"),
  row_cat("ATB3Mois", "Antibiotics in the previous 3 months"),
  row_cat("chirurgie30j", "Surgery in the previous 30 days"),
  row_cat("proto_hygiene", "Written care and hygiene protocols (>= 4/5)"),
  row_cat("diagnostic1", "Main ICU admission diagnosis",
          list(1:10, c("Neurologic", "Trauma", "Severe sepsis/septic shock", "Respiratory", "Metabolic",
                       "Burns", "Intoxication", "Other (post-op, cardiac arrest...)", "Peripartum", "Non-septic shock"))),
  row_cat("vm48h", "Invasive ventilation > 48 h"),
  row_cat("cath_central", "Central line > 48 h"),
  row_num("dds", "ICU length of stay (verified), days"),
  row_cat("evol_rea", "ICU mortality", list(1:2, c("Alive", "Deceased")))
)
t2$Missing[t2$Missing == 0] <- ""
t2 <- rbind(data.frame(Variable = "", Level = "n", Overall = fni(n_tot), NoInfection = fni(n0), Infection = fni(n1),
                       Missing = "", p = "", stringsAsFactors = FALSE), t2)
t2[t2 == "0 (0.0%)"] <- "0"

# ================= TABLE 1 : centres (n = 40) =================
ctr <- d %>%
  group_by(centre) %>%
  summarise(n_patients_fc = n(), jours_fc = sum(dds), jours_vm_fc = sum(vm_days, na.rm = TRUE),
            jours_cvc_fc = sum(cvc_days, na.rm = TRUE), n_pavm_fc = sum(n_pavm, na.rm = TRUE),
            n_clabsi_fc = sum(n_clabsi, na.rm = TRUE), n_bact_fc = sum(n_bact_m, na.rm = TRUE),
            pays_nom = first(pays_nom), pays = first(pays), income = first(income),
            region = first(region), type_rea = first(icu_type), n_lits_rea = first(icu_lits),
            microbio_dispo = first(microbio_on_site), microbio_77 = first(microbio_7_24),
            n_hc48 = first(n_hc48), n_bp48 = first(n_bp48), .groups = "drop")
bp_c <- d %>%
  group_by(centre) %>%
  summarise(n_pat = n(), jours = sum(dds), jours_vm = sum(vm_days, na.rm = TRUE),
            jours_cvc = sum(cvc_days, na.rm = TRUE), proto = first(proto_hygiene), .groups = "drop") %>%
  arrange(centre)
ctr_full <- ctr %>% arrange(centre) %>% left_join(bp_c, by = "centre")
stopifnot(nrow(ctr_full) == 40, !any(is.na(ctr_full$n_pat)))

hc100   <- ctr_full$n_hc48 / ctr_full$jours * 100
bp100vm <- ctr_full$n_bp48[ctr_full$jours_vm > 0] / ctr_full$jours_vm[ctr_full$jours_vm > 0] * 100

n_c <- 40
t1 <- data.frame(
  Variable = c("Country", "", "", "", "", "", "", "Region", "", "World Bank income group", "", "",
               "ICU type", "", "", "Number of ICU beds", "Patients included", "ICU patient-days",
               "Written care and hygiene protocols (>= 4/5)", "On-site microbiology laboratory",
               "Microbiology laboratory 7/7 - 24/24", "Blood cultures drawn after 48 h, per 100 ICU patient-days",
               "Respiratory specimens after 48 h, per 100 mechanical ventilation-days"),
  Level = c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia",
            "North Africa (Maghreb)", "Sub-Saharan Africa", "Upper-middle", "Lower-middle", "Lower",
            "Medical", "Surgical", "Mixed", "", "", "", "", "", "", "", ""),
  Value = c(
    fnp(sum(ctr_full$pays == 1), n_c), fnp(sum(ctr_full$pays == 2), n_c), fnp(sum(ctr_full$pays == 3), n_c),
    fnp(sum(ctr_full$pays == 4), n_c), fnp(sum(ctr_full$pays == 5), n_c), fnp(sum(ctr_full$pays == 6), n_c),
    fnp(sum(ctr_full$pays == 7), n_c),
    fnp(sum(ctr_full$region == 1), n_c), fnp(sum(ctr_full$region == 2), n_c),
    fnp(sum(ctr_full$income == 1), n_c), fnp(sum(ctr_full$income == 2), n_c), fnp(sum(ctr_full$income == 3), n_c),
    fnp(sum(ctr_full$type_rea == 2), n_c), fnp(sum(ctr_full$type_rea == 1), n_c), fnp(sum(ctr_full$type_rea == 3), n_c),
    fmt_mIQR(ctr_full$n_lits_rea), fmt_mIQR(ctr_full$n_pat), fmt_mIQR(ctr_full$jours),
    fnp(sum(ctr_full$proto == 1), n_c), fnp(sum(ctr_full$microbio_dispo == 1), n_c),
    fnp(sum(ctr_full$microbio_77 == 1), n_c), fmt_mIQR(hc100, 1), fmt_mIQR(bp100vm, 1)
  )
)

# ================= LANDMARK J3 =================
lm <- d[d$dds > 3, ]
lm_grp <- ifelse(lm$ils == 1 & !is.na(lm$delai_rea_inf) & lm$delai_rea_inf <= 3, "Inf <= J3",
          ifelse(lm$ils == 1, "Inf > J3", "No infection"))
lm_grp <- factor(lm_grp, levels = c("No infection", "Inf > J3", "Inf <= J3"))
lm_g <- lm_grp[lm_grp != "Inf <= J3"]
lm_x <- lm[lm_grp != "Inf <= J3", ]
tl <- data.frame(
  Variable = c("n", "Age, years, median [IQR]", "Sex, male", "APACHE II, median [IQR]",
               "Charlson (without age), median [IQR]"),
  NoInfection = c(fni(sum(lm_g == "No infection")), fmt_mIQR(lm_x$age[lm_g == "No infection"]),
                  fnp(sum(lm_x$sexe == 1 & lm_g == "No infection", na.rm = TRUE), sum(lm_g == "No infection")),
                  fmt_mIQR(lm_x$apache2[lm_g == "No infection"]), fmt_mIQR(lm_x$charlson_sans_age[lm_g == "No infection"])),
  InfAfterJ3  = c(fni(sum(lm_g == "Inf > J3")), fmt_mIQR(lm_x$age[lm_g == "Inf > J3"]),
                  fnp(sum(lm_x$sexe == 1 & lm_g == "Inf > J3", na.rm = TRUE), sum(lm_g == "Inf > J3")),
                  fmt_mIQR(lm_x$apache2[lm_g == "Inf > J3"]), fmt_mIQR(lm_x$charlson_sans_age[lm_g == "Inf > J3"]))
)

# ================= RECIDIVES + delai + sepsis =================
tab_vp <- table(factor(d$n_pavm[d$vm48h == 1], levels = 0:5))
tab_cl <- table(factor(d$n_clabsi[d$cath_central == 1], levels = 0:7))
inf <- d[d$ils == 1, ]
del_med <- fmt_mIQR(inf$delai_rea_inf)
del_vap <- fmt_mIQR(inf$delai_rea_inf[inf$premiere_inf == 2])
del_bac <- fmt_mIQR(inf$delai_rea_inf[inf$premiere_inf == 1])
n_inf_delay <- sum(!is.na(inf$delai_rea_inf))
sep_n <- sum(!is.na(inf$sepsis_diag)); sep_1 <- sum(inf$sepsis_diag == 1, na.rm = TRUE)

# nILS (nombre total d'episodes, fichier MDR/XDR - cle hopital + n hosp)
d$n_ils_joint <- ifelse(is.na(d$n_ils_m), 0, d$n_ils_m)
n_dup_key <- sum(duplicated(paste(d$hopital, d$id_hosp)))
cat("nILS joint depuis MDR ; cles dupliquees dans la base (re-admissions) :", n_dup_key, "(nILS identique pour ces cles, cf. rapport)\n")
tab_ils <- table(factor(d$n_ils, levels = 0:10))

# ================= exports =================
note_t2 <- c(
  "Values are n (%) or median [IQR]; age and severity scores are reported as median [IQR], as customary in critical care literature.",
  "Comparisons are descriptive only: infection is a time-dependent exposure, so infected patients necessarily survived longer; no etiological inference is drawn from these descriptive p-values (Mann-Whitney or chi-square/Fisher).",
  "Missing values shown per variable when > 0; no imputation applied to descriptive statistics.",
  "ICU length of stay is the verified length of stay (discharge date - admission date + 1)."
)
note_t1 <- c(
  "Values are n (%) of the 40 ICUs, or median [IQR].",
  "Patient counts and patient-days are sums of the verified patient-level database (dates take precedence; device-days capped at length of stay).",
  "Blood cultures and respiratory specimen volumes are centre-level totals recorded on the CRFs, expressed per 100 days."
)
note_tl <- c(
  "Landmark day 3: patients still hospitalised beyond day 3 (verified length of stay > 3 days).",
  "Descriptive only; patients infected on or before day 3 (n shown in report) are not included in these two columns."
)

wb <- createWorkbook()
addTable <- function(wb, sheet, df, notes) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, df, rowNames = FALSE)
  hs <- createStyle(textDecoration = "bold")
  addStyle(wb, sheet, hs, rows = 1, cols = seq_len(ncol(df)), gridExpand = TRUE, stack = TRUE)
  setColWidths(wb, sheet, cols = seq_len(ncol(df)), widths = "auto")
  start <- nrow(df) + 3
  writeData(wb, sheet, "Notes:", startRow = start)
  writeData(wb, sheet, notes, startRow = start + 1)
}
addTable(wb, "Table1_ICUs", t1, note_t1)
addTable(wb, "Table2_patients", t2, note_t2)
addTable(wb, "Landmark_J3", tl, note_tl)
saveWorkbook(wb, file.path(TAB_M, "descriptif_tables.xlsx"), overwrite = TRUE)

write.csv(t1, file.path(TAB_M, "table1_centres.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(t2, file.path(TAB_M, "table2_patients.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tl, file.path(TAB_M, "landmark_j3.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ================= rapport =================
add("# Etape 1 - Analyses descriptives (SAP section 3)", "",
    sprintf("Cohorte : %s patients ; %s infectes a J28 ; %s cas complets. Sources : jeu prepare (data/derived).", fni(n_tot), fni(n1), fni(sum(!d$cc_ok))), "",
    "## Table 1 - caracteristiques des 40 reanimations", "",
    knitr::kable(t1, format = "markdown"), "",
    paste0("Notes : ", paste(note_t1, collapse = " ")), "",
    "## Table 2 - caracteristiques des patients par statut infectieux a J28", "",
    knitr::kable(t2, format = "markdown"), "",
    paste0("Notes : ", paste(note_t2, collapse = " ")), "",
    "## Descriptif landmark J3", "",
    sprintf("Patients encore hospitalises au-dela de J3 : %s (%.1f %%) ; infectes le jour de J3 ou avant et encore presents : %s (exclus du contraste).",
            fni(nrow(lm)), 100 * nrow(lm) / n_tot, fni(sum(lm_grp == "Inf <= J3"))), "",
    knitr::kable(tl, format = "markdown"), "",
    paste0("Notes : ", paste(note_tl, collapse = " ")), "",
    "## Recidives", "",
    sprintf("- episodes de PAVM par patient ventile > 48 h (n = %s) : 0 = %s ; 1 = %s ; >= 2 = %s.",
            fni(sum(d$vm48h == 1)), fni(tab_vp[1]), fni(tab_vp[2]), fni(sum(tab_vp[3:length(tab_vp)]))),
    sprintf("- episodes de CLABSI par patient avec catheter central > 48 h (n = %s) : 0 = %s ; 1 = %s ; >= 2 = %s.",
            fni(sum(d$cath_central == 1)), fni(tab_cl[1]), fni(tab_cl[2]), fni(sum(tab_cl[3:length(tab_cl)]))),
    sprintf("- episodes totaux d'ILS par patient (nILS, fichier MDR/XDR) : 0 = %s ; 1 = %s ; >= 2 = %s (cles dupliquees pour re-admissions : %s ; valeur du dossier-source reprise pour ces cles).",
            fni(tab_ils[1]), fni(tab_ils[2]), fni(sum(tab_ils[3:length(tab_ils)])), fni(n_dup_key)), "",
    "## Delai jusqu'a la 1ere infection et sepsis au diagnostic (descriptif, chez les infectes)", "",
    sprintf("- delai admission rea -> 1ere infection, mediane [IQR] : %s jours (n = %s avec delai renseigne) ; PAVM en 1er episode : %s ; bacteriemie en 1er episode : %s.",
            del_med, fni(n_inf_delay), del_vap, del_bac),
    sprintf("- sepsis severe ou choc septique au moment du diagnostic (Sepsis-2) : %s/%s documentes (%.1f %%) ; disponible uniquement chez les infectes (mediation, SAP 5.6d).",
            fni(sep_1), fni(sep_n), 100 * sep_1 / sep_n), "",
    "## Statuts et livrables", "",
    "- ECRIT : scripts/03_descriptive.R ; EXECUTE : outputs/logs/descriptif_log.txt ; VALIDE : present rapport ; EXPORTE : tables/main/descriptif_tables.xlsx (+ CSV).",
    "- Aucune ligne individuelle affichee (confidentialite).")
writeLines(enc2utf8(L), con <- file(REP_MD, open = "w", encoding = "UTF-8")); close(con)
save_session_information(file.path(LOGS, "session_info_descriptif.txt"))
log_step("ETAPE 1 terminee", LOGF)

cat("\n===== RESUME CONSOLE =====\n")
cat("Table 1 centres :", nrow(t1), "lignes | Table 2 patients :", nrow(t2), "lignes | landmark J3 :", nrow(lm), "patients\n")
cat("infectes<=J3 encore presents :", sum(lm_grp == "Inf <= J3"), "| re-admissions (cles dup) :", n_dup_key, "\n")
