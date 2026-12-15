# ============================================================
# 02_preparation.R - ETAPE 0 : preparation des donnees (R1-R8)
# Reference : SAP REARIR v1.0, section 2.2
# Aucune ligne individuelle de donnees n'est affichee dans la
# conversation (regle de confidentialite du skill) : les listings
# de verification vont dans outputs/diagnostics/.
# ============================================================

PROJ <- getwd()  # racine du package (4_data_and_scripts/)
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
if (is.null(ORIG)) stop(
  "02_preparation.R rebuilds the dataset from the original SPSS files, which are\nnot redistributed (see README_data.txt). To rerun it, set ORIG to the SPSS file\npaths before sourcing; otherwise run the later steps (03-08) directly from\nbdd_anonymisee_reproduction.rds as documented in README_data.txt.")


REP_MD <- file.path(REP, "results", "preparation.md")
LOGF   <- file.path(LOGS, "prep_step0_log.txt")
log_step("ETAPE 0 - preparation des donnees (R1-R8)", LOGF)

suppressPackageStartupMessages({
  library(haven); library(dplyr)
})  # messages de chargement masques uniquement (pas des avertissements)

L <- character(0)
add <- function(...) L <<- c(L, as.character(unlist(list(...))))

# ---------- lecture data/original (lecture seule) ----------
base <- haven::read_sav(ORIG[["patients"]])
qc   <- haven::read_sav(ORIG[["qc"]])
mdr  <- haven::read_sav(ORIG[["mdr"]])
ctr  <- haven::read_sav(ORIG[["centres"]])
add("## 0. Sources et controle d'integrite", "",
    sprintf("- base patients : %s (%d lignes x %d colonnes)", basename(ORIG[["patients"]]), nrow(base), ncol(base)),
    sprintf("- fichier controle qualite : %s (%d lignes x %d colonnes)", basename(ORIG[["qc"]]), nrow(qc), ncol(qc)),
    sprintf("- fichier MDR/XDR : %s (%d lignes x %d colonnes)", basename(ORIG[["mdr"]]), nrow(mdr), ncol(mdr)),
    sprintf("- fichier centres : %s (%d lignes x %d colonnes)", basename(ORIG[["centres"]]), nrow(ctr), ncol(ctr)))

# ---------- selection/renommage robuste aux accents ----------
pick <- function(d, pattern) {
  n <- names(d); hit <- n[grepl(pattern, n)]
  if (length(hit) != 1) stop("pick('", pattern, "') -> [", paste(hit, collapse = " | "), "]")
  hit
}
ren <- function(d, map) {
  for (pat in names(map)) {
    hit <- pick(d, pat)
    if (hit != map[[pat]]) names(d)[which(names(d) == hit)] <- map[[pat]]
  }
  d
}
map_base <- c(
  "^DateEntr.eHopital$" = "date_ent_hop", "^DateEntr.eR.a$" = "date_ent_rea",
  "^DateSortieR.a$" = "date_sort_rea", "^Dur.eVM$" = "duree_vm",
  "^Cath.Central$" = "cath_central", "^Dur.eCath_Central$" = "duree_cvc",
  "^Bact.ri.mie$" = "bacteriemie", "^Bac.ri.mieJ28$" = "bacteriemie_j28",
  "^pavmBact.ri.mieJ28$" = "pavm_bac_j28",
  "^D.laiR.aInfection$" = "delai_rea_inf", "^D.laiHopInfection$" = "delai_hop_inf",
  "^D.laiDispositifInfection$" = "delai_dispo_inf",
  "^CHARLSONsansl.ge$" = "charlson_sans_age", "^hospitalisationAnt.rieure$" = "hospit_ant",
  "^DDSRea$" = "dds_rea", "^SepsispavmBact$" = "sepsis_diag",
  "^Age$" = "age", "^Sexe$" = "sexe", "^APACHEII$" = "apache2",
  "^Chirurgie30j$" = "chirurgie30j", "^ProtocolesHygiene$" = "proto_hygiene",
  "^Diagnostic1$" = "diagnostic1", "^pavm$" = "pavm", "^pavmJ28$" = "pavm_j28",
  "^npavm$" = "n_pavm", "^clabsi$" = "clabsi", "^nclabsi$" = "n_clabsi",
  "^TypeBacteriemia$" = "type_bacteriemie", "^ILS$" = "ils", "^ILSj28$" = "ils_j28",
  "^EvolutionREA$" = "evol_rea", "^EvolutionReaJ28$" = "evol_rea_j28",
  "^VM48H$" = "vm48h", "^H_pital$" = "hopital", "^Pays$" = "pays_nom",
  "^pays1$" = "pays", "^centre$" = "centre", "^Income$" = "income",
  "^MaghrebVSsubsah$" = "region", "^Identifiantpatient$" = "id_hosp", "^ORDRE1$" = "ordre1",
  "^Premi.reInfection1$" = "premiere_inf"
)
base <- ren(base, map_base)
qc   <- ren(qc, map_base)
ctr  <- ren(ctr, c("^nPatients$" = "n_patients_fc", "^JoursHospitalisation$" = "jours_fc",
                   "^JoursVentilation$" = "jours_vm_fc", "^JoursCVC$" = "jours_cvc_fc",
                   "^npavm$" = "n_pavm_fc", "^nclabsi$" = "n_clabsi_fc",
                   "^nBact.ri.mies$" = "n_bact_fc"))
mdr  <- ren(mdr, c("^Identifiantpatient$" = "id_hosp", "^H_pital$" = "hopital",
                   "^ILS$" = "ils_m", "^nBact.ri.mies$" = "n_bact_m",
                   "^BacterialSusceptibility1$" = "prof_m"))

# ---------- integrite : qc = base + drapeaux ----------
stopifnot(nrow(base) == nrow(qc))
stopifnot(all(qc$ligne_origine == seq_len(nrow(qc))))
ok_order <- all(as.character(base$ordre1) == as.character(qc$ordre1)) &&
  all(base$ils_j28 == qc$ils_j28) && all(base$dds_rea == qc$dds_rea)
stopifnot(ok_order)
stopifnot(isTRUE(all.equal(base$age, qc$age)),
          isTRUE(all.equal(base$apache2, qc$apache2)),
          isTRUE(all.equal(base$evol_rea, qc$evol_rea)))
add("", "Alignement base/QC verifie (ligne_origine, ordre1, ils_j28, dds_rea, age, APACHE II, issue rea).", "")
d <- qc  # socle de preparation = base + drapeaux QC + profil pre-fusionne

# ================= R1 - dates et durees =================
d$date_ent_rea_d  <- as.Date(trimws(as.character(d$date_ent_rea)),  format = "%d/%m/%Y")
d$date_sort_rea_d <- as.Date(trimws(as.character(d$date_sort_rea)), format = "%d/%m/%Y")
d$date_ent_hop_d  <- as.Date(trimws(as.character(d$date_ent_hop)),  format = "%d/%m/%Y")

n_na_ent <- sum(is.na(d$date_ent_rea_d)); n_na_sor <- sum(is.na(d$date_sort_rea_d))
add("## 1. Regle R1 - dates et durees", "",
    sprintf("- dates non analysables : entree rea = %d ; sortie rea = %d ; flag_date_illisible = %d ; DDS retenue sans recalcul pour ces dossiers.",
            n_na_ent, n_na_sor, sum(d$flag_date_illisible == 1, na.rm = TRUE)))

d$dds_dates  <- as.integer(d$date_sort_rea_d - d$date_ent_rea_d) + 1L
d$dds_anomal <- !is.na(d$dds_dates) & d$dds_dates <= 0
an_rows <- d[d$dds_anomal, c("pid", "centre", "date_ent_rea", "date_sort_rea", "dds_rea", "dds_dates")]
write.csv(an_rows, file.path(DIAG, "dds_dates_inversees.csv"), row.names = FALSE, fileEncoding = "UTF-8")
add(sprintf("- durees recalculees <= 0 (dates inversees) : %d -> listing complet dans outputs/diagnostics/dds_dates_inversees.csv (non affiche ici).", sum(d$dds_anomal)))

d$dds <- ifelse(!is.na(d$dds_dates) & d$dds_dates > 0, d$dds_dates, d$dds_rea)
d$flag_dds_corrige <- as.integer(!is.na(d$dds_dates) & d$dds_dates != d$dds_rea)
cross <- sum(d$dds != d$DDS_selon_dates, na.rm = TRUE)
add(sprintf("- DDS corrigees depuis les dates : %d (ancien flag_dds_vs_dates = %d).",
            sum(d$flag_dds_corrige == 1, na.rm = TRUE), sum(d$flag_dds_vs_dates == 1, na.rm = TRUE)),
    sprintf("- controle croise avec la variable derivee DDS_selon_dates : %d desaccords.", cross),
    sprintf("- jours-patients : somme DDS declaree = %d ; somme DDS verifiee = %d ; fichier centres = %d.",
            sum(d$dds_rea), sum(d$dds), sum(ctr$jours_fc)))

ec <- d[d$flag_dds_corrige == 1 & abs(d$dds_rea - d$dds) >= 5,
        c("pid", "centre", "date_ent_rea", "date_sort_rea", "dds_rea", "dds")]
write.csv(ec, file.path(DIAG, "dds_ecarts_extremes.csv"), row.names = FALSE, fileEncoding = "UTF-8")
add(sprintf("- ecarts extremes (|diff| >= 5 j) : %d -> outputs/diagnostics/dds_ecarts_extremes.csv (non affiche ici).", nrow(ec)))

# ================= R2 - jours-dispositifs plafonnes =================
d$vm_days     <- ifelse(d$vm48h == 1 & !is.na(d$duree_vm), pmin(d$duree_vm, d$dds), NA_real_)
d$cvc_days    <- ifelse(d$cath_central == 1 & !is.na(d$duree_cvc), pmin(d$duree_cvc, d$dds), NA_real_)
d$flag_vm_cap  <- as.integer(d$vm48h == 1 & !is.na(d$duree_vm) & d$duree_vm > d$dds)
d$flag_cvc_cap <- as.integer(d$cath_central == 1 & !is.na(d$duree_cvc) & d$duree_cvc > d$dds)
add("## 2. Regle R2 - jours-dispositifs plafonnes au sejour", "",
    sprintf("- VM > sejour plafonnees : %d | CVC > sejour plafonnes : %d.",
            sum(d$flag_vm_cap == 1), sum(d$flag_cvc_cap == 1)),
    sprintf("- jours VM : bruts = %d ; plafonnes = %d | jours CVC : bruts = %d ; plafonnes = %d.",
            sum(d$duree_vm, na.rm = TRUE), sum(d$vm_days, na.rm = TRUE),
            sum(d$duree_cvc, na.rm = TRUE), sum(d$cvc_days, na.rm = TRUE)),
    sprintf("- fichier centres : jours VM = %d ; jours CVC = %d.",
            sum(ctr$jours_vm_fc), sum(ctr$jours_cvc_fc)))

# ================= R3-R5 - drapeaux de cohorte =================
n_hp <- sum(d$flag_hors_periode == 1, na.rm = TRUE)
n_db <- sum(d$flag_doublon_probable == 1, na.rm = TRUE)
n_mn <- sum(d$flag_meme_n_hosp == 1, na.rm = TRUE)
add("## 3. Regles R3-R5 - drapeaux de cohorte", "",
    sprintf("- R3 hors periode : %d (conserves en principal, exclus en sensibilite).", n_hp),
    sprintf("- R4 doublons probables : %d (conserves en principal, exclus en sensibilite).", n_db),
    sprintf("- R5 meme n d'hospitalisation avec dates distinctes : %d (re admissions, conserves).", n_mn))

# ================= R6 - exposition temps-dependante =================
d$inf_j28   <- d$ils_j28
d$delai_inf <- ifelse(d$ils == 1, d$delai_rea_inf, NA_real_)
d$td_excl   <- as.integer(
  (d$ils == 1 & is.na(d$delai_rea_inf)) |
  (!is.na(d$flag_inf_apres_sortie) & d$flag_inf_apres_sortie == 1) |
  (!is.na(d$flag_inf_jour_sortie) & d$flag_inf_jour_sortie == 1) |
  (!is.na(d$delai_rea_inf) & !is.na(d$dds) & d$delai_rea_inf > d$dds))
n_inf    <- sum(d$ils == 1)
n_delai  <- sum(d$ils == 1 & !is.na(d$delai_rea_inf))
n_sup28  <- sum(d$ils == 1 & !is.na(d$delai_rea_inf) & d$delai_rea_inf > 28)
n_inf28  <- sum(d$ils_j28 == 1)
n_td     <- sum(d$td_excl == 1)
add("## 4. Regle R6 - exposition (1er episode, fenetre J28)", "",
    sprintf("- infectes (non censure) : %d ; avec delai renseigne : %d ; delai > 28 j : %d ; infectes a J28 (ILSj28) : %d.",
            n_inf, n_delai, n_sup28, n_inf28),
    sprintf("- exclus des modeles temps-dependants : %d (sans delai : %d ; infection apres sortie : %d ; jour de sortie/deces : %d).",
            n_td, sum(d$ils == 1 & is.na(d$delai_rea_inf)),
            sum(d$flag_inf_apres_sortie == 1, na.rm = TRUE),
            sum(d$flag_inf_jour_sortie == 1, na.rm = TRUE)),
    "-NB : les parentheses du SAP (3 / 2 / 9 / 6) etaient provisoires ; les decomptes ci-dessus font foi.",
    "")
tab_co <- table(Regle = factor(ifelse(d$ils == 1 & !is.na(d$delai_rea_inf) & d$delai_rea_inf <= 28, 1, 0)),
                ILSj28 = factor(d$ils_j28, levels = c(0, 1)))
add("Table de coherence (regle delai<=28 x ILSj28) :", "", knitr::kable(tab_co, format = "markdown"), "")
tab_type <- table(d$pavm_bac_j28, useNA = "ifany")
add("Type du 1er episode a J28 (0 = aucun, 1 = PAVM, 2 = bacteriemie, 3 = les deux) :",
    paste(names(tab_type), "=", as.integer(tab_type), collapse = " ; "), "")

# ================= R7 - profil de resistance =================
d <- d %>% rename(profil_res = BacterialSusceptibility1, who_group = WHOgroup1)
tab_pr <- table(d$profil_res, useNA = "ifany")
n_abs  <- sum(d$flag_mdr_absent == 1, na.rm = TRUE)
n_amb  <- sum(d$flag_mdr_ambigu == 1, na.rm = TRUE)
n_na_p <- sum(is.na(d$profil_res))
to_fill <- which(is.na(d$profil_res) & d$flag_mdr_absent == 1 & d$ils == 0)
d$profil_res[to_fill] <- 0; d$who_group[to_fill] <- 0
incoherent0 <- d$ils == 1 & !is.na(d$profil_res) & d$profil_res == 0
n_inc0 <- sum(incoherent0)
write.csv(d[incoherent0, c("pid", "centre", "ils", "ils_j28", "profil_res")],
          file.path(DIAG, "profil_0_chez_infectes.csv"), row.names = FALSE, fileEncoding = "UTF-8")
d$profil_res[incoherent0] <- NA; d$who_group[incoherent0] <- NA
n_inf_np <- sum(d$ils == 1 & is.na(d$profil_res))
n_prof_valide <- sum(d$ils == 1 & !is.na(d$profil_res))
add("## 5. Regle R7 - profil de resistance (1er episode)", "",
    sprintf("- profil du fichier QC (0 = non infecte, 1 = S, 2 = MDR, 3 = XDR/PDR, 4 = code 4) : %s.",
            paste(names(tab_pr), "=", as.integer(tab_pr), collapse = " ; ")),
    sprintf("- decompte des NA : absents du fichier MDR (flag_mdr_absent) = %d ; profils ambigus (flag_mdr_ambigu) = %d.", n_abs, n_amb),
    sprintf("- absents non infectes -> profil = 0 : %d ; profil 0 chez des infectes (incoherence -> NA ; listing : outputs/diagnostics/profil_0_chez_infectes.csv) : %d ;",
            length(to_fill), n_inc0),
    sprintf("- infectes avec profil defini (analysables pour la resistance) : %d ; infectes sans profil defini (NA, non imputes, exclus de l'analyse resistance) : %d.",
            n_prof_valide, n_inf_np))
tab_who <- table(d$who_group, useNA = "ifany")
add(sprintf("- groupe OMS (0 = non infecte, 1 = non critique, 2 = critique) : %s.",
            paste(names(tab_who), "=", as.integer(tab_who), collapse = " ; ")))

# controle croise MDR/XDR (agrege, aucune ligne affichee) ----
mdr_p <- mdr %>%
  group_by(hopital, id_hosp) %>%
  summarise(n_rows = n(),
            n_prof = n_distinct(prof_m[!is.na(prof_m)]),
            prof_mode = names(sort(table(prof_m[!is.na(prof_m)]), decreasing = TRUE))[1],
            n_bact_sum = sum(n_bact_m, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(key = paste(hopital, id_hosp))
keys_d <- d %>% transmute(key = paste(hopital, id_hosp), centre, ils, profil_res)
keys_dup <- sum(duplicated(keys_d$key))
mdr_p <- mdr_p %>% left_join(keys_d %>% distinct(key, .keep_all = TRUE), by = c("key" = "key"))
n_match <- sum(!is.na(mdr_p$centre))
n_disc  <- sum(mdr_p$n_prof > 1, na.rm = TRUE)
agree   <- mean(as.integer(as.numeric(mdr_p$prof_mode) == as.numeric(mdr_p$profil_res)), na.rm = TRUE)
add("",
    sprintf("- controle croise re-fusion MDR/XDR : %d cles patient ; apparies avec la base : %d ; cles patients presentes plusieurs fois dans la base : %d.",
            nrow(mdr_p), n_match, keys_dup),
    sprintf("- patients MDR avec profils discordants entre lignes dupliquees : %d ; accord profil modal (re-fusion) vs profil QC : %.1f %%",
            n_disc, 100 * agree))

# ================= issues =================
d$deces28          <- as.integer(d$evol_rea == 2 & d$dds <= 28)
d$sortie_vivante28 <- as.integer(d$evol_rea == 1 & d$dds <= 28)
d$encore_hosp28    <- as.integer(d$dds > 28)
tab_mm <- table(deces28 = factor(d$deces28, levels = c(0, 1)),
                statut_J28_declare = factor(d$evol_rea_j28, levels = c(1, 2)))
incoh_j28 <- d[(d$deces28 == 0 & d$evol_rea_j28 == 2) | (d$deces28 == 1 & d$evol_rea_j28 == 1),
               c("pid", "centre", "dds_rea", "dds", "date_ent_rea", "date_sort_rea", "evol_rea", "evol_rea_j28", "deces28")]
write.csv(incoh_j28, file.path(DIAG, "incoherences_statut_j28.csv"), row.names = FALSE, fileEncoding = "UTF-8")
n_incoh <- nrow(incoh_j28)
add("## 6. Issues a J28 (apres correction des durees)", "",
    sprintf("- deces en rea <= J28 : %d (statut declare EvolutionReaJ28 = deces : %d).",
            sum(d$deces28), sum(d$evol_rea_j28 == 2)),
    sprintf("- sortie vivante <= J28 : %d ; encore hospitalises a J28 : %d.",
            sum(d$sortie_vivante28), sum(d$encore_hosp28)),
    "", "Croise deces calcule (les dates font foi) x statut J28 declare :", "",
    knitr::kable(tab_mm, format = "markdown"), "",
    sprintf("- discordances calcule vs declare : %d dossiers -> listing dans outputs/diagnostics/incoherences_statut_j28.csv (a verifier par les investigateurs ; regle pre-specifiee : les dates font foi, decompte retenu %d).",
            n_incoh, sum(d$deces28)), "")

# ================= donnees manquantes =================
covs <- c("age", "sexe", "apache2", "charlson_sans_age", "hospit_ant",
          "ATB3Mois", "chirurgie30j", "proto_hygiene")
miss <- vapply(d[covs], function(x) sum(is.na(x)), integer(1))
d$cc_ok <- Reduce(`|`, lapply(d[covs], is.na))
tab_miss <- data.frame(covariable = covs, n_manquants = as.integer(miss),
                       pct = round(100 * miss / nrow(d), 1))
cmp_miss <- d %>%
  group_by(cc_ok) %>%
  summarise(n = n(),
            age_mediane = round(median(age, na.rm = TRUE), 1),
            apache_mediane = round(median(apache2, na.rm = TRUE), 1),
            pct_homme = round(100 * mean(sexe == 1, na.rm = TRUE), 1),
            pct_deces_rea = round(100 * mean(evol_rea == 2), 1),
            .groups = "drop")
pw_age <- wilcox.test(age ~ cc_ok, data = d)$p.value
pw_ap  <- wilcox.test(apache2 ~ cc_ok, data = d)$p.value
p_sex  <- chisq.test(table(d$sexe, d$cc_ok))$p.value
p_dec  <- chisq.test(table(d$evol_rea, d$cc_ok))$p.value
n_miss_any <- sum(d$cc_ok); n_cc <- sum(!d$cc_ok)
excl <- d[d$cc_ok == TRUE, ]; incl <- d[d$cc_ok == FALSE, ]
add("## 7. Donnees manquantes (covariables d'ajustement)", "",
    knitr::kable(tab_miss, format = "markdown"), "",
    sprintf("- patients avec au moins une donnee manquante : %d (%.1f %%) ; cas complets : %d (%.1f %%) -> analyse principale en cas complets selon la regle du SAP (< 5 %% par covariable, < 10 %% de patients) ; MICE m = 20 en sensibilite.",
            n_miss_any, 100 * mean(d$cc_ok), n_cc, 100 * mean(!d$cc_ok)),
    "", sprintf("Comparaison descriptive exclus (n = %d) vs inclus (n = %d) (p descriptives) :", n_miss_any, n_cc),
    sprintf("- age mediane %.1f (exclus) vs %.1f (inclus) (Wilcoxon p = %s) ; APACHE II mediane %.1f vs %.1f (p = %s) ;",
            median(excl$age, na.rm = TRUE), median(incl$age, na.rm = TRUE), fmt_p(pw_age),
            median(excl$apache2, na.rm = TRUE), median(incl$apache2, na.rm = TRUE), fmt_p(pw_ap)),
    sprintf("- hommes %.1f %% vs %.1f %% (p = %s) ; deces en rea %.1f %% vs %.1f %% (p = %s).",
            100 * mean(excl$sexe == 1, na.rm = TRUE), 100 * mean(incl$sexe == 1, na.rm = TRUE), fmt_p(p_sex),
            100 * mean(excl$evol_rea == 2), 100 * mean(incl$evol_rea == 2), fmt_p(p_dec)),
    "")

# ================= reconciliation centres =================
bact_centre <- mdr_p %>%
  filter(!is.na(centre), ils == 1) %>%
  group_by(centre) %>% summarise(n_bact_mdr = sum(n_bact_sum, na.rm = TRUE), .groups = "drop")
bp <- d %>%
  group_by(centre) %>%
  summarise(n_patients_bp = n(), jours_bp = sum(dds),
            jours_vm_bp = sum(vm_days, na.rm = TRUE),
            jours_cvc_bp = sum(cvc_days, na.rm = TRUE),
            n_pavm_bp = sum(n_pavm, na.rm = TRUE),
            n_clabsi_bp = sum(n_clabsi, na.rm = TRUE), .groups = "drop") %>%
  left_join(bact_centre, by = "centre") %>%
  mutate(n_bact_bp = ifelse(is.na(n_bact_mdr), 0, n_bact_mdr)) %>%
  left_join(ctr %>% transmute(centre, n_patients_fc, jours_fc, jours_vm_fc,
                              jours_cvc_fc, n_pavm_fc, n_bact_fc, n_clabsi_fc),
            by = "centre") %>%
  mutate(across(c(n_patients_fc, n_pavm_fc, n_bact_fc, n_clabsi_fc),
                function(x) ifelse(is.na(x), 0, x)),
         diff_patients = n_patients_bp - n_patients_fc,
         diff_jours = jours_bp - jours_fc,
         diff_vm = jours_vm_bp - jours_vm_fc,
         diff_cvc = jours_cvc_bp - jours_cvc_fc,
         diff_pavm = n_pavm_bp - n_pavm_fc,
         diff_bact = n_bact_bp - n_bact_fc,
         diff_clabsi = n_clabsi_bp - n_clabsi_fc)
write.csv(bp, file.path(DIAG, "reconciliation_centres.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
add("## 8. Reconciliation fichier centres <-> base patients", "",
    sprintf("- centres discrepants : patients = %d ; jours = %d ; VM = %d ; CVC = %d ; PAVM = %d ; bacteremies = %d ; CLABSI = %d.",
            sum(bp$diff_patients != 0), sum(bp$diff_jours != 0), sum(bp$diff_vm != 0),
            sum(bp$diff_cvc != 0), sum(bp$diff_pavm != 0), sum(bp$diff_bact != 0),
            sum(bp$diff_clabsi != 0)),
    sprintf("- totaux : jours bp = %d vs fc = %d | VM bp = %d vs fc = %d | CVC bp = %d vs fc = %d.",
            sum(bp$jours_bp), sum(bp$jours_fc), sum(bp$jours_vm_bp), sum(bp$jours_vm_fc),
            sum(bp$jours_cvc_bp), sum(bp$jours_cvc_fc)),
    "- detail par centre : outputs/diagnostics/reconciliation_centres.csv (regle retenue pour les densites : sommes de la base patients, jours-dispositifs plafonnes).", "")

# ================= effectifs par pays / evenements =================
tab_pays <- d %>% group_by(pays) %>%
  summarise(n = n(), infectes_j28 = sum(ils_j28 == 1), deces_rea = sum(evol_rea == 2),
            deces_j28 = sum(deces28), .groups = "drop")
add("## 9. Recapitulatif par pays (controle d'effectifs)", "",
    knitr::kable(tab_pays, format = "markdown"), "",
    sprintf("- total : %d patients ; %d infectes a J28 ; %d deces en rea ; %d deces <= J28.",
            nrow(d), n_inf28, sum(d$evol_rea == 2), sum(d$deces28)))

# ================= exports =================
d_export <- d %>%
  select(-all_of(c("dds_dates", "dds_anomal"))) %>%
  mutate(pid = as.character(pid))
saveRDS(d_export, file.path(DERIVED, "REARIR_patients_prepares.rds"))
haven::write_sav(d_export, file.path(DERIVED, "REARIR_patients_prepares.sav"))
add("## 10. Exports", "",
    sprintf("- jeu prepare : %s (%d lignes x %d colonnes).",
            file.path(DERIVED, "REARIR_patients_prepares.sav"), nrow(d_export), ncol(d_export)),
    "- rapport : reports/results/preparation.md ; logs : outputs/logs/ ; diagnostics : outputs/diagnostics/.")
writeLines(enc2utf8(L), con <- file(REP_MD, open = "w", encoding = "UTF-8")); close(con)
save_session_information(file.path(LOGS, "session_info_preparation.txt"))
log_step("ETAPE 0 terminee", LOGF)

cat("\n===== RESUME CONSOLE (agrege) =====\n")
cat("patients =", nrow(d), "| infectes J28 =", n_inf28, "| deces<=J28 =", sum(d$deces28),
    "| DDS corrigees =", sum(d$flag_dds_corrige == 1), "| VM plaf. =", sum(d$flag_vm_cap == 1),
    "| CVC plaf. =", sum(d$flag_cvc_cap == 1), "| TD exclus =", n_td,
    "| profil NA restant =", sum(is.na(d$profil_res)), "\n")
