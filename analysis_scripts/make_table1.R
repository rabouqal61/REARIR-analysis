# ============================================================
# make_table1.R - Table 1 : caracteristiques des patients avec comparaison
#                 infectes vs non infectes J28 (chi2/Fisher, Wilcoxon)
# Appelé par build_submission.R ; ecrit directement dans le package.
# ============================================================
PROJ <- getwd()  # racine du package (4_data_and_scripts/)
suppressPackageStartupMessages({ library(haven); library(dplyr) })

d <- readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds"))

# convertir UNIQUEMENT les colonnes haven_labelled (les colonnes character
# comme pays_nom doivent rester literales)
lab_cols <- c("region", "income", "sexe", "hospit_ant", "ATB3Mois", "chirurgie30j",
              "proto_hygiene", "evol_rea", "evol_rea_j28", "ils", "ils_j28",
              "cath_central", "vm48h", "pavm", "bacteriemie", "clabsi", "diagnostic1")
d[lab_cols] <- lapply(d[lab_cols], function(x) as.numeric(zap_labels(x)))

inf <- d$ils_j28 == 1
n_tot <- nrow(d); n_no <- sum(!inf); n_in <- sum(inf)

fmt_cat <- function(var, name, labels = NULL) {
  tab <- table(var, useNA = "ifany")
  lv <- names(tab)
  chi <- try(suppressWarnings(chisq.test(table(var, inf))), silent = TRUE)
  pval <- if (inherits(chi, "try-error")) NA else chi$p.value
  if (!inherits(chi, "try-error") && any(chi$expected < 5)) {
    ft <- try(suppressWarnings(fisher.test(table(var, inf))), silent = TRUE)
    if (!inherits(ft, "try-error")) pval <- ft$p.value
  }
  out <- data.frame()
  for (l in lv) {
    lbl <- if (is.na(l) || l == "NA") "Missing"
           else if (!is.null(labels) && l %in% names(labels)) labels[[l]]
           else if (l == "0") "No"
           else if (l == "1") "Yes"
           else l
    n_a <- if (is.na(l) || l == "NA") sum(is.na(var)) else tab[l]
    n_n <- sum(var == l & !inf, na.rm = TRUE); n_i <- sum(var == l & inf, na.rm = TRUE)
    out <- rbind(out, data.frame(Variable = name, Level = lbl,
      All = sprintf("%d (%.1f%%)", n_a, 100 * n_a / n_tot),
      NoInfection = sprintf("%d (%.1f%%)", n_n, 100 * n_n / n_no),
      Infection = sprintf("%d (%.1f%%)", n_i, 100 * n_i / n_in),
      p = "", stringsAsFactors = FALSE))
  }
  out$p[nrow(out)] <- if (is.na(pval)) "NA" else if (pval < 0.001) "<0.0001" else sprintf("%.3f", pval)
  out
}
fmt_cont <- function(var, name, digits = 0) {
  p <- suppressWarnings(wilcox.test(var ~ inf)$p.value)
  qq <- function(g) sprintf("%.0f (%.0f-%.0f)", median(var[g], na.rm = TRUE),
    quantile(var[g], .25, na.rm = TRUE), quantile(var[g], .75, na.rm = TRUE))
  data.frame(Variable = name, Level = "",
    All = qq(rep(TRUE, nrow(d))), NoInfection = qq(!inf), Infection = qq(inf),
    p = if (p < 0.001) "<0.0001" else sprintf("%.3f", p), stringsAsFactors = FALSE)
}

rows <- data.frame()
rows <- rbind(rows, fmt_cat(d$pays_nom, "Country"))
rows <- rbind(rows, fmt_cat(d$region, "Region",
                            labels = c("1" = "North Africa (Maghreb)", "2" = "Sub-Saharan Africa")))
rows <- rbind(rows, fmt_cat(d$income, "World Bank income group",
                            labels = c("1" = "Upper-middle income (Algeria)",
                                       "2" = "Lower-middle income (Congo-Brazzaville, Morocco, Senegal, Tunisia)",
                                       "3" = "Lower income (Mali, Niger)")))
rows <- rbind(rows, fmt_cont(d$age, "Age, years"))
rows <- rbind(rows, fmt_cat(d$sexe, "Sex (male)"))
rows <- rbind(rows, fmt_cont(d$apache2, "APACHE II score"))
rows <- rbind(rows, fmt_cont(d$charlson_sans_age, "Charlson index (without age)"))
rows <- rbind(rows, fmt_cat(d$hospit_ant, "Hospitalisation in previous 12 months"))
rows <- rbind(rows, fmt_cat(d$ATB3Mois, "Antibiotics within 3 months"))
rows <- rbind(rows, fmt_cat(d$chirurgie30j, "Surgery within 30 days"))
rows <- rbind(rows, fmt_cat(d$proto_hygiene, "Written care/hygiene protocols (>= 4/5)"))
rows <- rbind(rows, fmt_cat(d$diagnostic1, "ICU admission diagnosis"))
rows <- rbind(rows, fmt_cat(d$cath_central, "Central line > 48 h"))
rows <- rbind(rows, fmt_cat(d$vm48h, "Invasive mechanical ventilation > 48 h"))
rows <- rbind(rows, fmt_cont(d$dds, "ICU length of stay, days"))
rows <- rbind(rows, fmt_cat(d$evol_rea, "ICU mortality",
                            labels = c("1" = "Discharged alive", "2" = "Died in ICU")))

# mapping et ordonnancement des diagnostics d'admission (verifie vs Draft 8 Table 2)
mp <- setNames(c("Neurologic admission","Trauma injuries","Severe sepsis/Septic shock",
                 "Respiratory admission","Metabolic admission","Burns","Acute intoxications",
                 "Other admission diagnoses","Peripartum admission","Non-septic shocks"),
               as.character(1:10))
rows$Level <- ifelse(rows$Variable == "ICU admission diagnosis" &
                       rows$Level %in% names(mp), mp[rows$Level], rows$Level)
ord_diag <- c("Severe sepsis/Septic shock","Respiratory admission","Neurologic admission",
              "Trauma injuries","Metabolic admission","Acute intoxications","Peripartum admission",
              "Burns","Non-septic shocks","Other admission diagnoses","Missing")
idx <- which(rows$Variable == "ICU admission diagnosis")
rows[idx, ] <- rows[idx[order(match(rows$Level[idx], ord_diag))], ]

suppressPackageStartupMessages(library(openxlsx))
wb <- createWorkbook(); addWorksheet(wb, "Table1"); writeData(wb, "Table1", rows)
addWorksheet(wb, "Notes"); writeData(wb, "Notes", c(
  "N = 3045; infection = any ICU-acquired infection (VAP or BSI) by day 28 (n = 584).",
  "Categorical variables: chi-squared test (Fisher exact when expected counts < 5); continuous variables: Wilcoxon rank-sum test.",
  "Values in cells are n (%) or median (IQR).",
  "Region/income groups and the 10 admission-diagnosis categories match the original manuscript (Draft 8 Tables 1-2); all patient-level counts verified against the locked dataset (Microbiology_data_integration.md, Original_draft_enrichment.md)."
))
saveWorkbook(wb, "submission/2_main_manuscript/tables/Table1_patient_characteristics.xlsx", overwrite = TRUE)
cat("Table1 bivariate ecrite:", nrow(rows), "lignes\n")
