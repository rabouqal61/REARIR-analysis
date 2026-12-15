# ============================================================
# 00_setup.R - REARIR : chemins, packages, conventions, graine
# Reproduction depuis la racine du dossier 4_data_and_scripts du package.
# Le dataset de-identifie (bdd_anonymisee_reproduction.rds) fait foi.
# Les fichiers SPSS originaux ne sont pas requis (hors volet microbiologique).
# ============================================================
PROJ <- getwd()  # racine du dossier de reproduction (4_data_and_scripts/)

# En mode script, peripherique graphique nul : evite la creation d'un Rplots.pdf vide
# (les figures sont ecrites explicitement par ggsave / cairo_pdf / ragg).
if (!interactive()) grDevices::pdf(NULL)

# ORIG neutralise : le dataset de-identifie du package fait foi
ORIG <- NULL

DERIVED <- PROJ
LOGS    <- file.path(PROJ, "outputs", "logs")
DIAG    <- file.path(PROJ, "outputs", "diagnostics")
INTER   <- file.path(PROJ, "outputs", "intermediate")
TAB_M   <- file.path(PROJ, "tables", "main")
TAB_S   <- file.path(PROJ, "tables", "supplementary")
FIG_M   <- file.path(PROJ, "figures", "main")
FIG_S   <- file.path(PROJ, "figures", "supplementary")
REP     <- file.path(PROJ, "reports")

# charge le dataset de-identifie
d <- readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds"))

create_project_dirs <- function(proj) {
  dirs <- c("outputs", "outputs/logs", "outputs/diagnostics", "outputs/intermediate",
            "tables", "tables/main", "tables/supplementary", "figures", "figures/main",
            "figures/supplementary", "reports", "reports/results")
  created <- character(0)
  for (dd in dirs) {
    p <- file.path(proj, dd)
    if (!dir.exists(p)) { dir.create(p, recursive = TRUE); created <- c(created, p) }
  }
  invisible(created)
}
source(file.path(PROJ, "analysis_scripts", "quality-checks.R"))
created <- create_project_dirs(PROJ)
if (length(created)) cat("dossiers crees :", paste(basename(created), collapse = ", "), "\n")

set.seed(20231101)   # graine SAP (section 9)
options(width = 200, stringsAsFactors = FALSE)
options(warn = 1)

# ---------- Lancet typography helpers for figures (added 2026-11-22) ----------
# ld(): midline decimal point in labels built with sprintf (sprintf ignores OutDec)
ld <- function(x) gsub("(?<=\\d)\\.(?=\\d)", "·", x, perl = TRUE)
# ci_lancet(): "0.83 (0.66-1.05)" -> "0·83 (0·66–1·05)"
ci_lancet <- function(est, lo, hi, digits = 2)
  ld(sprintf(paste0("%.", digits, "f (%.", digits, "f–%.", digits, "f)"), est, lo, hi))
# p_lancet(): two significant figures, p<0·0001 below the threshold
p_lancet <- function(p) ifelse(p < 1e-4, "<0·0001",
                               ld(formatC(signif(p, 2), digits = 2, format = "fg", flag = "#")))
# Use around figure code only: options(OutDec = "·") gives midline axis ticks
# (ggplot2 default labels, formatC, forestploter); reset with options(OutDec = ".").
# fp_midline(): midline decimals on forestploter x-axis tick labels, applied after the plot
# is built (setting OutDec while forestploter builds the plot breaks set_labs arrows)
fp_midline <- function(pt) {
  for (i in which(grepl("^xaxis", pt$layout$name))) {
    g <- pt$grobs[[i]]
    pt$grobs[[i]] <- grid::editGrob(g, "label", label = ld(as.character(grid::getGrob(g, "label")$label)))
  }
  pt
}
