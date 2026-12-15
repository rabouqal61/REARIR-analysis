# R-BIOSTATISTICS v1.1 — fonctions utilitaires
# A sourcer depuis analysis_scripts/00_setup.R. Aucune fonction n'affiche de ligne
# individuelle de donnees : toutes les sorties sont agregees.

# ------------------------------------------------------------
# 1. Arborescence (ne cree que les dossiers absents)
# ------------------------------------------------------------
create_project_dirs <- function(root = ".") {
  stopifnot(dir.exists(root))
  dirs <- file.path(root, c(
    "data/original", "data/derived", "scripts",
    "outputs/logs", "outputs/diagnostics", "outputs/intermediate",
    "tables/main", "tables/supplementary",
    "figures/main", "figures/supplementary",
    "reports/analysis_plan", "reports/results", "references"
  ))
  created <- dirs[!dir.exists(dirs)]
  for (d in created) dir.create(d, recursive = TRUE)
  invisible(created)
}

# ------------------------------------------------------------
# 2. Packages : disponibilite et versions (n'installe rien)
# ------------------------------------------------------------
# Utilise installed.packages() : ne charge aucun package (rapide, sans effet de bord).
check_packages <- function(packages) {
  ip <- utils::installed.packages()[, c("Package", "Version")]
  ok <- packages %in% ip[, "Package"]
  data.frame(
    package   = packages,
    installed = ok,
    version   = ifelse(ok, ip[match(packages, ip[, "Package"]), "Version"], NA_character_),
    row.names = NULL
  )
}

# ------------------------------------------------------------
# 3. Inspection agregee d'un jeu de donnees
# ------------------------------------------------------------
inspect_dataset <- function(data, id = NULL) {
  stopifnot(is.data.frame(data))
  vars <- data.frame(
    variable  = names(data),
    class     = vapply(data, function(x) class(x)[1], character(1)),
    n_missing = vapply(data, function(x) sum(is.na(x)), integer(1)),
    pct_missing = round(100 * vapply(data, function(x) mean(is.na(x)), numeric(1)), 1),
    n_distinct  = vapply(data, function(x) length(unique(x[!is.na(x)])), integer(1)),
    row.names = NULL
  )
  out <- list(
    n_rows = nrow(data),
    n_cols = ncol(data),
    duplicated_rows = sum(duplicated(data)),
    variables = vars
  )
  if (!is.null(id)) {
    stopifnot(id %in% names(data))
    out$duplicated_ids <- sum(duplicated(data[[id]]))
  }
  out
}

# ------------------------------------------------------------
# 4. Coherence des dates : compte les incoherences sans afficher les lignes
#    pairs = list(c("admission", "discharge"), c("admission", "death"))
# ------------------------------------------------------------
check_date_order <- function(data, pairs) {
  do.call(rbind, lapply(pairs, function(p) {
    start <- data[[p[1]]]; end <- data[[p[2]]]
    both <- !is.na(start) & !is.na(end)
    data.frame(
      start = p[1], end = p[2],
      n_both_present = sum(both),
      n_end_before_start = sum(end[both] < start[both]),
      n_same_day = sum(end[both] == start[both])
    )
  }))
}

# ------------------------------------------------------------
# 5. Valeurs hors plage plausible : compte par variable
#    ranges = list(age = c(18, 110), sofa = c(0, 24))
# ------------------------------------------------------------
check_ranges <- function(data, ranges) {
  do.call(rbind, lapply(names(ranges), function(v) {
    x <- data[[v]]; r <- ranges[[v]]
    data.frame(variable = v, min_allowed = r[1], max_allowed = r[2],
               n_below = sum(x < r[1], na.rm = TRUE),
               n_above = sum(x > r[2], na.rm = TRUE))
  }))
}

# ------------------------------------------------------------
# 6. Structure multicentrique : patients et evenements par cluster
# ------------------------------------------------------------
cluster_summary <- function(data, cluster, event = NULL, small = 10) {
  g <- split(seq_len(nrow(data)), data[[cluster]])
  n <- vapply(g, length, integer(1))
  res <- list(
    n_clusters = length(g),
    patients_per_cluster = summary(n),
    clusters_below_small = sum(n < small)
  )
  if (!is.null(event)) {
    e <- vapply(g, function(i) sum(data[[event]][i] == 1, na.rm = TRUE), numeric(1))
    res$events_per_cluster  <- summary(e)
    res$clusters_zero_event <- sum(e == 0)
  }
  res
}

# ------------------------------------------------------------
# 7. Journal d'execution et informations de session
# ------------------------------------------------------------
log_step <- function(message, file = "outputs/logs/analysis_log.txt") {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", message, "\n",
      file = file, append = TRUE)
  invisible(file)
}

save_session_information <- function(file = "outputs/logs/session_info.txt") {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file)
  invisible(file)
}

# ------------------------------------------------------------
# 8. Format des p et des IC (references/conventions.md)
#    Noms fmt_* : ggsurvfit exporte deja format_p()
# ------------------------------------------------------------
fmt_p <- function(p) {
  ifelse(is.na(p), "",
  ifelse(p < 0.001, "<0.001",
  ifelse(p < 0.01, formatC(p, format = "f", digits = 3),
                   formatC(p, format = "f", digits = 2))))
}

fmt_ratio_ci <- function(est, lo, hi, digits = 2) {
  f <- function(x) formatC(x, format = "f", digits = digits)
  paste0(f(est), " (", f(lo), "–", f(hi), ")")
}

# ------------------------------------------------------------
# 9. Variables continues approximativement symetriques (Tableau 1)
#    |asymetrie| < seuil sur l'echantillon total -> mean (SD) ; sinon median [IQR].
#    A completer par un controle visuel (histogramme).
# ------------------------------------------------------------
symmetric_vars <- function(data, vars, threshold = 1) {
  skew <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 3 || stats::sd(x) == 0) return(NA_real_)
    mean((x - mean(x))^3) / stats::sd(x)^3
  }
  num <- vars[vapply(data[vars], is.numeric, logical(1)) &
              vapply(data[vars], function(x) length(unique(stats::na.omit(x))) > 2, logical(1))]
  s <- vapply(data[num], skew, numeric(1))
  num[!is.na(s) & abs(s) < threshold]
}

# ------------------------------------------------------------
# 10. SMD pour gtsummary::add_stat() (2 groupes), sans dependance au package smd
#     Continue : (m1 - m2) / sqrt((v1 + v2) / 2)  (valeur absolue)
#     Categorielle : SMD multivarie de Yang & Dalton (= |p1-p2|/sd poolee si binaire)
#     Usage : tbl_summary(...) |> add_stat(fns = everything() ~ smd_stat) |>
#             modify_header(smd ~ "**SMD**")
# ------------------------------------------------------------
smd_value <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  x <- x[ok]; g <- droplevels(as.factor(g[ok]))
  if (nlevels(g) != 2) stop("smd_value : exactement 2 groupes requis")
  lv <- levels(g)
  if (is.numeric(x) && length(unique(x)) > 2) {
    x1 <- x[g == lv[1]]; x2 <- x[g == lv[2]]
    return(abs(mean(x1) - mean(x2)) / sqrt((stats::var(x1) + stats::var(x2)) / 2))
  }
  x <- droplevels(as.factor(x))
  if (nlevels(x) < 2) return(0)
  p1 <- prop.table(table(x[g == lv[1]]))[-1]
  p2 <- prop.table(table(x[g == lv[2]]))[-1]
  covm <- function(p) { m <- -outer(p, p); diag(m) <- p * (1 - p); m }
  s <- (covm(p1) + covm(p2)) / 2
  dlt <- p1 - p2
  sqrt(as.numeric(t(dlt) %*% solve(s) %*% dlt))
}

smd_stat <- function(data, variable, by, ...) {
  data.frame(smd = smd_value(data[[variable]], data[[by]]))
}
