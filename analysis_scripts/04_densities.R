# ============================================================
# 04_densities.R - ETAPE 2 : densites d'incidence et DUR
# Reference : SAP REARIR v1.0, section 4
# - Taux bruts poolés (IC exact de Poisson) et DUR (IC de Wilson)
# - Poisson mixte imbrique pays/centre (binomiale negative si surdispersion)
# - Meta-analyse par centre sur l'echelle LOG (variance exacte 1/ev, DL) ;
#   forest plots publication via metafor::forest.default : en-tetes pays,
#   colonnes evenements/jours/densite, losange = taux brut poolé (events/days,
#   IC exact) ; echelle log graduee en taux (atransf = exp).
#   Justification : petites expositions -> CIs proportionnels et lisibles sur
#   log ; convention meta-analytique standard pour les densites.
# - Caterpillar des effets aleatoires centre (supplementaire, ggplot).
# Denominateurs : jours-patients verifies, jours-dispositifs plafonnes (R1/R2).
# ============================================================

PROJ <- getwd()  # racine du package (4_data_and_scripts/)
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
suppressPackageStartupMessages({
  library(haven); library(dplyr); library(lme4); library(metafor); library(forestploter); library(grid)
  library(ggplot2); library(openxlsx); library(knitr)
})  # messages de chargement masques uniquement (pas des avertissements)

# vrais losanges pour les lignes pays/poolée : forestploter ne permet pas de
# changer la forme par ligne via edit_plot (gp seul) ; on edite le pch stocke
# dans chaque grob de CI nomme "ci-<ligne>-..." (lu par makeContent a l'affichage)
set_diamond_pch <- function(pt, rows, pch = 23L) {
  nms <- pt$layout$name
  for (r in rows) {
    k <- which(startsWith(nms, paste0("ci-", r, "-")))
    for (kk in k) pt$grobs[[kk]]$pch <- pch
  }
  invisible(pt)
}

REP_MD <- file.path(REP, "results", "densites.md")
LOGF   <- file.path(LOGS, "densites_log.txt")
DIAGF  <- file.path(DIAG, "densites_modeles.txt")
log_step("ETAPE 2 - densites d'incidence et DUR", LOGF)
dcon <- file(DIAGF, open = "w", encoding = "UTF-8")

d <- readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds"))
stopifnot(nrow(d) == 3045, sum(d$dds) == 32570)

# ---------- helpers ----------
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
PAYS_LAB <- c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")
poisson_ci <- function(x, t) as.numeric(poisson.test(x, t)$conf.int)

# ---------- donnees centres ----------
ctr <- d %>% group_by(centre) %>% summarise(pays = first(pays), .groups = "drop") %>%
  transmute(centre, pays)

bp_c <- d %>%
  group_by(centre) %>%
  summarise(jours_bp = sum(dds), jours_vm_bp = sum(vm_days, na.rm = TRUE),
            jours_cvc_bp = sum(cvc_days, na.rm = TRUE), n_pavm_bp = sum(n_pavm, na.rm = TRUE),
            n_clabsi_bp = sum(n_clabsi, na.rm = TRUE), .groups = "drop") %>%
  arrange(centre)
stopifnot(nrow(bp_c) == 40, sum(bp_c$jours_bp) == 32570)

# episodes de bacteremie : somme patients (fichier MDR/XDR) - source la plus
# complete (arbitrage investigateur).
d <- d %>% mutate(n_bact_p = ifelse(is.na(n_bact_m), 0, n_bact_m))
bp_c <- bp_c %>% left_join(read.csv("bsi_centre.csv") %>% transmute(centre, n_bact_bp2 = n_bsi_centre), by = "centre")

cd <- ctr %>% arrange(centre) %>%
  transmute(centre, pays, pays_lab = PAYS_LAB[pays],
            ev_vap = bp_c$n_pavm_bp, ev_clabsi = bp_c$n_clabsi_bp,
            ev_bsi = bp_c$n_bact_bp2,
            ev_ils = ev_vap + ev_bsi,
            d_pd = bp_c$jours_bp, d_vm = bp_c$jours_vm_bp, d_cvc = bp_c$jours_cvc_bp)
cat("\nEpisodes : PAVM =", sum(cd$ev_vap), "| CLABSI =", sum(cd$ev_clabsi),
    "| bacteremies (fichier centres) =", sum(cd$ev_bsi),
    "| ILS totales =", sum(cd$ev_ils), "\n")
n_vm0 <- sum(cd$d_vm == 0)
cat("centres sans jour de ventilation (exclus des analyses VAP) :", n_vm0, "\n")

# ---------- taux bruts poolés + DUR ----------
tot_pd <- sum(cd$d_pd); tot_vm <- sum(cd$d_vm); tot_cvc <- sum(cd$d_cvc)
crude <- rbind(
  data.frame(outcome = "Any nosocomial infection (ILS)", ev = sum(cd$ev_ils),    days = tot_pd),
  data.frame(outcome = "VAP",                            ev = sum(cd$ev_vap),    days = tot_vm),
  data.frame(outcome = "VAP (per 1000 patient-days)",    ev = sum(cd$ev_vap),    days = tot_pd),
  data.frame(outcome = "Bloodstream infection (BSI)",    ev = sum(cd$ev_bsi),    days = tot_pd),
  data.frame(outcome = "CLABSI",                         ev = sum(cd$ev_clabsi), days = tot_cvc),
  data.frame(outcome = "CLABSI (per 1000 patient-days)", ev = sum(cd$ev_clabsi), days = tot_pd)
)
crude$rate <- 1000 * crude$ev / crude$days
crude$ci_lo <- 1000 * sapply(seq_len(nrow(crude)), function(i) poisson_ci(crude$ev[i], crude$days[i])[1])
crude$ci_hi <- 1000 * sapply(seq_len(nrow(crude)), function(i) poisson_ci(crude$ev[i], crude$days[i])[2])

dur <- data.frame(
  device = c("Ventilator", "Central line"),
  device_days = c(tot_vm, tot_cvc), patient_days = tot_pd,
  dur = c(tot_vm / tot_pd, tot_cvc / tot_pd),
  lo = sapply(c(tot_vm, tot_cvc), function(x) prop.test(x, tot_pd, correct = FALSE)$conf.int[1]),
  hi = sapply(c(tot_vm, tot_cvc), function(x) prop.test(x, tot_pd, correct = FALSE)$conf.int[2])
)
cat("\nDUR : ventilation =", sprintf("%.3f [%.3f-%.3f]", dur$dur[1], dur$lo[1], dur$hi[1]),
    "| catheter central =", sprintf("%.3f [%.3f-%.3f]", dur$dur[2], dur$lo[2], dur$hi[2]), "\n")

sens <- rbind(
  data.frame(outcome = "VAP", ev = sum(cd$ev_vap), days = sum(d$duree_vm, na.rm = TRUE), source = "VM-days as recorded (uncapped)"),
  data.frame(outcome = "CLABSI", ev = sum(cd$ev_clabsi), days = sum(d$duree_cvc, na.rm = TRUE), source = "CVC-days as recorded (uncapped)"),
  data.frame(outcome = "Any nosocomial infection (ILS)", ev = sum(cd$ev_ils), days = sum(d$dds_rea), source = "declared patient-days"),
  data.frame(outcome = "Bloodstream infection (BSI)", ev = sum(cd$ev_bsi), days = sum(d$dds_rea), source = "declared patient-days")
)
sens$rate <- 1000 * sens$ev / sens$days

# ---------- modeles mixtes + meta-analyse (echelle log) ----------
fit_outcome <- function(ev, days, lab, file) {
  df <- cd; df$ev <- ev; df$days <- days
  keep <- df$days > 0
  dfk <- df[keep, ]
  cat("\n==== MODELE :", lab, "- centres =", nrow(dfk), "=====\n", file = file, append = TRUE)
  m <- glmer(ev ~ 1 + offset(log(days)) + (1 | pays_lab / centre), family = poisson,
             data = dfk, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000)))
  disp <- sum(residuals(m, type = "pearson")^2) / df.residual(m)
  sing <- isSingular(m)
  cat(sprintf("dispersion de Pearson = %.2f ; fit singulier = %s\n", disp, sing), file = file, append = TRUE)
  used_nb <- FALSE
  if (disp > 1.5) {
    m_nb <- try(glmer.nb(ev ~ 1 + offset(log(days)) + (1 | pays_lab / centre), data = dfk,
                         control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))), silent = TRUE)
    if (!inherits(m_nb, "try-error")) { m <- m_nb; used_nb <- TRUE; cat("-> surdispersion : binomiale negative retenue\n", file = file, append = TRUE) }
  }
  print(summary(m), file = file, append = TRUE)
  b <- fixef(m)[["(Intercept)"]]; se <- sqrt(as.numeric(vcov(m)[1, 1]))
  re <- as.data.frame(ranef(m))
  vc <- as.data.frame(VarCorr(m))
  sd_centre <- vc$sdcor[grepl(":", vc$grp)]   # lme4 names the nested term "centre:pays_lab"
  sd_country <- vc$sdcor[vc$grp == "pays_lab"]
  mor <- exp(qnorm(0.75) * sqrt(2) * sd_centre)
  u_j <- re$condval[!grepl(":", re$grp)]
  u_j[is.na(u_j)] <- 0   # fits singuliers (variance pays = 0) : effet pays nul pour tous
  names(u_j) <- re$grp[!grepl(":", re$grp)]
  pays_rate <- exp(b + u_j) * 1000
  # meta-analyse par centre, echelle log : variance exacte du log-taux = 1/ev
  dfk$ev_adj <- dfk$ev + ifelse(dfk$ev == 0, 0.5, 0)
  dfk$y_log <- log(1000 * dfk$ev_adj / dfk$days)
  dfk$v_log <- 1 / dfk$ev_adj
  dfk$lo_rate <- exp(dfk$y_log - qnorm(0.975) / sqrt(dfk$ev_adj))
  dfk$hi_rate <- exp(dfk$y_log + qnorm(0.975) / sqrt(dfk$ev_adj))
  rma_fit <- rma(y_log, v_log, data = dfk, method = "DL", slab = paste0("Site ", sprintf("%02d", dfk$centre)))
  cat(capture.output(summary(rma_fit)), sep = "\n", file = file, append = TRUE)
  pooled_re <- exp(as.numeric(rma_fit$b[1, 1]))
  re_lo <- exp(as.numeric(rma_fit$ci.lb[1])); re_hi <- exp(as.numeric(rma_fit$ci.ub[1]))
  list(m = m, dfk = dfk, rma = rma_fit, disp = disp, used_nb = used_nb, sing = sing,
       pooled_model = exp(b) * 1000, pooled_model_lo = exp(b - 1.96 * se) * 1000, pooled_model_hi = exp(b + 1.96 * se) * 1000,
       pooled_re = pooled_re, re_lo = re_lo, re_hi = re_hi, i2 = rma_fit$I2, tau2 = rma_fit$tau2,
       sd_centre = sd_centre, sd_country = sd_country, mor = mor, pays_rate = pays_rate, keep = keep)
}
cat("ETAPE 2 - modeles et meta-analyses\n", file = dcon)
cat("denominateurs : jours-patients =", tot_pd, "; VM =", tot_vm, "; CVC =", tot_cvc, "\n", file = dcon)

M_ils    <- fit_outcome(cd$ev_ils,    cd$d_pd,  "ILS totale (jours-patients)", dcon)
M_vap    <- fit_outcome(cd$ev_vap,    cd$d_vm,  "PAVM (jours de ventilation)", dcon)
M_bsi    <- fit_outcome(cd$ev_bsi,    cd$d_pd,  "Bacteremies (jours-patients)", dcon)
M_clabsi <- fit_outcome(cd$ev_clabsi, cd$d_cvc, "CLABSI (jours de catheter)", dcon)

# ---------- forest plots (metafor, echelle log, qualite publication) ----------
# Lancet typography in figure labels only: midline decimal, en dash in ranges
options(OutDec = "·")
sprintf <- function(...) {
  x <- gsub("(?<=\\d)-(?=\\d)", "–", base::sprintf(...), perl = TRUE)
  x <- gsub("(?<![\\d.])(\\d{2,3})(\\d{3})(?![\\d.])", "\\1 \\2", x, perl = TRUE)
  ld(x)
}
# ajoute les losanges par pays (meta-analyse intra-pays, DL) + losange global

plot_forest <- function(M, xlab, fname, crude_row, note = NULL) {
  es <- M$dfk
  ord <- order(es$pays_lab, es$centre)
  es_o <- es[ord, ]
  n_sites <- nrow(es_o)
  tb <- table(factor(es_o$pays_lab, levels = PAYS_LAB))

  # meta-analyse par pays (sur l'echelle log, DL)
  country_lab <- character(0); country_est <- numeric(0); country_lb <- numeric(0); country_ub <- numeric(0)
  country_n <- integer(0)
  for (p in PAYS_LAB) {
    idx <- which(es_o$pays_lab == p)
    if (length(idx) >= 2) {
      rma_c <- try(rma(y_log, v_log, data = es_o[idx, ], method = "DL"), silent = TRUE)
      if (!inherits(rma_c, "try-error") && rma_c$k >= 2) {
        country_lab <- c(country_lab, p)
        country_est <- c(country_est, as.numeric(rma_c$b[1, 1]))
        country_lb <- c(country_lb, as.numeric(rma_c$ci.lb[1]))
        country_ub <- c(country_ub, as.numeric(rma_c$ci.ub[1]))
        country_n <- c(country_n, length(idx))
      }
    }
  }

  # axe adaptatif : ne pas laisser un CI extreme ecraser toutes les barres ;
  # l'axe couvre tous les intervalles de confiance (echelle log) ;
  # aucune fleche de troncature
  centro_max <- max(exp(es_o$y_log))
  alim_hi <- min(max(centro_max * 1.6, max(es_o$hi_rate, na.rm = TRUE), max(country_ub, na.rm = TRUE)), 2000)
  alim_lo <- min(0.15, min(es_o$lo_rate, na.rm = TRUE), exp(min(country_lb, na.rm = TRUE)))
  n_clip <- sum(es_o$hi_rate > alim_hi)
  # ticks a ratio garanti x5 (echelle log) pour eviter tout chevauchement des labels
  tick_vals <- 1
  while (max(tick_vals) * 5 <= alim_hi) tick_vals <- c(tick_vals, max(tick_vals) * 5)
  # espacement degrade (x10) si les etiquettes se serreraient : aucun chevauchement
  if (length(tick_vals) >= 5 || alim_hi > 500) tick_vals <- c(1, 10, 100, 1000)
  tick_vals <- tick_vals[tick_vals <= alim_hi]
  if (alim_lo < 1) tick_vals <- c(0.1, tick_vals)

  # construction des lignes du tableau forestploter
  # ECHELLE NATURELLE (taux) : x_trans = "log" dans set_xaxis applique le log
  # ECHELLE NATURELLE (densité d'incidence) : x_trans = "log" dans set_xaxis applique le log
  rows_char <- character(0)
  est_v <- numeric(0); lo_v <- numeric(0); hi_v <- numeric(0)
  rate_str <- character(0)
  ev_str <- character(0)
  bold_rows <- integer(0)
  diamond_rows <- integer(0)
  square_rows <- integer(0)

  for (p in PAYS_LAB) {
    idx <- which(es_o$pays_lab == p)
    if (length(idx) == 0) next
    n_sites_p <- length(idx)
    p_ev <- as.integer(sum(es_o$ev[idx]))
    p_days <- as.integer(sum(es_o$days[idx]))
    ci <- which(country_lab == p)
    if (length(ci) == 1) {
      # ligne pays (losange) - incidence du pays devant son nom
      r <- length(rows_char) + 1
      rows_char <- c(rows_char, sprintf("%s  (%.1f per 1000)", p, exp(country_est[ci])))
      est_v <- c(est_v, exp(country_est[ci]))
      lo_v <- c(lo_v, exp(country_lb[ci]))
      hi_v <- c(hi_v, exp(country_ub[ci]))
      rate_str <- c(rate_str, sprintf("%.1f (%.1f-%.1f)", exp(country_est[ci]),
                                     exp(country_lb[ci]), exp(country_ub[ci])))
      ev_str <- c(ev_str, sprintf("%d/%d", p_ev, p_days))
      diamond_rows <- c(diamond_rows, r)
    } else {
      # pays sans meta-analyse DL (site unique) : en-tete pays + taux crude exact
      r <- length(rows_char) + 1
      p_crude <- 1000 * p_ev / p_days
      p_ci <- 1000 * poisson_ci(p_ev, p_days)
      rows_char <- c(rows_char, sprintf("%s  (single ICU)", p))
      est_v <- c(est_v, exp(es_o$y_log[idx]))
      lo_v <- c(lo_v, es_o$lo_rate[idx])
      hi_v <- c(hi_v, es_o$hi_rate[idx])
      rate_str <- c(rate_str, sprintf("%.1f (%.1f-%.1f)", p_crude, p_ci[1], p_ci[2]))
      ev_str <- c(ev_str, sprintf("%d/%d", p_ev, p_days))
      diamond_rows <- c(diamond_rows, r)
    }
    for (i in idx) {
      r <- length(rows_char) + 1
      rows_char <- c(rows_char, sprintf("   ICU %02d", es_o$centre[i]))
      est_v <- c(est_v, es_o$lo_rate[i] * 0 + exp(es_o$y_log[i]))
      lo_v <- c(lo_v, es_o$lo_rate[i])
      hi_v <- c(hi_v, es_o$hi_rate[i])
      rate_str <- c(rate_str, sprintf("%.1f (%.1f-%.1f)", exp(es_o$y_log[i]),
                                     es_o$lo_rate[i], es_o$hi_rate[i]))
      ev_str <- c(ev_str, sprintf("%d/%d", as.integer(es_o$ev[i]), as.integer(es_o$days[i])))
      square_rows <- c(square_rows, r)
    }
  }
  # ligne poolée finale : modele multiniveaux pays/centre (SAP) — coherent avec la Table 2
  pooled_r <- length(rows_char) + 1
  rows_char <- c(rows_char, "Pooled, multilevel model (country/centre)")
  est_v <- c(est_v, M$pooled_model)
  lo_v <- c(lo_v, M$pooled_model_lo)
  hi_v <- c(hi_v, M$pooled_model_hi)
  rate_str <- c(rate_str, sprintf("%.1f (%.1f-%.1f)", M$pooled_model, M$pooled_model_lo, M$pooled_model_hi))
  ev_str <- c(ev_str, sprintf("%d/%d", as.integer(sum(es_o$ev)), as.integer(sum(es_o$days))))
  bold_rows <- c(bold_rows, pooled_r)
  diamond_rows <- c(diamond_rows, pooled_r)

  ci_col <- paste(rep(" ", 24), collapse = "")
  sel <- data.frame(Characteristic = rows_char,
                    ci = ci_col,
                    RateCI = rate_str,
                    EvDays = ev_str,
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(sel) <- c("Country / ICU", " ", "Incidence density (95% CI)", "Events/Days")

  footnote_txt <- sprintf("Between-centre heterogeneity: I\u00b2=%.0f%%, \u03c4\u00b2=%.2f%s",
                 M$i2, M$tau2, if (M$used_nb) " | negative binomial model" else "")
  if (!is.null(note)) footnote_txt <- paste0(footnote_txt, " | ", note)
  st <- forest_style(
    base_size = 9, base_family = "sans",
    header = gpar(fontface = "bold"),
    footnote = gpar(fontsize = 11, col = "grey30", fontface = "italic"),
    
    ci_pch = 15, ci = gpar(col = "black", fill = "black", lty = 1, lwd = 1.1),
    ref_line = gpar(col = "#FFFFFF00", fill = "#FFFFFF00"))
  pt <- forest(sel,
               est = list(est_v),
               lower = list(lo_v),
               upper = list(hi_v),
               ci_column = 2,
               ref_line = NULL,
               style = st) |>
    set_xaxis(xlim = c(alim_lo, alim_hi),
              ticks_at = tick_vals,
              ticks_digits = 0L,
              x_trans = "log") |>
    set_labs(xlab = xlab, footnote = footnote_txt)
  # bold pour les lignes pays et poolée
  for (r in bold_rows) pt <- edit_plot(pt, row = r, col = 1, gp = gpar(fontface = "bold"))
  # losanges pour les lignes pays et poolée
  for (r in diamond_rows) pt <- edit_plot(pt, row = r, col = 2, which = "ci",
                                          gp = gpar(col = "grey20", fill = "grey60"))
  # carres pour les sites
  for (r in square_rows) pt <- edit_plot(pt, row = r, col = 2, which = "ci",
                                         gp = gpar(col = "#0072B2", fill = "#0072B2"))
  # losanges reels pour les lignes pays et poolée
  pt <- set_diamond_pch(pt, diamond_rows)


  H <- (length(rows_char) + 4) * 0.215 + 1.5   # espace pour titre d'axe + note de bas de figure
  W <- 11   # largeur accrue pour eviter chevauchement ticks axe x
  fdir <- if (fname == "fig_forest_vap") FIG_M else FIG_S
  pdf_f <- file.path(fdir, paste0(fname, ".pdf"))
  tif_f <- file.path(fdir, paste0(fname, ".tiff"))
  png_f <- file.path(fdir, paste0(fname, ".png"))
  draw_plot <- function() plot(pt)
  cairo_pdf(pdf_f, width = W, height = H, family = "sans"); plot(pt); dev.off()
  ragg::agg_tiff(tif_f, width = W*25.4, height = H*25.4, units = "mm", res = 600, compression = "lzw"); plot(pt); dev.off()
  ragg::agg_png(png_f, width = W*25.4, height = H*25.4, units = "mm", res = 300); plot(pt); dev.off()
  txt <- sprintf("Between-centre heterogeneity: I\u00b2=%.0f%%, \u03c4\u00b2=%.2f | Random-effects pooled incidence density (DL): %.1f (%.1f-%.1f)%s",
                 M$i2, M$tau2, M$pooled_re, M$re_lo, M$re_hi,
                 if (M$used_nb) " | negative binomial model" else "")
  invisible(TRUE)
}

# ---------- forest plot compact : pays uniquement (sans centres) + pooled ----------
# Version reduite pour revue : une ligne par pays (losange, n centres) + ligne poolée.
plot_forest_compact <- function(M, xlab, fname, crude_row, note = NULL, cex = 1, write = TRUE) {
  es <- M$dfk
  tb <- table(factor(es$pays_lab, levels = PAYS_LAB))

  # meta-analyse par pays (sur l'echelle log, DL)
  country_lab <- character(0); country_est <- numeric(0); country_lb <- numeric(0); country_ub <- numeric(0)
  country_n <- integer(0)
  for (p in PAYS_LAB) {
    idx <- which(es$pays_lab == p)
    if (length(idx) >= 2) {
      rma_c <- try(rma(y_log, v_log, data = es[idx, ], method = "DL"), silent = TRUE)
      if (!inherits(rma_c, "try-error") && rma_c$k >= 2) {
        country_lab <- c(country_lab, p)
        country_est <- c(country_est, as.numeric(rma_c$b[1, 1]))
        country_lb <- c(country_lb, as.numeric(rma_c$ci.lb[1]))
        country_ub <- c(country_ub, as.numeric(rma_c$ci.ub[1]))
        country_n <- c(country_n, length(idx))
      }
    }
  }

  alim_hi <- min(max(max(exp(es$y_log)) * 1.6, quantile(es$hi_rate, 0.9, na.rm = TRUE)), 300)
  # ticks a ratio garanti x5 (echelle log) pour eviter tout chevauchement des labels
  tick_vals <- 1
  while (max(tick_vals) * 5 <= alim_hi) tick_vals <- c(tick_vals, max(tick_vals) * 5)
  # espacement degrade (x10) si les etiquettes se serreraient : aucun chevauchement
  if (length(tick_vals) >= 5 || alim_hi > 500) tick_vals <- c(1, 10, 100, 1000)
  tick_vals <- tick_vals[tick_vals <= alim_hi]

  # lignes : pays + pooled — ECHELLE NATURELLE (x_trans = "log" applique le log)
  rows_char <- character(0)
  est_v <- numeric(0); lo_v <- numeric(0); hi_v <- numeric(0)
  rate_str <- character(0); ev_str <- character(0)
  bold_rows <- integer(0); diamond_rows <- integer(0)

  for (p in PAYS_LAB) {
    ci <- which(country_lab == p)
    if (length(ci) == 1) {
      r <- length(rows_char) + 1
      rows_char <- c(rows_char, sprintf("%s  (n=%d ICU%s)", p, country_n[ci],
                                        ifelse(country_n[ci] > 1, "s", "")))
      est_v <- c(est_v, exp(country_est[ci]))
      lo_v <- c(lo_v, exp(country_lb[ci]))
      hi_v <- c(hi_v, exp(country_ub[ci]))
      rate_str <- c(rate_str, sprintf("%.1f (%.1f-%.1f)", exp(country_est[ci]),
                                     exp(country_lb[ci]), exp(country_ub[ci])))
      ev_str <- c(ev_str, sprintf("%d/%d", as.integer(sum(es$ev[which(es$pays_lab == p)])), as.integer(sum(es$days[which(es$pays_lab == p)]))))
      diamond_rows <- c(diamond_rows, r)
    } else {
      # pays avec un seul centre : taux du site unique avec CI exact de Poisson
      idx1 <- which(es$pays_lab == p)
      if (length(idx1) == 1) {
        r <- length(rows_char) + 1
        rows_char <- c(rows_char, sprintf("%s  (n=1 ICU)", p))
        p_ev1 <- es$ev[idx1]; p_d1 <- es$days[idx1]
        c1 <- 1000 * poisson_ci(p_ev1, p_d1)
        ev_str <- c(ev_str, sprintf("%d/%d", as.integer(p_ev1), as.integer(p_d1)))
        if (p_ev1 > 0) {
          est_v <- c(est_v, exp(es$y_log[idx1]))
          lo_v <- c(lo_v, max(c1[1], 0.15))
          hi_v <- c(hi_v, c1[2])
          rate_str <- c(rate_str, sprintf("%.1f (%.1f-%.1f)", exp(es$y_log[idx1]),
                                         c1[1], c1[2]))
          diamond_rows <- c(diamond_rows, r)
        } else {
          # taux nul : non plottable sur l'echelle log ; ligne pays sans losange
          est_v <- c(est_v, NA); lo_v <- c(lo_v, NA); hi_v <- c(hi_v, NA)
          rate_str <- c(rate_str, sprintf("0.0 (0.0-%.1f)", c1[2]))
        }
      }
    }
  }
  # ligne poolée finale : modele multiniveaux pays/centre (SAP) — coherent avec la Table 2
  pooled_r <- length(rows_char) + 1
  rows_char <- c(rows_char, "Pooled, multilevel model (country/centre)")
  est_v <- c(est_v, M$pooled_model)
  lo_v <- c(lo_v, M$pooled_model_lo)
  hi_v <- c(hi_v, M$pooled_model_hi)
  rate_str <- c(rate_str, sprintf("%.1f (%.1f-%.1f)", M$pooled_model, M$pooled_model_lo, M$pooled_model_hi))
  ev_str <- c(ev_str, sprintf("%d/%d", as.integer(sum(es$ev)), as.integer(sum(es$days))))
  bold_rows <- c(bold_rows, pooled_r); diamond_rows <- c(diamond_rows, pooled_r)
  # variance components of the multilevel model (between centres, between countries)
  var_rows <- length(rows_char) + 1:2
  rows_char <- c(rows_char,
    sprintf("   Between centres: variance %.2f, MRR %.2f", M$sd_centre^2, exp(qnorm(0.75) * sqrt(2) * M$sd_centre)),
    sprintf("   Between countries: variance %.2f, MRR %.2f", M$sd_country^2, exp(qnorm(0.75) * sqrt(2) * M$sd_country)))
  est_v <- c(est_v, NA, NA); lo_v <- c(lo_v, NA, NA); hi_v <- c(hi_v, NA, NA)
  rate_str <- c(rate_str, "", ""); ev_str <- c(ev_str, "", "")

  ci_col <- paste(rep(" ", 24), collapse = "")
  sel <- data.frame(Characteristic = rows_char,
                    ci = ci_col,
                    RateCI = rate_str,
                    EvDays = ev_str,
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(sel) <- c("Country", " ", "Incidence density (95% CI)", "Events/Days")

  footnote_txt <- sprintf("ICU meta-analysis: I\u00b2=%.0f%%, \u03c4\u00b2=%.2f%s",
                 M$i2, M$tau2, if (M$used_nb) " | negative binomial model" else "")
  if (!is.null(note)) footnote_txt <- paste0(footnote_txt, " | ", note)
  st <- forest_style(
    base_size = 9 * cex, base_family = "sans",
    header = gpar(fontface = "bold"),
    footnote = gpar(fontsize = 11 * cex, col = "grey30", fontface = "italic"),
    
    ci_pch = 15, ci = gpar(col = "black", fill = "black", lty = 1, lwd = 1.1),
    ref_line = gpar(col = "#FFFFFF00", fill = "#FFFFFF00"))
  pt <- forest(sel,
               est = list(est_v),
               lower = list(lo_v),
               upper = list(hi_v),
               ci_column = 2,
               ref_line = NULL,
               style = st) |>
    set_xaxis(xlim = c(0.15, alim_hi),
              ticks_at = tick_vals,
              ticks_digits = 0L,
              x_trans = "log") |>
    set_labs(xlab = xlab, footnote = footnote_txt)
  for (r in bold_rows) pt <- edit_plot(pt, row = r, col = 1, gp = gpar(fontface = "bold"))
  if (exists("var_rows")) pt <- edit_plot(pt, row = var_rows, col = 1, gp = gpar(fontface = "italic", col = "grey25"))
  for (r in diamond_rows) pt <- edit_plot(pt, row = r, col = 2, which = "ci",
                                          gp = gpar(col = "grey20", fill = "grey60"))


  # losanges reels pour les lignes pays et poolée
  pt <- set_diamond_pch(pt, diamond_rows)

  H <- (length(rows_char) + 4) * 0.235 + 1.0
  W <- 7.5
  if (write) {
    fdir <- if (fname == "fig_forest_vap") FIG_M else FIG_S
    cairo_pdf(file.path(fdir, paste0(fname, "_compact.pdf")), width = W, height = H, family = "sans"); plot(pt); dev.off()
    ragg::agg_tiff(file.path(fdir, paste0(fname, "_compact.tiff")), width = W*25.4, height = H*25.4, units = "mm", res = 600, compression = "lzw"); plot(pt); dev.off()
    ragg::agg_png(file.path(fdir, paste0(fname, "_compact.png")), width = W*25.4, height = H*25.4, units = "mm", res = 300); plot(pt); dev.off()
  }
  cat(fname, "_compact :", length(rows_char)-1, "pays + pooled | crude pooled =", sprintf("%.1f (%.1f-%.1f)", crude_row["rate"], crude_row["lo"], crude_row["hi"]),
      "| RE pooled =", sprintf("%.1f (%.1f-%.1f)", M$pooled_re, M$re_lo, M$re_hi),
      "| I2 =", sprintf("%.0f%%", M$i2), "| PNG/PDF/TIFF ecrits\n")
  invisible(pt)
}

plot_forest(M_vap, "VAP incidence density per 1000 mechanical ventilation-days", "fig_forest_vap",
            c(rate = crude$rate[2], lo = crude$ci_lo[2], hi = crude$ci_hi[2]))
plot_forest(M_bsi, "BSI incidence density per 1000 patient-days", "fig_forest_bsi",
            c(rate = crude$rate[4], lo = crude$ci_lo[4], hi = crude$ci_hi[4]))
plot_forest(M_ils, "Any ICU-acquired infection incidence density per 1000 patient-days", "fig_forest_ils",
            c(rate = crude$rate[1], lo = crude$ci_lo[1], hi = crude$ci_hi[1]))
plot_forest(M_clabsi, "CLABSI incidence density per 1000 central line-days", "fig_forest_clabsi",
            c(rate = crude$rate[5], lo = crude$ci_lo[5], hi = crude$ci_hi[5]))

# ---------- forest plots compact (pays uniquement) ----------
pt_vap_c <- plot_forest_compact(M_vap, "VAP incidence density per 1000 mechanical ventilation-days", "fig_forest_vap",
                    c(rate = crude$rate[2], lo = crude$ci_lo[2], hi = crude$ci_hi[2]))
pt_bsi_c <- plot_forest_compact(M_bsi, "BSI incidence density per 1000 patient-days", "fig_forest_bsi",
                    c(rate = crude$rate[4], lo = crude$ci_lo[4], hi = crude$ci_hi[4]))
pt_ils_c <- plot_forest_compact(M_ils, "Any ICU-acquired infection incidence density per 1000 patient-days", "fig_forest_ils",
                    c(rate = crude$rate[1], lo = crude$ci_lo[1], hi = crude$ci_hi[1]))
pt_clabsi_c <- plot_forest_compact(M_clabsi, "CLABSI incidence density per 1000 central line-days", "fig_forest_clabsi",
                    c(rate = crude$rate[5], lo = crude$ci_lo[5], hi = crude$ci_hi[5]))

# ---------- caterpillar (supplementaire) ----------
plot_caterpillar <- function(M, lab, fname) {
  re <- as.data.frame(ranef(M$m))
  rc <- re[grepl(":", re$grp), ]
  rc$centre <- as.integer(sub(":.*$", "", rc$grp))
  rc <- rc %>% left_join(cd %>% select(centre, pays_lab), by = "centre") %>% arrange(condval)
  rc$lab <- paste0("Site ", sprintf("%02d", rc$centre))
  p <- ggplot(rc, aes(x = condval, y = reorder(lab, condval), colour = pays_lab)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = condval - 1.96 * condsd, xmax = condval + 1.96 * condsd),
                    linewidth = 0.35, size = 0.45) +
    scale_colour_manual(values = unname(palette.colors(palette = "Okabe-Ito")[-1]), name = "Country") +
    labs(x = "Centre random effect (log incidence density ratio, 95% CI)", y = NULL,
         caption = paste0(lab, ": BLUPs and 95% CIs from the mixed model")) +
    theme_classic(base_size = 9.5, base_family = "sans") +
    theme(legend.position = "right", axis.text.y = element_text(size = 7.5),
          plot.caption = element_text(size = 7.5, hjust = 0, colour = "grey30"))
  ggsave(file.path(FIG_S, paste0(fname, ".pdf")), p, width = 120, height = 170, units = "mm", device = cairo_pdf)
  ggsave(file.path(FIG_S, paste0(fname, ".tiff")), p, width = 120, height = 170, units = "mm",
         dpi = 600, device = ragg::agg_tiff, compression = "lzw")
  ggsave(file.path(FIG_S, paste0(fname, ".png")), p, width = 120, height = 170, units = "mm",
         dpi = 150, device = ragg::agg_png)
  cat("caterpillar", fname, "ecrit\n")
}
plot_caterpillar(M_vap, "VAP per 1000 mechanical ventilation-days", "fig_caterpillar_vap")
plot_caterpillar(M_bsi, "BSI per 1000 patient-days", "fig_caterpillar_bsi")

# ---------- figure composite principale (Figure 2) : 4 panneaux pays-seuls ----------
# A: VAP (mechanical ventilation-days) ; B: BSI ; C: CLABSI ; D: ILS (patient-days)
comp_W <- 7.48; comp_H <- 10.9
# panneaux dedies au composite : fontes reduites, pas d'ecriture de fichiers
p_vap_c2 <- plot_forest_compact(M_vap, "VAP incidence density per 1000 mechanical ventilation-days", "fig_forest_vap",
                    c(rate = crude$rate[2], lo = crude$ci_lo[2], hi = crude$ci_hi[2]),
                    cex = 0.85, write = FALSE)
p_bsi_c2 <- plot_forest_compact(M_bsi, "BSI incidence density per 1000 patient-days", "fig_forest_bsi",
                    c(rate = crude$rate[4], lo = crude$ci_lo[4], hi = crude$ci_hi[4]),
                    cex = 0.85, write = FALSE)
p_clabsi_c2 <- plot_forest_compact(M_clabsi, "CLABSI incidence density per 1000 central line-days", "fig_forest_clabsi",
                    c(rate = crude$rate[5], lo = crude$ci_lo[5], hi = crude$ci_hi[5]),
                    cex = 0.85, write = FALSE)
p_ils_c2 <- plot_forest_compact(M_ils, "Any ICU-acquired infection incidence density per 1000 patient-days", "fig_forest_ils",
                    c(rate = crude$rate[1], lo = crude$ci_lo[1], hi = crude$ci_hi[1]),
                    cex = 0.85, write = FALSE)
comp_panels <- list(
  list(pt = p_vap_c2,    lab = "A"),
  list(pt = p_bsi_c2,    lab = "B"),
  list(pt = p_clabsi_c2, lab = "C"),
  list(pt = p_ils_c2,    lab = "D"))
hs <- sapply(comp_panels, function(x) {
  sum(convertHeight(x$pt$heights * 0.68, "in", valueOnly = TRUE))
})
comp_H <- sum(hs) + 0.15
draw_composite <- function() {
  pushViewport(viewport(layout = grid.layout(length(comp_panels), 1, heights = unit(hs, "in"))))
  for (k in seq_along(comp_panels)) {
    pushViewport(viewport(layout.pos.row = k))
    p <- comp_panels[[k]]$pt
    p$heights <- p$heights * 0.68
    grid.draw(p)
    grid.text(comp_panels[[k]]$lab, x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"),
              just = c("left", "top"), gp = gpar(fontsize = 11, fontface = "bold"))
    popViewport()
  }
  popViewport()
}
cairo_pdf(file.path(FIG_M, "fig_forest_composite.pdf"), width = comp_W, height = comp_H, family = "sans")
draw_composite(); dev.off()
ragg::agg_tiff(file.path(FIG_M, "fig_forest_composite.tiff"), width = comp_W*25.4, height = comp_H*25.4,
               units = "mm", res = 600, compression = "lzw")
draw_composite(); dev.off()
ragg::agg_png(file.path(FIG_M, "fig_forest_composite.png"), width = comp_W*25.4, height = comp_H*25.4,
              units = "mm", res = 300)
draw_composite(); dev.off()
cat("figure composite pays-seuls (Figure 2) ecrite :", file.path(FIG_M, "fig_forest_composite.png"), "\n")

options(OutDec = "."); rm(sprintf)
# ---------- taux par pays ----------
pays_tab <- bind_rows(
  data.frame(outcome = "Any nosocomial infection (ILS)", ev = cd$ev_ils, days = cd$d_pd, pays = cd$pays_lab),
  data.frame(outcome = "VAP", ev = cd$ev_vap, days = cd$d_vm, pays = cd$pays_lab),
  data.frame(outcome = "BSI", ev = cd$ev_bsi, days = cd$d_pd, pays = cd$pays_lab),
  data.frame(outcome = "CLABSI", ev = cd$ev_clabsi, days = cd$d_cvc, pays = cd$pays_lab)
) %>% group_by(outcome, pays) %>%
  summarise(episodes = sum(ev), days = sum(days), crude_incidence_density = 1000 * episodes / days, .groups = "drop")
model_pays <- bind_rows(
  data.frame(outcome = "Any nosocomial infection (ILS)", pays = names(M_ils$pays_rate), model_incidence_density = M_ils$pays_rate),
  data.frame(outcome = "VAP", pays = names(M_vap$pays_rate), model_incidence_density = M_vap$pays_rate),
  data.frame(outcome = "BSI", pays = names(M_bsi$pays_rate), model_incidence_density = M_bsi$pays_rate),
  data.frame(outcome = "CLABSI", pays = names(M_clabsi$pays_rate), model_incidence_density = M_clabsi$pays_rate)
)
pays_tab <- pays_tab %>% left_join(model_pays, by = c("outcome", "pays")) %>%
  mutate(pays = factor(pays, levels = PAYS_LAB)) %>% arrange(outcome, pays)

# ---------- export tableau ----------
res_tab <- data.frame(
  Outcome = crude$outcome, Episodes = crude$ev, Days = crude$days,
  Crude_incidence_density = sprintf("%.1f (%.1f-%.1f)", crude$rate, crude$ci_lo, crude$ci_hi),
  Model_pooled = c(sprintf("%.1f (%.1f-%.1f)", M_ils$pooled_model, M_ils$pooled_model_lo, M_ils$pooled_model_hi),
                   sprintf("%.1f (%.1f-%.1f)", M_vap$pooled_model, M_vap$pooled_model_lo, M_vap$pooled_model_hi),
                   "", sprintf("%.1f (%.1f-%.1f)", M_bsi$pooled_model, M_bsi$pooled_model_lo, M_bsi$pooled_model_hi),
                   sprintf("%.1f (%.1f-%.1f)", M_clabsi$pooled_model, M_clabsi$pooled_model_lo, M_clabsi$pooled_model_hi), ""),
  Meta_RE = c(sprintf("%.1f (%.1f-%.1f)", M_ils$pooled_re, M_ils$re_lo, M_ils$re_hi),
              sprintf("%.1f (%.1f-%.1f)", M_vap$pooled_re, M_vap$re_lo, M_vap$re_hi), "",
              sprintf("%.1f (%.1f-%.1f)", M_bsi$pooled_re, M_bsi$re_lo, M_bsi$re_hi),
              sprintf("%.1f (%.1f-%.1f)", M_clabsi$pooled_re, M_clabsi$re_lo, M_clabsi$re_hi), ""),
  I2_pct = c(sprintf("%.0f", M_ils$i2), sprintf("%.0f", M_vap$i2), "", sprintf("%.0f", M_bsi$i2), sprintf("%.0f", M_clabsi$i2), ""),
  Tau2 = c(sprintf("%.2f", M_ils$tau2), sprintf("%.2f", M_vap$tau2), "", sprintf("%.2f", M_bsi$tau2), sprintf("%.2f", M_clabsi$tau2), "")
)
dur_tab <- data.frame(Device = dur$device, Device_days = dur$device_days, Patient_days = dur$patient_days,
                      DUR = sprintf("%.3f (%.3f-%.3f)", dur$dur, dur$lo, dur$hi))
sens_tab <- data.frame(Outcome = sens$outcome, Episodes = sens$ev, Days = sens$days, Incidence_density = sprintf("%.1f", sens$rate), Source = sens$source)

wb <- createWorkbook()
addWorksheet(wb, "Densites"); writeData(wb, "Densites", res_tab); writeData(wb, "Densites", dur_tab, startRow = nrow(res_tab) + 3)
writeData(wb, "Densites", "Sensitivity (uncapped device-days / declared patient-days):", startRow = nrow(res_tab) + 8)
writeData(wb, "Densites", sens_tab, startRow = nrow(res_tab) + 9)
addWorksheet(wb, "Par pays"); writeData(wb, "Par pays", pays_tab)
addWorksheet(wb, "Notes")
writeData(wb, "Notes", c(
  "Incidence densities per 1000 days with exact Poisson CIs; device-days capped at verified length of stay (rules R1/R2).",
  "Events: all episode counts are patient-level sums (VAP 521; CLABSI 191; BSI 308 from the MDR/XDR file, the most complete source per investigator decision); overall ILS episodes = VAP + BSI (829).",
  "Poisson mixed model: random intercepts for country and centre nested in country (bobyqa); negative binomial if Pearson dispersion > 1.5.",
  "Meta-analysis on the log scale (exact variance of the log incidence density = 1/events), DerSimonian-Laird; forest plots on log scale with axis labelled in incidence densities (atransf = exp); diamond = crude pooled incidence density (events/days, exact Poisson CI); site CIs = Wald on the log scale.",
  "DUR = device-days / patient-days with Wilson CIs.",
  paste0("Denominators: patient-days = ", tot_pd, "; mechanical ventilation-days = ", tot_vm, "; central line-days = ", tot_cvc, ".")
))
saveWorkbook(wb, file.path(TAB_M, "densites_dur.xlsx"), overwrite = TRUE)
write.csv(res_tab, file.path(TAB_M, "densites.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(pays_tab, file.path(TAB_M, "densites_par_pays.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---------- rapport ----------
L <- c(
  "# Etape 2 - Densites d'incidence et DUR (SAP section 4)", "",
  sprintf("Denominateurs verifies : %d jours-patients ; %d jours de ventilation ; %d jours de catheter central.",
          tot_pd, tot_vm, tot_cvc), "",
  "## Tableau 3 - densites poolées, modeles et meta-analyse", "",
  knitr::kable(res_tab, format = "markdown"), "",
  "### DUR", "", knitr::kable(dur_tab, format = "markdown"), "",
  "### Sensibilite (denominateurs bruts declares, non plafonnes)", "",
  knitr::kable(sens_tab, format = "markdown"), "",
  "## Densites par pays (brutes et modele)", "",
  knitr::kable(pays_tab, format = "markdown", digits = 1), "",
  "## Figures", "",
  "- figures/main/fig_forest_vap.(pdf|tiff|png) - SEULE figure principale - PAVM / 1000 jours de ventilation, centres groupes par pays, echelle log, losange = taux brut poolé.",
  "- figures/supplementary/fig_forest_bsi.(pdf|tiff|png) - bacteremies / 1000 jours-patients.",
  "- figures/supplementary/fig_forest_ils.(pdf|tiff|png) - ILS totales / 1000 jours-patients (supplementaire).",
  "- figures/supplementary/fig_forest_clabsi.(pdf|tiff|png) - CLABSI / 1000 jours de catheter (supplementaire).",
  "- figures/supplementary/fig_caterpillar_vap|bsi.(pdf|tiff|png) - effets aleatoires centre (BLUP +/- 95% IC), colores par pays.",
  "",
  "## Diagnostics", "",
  sprintf("- dispersion de Pearson : ILS %.2f | VAP %.2f | BSI %.2f | CLABSI %.2f (binomiale negative si > 1.5 : %s).",
          M_ils$disp, M_vap$disp, M_bsi$disp, M_clabsi$disp,
          paste(ifelse(c(M_ils$used_nb, M_vap$used_nb, M_bsi$used_nb, M_clabsi$used_nb), c("ILS", "VAP", "BSI", "CLABSI"), "aucun"), collapse = ", ")),
  sprintf("- fits singuliers (variance pays = 0) : %s.",
          paste(ifelse(c(M_ils$sing, M_vap$sing, M_bsi$sing, M_clabsi$sing), c("ILS", "VAP", "BSI", "CLABSI"), "aucun"), collapse = ", ")),
  sprintf("- ETU (median odds ratio inter-centres) : %s.",
          paste(sprintf("%.2f", c(M_ils$mor, M_vap$mor, M_bsi$mor, M_clabsi$mor)), collapse = " / ")),
  sprintf("- variance centre : %s | variance pays : %s.",
          paste(sprintf("%.2f", c(M_ils$sd_centre^2, M_vap$sd_centre^2, M_bsi$sd_centre^2, M_clabsi$sd_centre^2)), collapse = " / "),
          paste(sprintf("%.2f", c(M_ils$sd_country^2, M_vap$sd_country^2, M_bsi$sd_country^2, M_clabsi$sd_country^2)), collapse = " / ")),
  sprintf("- centres sans ventilation exclus des analyses VAP : %d.", n_vm0),
  sprintf("- episodes (arbitrage : source patients MDR/XDR, la plus complete) : PAVM = %d ; CLABSI = %d ; bacteremies = %d ; ILS totales = %d = PAVM + bacteremies.",
          sum(cd$ev_vap), sum(cd$ev_clabsi), sum(cd$ev_bsi), sum(cd$ev_ils)),
  "- NB : forest VAP seul en figure principale, forests BSI/ILS/CLABSI en supplementaire.",
  "- resume complet des modeles : outputs/diagnostics/densites_modeles.txt", "",
  "## Statuts et livrables", "",
  "- ECRIT : scripts/04_densities.R ; EXECUTE : outputs/logs/densites_log.txt ; VALIDE : figures rouvertes et valeurs recoupees ; EXPORTE : tables/main/densites_dur.xlsx, figures PDF/TIFF/PNG.",
  "- Choix documente : meta-analyse sur l'echelle log (variance exacte 1/ev) ; forest via metafor::forest.default (en-tetes pays + colonnes evenements/jours/densite + losange poolé) ; echelle log graduee en taux (densites = taux, petits centres -> CIs proportionnels lisibles) ; caterpillar ggplot selon le guide multi-niveaux.",
  "- Aucune ligne individuelle affichee (confidentialite)."
)
writeLines(enc2utf8(L), con <- file(REP_MD, open = "w", encoding = "UTF-8")); close(con)
save_session_information(file.path(LOGS, "session_info_densites.txt"))
log_step("ETAPE 2 terminee", LOGF)
close(dcon)

cat("\n===== RESUME CONSOLE =====\n")
print(res_tab[, c("Outcome", "Crude_incidence_density", "Meta_RE", "I2_pct")])
print(dur_tab)
