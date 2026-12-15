# ============================================================
# 17_multilevel_forest.R - REARIR : incidence densities displayed with the multilevel
# Poisson model only (Figure 2 and Figures S1-S4), replacing the DerSimonian-Laird
# displays, which are kept as a pre-specified sensitivity analysis (deviation D23).
#
# Per outcome (VAP / ventilation-days, CLABSI / central line-days, BSI and any infection /
# patient-days), centre-level counts, offset log(days):
#   nested model    : ev ~ 1 + (1 | country / centre)  -> centre-typical density, variance
#                     components, median rate ratios, 95% prediction interval for a new ICU
#   country model   : ev ~ 0 + country + (1 | centre)  -> one density per country (no
#                     shrinkage between countries; used for the country rows)
#   centre estimates: observed density (exact Poisson CI) and model-based density
#                     exp(b0 + u_country + u_centre) with an approximate 95% CI
#                     (variance = var(b0) + conditional variances of the two random effects)
#   DerSimonian-Laird random-effects meta-analysis of centre log densities (sensitivity)
#   regions         : nested model within each region -> between-centre variance and MRR
# Negative binomial when Pearson dispersion > 1.5 (as in 04_densities.R).
# Aggregated outputs only (centres identified by code). Run from data_and_scripts/.
# ============================================================
PROJ <- getwd()
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
suppressPackageStartupMessages({
  library(dplyr); library(lme4); library(metafor); library(forestploter); library(grid)
})
dir.create(file.path(PROJ, "tables", "supplementary"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(PROJ, "figures", "main"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(PROJ, "figures", "supplementary"), recursive = TRUE, showWarnings = FALSE)

d <- haven::zap_labels(readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds")))
b <- read.csv(file.path(PROJ, "bsi_centre.csv"))
PAYS <- c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")
d$vm_days[is.na(d$vm_days)] <- 0; d$cvc_days[is.na(d$cvc_days)] <- 0
d$n_pavm[is.na(d$n_pavm)] <- 0; d$n_clabsi[is.na(d$n_clabsi)] <- 0
cd <- d %>% mutate(pays_lab = PAYS[as.numeric(pays)]) %>%
  group_by(centre, pays_lab, region) %>%
  summarise(pd = sum(dds), vm = sum(vm_days), cvc = sum(cvc_days), vap = sum(n_pavm), cl = sum(n_clabsi),
            .groups = "drop") %>%
  left_join(b, by = "centre") %>% mutate(bsi = n_bsi_centre, ils = vap + bsi) %>% arrange(pays_lab, centre)
stopifnot(nrow(cd) == 40)

OUT <- list(VAP = c("vap", "vm", "VAP per 1000 mechanical ventilation-days"),
            CLABSI = c("cl", "cvc", "CLABSI per 1000 central line-days"),
            BSI = c("bsi", "pd", "BSI per 1000 patient-days"),
            ANY = c("ils", "pd", "Any ICU-acquired infection per 1000 patient-days"))
ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
fitm <- function(f, df, nb) {
  m <- suppressMessages(glmer(f, family = poisson, data = df, control = ctl))
  disp <- sum(residuals(m, type = "pearson")^2) / df.residual(m)
  if (is.null(nb)) nb <- disp > 1.5
  if (nb) { m2 <- try(suppressMessages(glmer.nb(f, data = df, control = ctl)), silent = TRUE)
            if (!inherits(m2, "try-error")) m <- m2 else nb <- FALSE }
  list(m = m, nb = nb, disp = disp)
}
mrr <- function(v) exp(sqrt(2 * v) * qnorm(0.75))
pci <- function(x, t) as.numeric(poisson.test(x, t)$conf.int) * 1000

pooled <- list(); country <- list(); centre <- list(); region <- list()
for (o in names(OUT)) {
  ev <- OUT[[o]][1]; dy <- OUT[[o]][2]
  df <- cd[cd[[dy]] > 0, ]; df$ev <- df[[ev]]; df$dy <- df[[dy]]
  # nested model
  F1 <- fitm(ev ~ 1 + offset(log(dy)) + (1 | pays_lab / centre), df, NULL)
  m <- F1$m; b0 <- fixef(m)[1]; se0 <- sqrt(vcov(m)[1, 1])
  vc <- as.data.frame(VarCorr(m)); vcen <- vc$vcov[grepl(":", vc$grp)]; vcou <- vc$vcov[vc$grp == "pays_lab"]
  sd_pi <- sqrt(se0^2 + vcen + vcou)
  # DL meta-analysis (sensitivity)
  es <- escalc(measure = "IRLN", xi = df$ev, ti = df$dy / 1000, add = 0.5, to = "only0")
  ma <- rma(yi, vi, data = es, method = "DL")
  pooled[[o]] <- data.frame(outcome = o, centres = nrow(df), events = sum(df$ev), days = sum(df$dy),
    crude = 1000 * sum(df$ev) / sum(df$dy), crude_lo = pci(sum(df$ev), sum(df$dy))[1], crude_hi = pci(sum(df$ev), sum(df$dy))[2],
    ml = 1000 * exp(b0), ml_lo = 1000 * exp(b0 - 1.96 * se0), ml_hi = 1000 * exp(b0 + 1.96 * se0),
    pi_lo = 1000 * exp(b0 - 1.96 * sd_pi), pi_hi = 1000 * exp(b0 + 1.96 * sd_pi),
    var_centre = vcen, var_country = vcou, mrr_centre = mrr(vcen), mrr_country = mrr(vcou),
    negbin = F1$nb, dl = exp(ma$b[1]), dl_lo = exp(ma$ci.lb), dl_hi = exp(ma$ci.ub), I2 = ma$I2, tau2 = ma$tau2)
  # centre-specific model-based densities
  re <- ranef(m, condVar = TRUE)
  rc <- as.data.frame(re)
  uc <- rc[grepl(":", rc$grp), ]; uc$centre <- as.integer(sub(":.*$", "", uc$grp))
  up <- rc[rc$grpvar == "pays_lab", ]
  df$u_c <- uc$condval[match(df$centre, uc$centre)]; df$s_c <- uc$condsd[match(df$centre, uc$centre)]
  df$u_p <- up$condval[match(df$pays_lab, up$grp)]; df$s_p <- up$condsd[match(df$pays_lab, up$grp)]
  df$u_p[is.na(df$u_p)] <- 0; df$s_p[is.na(df$s_p)] <- 0
  eta <- b0 + df$u_p + df$u_c; s <- sqrt(se0^2 + df$s_p^2 + df$s_c^2)
  obs_ci <- t(mapply(pci, df$ev, df$dy))
  centre[[o]] <- data.frame(outcome = o, pays_lab = df$pays_lab, centre = df$centre, events = df$ev, days = df$dy,
    obs = 1000 * df$ev / df$dy, obs_lo = obs_ci[, 1], obs_hi = obs_ci[, 2],
    model = 1000 * exp(eta), model_lo = 1000 * exp(eta - 1.96 * s), model_hi = 1000 * exp(eta + 1.96 * s))
  # country model (country fixed, centre random), same family as the nested model
  # countries without any event have no estimable density (reported as 0 events, no CI) and are
  # left out of the fit, which would otherwise be singular
  cc <- df %>% group_by(pays_lab) %>% summarise(icus = n(), events = sum(ev), days = sum(dy), .groups = "drop")
  dfp <- df[df$pays_lab %in% cc$pays_lab[cc$events > 0], ]
  F2 <- fitm(ev ~ 0 + pays_lab + offset(log(dy)) + (1 | centre), dfp, F1$nb)
  bf <- fixef(F2$m); sf <- sqrt(diag(as.matrix(vcov(F2$m))))
  k <- match(paste0("pays_lab", cc$pays_lab), names(bf))
  cc$est <- 1000 * exp(bf[k]); cc$lo <- 1000 * exp(bf[k] - 1.96 * sf[k]); cc$hi <- 1000 * exp(bf[k] + 1.96 * sf[k])
  cc$est[cc$events == 0] <- NA; cc$lo[cc$events == 0] <- NA; cc$hi[cc$events == 0] <- NA
  cc$crude <- 1000 * cc$events / cc$days
  country[[o]] <- cbind(outcome = o, as.data.frame(cc))
  # regions: within-region nested model -> between-centre variance and MRR
  for (r in 1:2) {
    sr <- df[df$region == r, ]
    Fr <- fitm(ev ~ 1 + offset(log(dy)) + (1 | pays_lab / centre), sr, NULL)
    vr <- as.data.frame(VarCorr(Fr$m))
    region[[paste(o, r)]] <- data.frame(outcome = o, region = c("North Africa", "Sub-Saharan Africa")[r], icus = nrow(sr),
      var_centre = vr$vcov[grepl(":", vr$grp)], var_country = vr$vcov[vr$grp == "pays_lab"],
      mrr_centre = mrr(vr$vcov[grepl(":", vr$grp)]), singular = isSingular(Fr$m), negbin = Fr$nb)
  }
}
pooled <- do.call(rbind, pooled); country <- do.call(rbind, country); centre <- do.call(rbind, centre); region <- do.call(rbind, region)
write.csv(pooled, file.path(PROJ, "tables", "supplementary", "ml_pooled.csv"), row.names = FALSE)
write.csv(country, file.path(PROJ, "tables", "supplementary", "ml_country.csv"), row.names = FALSE)
write.csv(centre, file.path(PROJ, "tables", "supplementary", "ml_centre.csv"), row.names = FALSE)
write.csv(region, file.path(PROJ, "tables", "supplementary", "ml_region.csv"), row.names = FALSE)
options(width = 220)
print(pooled, digits = 3); print(country, digits = 3); print(region, digits = 3)

# ------------------------------------------------------------ figures
f1 <- function(x) ld(formatC(x, format = "f", digits = 1))
ci_txt <- function(e, l, h) ifelse(is.na(e), "..", paste0(f1(e), " (", f1(l), "–", f1(h), ")"))
nsp <- function(x) ifelse(x >= 10000, formatC(x, big.mark = " ", format = "d"), as.character(x))
set_pch <- function(pt, rows, pch) {
  nms <- pt$layout$name
  for (r in rows) for (kk in which(startsWith(nms, paste0("ci-", r, "-")))) pt$grobs[[kk]]$pch <- pch
  pt
}
ticks_for <- function(lo, hi) {
  t <- c(0.3, 1, 3, 10, 30, 100, 300)
  t[t >= lo & t <= hi]
}

# Figure 2: one panel per outcome, country rows (country model) + pooled + prediction interval
panel_country <- function(o, cex = 0.85) {
  P <- pooled[pooled$outcome == o, ]; C <- country[country$outcome == o, ]
  C <- C[match(PAYS, C$pays_lab), ]; C <- C[!is.na(C$pays_lab), ]
  lab <- paste0(C$pays_lab, " (", C$icus, " ICU", ifelse(C$icus > 1, "s", ""), ")")
  rows <- c(lab, "Centre-typical density (multilevel model)", "   95% prediction interval for a new ICU",
            ld(sprintf("   Between centres: variance %.2f, MRR %.2f", P$var_centre, P$mrr_centre)),
            ld(sprintf("   Between countries: variance %.2f, MRR %.2f", P$var_country, P$mrr_country)))
  est <- c(C$est, P$ml, P$ml, NA, NA); lo <- c(C$lo, P$ml_lo, P$pi_lo, NA, NA); hi <- c(C$hi, P$ml_hi, P$pi_hi, NA, NA)
  txt <- c(ci_txt(C$est, C$lo, C$hi), ci_txt(P$ml, P$ml_lo, P$ml_hi), paste0(f1(P$pi_lo), "–", f1(P$pi_hi)), "", "")
  evd <- c(paste0(C$events, "/", nsp(C$days)), paste0(P$events, "/", nsp(P$days)), "", "", "")
  dt <- data.frame(a = rows, b = paste(rep(" ", 44), collapse = ""), c = txt, d = evd, check.names = FALSE)
  names(dt) <- c("Country", " ", "Density (95% CI)", "Events/days")
  lo_ax <- max(0.3, min(lo, na.rm = TRUE) * 0.8); hi_ax <- min(120, max(hi, na.rm = TRUE) * 1.25)
  st <- forest_style(base_size = 9 * cex, base_family = "sans", header = gpar(fontface = "bold"),
                     ci_pch = 15, ci = gpar(col = "black", fill = "black", lwd = 1.1),
                     ref_line = gpar(col = "#FFFFFF00"))
  pt <- forest(dt, est = list(est), lower = list(lo), upper = list(hi), ci_column = 2, ref_line = NULL, style = st) |>
    set_xaxis(xlim = c(lo_ax, hi_ax), ticks_at = ticks_for(lo_ax, hi_ax), ticks_digits = 1L, x_trans = "log") |>
    set_labs(xlab = OUT[[o]][3])
  nC <- nrow(C)
  pt <- edit_plot(pt, row = nC + 1, col = 1, gp = gpar(fontface = "bold"))
  pt <- edit_plot(pt, row = nC + 2:4, col = 1, gp = gpar(fontface = "italic", col = "grey25"))
  pt <- edit_plot(pt, row = 1:(nC + 1), col = 2, which = "ci", gp = gpar(col = "grey20", fill = "grey60"))
  pt <- edit_plot(pt, row = nC + 2, col = 2, which = "ci", gp = gpar(col = "grey45", fill = "grey45"))
  pt <- set_pch(pt, 1:(nC + 1), 23L)
  pt <- set_pch(pt, nC + 2, NA)
  fp_midline(pt)
}
panels <- lapply(c("VAP", "BSI", "CLABSI", "ANY"), panel_country)   # panel order of the Figure 2 legend
hs <- sapply(panels, function(p) sum(convertHeight(p$heights * 0.68, "in", valueOnly = TRUE)))
W2 <- 7.48; H2 <- sum(hs) + 0.15
draw2 <- function() {
  pushViewport(viewport(layout = grid.layout(length(panels), 1, heights = unit(hs, "in"))))
  for (k in seq_along(panels)) {
    pushViewport(viewport(layout.pos.row = k)); p <- panels[[k]]; p$heights <- p$heights * 0.68; grid.draw(p)
    grid.text(LETTERS[k], x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"), just = c("left", "top"),
              gp = gpar(fontsize = 11, fontface = "bold"))
    popViewport()
  }
  popViewport()
}
fm <- file.path(PROJ, "figures", "main", "fig2_multilevel_densities")
cairo_pdf(paste0(fm, ".pdf"), width = W2, height = H2, family = "sans"); draw2(); dev.off()
ragg::agg_tiff(paste0(fm, ".tiff"), width = W2 * 25.4, height = H2 * 25.4, units = "mm", res = 600, compression = "lzw"); draw2(); dev.off()
ragg::agg_png(paste0(fm, ".png"), width = W2 * 25.4, height = H2 * 25.4, units = "mm", res = 300, background = "white"); draw2(); dev.off()

# Figures S1-S4: one row per ICU, observed and model-based densities, grouped by country
panel_centre <- function(o) {
  P <- pooled[pooled$outcome == o, ]; C <- country[country$outcome == o, ]; Z <- centre[centre$outcome == o, ]
  rows <- character(0); e1 <- l1 <- h1 <- e2 <- l2 <- h2 <- numeric(0); t1 <- t2 <- ed <- character(0); crow <- integer(0)
  for (p in PAYS) {
    z <- Z[Z$pays_lab == p, ]; if (!nrow(z)) next
    cc <- C[C$pays_lab == p, ]
    rows <- c(rows, paste0(p, " (country model)")); crow <- c(crow, length(rows))
    e1 <- c(e1, cc$est); l1 <- c(l1, cc$lo); h1 <- c(h1, cc$hi); e2 <- c(e2, NA); l2 <- c(l2, NA); h2 <- c(h2, NA)
    t1 <- c(t1, ""); t2 <- c(t2, ci_txt(cc$est, cc$lo, cc$hi)); ed <- c(ed, paste0(cc$events, "/", nsp(cc$days)))
    z <- z[order(z$centre), ]
    for (i in seq_len(nrow(z))) {
      rows <- c(rows, sprintf("   ICU %02d", z$centre[i]))
      ob <- if (z$events[i] > 0) z$obs[i] else NA
      e1 <- c(e1, ob); l1 <- c(l1, if (is.na(ob)) NA else z$obs_lo[i]); h1 <- c(h1, if (is.na(ob)) NA else z$obs_hi[i])
      e2 <- c(e2, z$model[i]); l2 <- c(l2, z$model_lo[i]); h2 <- c(h2, z$model_hi[i])
      t1 <- c(t1, paste0(f1(z$obs[i]), " (", f1(z$obs_lo[i]), "–", f1(z$obs_hi[i]), ")"))
      t2 <- c(t2, ci_txt(z$model[i], z$model_lo[i], z$model_hi[i])); ed <- c(ed, paste0(z$events[i], "/", nsp(z$days[i])))
    }
  }
  rows <- c(rows, "Centre-typical density (multilevel model)", "   95% prediction interval for a new ICU")
  prow <- length(rows) - 1
  e1 <- c(e1, P$ml, P$ml); l1 <- c(l1, P$ml_lo, P$pi_lo); h1 <- c(h1, P$ml_hi, P$pi_hi)
  e2 <- c(e2, NA, NA); l2 <- c(l2, NA, NA); h2 <- c(h2, NA, NA)
  t1 <- c(t1, "", ""); t2 <- c(t2, ci_txt(P$ml, P$ml_lo, P$ml_hi), paste0(f1(P$pi_lo), "–", f1(P$pi_hi)))
  ed <- c(ed, paste0(P$events, "/", nsp(P$days)), "")
  dt <- data.frame(a = rows, b = paste(rep(" ", 40), collapse = ""), c = t1, d = t2, e = ed, check.names = FALSE)
  names(dt) <- c("Country / ICU", " ", "Observed (95% CI)", "Multilevel model (95% CI)", "Events/days")
  lo_ax <- max(0.3, min(c(l1, l2), na.rm = TRUE) * 0.8); hi_ax <- min(150, max(c(h1, h2), na.rm = TRUE) * 1.2)
  st <- forest_style(base_size = 8.5, base_family = "sans", header = gpar(fontface = "bold"),
                     ci_pch = c(22, 15), ci = gpar(col = c("#0072B2", "#D55E00"), fill = c("white", "#D55E00"), lwd = 1),
                     ref_line = gpar(col = "#FFFFFF00"), legend_position = "bottom")
  pt <- forest(dt, est = list(e1, e2), lower = list(l1, l2), upper = list(h1, h2), ci_column = 2, ref_line = NULL,
               nudge_y = 0.2, style = st) |>
    set_xaxis(xlim = c(lo_ax, hi_ax), ticks_at = ticks_for(lo_ax, hi_ax), ticks_digits = 1L, x_trans = "log") |>
    set_labs(xlab = OUT[[o]][3], legend_title = "", legend_labels = c("Observed density", "Multilevel model"))
  pt <- edit_plot(pt, row = c(crow, prow), col = 1, gp = gpar(fontface = "bold"))
  pt <- edit_plot(pt, row = prow + 1, col = 1, gp = gpar(fontface = "italic"))
  pt <- edit_plot(pt, row = c(crow, prow), col = 2, which = "ci", gp = gpar(col = "grey20", fill = "grey60"))
  pt <- edit_plot(pt, row = prow + 1, col = 2, which = "ci", gp = gpar(col = "grey45", fill = "grey45"))
  pt <- set_pch(pt, c(crow, prow), 23L); pt <- set_pch(pt, prow + 1, NA)
  list(pt = fp_midline(pt), n = length(rows))
}
SN <- c(VAP = "FigureS1_VAP_incidence_density", BSI = "FigureS2_BSI_incidence_density",
        ANY = "FigureS3_nosocomial_infection_density", CLABSI = "FigureS4_CLABSI_incidence_density")
for (o in names(SN)) {
  r <- panel_centre(o); W <- 11; H <- r$n * 0.2 + 1.6
  f <- file.path(PROJ, "figures", "supplementary", SN[[o]])
  cairo_pdf(paste0(f, ".pdf"), width = W, height = H, family = "sans"); plot(r$pt); dev.off()
  ragg::agg_tiff(paste0(f, ".tiff"), width = W * 25.4, height = H * 25.4, units = "mm", res = 600, compression = "lzw"); plot(r$pt); dev.off()
  ragg::agg_png(paste0(f, ".png"), width = W * 25.4, height = H * 25.4, units = "mm", res = 300, background = "white"); plot(r$pt); dev.off()
}
cat("figures written\n")
