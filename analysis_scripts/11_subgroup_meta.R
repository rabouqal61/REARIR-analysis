# ============================================================
# 11_subgroup_meta.R - meta-analyse multiniveaux Poisson en sous-groupes Maghreb vs subsaharien (Tableau 4, Table S21)
# Analyse ajoutee apres le SAP v1.0 (exploratoire) - deviation D20
# A lancer depuis la racine du package (data_and_scripts/)
# ============================================================

suppressMessages({library(lme4); library(metafor)})
d <- readRDS("bdd_anonymisee_reproduction.rds")
b <- read.csv("bsi_centre.csv")
d$vm_days[is.na(d$vm_days)] <- 0; d$cvc_days[is.na(d$cvc_days)] <- 0
d$n_pavm[is.na(d$n_pavm)] <- 0; d$n_clabsi[is.na(d$n_clabsi)] <- 0
c <- aggregate(cbind(pd = dds, vm = vm_days, cvc = cvc_days, vap = n_pavm, cl = n_clabsi) ~ centre + pays_nom + region, data = d, FUN = sum)
c <- merge(c, b, by = "centre"); c$bsi <- c$n_bsi_centre; c$ils <- c$vap + c$bsi
outs <- list(VAP = c("vap", "vm"), CLABSI = c("cl", "cvc"), BSI = c("bsi", "pd"), ILS = c("ils", "pd"))
ml <- function(df, ev, dy, reg = FALSE) {
  df <- df[df[[dy]] > 0, ]; df$ev <- df[[ev]]; df$dy <- df[[dy]]
  f <- if (reg) ev ~ factor(region) + offset(log(dy)) + (1 | pays_nom / centre) else ev ~ 1 + offset(log(dy)) + (1 | pays_nom / centre)
  f <- update(f, ev ~ .)
  m <- suppressMessages(glmer(f, family = poisson, data = df, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))))
  disp <- sum(residuals(m, type = "pearson")^2) / df.residual(m)
  if (disp > 1.5) { m2 <- try(suppressMessages(glmer.nb(f, data = df, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))), silent = TRUE); if (!inherits(m2, "try-error")) m <- m2 }
  m
}
fmt <- function(x) sprintf("%.1f (%.1f-%.1f)", x[1], x[2], x[3])
res <- data.frame()
for (o in names(outs)) {
  ev <- outs[[o]][1]; dy <- outs[[o]][2]
  for (r in 1:2) {
    s <- c[c$region == r & c[[dy]] > 0, ]
    m <- ml(s, ev, dy); bb <- fixef(m)[1]; se <- sqrt(vcov(m)[1, 1])
    es <- escalc(measure = "IRLN", xi = s[[ev]], ti = s[[dy]] / 1000, add = 0.5, to = "only0")
    ma <- rma(yi, vi, data = es, method = "DL")
    res <- rbind(res, data.frame(outcome = o, region = c("North Africa", "Sub-Saharan")[r], icus = nrow(s), events = sum(s[[ev]]), days = sum(s[[dy]]),
      crude = round(1000 * sum(s[[ev]]) / sum(s[[dy]]), 1), multilevel = fmt(1000 * exp(c(bb, bb - 1.96 * se, bb + 1.96 * se))),
      re_pooled = fmt(exp(c(ma$b, ma$ci.lb, ma$ci.ub))), I2 = round(ma$I2), tau2 = round(ma$tau2, 2), Q_p = signif(ma$QEp, 2)))
  }
  # subgroup difference: meta-regression and multilevel rate ratio
  s <- c[c[[dy]] > 0, ]
  es <- escalc(measure = "IRLN", xi = s[[ev]], ti = s[[dy]] / 1000, add = 0.5, to = "only0")
  mr <- rma(yi, vi, mods = ~ factor(s$region), data = es, method = "DL")
  m <- ml(s, ev, dy, reg = TRUE); k <- grep("region", names(fixef(m))); bb <- fixef(m)[k]; se <- sqrt(vcov(m)[k, k])
  cat(o, ": subgroup difference meta-regression QM p =", signif(mr$QMp, 2),
      "| multilevel rate ratio SSA vs North Africa", sprintf("%.2f (%.2f-%.2f)", exp(bb), exp(bb - 1.96 * se), exp(bb + 1.96 * se)),
      "p =", signif(2 * pnorm(-abs(bb / se)), 2), "\n")
}
print(res, row.names = FALSE)
write.csv(res, "subgroup_meta.csv", row.names = FALSE)
