# ============================================================
# 14_multilevel_density_components.R - what the multilevel Poisson model adds to the crude densities
# Same models as 04_densities.R (glmer Poisson, random intercepts for country and centre nested in
# country, offset log days; negative binomial if Pearson dispersion > 1.5). Reports, per outcome:
# centre-typical density, crude pooled density, variance components (country, centre), share of
# the between-unit variance at country level, median rate ratio (MRR) between two ICUs of the same
# country, and model-based country densities (exp(b + u_country) and mean of centre predictions).
# Run from the package root.
# ============================================================
suppressPackageStartupMessages({library(dplyr); library(lme4)})
d <- haven::zap_labels(readRDS("bdd_anonymisee_reproduction.rds"))
b <- read.csv("bsi_centre.csv")
pays_lab <- c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")
d$vm_days[is.na(d$vm_days)] <- 0; d$cvc_days[is.na(d$cvc_days)] <- 0
d$n_pavm[is.na(d$n_pavm)] <- 0; d$n_clabsi[is.na(d$n_clabsi)] <- 0
cd <- d %>% mutate(pays_lab = pays_lab[as.numeric(pays)]) %>%
  group_by(centre, pays_lab) %>%
  summarise(pd = sum(dds), vm = sum(vm_days), cvc = sum(cvc_days), vap = sum(n_pavm), cl = sum(n_clabsi), .groups = "drop") %>%
  left_join(b, by = "centre") %>% mutate(bsi = n_bsi_centre, ils = vap + bsi)
outs <- list(`Any ICU-acquired infection` = c("ils", "pd"), VAP = c("vap", "vm"),
             BSI = c("bsi", "pd"), CLABSI = c("cl", "cvc"))
res <- list(); ctry <- list()
for (o in names(outs)) {
  ev <- outs[[o]][1]; dy <- outs[[o]][2]
  df <- cd[cd[[dy]] > 0, ]; df$ev <- df[[ev]]; df$dy <- df[[dy]]
  m <- glmer(ev ~ 1 + offset(log(dy)) + (1 | pays_lab / centre), family = poisson, data = df,
             control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  disp <- sum(residuals(m, type = "pearson")^2) / df.residual(m)
  if (disp > 1.5) m <- glmer.nb(ev ~ 1 + offset(log(dy)) + (1 | pays_lab / centre), data = df,
                                control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  vc <- as.data.frame(VarCorr(m))
  v_centre <- vc$vcov[grepl(":", vc$grp)]; v_country <- vc$vcov[vc$grp == "pays_lab"]
  b0 <- fixef(m)[1]; se <- sqrt(vcov(m)[1, 1])
  res[[o]] <- data.frame(outcome = o, centres = nrow(df),
    centre_typical = exp(b0) * 1000, lo = exp(b0 - 1.96 * se) * 1000, hi = exp(b0 + 1.96 * se) * 1000,
    crude = sum(df$ev) / sum(df$dy) * 1000,
    var_country = v_country, var_centre = v_centre,
    share_country = v_country / (v_country + v_centre),
    MRR_centre = exp(sqrt(2 * v_centre) * qnorm(0.75)),
    MRR_country = exp(sqrt(2 * v_country) * qnorm(0.75)),
    dispersion = disp, singular = isSingular(m))
  # model-based country density: mean of the centre predictions (fixed + country + centre effects) weighted by days
  df$pred <- predict(m, type = "response")            # expected events per centre
  cc <- df %>% group_by(pays_lab) %>% summarise(events = sum(ev), days = sum(dy),
                                                crude = sum(ev) / sum(dy) * 1000,
                                                model = sum(pred) / sum(dy) * 1000, .groups = "drop")
  u <- ranef(m)$pays_lab; cc$country_effect <- exp(b0 + u[cc$pays_lab, 1]) * 1000
  ctry[[o]] <- cbind(outcome = o, cc)
}
res <- do.call(rbind, res); ctry <- do.call(rbind, ctry)
num <- sapply(res, is.numeric); res[num] <- lapply(res[num], function(x) round(x, 3))
print(res); print(ctry, digits = 3)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
write.csv(res, "tables/supplementary/density_multilevel_components.csv", row.names = FALSE)
write.csv(ctry, "tables/supplementary/density_multilevel_by_country.csv", row.names = FALSE)
