# ============================================================
# 10_dur_regional.R - DUR par pays/region, quasi-binomial, GLMM, Wilcoxon centres
# Analyse ajoutee apres le SAP v1.0 (exploratoire) - deviation D20
# A lancer depuis la racine du package (data_and_scripts/)
# ============================================================

suppressMessages(library(lme4))
d <- readRDS("bdd_anonymisee_reproduction.rds")
d$vm_days[is.na(d$vm_days)] <- 0; d$cvc_days[is.na(d$cvc_days)] <- 0
c <- aggregate(cbind(pd = dds, vm = vm_days, cvc = cvc_days) ~ centre + pays_nom + region, data = d, FUN = sum)
c$vdur <- c$vm / c$pd; c$cdur <- c$cvc / c$pd
cat("== centre-level DUR by country: median (IQR) [n ICUs]\n")
for (k in c("vdur","cdur")) { cat(k, "\n"); print(do.call(rbind, tapply(c[[k]], c$pays_nom, function(x) round(c(med = median(x), q1 = quantile(x, .25), q3 = quantile(x, .75), n = length(x)), 2)))) }
cat("\n== region (pooled ratio; centre-level median)\n")
for (r in 1:2) { s <- c[c$region == r, ]; cat("region", r, "pooled V", round(sum(s$vm)/sum(s$pd),2), "C", round(sum(s$cvc)/sum(s$pd),2), "| centre median V", round(median(s$vdur),2), "C", round(median(s$cdur),2), "\n") }
# Region difference: binomial GLMM with centre random effect (patient-day level aggregated) -> ratio of odds; plus quasi-binomial centre-level ratio of DUR
for (k in c("vm","cvc")) {
  m <- glmer(cbind(round(c[[k]]), round(c$pd - c[[k]])) ~ factor(region) + (1 | centre), family = binomial, data = c,
             control = glmerControl(optimizer = "bobyqa"))
  q <- glm(cbind(round(c[[k]]), round(c$pd - c[[k]])) ~ factor(region), family = quasibinomial, data = c)
  pr <- predict(q, newdata = data.frame(region = 1:2), type = "response")
  cat(k, ": quasi-binomial DUR Maghreb", round(pr[1],2), "SSA", round(pr[2],2), "ratio", round(pr[2]/pr[1],2),
      "p", signif(summary(q)$coefficients[2,4],2), "| GLMM OR SSA vs Maghreb", round(exp(fixef(m)[2]),2),
      "(", round(exp(confint(m, method = "Wald")[3,]),2), ") p", signif(summary(m)$coefficients[2,4],2), "\n")
  cat("   Wilcoxon centre-level p", signif(wilcox.test(c[[paste0(substr(k,1,1), "dur")]] ~ c$region)$p.value, 2), "\n")
}
# Homogeneity within Maghreb (3 countries): quasi-binomial country effect, Kruskal-Wallis on centres
mg <- c[c$region == 1, ]
for (k in c("vm","cvc")) {
  q0 <- glm(cbind(round(mg[[k]]), round(mg$pd - mg[[k]])) ~ 1, family = quasibinomial, data = mg)
  q1 <- glm(cbind(round(mg[[k]]), round(mg$pd - mg[[k]])) ~ pays_nom, family = quasibinomial, data = mg)
  cat("Maghreb", k, ": F-test country p", signif(anova(q0, q1, test = "F")$`Pr(>F)`[2], 2),
      "| Kruskal-Wallis centres p", signif(kruskal.test(mg[[k]]/mg$pd ~ mg$pays_nom)$p.value, 2), "\n")
}
