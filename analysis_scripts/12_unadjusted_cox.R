# ============================================================
# 12_unadjusted_cox.R - unadjusted cause-specific hazard ratios for infection
# (STROBE item 16a: unadjusted alongside adjusted estimates)
# Same analysis population, time axis, piecewise exposure, and centre-clustered
# robust standard errors as 05_cox.R; the only difference is the absence of
# adjustment covariates and country effects.
# Analysis added after SAP v1.0 (reporting completeness) - run from the package root.
# ============================================================
suppressPackageStartupMessages({library(survival); library(dplyr)})
d <- haven::zap_labels(readRDS("bdd_anonymisee_reproduction.rds"))
an <- d %>% filter(!cc_ok, td_excl == 0) %>%
  mutate(t_horizon = pmin(dds, 28),
         evA = as.integer(as.numeric(evol_rea) == 2 & dds <= 28),
         evB = as.integer(as.numeric(evol_rea) == 1 & dds <= 28),
         D_inf = ifelse(ils_j28 == 1, delai_inf, 999))
stopifnot(nrow(an) == 2931)
cuts <- sort(unique(c(an$D_inf[an$D_inf <= 21] + 7, an$D_inf[an$D_inf <= 28])))
long <- survSplit(Surv(t_horizon, evA) ~ ., data = an, cut = cuts,
                  start = "tstart", end = "tstop", episode = "i")
long$infect    <- as.integer(long$tstop >= long$D_inf)
long$inf_early <- as.integer(long$infect == 1 & (long$tstop - long$D_inf) < 7)
long$inf_late  <- as.integer(long$infect == 1 & (long$tstop - long$D_inf) >= 7)

fit <- function(ev, rhs) coxph(as.formula(paste0("Surv(tstart, tstop, ", ev, ") ~ ", rhs)),
                               data = long, ties = "efron", cluster = centre, robust = TRUE)
get <- function(m, v, inverse = FALSE) {
  ci <- summary(m)$conf.int[v, c("exp(coef)", "lower .95", "upper .95")]
  p <- summary(m)$coefficients[v, grep("^Pr", colnames(summary(m)$coefficients))[1]]
  if (inverse) ci <- c(1 / ci[1], 1 / ci[3], 1 / ci[2])
  data.frame(term = v, HR = ci[1], lo = ci[2], hi = ci[3], p = p, row.names = NULL)
}
uA <- fit("evA", "inf_early + inf_late"); uB <- fit("evB", "inf_early + inf_late")
uA1 <- fit("evA", "infect"); uB1 <- fit("evB", "infect")
res <- rbind(
  cbind(model = "A, ICU death (CSHR)", rbind(get(uA, "inf_early"), get(uA, "inf_late"), get(uA1, "infect"))),
  cbind(model = "B, discharge alive (1/CSHR, delay ratio)",
        rbind(get(uB, "inf_early", TRUE), get(uB, "inf_late", TRUE), get(uB1, "infect", TRUE))))
res[, c("HR", "lo", "hi")] <- round(res[, c("HR", "lo", "hi")], 2)
res$p <- signif(res$p, 2)
print(res)
dir.create("tables/supplementary", recursive = TRUE, showWarnings = FALSE)
write.csv(res, "tables/supplementary/cox_unadjusted.csv", row.names = FALSE)
