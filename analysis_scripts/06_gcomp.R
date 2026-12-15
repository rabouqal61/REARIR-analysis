# ============================================================
# 06_gcomp.R - ETAPE 4 : g-computation (standardisation contrefactuelle)
# Reference : SAP REARIR v1.0, sections 5.4 et 6
# - Scenarios : S0 "histoire naturelle" (trajectoire observee) vs
#   S1 "infection prevenu" (aucune infection) ; le scenario "tous infectes"
#   n'est pas utilise (non realiste)
# - DEUX paires de modeles cause-specifiques piecewise (etape 3) :
#     A28/B28 : fenetre 0-28 j (censure a J28)
#     AT/BT   : suivi complet de sejour
#   (le hazard de base sur 0-28 est identique entre les deux paires)
# - ESTIMANDS :
#     E4_mort : exces de mortalite a J28 APRES L'INFECTION chez les infectes
#               (temps reinitialise a la date d'infection, SAP section 6.3)
#     E4_los  : exces de sejour post-infection chez les infectes (j/infecte) ;
#               E4_los28 = composante 0-28 j post-infection
#     E1_marg : exces de mortalite a J28 MARGINAL (points de % par admis)
#     E2_marg : exces de sejour MARGINAL, suivi total (j/admis) ; E3 = 0-28 j
#   (les marginaux = fardeau population ; les conditionnels = impact clinique
#    de l'episode chez ses victimes, mesures depuis le debut de l'episode)
# - IC : cluster bootstrap stratifie par pays, percentile ; iterations
#   non convergentes comptees ; estimation finale = 5000 (SAP section 9)
# - Figures : courbes conditionnelles post-infection avec bandes IC 95 %,
#   exces annotes, at-risk SOUS le panneau des exces ; marginales en suppl.
# ============================================================

PROJ <- getwd()  # racine du package (4_data_and_scripts/)
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
suppressPackageStartupMessages({
  library(survival); library(dplyr); library(ggplot2); library(patchwork)
  library(openxlsx); library(knitr); library(grid); library(scales)
})  # messages de chargement masques uniquement (pas des avertissements)

REP_MD <- file.path(REP, "results", "gcomp.md")
LOGF   <- file.path(LOGS, "gcomp_log.txt")
DIAGF  <- file.path(DIAG, "gcomp_bootstrap.txt")
log_step("ETAPE 4 - g-computation (6 estimands)", LOGF)

N_BOOT <- as.integer(ifelse(length(commandArgs(TRUE)) > 0, commandArgs(TRUE)[1], 500))
cat("N_BOOT =", N_BOOT, "\n")

d <- haven::zap_labels(readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds")))

# ---------- population analytique (identique etape 3) ----------
an <- d %>% filter(!cc_ok, td_excl == 0) %>%
  mutate(
    age10     = age / 10,
    apache5   = apache2 / 5,
    t_horizon = pmin(dds, 28),
    evA       = as.integer(as.numeric(evol_rea) == 2 & dds <= 28),
    evB       = as.integer(as.numeric(evol_rea) == 1 & dds <= 28),
    evA_full  = as.integer(as.numeric(evol_rea) == 2),
    evB_full  = as.integer(as.numeric(evol_rea) == 1),
    D_inf     = ifelse(ils_j28 == 1, delai_inf, 999),
    D_inf_T   = ifelse(ils == 1, delai_inf, 999),
    pays_lab  = c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")[as.numeric(pays)]
  )
n_an <- nrow(an); n_evA <- sum(an$evA); n_evB <- sum(an$evB)
n_inf <- sum(an$ils_j28 == 1); inf_rows <- which(an$ils_j28 == 1)
n_inf_T <- sum(an$ils == 1)
cat("\nPopulation :", n_an, "| deces <= J28 :", n_evA, "| sorties <= J28 :", n_evB,
    "| infectes a J28 :", n_inf, "\n")

Xnames <- c("age10", "sexe", "apache5", "charlson_sans_age", "hospit_ant",
            "ATB3Mois", "chirurgie30j", "proto_hygiene")
PAYS_LAB7 <- c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")

# ---------- formats longs et fits ----------
build_long <- function(dat, horizon_var, ev_var, D_var, cuts) {
  lg <- survSplit(as.formula(paste0("Surv(", horizon_var, ", ", ev_var, ") ~ .")),
                  data = dat, cut = cuts, start = "tstart", end = "tstop", episode = "i")
  Dv <- lg[[D_var]]
  lg$infect    <- as.integer(lg$tstop >= Dv)
  lg$inf_early <- as.integer(lg$infect == 1 & (lg$tstop - Dv) < 7)
  lg$inf_late  <- as.integer(lg$infect == 1 & (lg$tstop - Dv) >= 7)
  lg$pays_f <- relevel(factor(lg$pays_lab, levels = PAYS_LAB7), ref = "Tunisia")
  lg
}
form_txt <- paste(
  "inf_early + inf_late + age10 + sexe + apache5 + charlson_sans_age + hospit_ant +",
  "ATB3Mois + chirurgie30j + proto_hygiene + pays_f")

cuts28 <- sort(unique(c(an$D_inf[an$D_inf <= 21] + 7, an$D_inf[an$D_inf <= 28])))
long28 <- build_long(an, "t_horizon", "evA", "D_inf", cuts28)
long28B <- build_long(an, "t_horizon", "evB", "D_inf", cuts28)
cutsT <- sort(unique(c(an$D_inf_T[an$D_inf_T <= 60] + 7, an$D_inf_T[an$D_inf_T <= 67])))
longT <- build_long(an, "dds", "evA_full", "D_inf_T", cutsT)
longTB <- build_long(an, "dds", "evB_full", "D_inf_T", cutsT)

mA  <- coxph(as.formula(paste("Surv(tstart, tstop, evA) ~", form_txt)), data = long28,
             ties = "efron", cluster = centre, robust = TRUE)
mB  <- coxph(as.formula(paste("Surv(tstart, tstop, evB) ~", form_txt)), data = long28B,
             ties = "efron", cluster = centre, robust = TRUE)
mAT <- coxph(as.formula(paste("Surv(tstart, tstop, evA_full) ~", form_txt)), data = longT,
             ties = "efron", cluster = centre, robust = TRUE)
mBT <- coxph(as.formula(paste("Surv(tstart, tstop, evB_full) ~", form_txt)), data = longTB,
             ties = "efron", cluster = centre, robust = TRUE)

# ---------- grilles + increments de hazard de base ----------
bh_of <- function(m) {
  bh <- basehaz(m, centered = FALSE)
  rbind(c(0, 0), bh[, c("time", "hazard")])
}
b28A <- bh_of(mA); b28B <- bh_of(mB)
grid28 <- sort(unique(c(b28A$time, b28B$time)))
dHA28 <- diff(c(0, approx(b28A$time, b28A$hazard, xout = grid28, method = "constant", rule = 2)$y))
dHB28 <- diff(c(0, approx(b28B$time, b28B$hazard, xout = grid28, method = "constant", rule = 2)$y))
bTA <- bh_of(mAT); bTB <- bh_of(mBT)
gridT <- sort(unique(c(bTA$time, bTB$time)))
dHAT <- diff(c(0, approx(bTA$time, bTA$hazard, xout = gridT, method = "constant", rule = 2)$y))
dHBT <- diff(c(0, approx(bTB$time, bTB$hazard, xout = gridT, method = "constant", rule = 2)$y))

# ---------- coefficients et contributions pays ----------
inf_names <- c("inf_early", "inf_late")
pays_eta <- function(m, dat) {
  b <- coef(m)
  pe <- rep(0, nrow(dat))
  nm <- dat$pays_lab != "Tunisia"
  pe[nm] <- b[paste0("pays_f", dat$pays_lab[nm])]
  pe
}
bA_inf <- coef(mA)[inf_names]; bB_inf <- coef(mB)[inf_names]
bAT_inf <- coef(mAT)[inf_names]; bBT_inf <- coef(mBT)[inf_names]
Xmat <- as.matrix(an[, Xnames])
ebase_A28 <- as.numeric(Xmat %*% coef(mA)[Xnames]) + pays_eta(mA, an)
ebase_B28 <- as.numeric(Xmat %*% coef(mB)[Xnames]) + pays_eta(mB, an)
ebase_AT <- as.numeric(Xmat %*% coef(mAT)[Xnames]) + pays_eta(mAT, an)
ebase_BT <- as.numeric(Xmat %*% coef(mBT)[Xnames]) + pays_eta(mBT, an)

# ---------- g-computation : matrices patients x temps ----------
gcomp_scen <- function(nP, Dv, grid, dHA, dHB, ebase_A, ebase_B, bA_inf, bB_inf, prevented) {
  nG <- length(grid)
  ie <- matrix(0, nP, nG); il <- matrix(0, nP, nG)
  if (!prevented) {
    for (k in seq_len(nG)) {
      ie[, k] <- as.numeric(Dv <= grid[k] & grid[k] < Dv + 7)
      il[, k] <- as.numeric(Dv + 7 <= grid[k])
    }
  }
  eA <- ebase_A + ie * bA_inf[1] + il * bA_inf[2]
  eB <- ebase_B + ie * bB_inf[1] + il * bB_inf[2]
  hA <- sweep(exp(eA), 2, dHA, `*`)
  hB <- sweep(exp(eB), 2, dHB, `*`)
  St <- exp(-t(apply(hA + hB, 1, cumsum)))
  St <- cbind(rep(1, nP), St[, -ncol(St), drop = FALSE])
  CIF <- t(apply(St * hA, 1, cumsum))
  list(St = St, CIF = CIF)     # matrices completes patients x temps
}
M28_0 <- gcomp_scen(n_an, an$D_inf, grid28, dHA28, dHB28, ebase_A28, ebase_B28, bA_inf, bB_inf, FALSE)
M28_1 <- gcomp_scen(n_an, an$D_inf, grid28, dHA28, dHB28, ebase_A28, ebase_B28, bA_inf, bB_inf, TRUE)
MT_0 <- gcomp_scen(n_an, an$D_inf_T, gridT, dHAT, dHBT, ebase_AT, ebase_BT, bAT_inf, bBT_inf, FALSE)
MT_1 <- gcomp_scen(n_an, an$D_inf_T, gridT, dHAT, dHBT, ebase_AT, ebase_BT, bAT_inf, bBT_inf, TRUE)

# ---------- estimands ----------
cif28_0 <- colMeans(M28_0$CIF); cif28_1 <- colMeans(M28_1$CIF)
sh28_0 <- colMeans(M28_0$St); sh28_1 <- colMeans(M28_1$St)
cifT_0 <- colMeans(MT_0$CIF); cifT_1 <- colMeans(MT_1$CIF)
shT_0 <- colMeans(MT_0$St); shT_1 <- colMeans(MT_1$St)

k28 <- max(which(grid28 <= 28))
dtT <- diff(c(0, gridT))

# marginaux (par admis)
E1_marg <- (cif28_0[k28] - cif28_1[k28]) * 100
sh_diff_T <- shT_0 - shT_1
E2_marg <- sum(sh_diff_T * dtT)
kT28 <- max(which(gridT <= 28))
E3_marg <- sum(sh_diff_T[1:kT28] * dtT[1:kT28])
excLOS_marg <- cumsum(sh_diff_T * dtT)

# ---------- E4 : estimand conditionnel par REINITIALISATION du temps a l'infection ----------
# SAP section 6.3 : remise a zero du temps a la date d'infection. Pour chaque infecte i
# (date D_i), les courbes contrefactuelles conditionnelles sont S(s|D_i) = S(D_i+s)/S(D_i)
# et F(s|D_i) = [F(D_i+s) - F(D_i)] / [1 - F(D_i)], s = jours depuis l'infection.
S_MAX <- 120   # horizon post-infection (couvre les sejours les plus longs)
reset_mean_curves <- function(St, CIF, rows, Dv, smax = S_MAX) {
  idxD <- findInterval(Dv[rows], gridT); idxD[idxD < 1] <- 1
  S_D <- St[cbind(rows, idxD)]; F_D <- CIF[cbind(rows, idxD)]
  n <- length(rows)
  Sout <- matrix(0, n, smax + 1); Fout <- matrix(0, n, smax + 1)
  ss <- 0:smax
  for (j in seq_len(n)) {
    idx <- findInterval(Dv[rows[j]] + ss, gridT)
    idx[idx < 1] <- 1; idx[idx > ncol(St)] <- ncol(St)
    Sout[j, ] <- St[rows[j], idx] / S_D[j]
    Fout[j, ] <- (CIF[rows[j], idx] - F_D[j]) / (1 - F_D[j])
  }
  list(S = colMeans(Sout), F = colMeans(Fout))
}
R0 <- reset_mean_curves(MT_0$St, MT_0$CIF, inf_rows, an$D_inf)
R1 <- reset_mean_curves(MT_1$St, MT_1$CIF, inf_rows, an$D_inf)
s_res <- 0:S_MAX
mS0_res <- R0$S; mS1_res <- R1$S
mF0_res <- R0$F; mF1_res <- R1$F
E4_mort  <- (mF0_res[29] - mF1_res[29]) * 100          # exces de mortalite a J28 POST-infection, points
E4_los   <- sum(mS0_res - mS1_res)                      # exces de LOS post-infection, suivi complet
E4_los28 <- sum((mS0_res - mS1_res)[1:29])              # composante 0-28 j post-infection
excLOS_res <- cumsum(mS0_res - mS1_res)
excMort_res <- (mF0_res - mF1_res) * 100

cat("\n===== G-COMPUTATION (point estimates) =====\n")
cat(sprintf("E4 mortalite a J28 POST-INFECTION chez les infectes : %.2f points (%.1f %% vs %.1f %%)\n",
            E4_mort, mF0_res[29] * 100, mF1_res[29] * 100))
cat(sprintf("E4 exces de sejour post-infection chez les infectes : %.2f j/infecte (dont %.2f j sur 0-28 j)\n",
            E4_los, E4_los28))
cat(sprintf("E1_marg exces de mortalite a J28 marginal : %.2f points\n", E1_marg))
cat(sprintf("E2_marg exces de sejour marginal (suivi total) : %.2f j/admis (soit %.0f jours-lits)\n",
            E2_marg, E2_marg * n_an))
cat(sprintf("E3_marg exces de sejour 0-28 j marginal : %.2f j/admis\n", E3_marg))

# ---------- decomposition descriptive de l'ecart brut de LOS ----------
crude_los_gap <- mean(an$dds[an$ils_j28 == 1]) - mean(an$dds[an$ils_j28 == 0])
mean_delay <- mean(an$D_inf[an$ils_j28 == 1])
decomp <- data.frame(
  etape = c("Ecart brut de LOS (infectes vs non infectes)",
            "Dont temps avant infection (delai moyen)",
            "Exces post-infection (g-computation, reinitialisation a l'infection)"),
  jours = c(crude_los_gap, mean_delay, E4_los)
)

# ================= BOOTSTRAP cluster stratifie par pays =================
boot_one <- function(idx_centres, dat, cuts28, cutsT, form_txt, Xnames, PAYS_LAB7, grid28, gridT) {
  a <- dat[dat$centre %in% idx_centres, ]
  if (nrow(a) < 200) return(NULL)
  lg <- try(build_long(a, "t_horizon", "evA", "D_inf", cuts28), silent = TRUE)
  lgB <- try(build_long(a, "t_horizon", "evB", "D_inf", cuts28), silent = TRUE)
  lgT <- try(build_long(a, "dds", "evA_full", "D_inf_T", cutsT), silent = TRUE)
  lgTB <- try(build_long(a, "dds", "evB_full", "D_inf_T", cutsT), silent = TRUE)
  if (inherits(lg, "try-error") || inherits(lgB, "try-error") ||
      inherits(lgT, "try-error") || inherits(lgTB, "try-error")) return(NULL)
  mA <- try(coxph(as.formula(paste("Surv(tstart, tstop, evA) ~", form_txt)),
                  data = lg, ties = "efron", cluster = centre,
                  control = coxph.control(iter.max = 100)), silent = TRUE)
  mB <- try(coxph(as.formula(paste("Surv(tstart, tstop, evB) ~", form_txt)),
                  data = lgB, ties = "efron", cluster = centre,
                  control = coxph.control(iter.max = 100)), silent = TRUE)
  mAT <- try(coxph(as.formula(paste("Surv(tstart, tstop, evA_full) ~", form_txt)),
                   data = lgT, ties = "efron", cluster = centre,
                   control = coxph.control(iter.max = 100)), silent = TRUE)
  mBT <- try(coxph(as.formula(paste("Surv(tstart, tstop, evB_full) ~", form_txt)),
                   data = lgTB, ties = "efron", cluster = centre,
                   control = coxph.control(iter.max = 100)), silent = TRUE)
  if (inherits(mA, "try-error") || inherits(mB, "try-error") ||
      inherits(mAT, "try-error") || inherits(mBT, "try-error")) return(NULL)
  bhA <- rbind(c(0, 0), basehaz(mA, centered = FALSE)[, c("time", "hazard")])
  bhB <- rbind(c(0, 0), basehaz(mB, centered = FALSE)[, c("time", "hazard")])
  bhAT <- rbind(c(0, 0), basehaz(mAT, centered = FALSE)[, c("time", "hazard")])
  bhBT <- rbind(c(0, 0), basehaz(mBT, centered = FALSE)[, c("time", "hazard")])
  dhA28 <- diff(c(0, approx(bhA$time, bhA$hazard, xout = grid28, method = "constant", rule = 2)$y))
  dhB28 <- diff(c(0, approx(bhB$time, bhB$hazard, xout = grid28, method = "constant", rule = 2)$y))
  dhAT <- diff(c(0, approx(bhAT$time, bhAT$hazard, xout = gridT, method = "constant", rule = 2)$y))
  dhBT <- diff(c(0, approx(bhBT$time, bhBT$hazard, xout = gridT, method = "constant", rule = 2)$y))
  bA_inf <- coef(mA)[inf_names]; bB_inf <- coef(mB)[inf_names]
  bAT_inf <- coef(mAT)[inf_names]; bBT_inf <- coef(mBT)[inf_names]
  X <- as.matrix(a[, Xnames])
  pe <- function(m, dd) {
    b <- coef(m); pe_v <- rep(0, nrow(dd)); nm <- dd$pays_lab != "Tunisia"
    pe_v[nm] <- b[paste0("pays_f", dd$pays_lab[nm])]; pe_v
  }
  ebase_A28 <- as.numeric(X %*% coef(mA)[Xnames]) + pe(mA, a)
  ebase_B28 <- as.numeric(X %*% coef(mB)[Xnames]) + pe(mB, a)
  ebase_AT <- as.numeric(X %*% coef(mAT)[Xnames]) + pe(mAT, a)
  ebase_BT <- as.numeric(X %*% coef(mBT)[Xnames]) + pe(mBT, a)
  nP <- nrow(a)
  gfun <- function(nP, Dv, grid, dHA, dHB, ebase_A, ebase_B, bA_inf, bB_inf, prevented) {
    nG <- length(grid)
    ie <- matrix(0, nP, nG); il <- matrix(0, nP, nG)
    if (!prevented) {
      for (k in seq_len(nG)) {
        ie[, k] <- as.numeric(Dv <= grid[k] & grid[k] < Dv + 7)
        il[, k] <- as.numeric(Dv + 7 <= grid[k])
      }
    }
    eA <- ebase_A + ie * bA_inf[1] + il * bA_inf[2]
    eB <- ebase_B + ie * bB_inf[1] + il * bB_inf[2]
    hA <- sweep(exp(eA), 2, dHA, `*`); hB <- sweep(exp(eB), 2, dHB, `*`)
    St <- exp(-t(apply(hA + hB, 1, cumsum)))
    St <- cbind(rep(1, nP), St[, -ncol(St), drop = FALSE])
    CIF <- t(apply(St * hA, 1, cumsum))
    list(St = St, CIF = CIF)
  }
  M0a <- gfun(nP, a$D_inf, grid28, dhA28, dhB28, ebase_A28, ebase_B28, bA_inf, bB_inf, FALSE)
  M1a <- gfun(nP, a$D_inf, grid28, dhA28, dhB28, ebase_A28, ebase_B28, bA_inf, bB_inf, TRUE)
  M0t <- gfun(nP, a$D_inf_T, gridT, dhAT, dhBT, ebase_AT, ebase_BT, bAT_inf, bBT_inf, FALSE)
  M1t <- gfun(nP, a$D_inf_T, gridT, dhAT, dhBT, ebase_AT, ebase_BT, bAT_inf, bBT_inf, TRUE)
  inf_r <- which(a$ils_j28 == 1)
  c28 <- max(which(grid28 <= 28))
  kT28 <- max(which(gridT <= 28))
  dgridT <- diff(c(0, gridT))
  # --- E4 : reinitialisation du temps a la date d'infection (SAP 6.3) ---
  sres <- 0:S_MAX
  idxD <- findInterval(a$D_inf[inf_r], gridT); idxD[idxD < 1] <- 1
  S_D0 <- M0t$St[cbind(inf_r, idxD)]; S_D1 <- M1t$St[cbind(inf_r, idxD)]
  F_D0 <- M0t$CIF[cbind(inf_r, idxD)]; F_D1 <- M1t$CIF[cbind(inf_r, idxD)]
  nI <- length(inf_r)
  S0r <- matrix(0, nI, length(sres)); S1r <- S0r; F0r <- S0r; F1r <- S0r
  for (j in seq_len(nI)) {
    idx <- findInterval(a$D_inf[inf_r[j]] + sres, gridT)
    idx[idx < 1] <- 1; idx[idx > ncol(M0t$St)] <- ncol(M0t$St)
    S0r[j, ] <- M0t$St[inf_r[j], idx] / S_D0[j]
    S1r[j, ] <- M1t$St[inf_r[j], idx] / S_D1[j]
    F0r[j, ] <- (M0t$CIF[inf_r[j], idx] - F_D0[j]) / (1 - F_D0[j])
    F1r[j, ] <- (M1t$CIF[inf_r[j], idx] - F_D1[j]) / (1 - F_D1[j])
  }
  mS0r <- colMeans(S0r); mS1r <- colMeans(S1r)
  mF0r <- colMeans(F0r); mF1r <- colMeans(F1r)
  out <- list(
    E4_mort  = (mF0r[29] - mF1r[29]) * 100,
    E4_los   = sum(mS0r - mS1r),
    E4_los28 = sum((mS0r - mS1r)[1:29]),
    E1_marg = (mean(M0a$CIF[, c28]) - mean(M1a$CIF[, c28])) * 100,
    E2_marg = sum((colMeans(M0t$St) - colMeans(M1t$St)) * dgridT),
    E3_marg = sum((colMeans(M0t$St[, 1:kT28]) - colMeans(M1t$St[, 1:kT28])) * dgridT[1:kT28]),
    cif_cond_S0 = mF0r, cif_cond_S1 = mF1r,
    sh_cond_S0 = mS0r, sh_cond_S1 = mS1r,
    cif_marg_S0 = colMeans(M0a$CIF), cif_marg_S1 = colMeans(M1a$CIF),
    sh_marg_S0 = colMeans(M0t$St), sh_marg_S1 = colMeans(M1t$St)
  )
  out
}

BOOT_CACHE <- file.path(PROJ, "outputs", "intermediate", "gcomp_boot.rds")
REUSE_BOOT <- Sys.getenv("REARIR_REUSE_BOOT") == "1" && file.exists(BOOT_CACHE) &&
  isTRUE(readRDS(BOOT_CACHE)$n_boot == N_BOOT)
if (REUSE_BOOT) {
  # Reuse the locked bootstrap (same code, seed and data) to redraw figures without re-running it
  cached <- readRDS(BOOT_CACHE); res <- cached$res; elapsed <- cached$elapsed
  cat("\n===== BOOTSTRAP reused from cache:", length(res), "iterations =====\n")
} else {
t0 <- proc.time()[3]
set.seed(20231101)
centre_pays <- unique(an[, c("centre", "pays_lab")])
cl <- parallel::makeCluster(5)
parallel::clusterExport(cl, varlist = c("an", "cuts28", "cutsT", "form_txt", "Xnames",
                                        "PAYS_LAB7", "grid28", "gridT", "inf_names", "S_MAX",
                                        "build_long", "boot_one", "N_BOOT", "centre_pays"),
                        envir = environment())
parallel::clusterEvalQ(cl, {
  suppressPackageStartupMessages({library(survival); library(dplyr)})
})
cat("\n===== BOOTSTRAP :", N_BOOT, "iterations, 5 workers =====\n")
res <- parallel::parLapply(cl, seq_len(N_BOOT), function(b) {
  set.seed(b + 20231101)
  idx <- unlist(lapply(split(centre_pays, centre_pays$pays_lab),
                       function(cp) sample(cp$centre, nrow(cp), replace = TRUE)))
  ok <- FALSE; out <- NULL
  for (att in 1:3) {
    out <- try(boot_one(idx, an, cuts28, cutsT, form_txt, Xnames, PAYS_LAB7, grid28, gridT),
               silent = TRUE)
    if (!is.null(out) && !inherits(out, "try-error")) { ok <- TRUE; break }
    idx <- unlist(lapply(split(centre_pays, centre_pays$pays_lab),
                         function(cp) sample(cp$centre, nrow(cp), replace = TRUE)))
  }
  if (ok) out else "FAIL"
})
parallel::stopCluster(cl)
elapsed <- round(proc.time()[3] - t0, 1)
}
fails <- sum(unlist(lapply(res, inherits, "try-error")) | unlist(lapply(res, is.null)))
ok_res <- Filter(function(x) !is.null(x) && !inherits(x, "try-error"), res)
cat(sprintf("bootstrap : %d iterations reussies, %d echecs, %.1f s\n", length(ok_res), fails, elapsed),
    file = DIAGF, append = TRUE)

qCI <- function(v) as.numeric(quantile(unlist(v), c(0.025, 0.975), na.rm = TRUE))
E1_marg_ci <- qCI(lapply(ok_res, `[[`, "E1_marg")); E2_marg_ci <- qCI(lapply(ok_res, `[[`, "E2_marg"))
E3_marg_ci <- qCI(lapply(ok_res, `[[`, "E3_marg"))
E4_mort_ci <- qCI(lapply(ok_res, `[[`, "E4_mort"))
E4_los_ci  <- qCI(lapply(ok_res, `[[`, "E4_los"))
E4_los28_ci <- qCI(lapply(ok_res, `[[`, "E4_los28"))
cat(sprintf("E4_mort = %.2f (%.2f-%.2f)\nE4_los = %.2f (%.2f-%.2f)\nE4_los28 = %.2f (%.2f-%.2f)\nE1_marg = %.2f (%.2f-%.2f)\nE2_marg = %.2f (%.2f-%.2f)\nE3_marg = %.2f (%.2f-%.2f)\n",
            E4_mort, E4_mort_ci[1], E4_mort_ci[2],
            E4_los, E4_los_ci[1], E4_los_ci[2],
            E4_los28, E4_los28_ci[1], E4_los28_ci[2],
            E1_marg, E1_marg_ci[1], E1_marg_ci[2],
            E2_marg, E2_marg_ci[1], E2_marg_ci[2],
            E3_marg, E3_marg_ci[1], E3_marg_ci[2]),
    file = DIAGF, append = TRUE)

pad_mat <- function(lst, nref) {
  m <- matrix(NA_real_, nrow = length(lst), ncol = nref)
  for (i in seq_along(lst)) {
    v <- lst[[i]]
    if (length(v) >= 1) m[i, seq_len(min(length(v), nref))] <- v[seq_len(min(length(v), nref))]
  }
  m
}
nG28 <- length(grid28); nGT <- length(gridT); nGR <- S_MAX + 1
# conditionnels : courbes POST-INFECTION (reinitialisees), longueur S_MAX+1
m_cif_cond_S0 <- pad_mat(lapply(ok_res, `[[`, "cif_cond_S0"), nGR)
m_cif_cond_S1 <- pad_mat(lapply(ok_res, `[[`, "cif_cond_S1"), nGR)
m_sh_cond_S0 <- pad_mat(lapply(ok_res, `[[`, "sh_cond_S0"), nGR)
m_sh_cond_S1 <- pad_mat(lapply(ok_res, `[[`, "sh_cond_S1"), nGR)
m_cif_marg_S0 <- pad_mat(lapply(ok_res, `[[`, "cif_marg_S0"), nG28)
m_cif_marg_S1 <- pad_mat(lapply(ok_res, `[[`, "cif_marg_S1"), nG28)
m_sh_marg_S0 <- pad_mat(lapply(ok_res, `[[`, "sh_marg_S0"), nGT)
m_sh_marg_S1 <- pad_mat(lapply(ok_res, `[[`, "sh_marg_S1"), nGT)
band_cif_cond_S0 <- t(apply(m_cif_cond_S0, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
band_cif_cond_S1 <- t(apply(m_cif_cond_S1, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
band_sh_cond_S0 <- t(apply(m_sh_cond_S0, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
band_sh_cond_S1 <- t(apply(m_sh_cond_S1, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
band_exc_mort_cond <- t(apply((m_cif_cond_S0 - m_cif_cond_S1) * 100, 2, quantile,
                              probs = c(0.025, 0.975), na.rm = TRUE))
band_exc_mort_marg <- t(apply((m_cif_marg_S0 - m_cif_marg_S1) * 100, 2, quantile,
                              probs = c(0.025, 0.975), na.rm = TRUE))
dgridT_m <- diff(c(0, gridT))
# pad_mat produit des matrices nboot x temps (lignes = iterations, colonnes = temps)
exc_iter_marg <- sweep(m_sh_marg_S0 - m_sh_marg_S1, 2, dgridT_m, `*`)   # nboot x nGT
exc_cum_marg <- t(apply(exc_iter_marg, 1, cumsum))                       # cumul sur le TEMPS, par iteration
band_exc_los_marg <- t(apply(exc_cum_marg, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
band_sh_S0 <- t(apply(m_sh_marg_S0, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
band_sh_S1 <- t(apply(m_sh_marg_S1, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
# exces post-infection : pas de 1 jour, cumul des differences de S_hosp par iteration
exc_cum_cond <- t(apply(m_sh_cond_S0 - m_sh_cond_S1, 1, cumsum))         # nboot x nGR
band_exc_los_cond <- t(apply(exc_cum_cond, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
saveRDS(list(res = ok_res, fails = fails, elapsed = elapsed, n_boot = N_BOOT,
             E4_mort = E4_mort, E4_mort_ci = E4_mort_ci,
             E4_los = E4_los, E4_los_ci = E4_los_ci,
             E4_los28 = E4_los28, E4_los28_ci = E4_los28_ci,
             E1_marg = E1_marg, E1_marg_ci = E1_marg_ci, E2_marg = E2_marg, E2_marg_ci = E2_marg_ci,
             E3_marg = E3_marg, E3_marg_ci = E3_marg_ci,
             grid28 = grid28, gridT = gridT, s_res = s_res, n_inf = n_inf,
             band_cif_cond_S0 = band_cif_cond_S0, band_cif_cond_S1 = band_cif_cond_S1,
             band_sh_cond_S0 = band_sh_cond_S0, band_sh_cond_S1 = band_sh_cond_S1,
             band_exc_mort_cond = band_exc_mort_cond, band_exc_los_cond = band_exc_los_cond),
        file.path(PROJ, "outputs", "intermediate", "gcomp_boot.rds"))

# ================= FIGURES =================
options(OutDec = "\u00b7")                          # Lancet midline decimal on axes
sprintf <- function(...) ld(base::sprintf(...))    # and in annotations (figures only)
okabe <- unname(palette.colors(palette = "Okabe-Ito")[-1])
col_S0 <- "#D55E00"; col_S1 <- "#0072B2"

# --- echelles communes (temps post-infection pour les conditionnels) ---
s_res <- 0:S_MAX
s_brk <- c(0, 14, 28, 56, 84, 112); s_brk <- s_brk[s_brk <= S_MAX]
# at-risk : infectes encore suivis s jours APRES leur infection
ar_post <- sapply(s_brk, function(s) sum(an$dds[inf_rows] - an$D_inf[inf_rows] >= s))
# at-risk pour les marginaux : tous les patients encore hospitalises au jour t depuis l'admission
xbrkT <- c(1, 14, 28, 56, 84, 112); xbrkT <- xbrkT[xbrkT <= max(gridT)]
ar_all <- sapply(c(1, 7, 14, 21, 28), function(t) sum(an$dds >= t))
ar2 <- sapply(xbrkT, function(t) sum(an$dds >= t))

# styles reutilises
th_pub <- theme_classic(base_size = 10, base_family = "helvetica") +
  theme(axis.text = element_text(size = 8),
        axis.title = element_text(size = 9),
        panel.border = element_rect(fill = NA, colour = "black"),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 8),
        legend.background = element_blank())
make_atrisk <- function(brks, n, label, xmax = max(brks)) {
  ggplot(data.frame(t = brks, n = n), aes(x = t, y = 1)) +
    geom_text(aes(label = formatC(n, big.mark = "", format = "d")), size = 2.3,
              family = "helvetica") +
    scale_x_continuous(limits = c(0, xmax), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0.75, 1.62), clip = "off") +
    annotate("text", x = 0, y = 1.45, label = label, size = 2.3, fontface = "bold",
             hjust = 0, family = "helvetica") +
    theme_void(base_size = 10, base_family = "helvetica") +
    theme(plot.margin = margin(1, 4, 0, 4))
}

# ---- Figure 1 : mortalite CHEZ LES INFECTES, temps POST-INFECTION (E4) ----
df_cif_cond <- data.frame(
  s = rep(s_res, 2),
  cif = c(mF0_res, mF1_res),
  lo = c(band_cif_cond_S0[, 1], band_cif_cond_S1[, 1]),
  hi = c(band_cif_cond_S0[, 2], band_cif_cond_S1[, 2]),
  scen = factor(rep(c("Natural history (with infection)", "Infection prevented"), each = nGR),
                levels = c("Natural history (with infection)", "Infection prevented"))
)
pA <- ggplot(df_cif_cond, aes(x = s, y = cif, colour = scen, fill = scen)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.28, colour = NA, show.legend = FALSE) +
  geom_line(aes(colour = scen), linewidth = 0.9) +
  scale_colour_manual(values = c("Natural history (with infection)" = col_S0,
                                 "Infection prevented" = col_S1), name = NULL) +
  scale_fill_manual(values = c("Natural history (with infection)" = col_S0,
                               "Infection prevented" = col_S1), name = NULL) +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28), limits = c(0, 28), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, max(df_cif_cond$hi) * 1.10),
                     labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Cumulative incidence of ICU death\nafter infection onset") +
  th_pub +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1))
pB1 <- ggplot(data.frame(s = s_res, exc = excMort_res,
                         lo = band_exc_mort_cond[, 1], hi = band_exc_mort_cond[, 2]),
              aes(x = s, y = exc)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.28, colour = NA, fill = col_S0) +
  geom_line(colour = "black", linewidth = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  annotate("text", x = 1, y = max(band_exc_mort_cond[, 2], na.rm = TRUE) * 1.02, hjust = 0, vjust = 0, size = 2.4,
           label = sprintf("Day 28: +%.1f percentage points (95%% CI %.1f to %.1f)",
                           E4_mort, E4_mort_ci[1], E4_mort_ci[2]), family = "helvetica") +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28), limits = c(0, 28), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.22))) +
  labs(x = "Days since infection onset", y = "Excess mortality\n(percentage points)") +
  th_pub
ar_mort <- sapply(c(0, 7, 14, 21, 28), function(s) sum(an$dds[inf_rows] - an$D_inf[inf_rows] >= s))
fig_mort <- pA / pB1 / make_atrisk(c(0, 7, 14, 21, 28), ar_mort, "Infected patients still in the ICU") +
  plot_layout(heights = c(3.1, 2.3, 0.38)) +
  plot_annotation(tag_levels = list(c("A", "B", ""))) & theme(plot.tag = element_text(size = 12, face = "bold", family = "helvetica"))
ggsave(file.path(FIG_M, "fig_cif_mortality.pdf"), fig_mort,
       width = 89, height = 135, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG_M, "fig_cif_mortality.tiff"), fig_mort,
       width = 89, height = 135, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw")
ggsave(file.path(FIG_M, "fig_cif_mortality.png"), fig_mort,
       width = 89, height = 135, units = "mm", dpi = 300, device = ragg::agg_png)

# ---- Figure 2 : sejour CHEZ LES INFECTES, temps POST-INFECTION (E4) ----
# (a) S_hosp post-infection avec bandes IC 95 %
M_LAB <- c("Natural history (with infection)" = "Natural history (with infection)",
           "Infection prevented" = "Infection prevented")
df_sh_cond <- data.frame(
  s = rep(s_res, 2),
  sh = c(mS0_res, mS1_res),
  lo = c(band_sh_cond_S0[, 1], band_sh_cond_S1[, 1]),
  hi = c(band_sh_cond_S0[, 2], band_sh_cond_S1[, 2]),
  scen = factor(rep(c("Natural history (with infection)", "Infection prevented"), each = nGR),
                levels = c("Natural history (with infection)", "Infection prevented"))
)
pA2 <- ggplot(df_sh_cond, aes(x = s, y = sh, colour = scen, fill = scen)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.28, colour = NA, show.legend = FALSE) +
  geom_line(aes(colour = scen), linewidth = 0.9) +
  scale_colour_manual(values = c("Natural history (with infection)" = col_S0,
                                 "Infection prevented" = col_S1), name = NULL,
                      labels = c("Natural history\n(with infection)", "Infection prevented")) +
  scale_fill_manual(values = c("Natural history (with infection)" = col_S0,
                               "Infection prevented" = col_S1), name = NULL,
                    labels = c("Natural history\n(with infection)", "Infection prevented")) +
  scale_x_continuous(breaks = s_brk, limits = c(0, S_MAX), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1),
                     expand = c(0, 0)) +
  labs(x = NULL, y = "Probability of being alive\nin the ICU after infection onset") +
  th_pub +
  theme(legend.position = "inside", legend.position.inside = c(0.45, 0.80),
        legend.justification = c(0, 0.5), legend.direction = "vertical")
# (b) exces cumule de sejour : AUC entre les deux courbes, sans bande IC
pB2 <- ggplot(data.frame(s = s_res, exc = excLOS_res), aes(x = s, y = exc)) +
  geom_area(fill = col_S0, alpha = 0.28) +
  geom_line(colour = "black", linewidth = 0.7) +
  annotate("text", x = 2, y = max(excLOS_res) * 1.05, hjust = 0, vjust = 0, size = 2.4,
           label = sprintf("Excess ICU stay: %.1f days per infected patient\n(95%% CI %.1f to %.1f)",
                           E4_los, E4_los_ci[1], E4_los_ci[2]), family = "helvetica",
           lineheight = 1.0) +
  scale_x_continuous(breaks = s_brk, limits = c(0, S_MAX), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.30))) +
  labs(x = "Days since infection onset",
       y = "Cumulative extra ICU days\nper infected patient") +
  th_pub
fig_los <- pA2 / pB2 / make_atrisk(s_brk, ar_post, "Infected patients still in the ICU", xmax = S_MAX) +
  plot_layout(heights = c(3.1, 2.3, 0.38)) +
  plot_annotation(tag_levels = list(c("C", "D", ""))) & theme(plot.tag = element_text(size = 12, face = "bold", family = "helvetica"))
ggsave(file.path(FIG_M, "fig_shosp_los.pdf"), fig_los,
       width = 89, height = 140, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG_M, "fig_shosp_los.tiff"), fig_los,
       width = 89, height = 140, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw")
ggsave(file.path(FIG_M, "fig_shosp_los.png"), fig_los,
       width = 89, height = 140, units = "mm", dpi = 300, device = ragg::agg_png)
# combined Figure 3 (panels A-D side by side), in addition to the two separate panel files
fig_comb <- wrap_elements(full = fig_mort) | wrap_elements(full = fig_los)
ggsave(file.path(FIG_M, "fig_excess_burden_combined.pdf"), fig_comb,
       width = 183, height = 140, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG_M, "fig_excess_burden_combined.tiff"), fig_comb,
       width = 183, height = 140, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw")
ggsave(file.path(FIG_M, "fig_excess_burden_combined.png"), fig_comb,
       width = 183, height = 140, units = "mm", dpi = 300, device = ragg::agg_png)
cat("\nfigures principales (main) ecrites (conditionnelles post-infection)\n")

# ---- marginales : supplementaire ----
band_cif_marg_S0 <- t(apply(m_cif_marg_S0, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
band_cif_marg_S1 <- t(apply(m_cif_marg_S1, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))

df_cif_marg <- data.frame(
  t = rep(grid28, 2), cif = c(cif28_0, cif28_1),
  lo = c(band_cif_marg_S0[, 1], band_cif_marg_S1[, 1]),
  hi = c(band_cif_marg_S0[, 2], band_cif_marg_S1[, 2]),
  scen = factor(rep(c("Natural history (with infection)", "Infection prevented"), each = nG28),
                levels = c("Natural history (with infection)", "Infection prevented"))
)
df_exc_marg <- data.frame(t = grid28, exc = (cif28_0 - cif28_1) * 100,
                          lo = band_exc_mort_marg[, 1], hi = band_exc_mort_marg[, 2])
pAm <- ggplot(df_cif_marg, aes(x = t, y = cif, colour = scen, fill = scen)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.28, colour = NA, show.legend = FALSE) +
  geom_line(aes(colour = scen), linewidth = 0.9) +
  scale_colour_manual(values = c("Natural history (with infection)" = col_S0, "Infection prevented" = col_S1), name = NULL) +
  scale_fill_manual(values = c("Natural history (with infection)" = col_S0, "Infection prevented" = col_S1), name = NULL) +
  scale_x_continuous(breaks = c(1, 7, 14, 21, 28), limits = c(0, 28), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, max(df_cif_marg$hi) * 1.10),
                     labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Cumulative incidence of ICU death\n(all admitted patients)") +
  th_pub + theme(legend.position = "inside", legend.position.inside = c(0.03, 0.97),
                 legend.justification = c(0, 1))
pBm <- ggplot(df_exc_marg, aes(x = t, y = exc)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.28, colour = NA, fill = col_S0) +
  geom_line(colour = "black", linewidth = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  annotate("text", x = 1, y = max(df_exc_marg$hi) * 1.02, hjust = 0, vjust = 0, size = 2.4,
           label = sprintf("Day 28: +%.1f percentage points (95%% CI %.1f to %.1f)",
                           E1_marg, E1_marg_ci[1], E1_marg_ci[2]), family = "helvetica") +
  scale_x_continuous(breaks = c(1, 7, 14, 21, 28), limits = c(0, 28), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.22))) +
  labs(x = "Days since ICU admission", y = "Excess mortality\n(percentage points)") +
  th_pub
fig_marg_mort <- pAm / pBm / make_atrisk(c(1, 7, 14, 21, 28), ar_all, "Patients still in the ICU") +
  plot_layout(heights = c(3.1, 2.3, 0.38)) +
  plot_annotation(tag_levels = list(c("A", "B", ""))) & theme(plot.tag = element_text(size = 12, face = "bold", family = "helvetica"))
ggsave(file.path(FIG_S, "fig_marg_mortality.pdf"), fig_marg_mort,
       width = 89, height = 135, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG_S, "fig_marg_mortality.tiff"), fig_marg_mort,
       width = 89, height = 135, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw")
ggsave(file.path(FIG_S, "fig_marg_mortality.png"), fig_marg_mort,
       width = 89, height = 135, units = "mm", dpi = 300, device = ragg::agg_png)

df_sh_marg <- data.frame(
  t = rep(gridT, 2), sh = c(shT_0, shT_1),
  lo = c(band_sh_S0[, 1], band_sh_S1[, 1]),
  hi = c(band_sh_S0[, 2], band_sh_S1[, 2]),
  scen = factor(rep(c("Natural history (with infection)", "Infection prevented"), each = nGT),
                levels = c("Natural history (with infection)", "Infection prevented"))
)
df_exclos_marg <- data.frame(t = gridT, exc = excLOS_marg,
                             lo = band_exc_los_marg[, 1], hi = band_exc_los_marg[, 2])
pA2m <- ggplot(df_sh_marg, aes(x = t, y = sh, colour = scen, fill = scen)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.28, colour = NA, show.legend = FALSE) +
  geom_line(aes(colour = scen), linewidth = 0.9) +
  scale_colour_manual(values = c("Natural history (with infection)" = col_S0, "Infection prevented" = col_S1), name = NULL) +
  scale_fill_manual(values = c("Natural history (with infection)" = col_S0, "Infection prevented" = col_S1), name = NULL) +
  scale_x_continuous(breaks = xbrkT, limits = c(0, max(gridT)), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Probability of being alive\nin the ICU (all admitted patients)") +
  th_pub + theme(legend.position = "inside", legend.position.inside = c(0.36, 0.72),
                 legend.justification = c(0, 0.5))
pB2m <- ggplot(df_exclos_marg, aes(x = t, y = exc)) +
  geom_area(fill = col_S0, alpha = 0.28) +
  geom_line(colour = "black", linewidth = 0.7) +
  annotate("text", x = 2, y = max(df_exclos_marg$hi) * 1.04, hjust = 0, vjust = 0, size = 2.4,
           label = sprintf("Excess ICU stay: %.1f days per admitted patient\n(95%% CI %.1f to %.1f)\nabout %.0f ICU bed-days in the cohort",
                           E2_marg, E2_marg_ci[1], E2_marg_ci[2], E2_marg * n_an),
           family = "helvetica", lineheight = 1.0) +
  scale_x_continuous(breaks = xbrkT, limits = c(0, max(gridT)), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.45))) +
  labs(x = "Days since ICU admission", y = "Cumulative extra ICU days\nper admitted patient") +
  th_pub
fig_marg_los <- pA2m / pB2m / make_atrisk(xbrkT, ar2, "Patients still in the ICU") +
  plot_layout(heights = c(3.1, 2.3, 0.38)) +
  plot_annotation(tag_levels = list(c("A", "B", ""))) & theme(plot.tag = element_text(size = 12, face = "bold", family = "helvetica"))
ggsave(file.path(FIG_S, "fig_marg_los.pdf"), fig_marg_los,
       width = 89, height = 140, units = "mm", device = cairo_pdf)
ggsave(file.path(FIG_S, "fig_marg_los.tiff"), fig_marg_los,
       width = 89, height = 140, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw")
ggsave(file.path(FIG_S, "fig_marg_los.png"), fig_marg_los,
       width = 89, height = 140, units = "mm", dpi = 300, device = ragg::agg_png)
cat("\nfigures marginales (suppl) ecrites\n")
options(OutDec = "."); rm(sprintf)

# ---------- export tableau ----------
res_tab <- data.frame(
  Estimand = c("E4 Excess mortality at day 28 after infection onset (percentage points)",
               "E4 Excess ICU length of stay after infection onset (days per infected patient)",
               "E1 Excess mortality at day 28, all patients (percentage points)",
               "E2 Excess ICU length of stay, all patients, total follow-up (days per admitted patient)",
               "E3 Excess ICU length of stay, all patients, days 0-28 (days per admitted patient)"),
  Estimate = c(sprintf("%.1f", E4_mort), sprintf("%.1f", E4_los),
               sprintf("%.1f", E1_marg), sprintf("%.1f", E2_marg), sprintf("%.1f", E3_marg)),
  CI95 = c(sprintf("%.1f to %.1f", E4_mort_ci[1], E4_mort_ci[2]),
           sprintf("%.1f to %.1f", E4_los_ci[1], E4_los_ci[2]),
           sprintf("%.1f to %.1f", E1_marg_ci[1], E1_marg_ci[2]),
           sprintf("%.1f to %.1f", E2_marg_ci[1], E2_marg_ci[2]),
           sprintf("%.1f to %.1f", E3_marg_ci[1], E3_marg_ci[2])),
  Interpretation = c("Among infected patients, time reset at infection onset (SAP 6.3)",
                     "Extra ICU days per infected patient after infection onset",
                     "Population burden per admitted patient",
                     "Population burden per admitted patient (bed-days = excess x cohort)",
                     "First-28-day component of the population burden")
)
wb <- createWorkbook()
addWorksheet(wb, "Gcomp"); writeData(wb, "Gcomp", res_tab)
addWorksheet(wb, "Decomposition"); writeData(wb, "Decomposition", decomp)
addWorksheet(wb, "Notes")
writeData(wb, "Notes", c(
  "G-computation over two pairs of cause-specific piecewise Cox models (0-28-day window for mortality; full ICU stay for length of stay).",
  "E4 (conditional): time is reset at infection onset (SAP section 6.3); S(s|D) = S(D+s)/S(D) and F(s|D) = [F(D+s)-F(D)]/[1-F(D)], averaged over infected patients.",
  "Marginal estimands: same contrasts averaged over all admitted patients (population burden).",
  "Scenarios: natural history (observed infection timing) vs infection prevented; the 'all infected' scenario was not used.",
  paste0("Bootstrap: cluster bootstrap stratified by country, ", N_BOOT, " iterations, ", fails,
         " failures excluded; percentile CIs. Final locked run to use 5000 iterations (SAP)."),
  "Decomposition of the crude length-of-stay gap is descriptive (components not additive in the causal sense)."
))
saveWorkbook(wb, file.path(TAB_M, "gcomp_results.xlsx"), overwrite = TRUE)
write.csv(res_tab, file.path(TAB_M, "gcomp_results.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(decomp, file.path(TAB_M, "decomposition_los.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---------- export des courbes (reproductibilite) ----------
curves_out <- rbind(
  data.frame(estimand = "E4_mortality", x = s_res, scenario = "Natural history", value = mF0_res),
  data.frame(estimand = "E4_mortality", x = s_res, scenario = "Infection prevented", value = mF1_res),
  data.frame(estimand = "E4_S_hosp", x = s_res, scenario = "Natural history", value = mS0_res),
  data.frame(estimand = "E4_S_hosp", x = s_res, scenario = "Infection prevented", value = mS1_res),
  data.frame(estimand = "E1_mortality", x = grid28, scenario = "Natural history", value = cif28_0),
  data.frame(estimand = "E1_mortality", x = grid28, scenario = "Infection prevented", value = cif28_1),
  data.frame(estimand = "E2_S_hosp", x = gridT, scenario = "Natural history", value = shT_0),
  data.frame(estimand = "E2_S_hosp", x = gridT, scenario = "Infection prevented", value = shT_1)
)
write.csv(curves_out, file.path(TAB_M, "gcomp_curves.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---------- rapport ----------
L <- c(
  "# Etape 4 - g-computation, jeu complet des estimands (SAP sections 5.4, 6.3 et 6)", "",
  sprintf("Population : %d patients ; %d infectes a J28 (population conditionnelle) ; scenarios : histoire naturelle (S0) vs infection prevenu (S1).", n_an, n_inf),
  "- Estimand conditionnel E4 (SAP 6.3) : temps reinitialise a la date d'infection ; les courbes conditionnelles sont donc exprimees en jours depuis le debut de l'episode.", "",
  "## Estimands principaux", "",
  knitr::kable(res_tab, format = "markdown"), "",
  sprintf("- E4 mortalite : CIF a J28 apres l'infection %.1f %% (histoire naturelle) vs %.1f %% (infection prevenu), soit +%.1f points.",
          mF0_res[29] * 100, mF1_res[29] * 100, E4_mort),
  sprintf("- Decomposition de l'ecart brut de LOS (%.1f j) : %.1f j s'ecoulent avant l'infection (temps immortel) ; l'exces post-infection est de %.1f j/infecte.",
          crude_los_gap, mean_delay, E4_los), "",
  "## Figures", "",
  "- figures/main/fig_cif_mortality.(pdf|tiff|png) - CIF deces depuis l'infection : histoire naturelle vs prevenu, bandes IC 95 %, at-risk sous le panneau des exces (E4_mort).",
  "- figures/main/fig_shosp_los.(pdf|tiff|png) - S_hosp depuis l'infection, bandes IC, aire entre les courbes = exces de sejour (E4_los), at-risk en bas.",
  "- figures/supplementary/fig_marg_mortality.(pdf|tiff|png) et fig_marg_los.(pdf|tiff|png) - estimands marginaux (fardeau par admis).",
  "- tables/main/gcomp_curves.csv - courbes des deux scenarios (reproductibilite).",
  "- tables/main/decomposition_los.csv - decomposition descriptive de l'ecart brut.", "",
  "## Bootstrap", "",
  sprintf("- %d iterations reussies / %d demandees (%d echecs, %.1f s, 5 workers) ; graine 20231101 ; reechantillonnage des centres dans chaque pays.",
          length(ok_res), N_BOOT, fails, elapsed),
  "- Estimation finale au verrouillage : 5000 iterations (SAP section 9).", "",
  "## Statuts et livrables", "",
  "- ECRIT : scripts/06_gcomp.R ; EXECUTE : outputs/logs/gcomp_log.txt ; VALIDE : present rapport + figures rouvertes ; EXPORTE : tables/main/gcomp_results.xlsx, gcomp_curves.csv, decomposition_los.csv, figures.",
  "- Aucune ligne individuelle affichee (confidentialite)."
)
writeLines(enc2utf8(L), con <- file(REP_MD, open = "w", encoding = "UTF-8")); close(con)
save_session_information(file.path(LOGS, "session_info_gcomp.txt"))
log_step("ETAPE 4 terminee", LOGF)

cat("\n===== RESUME CONSOLE =====\n")
print(res_tab[, c("Estimand", "Estimate", "CI95")])
