# ============================================================
# 09_multistate.R - modele multi-etats (illness-death), excedent de sejour (etm::clos), bootstrap 500 centres dans pays
# Analyse ajoutee apres le SAP v1.0 (exploratoire) - deviation D18
# A lancer depuis la racine du package (data_and_scripts/)
# ============================================================

suppressMessages({library(etm)})
d <- readRDS("bdd_anonymisee_reproduction.rds")
a <- d[!d$cc_ok & d$td_excl == 0, ]
cat("n", nrow(a), " infected", sum(a$ils_j28 == 1), " min delay", min(a$delai_inf[a$ils_j28==1], na.rm=TRUE), "\n")
mk <- function(a) {
  a$id <- seq_len(nrow(a))
  inf <- a$ils_j28 == 1 & !is.na(a$delai_inf)
  endst <- ifelse(a$evol_rea == 2, 3, 2)
  tinf <- pmax(a$delai_inf, 0.5)
  r1 <- data.frame(id = a$id[!inf], from = 0, to = endst[!inf], entry = 0, exit = a$dds[!inf])
  r2 <- data.frame(id = a$id[inf], from = 0, to = 1, entry = 0, exit = tinf[inf])
  r3 <- data.frame(id = a$id[inf], from = 1, to = endst[inf], entry = tinf[inf], exit = a$dds[inf])
  x <- rbind(r1, r2, r3); x$exit <- ifelse(x$exit <= x$entry, x$entry + 0.5, x$exit); x
}
tra <- matrix(FALSE, 4, 4, dimnames = list(c("0","1","2","3"), c("0","1","2","3")))
tra["0", c("1","2","3")] <- TRUE; tra["1", c("2","3")] <- TRUE
est <- function(a) { x <- mk(a); e <- etm(x, c("0","1","2","3"), tra, "cens", s = 0, delta.na = TRUE); cl <- clos(e); c(los = cl$e.phi, los_disch = cl$e.phi2, los_death = cl$e.phi3) }
pt <- est(a); print(round(pt, 2))
set.seed(20231101)
cent <- split(seq_len(nrow(a)), a$pays)
B <- 500; res <- matrix(NA, B, 3)
for (b in seq_len(B)) {
  idx <- unlist(lapply(cent, function(ii) { cs <- unique(a$centre[ii]); pick <- sample(cs, length(cs), replace = TRUE); unlist(lapply(pick, function(cc) ii[a$centre[ii] == cc])) }))
  r <- try(est(a[idx, ]), silent = TRUE); if (!inherits(r, "try-error")) res[b, ] <- r
}
ci <- apply(res, 2, quantile, c(.025, .975), na.rm = TRUE)
cat("excess LOS", round(pt[1],1), "(", round(ci[1,1],1), "to", round(ci[2,1],1), ") ok reps", sum(!is.na(res[,1])), "\n")
cat("component discharge", round(pt[2],1), " death", round(pt[3],1), "\n")
# by region
for (r in 1:2) { ar <- a[a$region == r, ]; cat("region", r, "n", nrow(ar), "inf", sum(ar$ils_j28==1), "excess LOS", round(est(ar)[1],1), "\n") }

# ================= Figure S12: multistate (illness-death) model =================
suppressMessages({library(ggplot2); library(patchwork)})
source(file.path("analysis_scripts", "00_setup.R"))       # ld() and figure directories
dir.create(FIG_S, recursive = TRUE, showWarnings = FALSE)
options(OutDec = "·")
x0 <- mk(a); e0 <- etm(x0, c("0", "1", "2", "3"), tra, "cens", s = 0, delta.na = TRUE); cl0 <- clos(e0)
ntr <- table(paste(x0$from, x0$to))
fmtn <- function(n) ifelse(n >= 10000, formatC(n, big.mark = " ", format = "d"), as.character(n))  # Lancet: space only from 5 digits

# Panel A: model diagram with observed transition counts
box <- data.frame(id = c("0", "1", "2", "3"), x = c(1, 1, 3.2, 3.2), y = c(2.2, 0.8, 2.2, 0.8),
                  lab = c(sprintf("Admitted,\nnot infected\n(n=%s)", fmtn(nrow(a))),
                          sprintf("ICU-acquired\ninfection\n(n=%s)", fmtn(sum(ntr[c("1 2", "1 3")]))),
                          "Discharged\nalive", "Died in\nthe ICU"))
arr <- data.frame(x = c(1, 1.55, 1.55, 1.55, 1.55), y = c(1.85, 2.2, 2.05, 0.95, 0.8),
                  xend = c(1, 2.65, 2.65, 2.65, 2.65), yend = c(1.15, 2.2, 0.95, 2.05, 0.8),
                  n = c(ntr["0 1"], ntr["0 2"], ntr["0 3"], ntr["1 2"], ntr["1 3"]))
arr$lx <- c(0.93, 2.1, 1.75, 1.75, 2.1); arr$ly <- c(1.5, 2.3, 2.05, 0.95, 0.7)
arr$hj <- c(1, 0.5, 0, 0, 0.5)
pA <- ggplot() +
  geom_segment(data = arr, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(1.8, "mm"), type = "closed"), linewidth = 0.4) +
  geom_label(data = box, aes(x = x, y = y, label = lab), size = 2.4, family = "helvetica",
             label.r = unit(0, "mm"), label.padding = unit(1.6, "mm"), lineheight = 0.95) +
  geom_text(data = arr, aes(x = lx, y = ly, label = fmtn(n), hjust = hj), size = 2.3,
            family = "helvetica") +
  coord_cartesian(xlim = c(0.35, 3.85), ylim = c(0.35, 2.65)) +
  theme_void(base_family = "helvetica")

# Panel B: expected remaining ICU stay by infection status on day s, with infection-time weights
nb <- min(length(cl0$time), max(which(cl0$time <= 42)))
dfB <- data.frame(t = rep(cl0$time[1:nb], 2),
                  los = c(cl0$phi.case[1:nb], cl0$phi.control[1:nb]),
                  grp = factor(rep(c("Infected (by day s)", "Not yet infected (on day s)"), each = nb),
                               levels = c("Infected (by day s)", "Not yet infected (on day s)")))
dfW <- data.frame(t = cl0$w.time, w = cl0$weights); dfW <- dfW[dfW$t <= 42, ]
wscale <- max(dfB$los) / max(dfW$w) * 0.35
pB <- ggplot() +
  geom_col(data = dfW, aes(x = t, y = w * wscale), fill = "grey80", width = 0.8) +
  geom_step(data = dfB, aes(x = t, y = los, colour = grp), linewidth = 0.8) +
  scale_colour_manual(values = c("#D55E00", "#0072B2"), name = NULL) +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28, 35, 42), limits = c(0, 42), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25)),
                     sec.axis = sec_axis(~ . / wscale, name = "Weight (distribution of infection day)")) +
  annotate("text", x = 1.5, y = max(dfB$los) * 1.2, hjust = 0, vjust = 1, size = 2.4, family = "helvetica",
           lineheight = 1,
           label = ld(sprintf("Excess ICU stay: %.1f days per infected patient (95%% CI %.1f to %.1f)\nunadjusted; %.1f days in stays ending in discharge alive,\n%.1f in stays ending in death",
                              pt[1], ci[1, 1], ci[2, 1], pt[2], pt[3]))) +
  labs(x = "Days since ICU admission (s)", y = "Expected length of ICU stay (days)") +
  theme_classic(base_size = 10, base_family = "helvetica") +
  theme(axis.text = element_text(size = 8), axis.title = element_text(size = 9),
        panel.border = element_rect(fill = NA, colour = "black"),
        legend.position = "inside", legend.position.inside = c(0.02, 0.70),
        legend.justification = c(0, 1), legend.text = element_text(size = 7.5),
        legend.background = element_blank(), legend.key.size = unit(3, "mm"))
fig <- pA / pB + plot_layout(heights = c(1, 1.35)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "helvetica"))
for (ext in c("pdf", "tiff", "png")) {
  f <- file.path(FIG_S, paste0("fig_multistate.", ext))
  if (ext == "pdf") ggsave(f, fig, width = 120, height = 150, units = "mm", device = cairo_pdf)
  if (ext == "tiff") ggsave(f, fig, width = 120, height = 150, units = "mm", dpi = 600,
                            device = ragg::agg_tiff, compression = "lzw")
  if (ext == "png") ggsave(f, fig, width = 120, height = 150, units = "mm", dpi = 300, device = ragg::agg_png)
}
options(OutDec = ".")
cat("Figure S12 (multistate) written\n")
