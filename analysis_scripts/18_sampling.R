# ============================================================
# 18_sampling.R - REARIR : microbiological sampling intensity and recorded incidence
# densities (exploratory, descriptive; deviation D24). Table S25 and Figure S13.
#
# Sampling volumes are the centre-level totals recorded on the CRFs (blood cultures and
# respiratory specimens drawn after 48 h; variables n_hc48 and n_bp48, as in Table S1).
#   blood cultures per 100 patient-days (verified length of stay)
#   respiratory specimens per 100 ventilation-days (capped at length of stay)
# Densities: VAP per 1000 ventilation-days (patient database, as in Table S3) and BSI per
# 1000 patient-days (centre surveillance totals, bsi_centre.csv), crude ratios of sums.
# Association: Spearman rank correlation across the 7 countries and across ICUs.
# No adjustment of densities for sampling: sampling also responds to suspected infection,
# so the correlation is descriptive and cannot separate detection from occurrence.
# Aggregated outputs only (centres identified by code). Run from data_and_scripts/.
# ============================================================
PROJ <- getwd()
source(file.path(PROJ, "analysis_scripts", "00_setup.R"))
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })
dir.create(file.path(PROJ, "tables", "supplementary"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(PROJ, "figures", "supplementary"), recursive = TRUE, showWarnings = FALSE)

d <- haven::zap_labels(readRDS(file.path(PROJ, "bdd_anonymisee_reproduction.rds")))
b <- read.csv(file.path(PROJ, "bsi_centre.csv"))
PAYS <- c("Algeria", "Congo-Brazzaville", "Mali", "Morocco", "Niger", "Senegal", "Tunisia")
d$vm_days[is.na(d$vm_days)] <- 0; d$n_pavm[is.na(d$n_pavm)] <- 0
cd <- d %>% mutate(pays_lab = PAYS[as.numeric(pays)]) %>%
  group_by(centre, pays_lab, region) %>%
  summarise(n = n(), pd = sum(dds), vm = sum(vm_days), vap = sum(n_pavm),
            hc = first(n_hc48), bp = first(n_bp48), .groups = "drop") %>%
  left_join(b, by = "centre") %>% mutate(bsi = n_bsi_centre) %>% arrange(pays_lab, centre)
stopifnot(nrow(cd) == 40, sum(cd$vap) == 521, sum(cd$bsi) == 287, !any(is.na(cd$hc)))
cat("Centres with missing respiratory specimen count:", sum(is.na(cd$bp)), "\n")

summ <- function(g) g %>% summarise(
  ICUs = n(), Patients = sum(n), PatientDays = sum(pd),
  BC100 = 100 * sum(hc) / sum(pd),
  RS100 = 100 * sum(bp, na.rm = TRUE) / sum(vm[!is.na(bp)]),
  NoRS = sum(bp == 0, na.rm = TRUE),
  VAP = 1000 * sum(vap) / sum(vm), BSI = 1000 * sum(bsi) / sum(pd), .groups = "drop")
reg <- summ(group_by(cd, region)) %>% mutate(Level = c("North African ICUs", "Sub-Saharan ICUs")[region])
cty <- summ(group_by(cd, pays_lab, region)) %>% arrange(region, pays_lab) %>% mutate(Level = pays_lab)
tot <- summ(cd) %>% mutate(Level = "All ICUs")
tab <- bind_rows(cty, reg, tot) %>%
  transmute(Level, ICUs, Patients, PatientDays, BC100 = round(BC100, 1), RS100 = round(RS100, 1),
            NoRS, VAP = round(VAP, 1), BSI = round(BSI, 1))
write.csv(tab, file.path(PROJ, "tables", "supplementary", "TableS25_sampling.csv"), row.names = FALSE)
print(tab)

# Spearman correlations
sp <- function(x, y) { t <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); c(rho = unname(t$estimate), p = t$p.value, n = sum(complete.cases(x, y))) }
cty2 <- summ(group_by(cd, pays_lab))
cv <- cd %>% filter(vm > 0, !is.na(bp)) %>% mutate(rs100 = 100 * bp / vm, vapr = 1000 * vap / vm)
cb <- cd %>% mutate(bc100 = 100 * hc / pd, bsir = 1000 * bsi / pd)
res <- rbind(country_VAP = sp(cty2$RS100, cty2$VAP), country_BSI = sp(cty2$BC100, cty2$BSI),
             icu_VAP = sp(cv$rs100, cv$vapr), icu_BSI = sp(cb$bc100, cb$bsir))
print(round(res, 5))
write.csv(data.frame(analysis = rownames(res), res), file.path(PROJ, "tables", "supplementary", "TableS25_spearman.csv"), row.names = FALSE)

# Figure S13
fmt_r <- function(r) ld(sprintf("Spearman ρ %.2f, p%s (%d ICUs)", r["rho"],
                                 ifelse(r["p"] < 1e-4, "<0.0001", paste0("=", signif(r["p"], 2))), r["n"]))
cols <- c("North Africa" = "#2E6E9E", "Sub-Saharan Africa" = "#D9822B")
cv$Region <- c("North Africa", "Sub-Saharan Africa")[cv$region]
cb$Region <- c("North Africa", "Sub-Saharan Africa")[cb$region]
th <- theme_classic(base_size = 10, base_family = "sans") +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 8.5))
pA <- ggplot(cv, aes(rs100, vapr, size = n, colour = Region)) + geom_point(alpha = 0.75) +
  scale_colour_manual(values = cols, name = NULL) + scale_size_area(max_size = 7, name = "Patients") +
  scale_x_continuous(labels = function(x) ld(format(x))) + scale_y_continuous(labels = function(x) ld(format(x))) +
  labs(title = "A  VAP", subtitle = fmt_r(res["icu_VAP", ]),
       x = "Respiratory specimens per 100 ventilation-days", y = "VAP per 1000 ventilation-days") + th
pB <- ggplot(cb, aes(bc100, bsir, size = n, colour = Region)) + geom_point(alpha = 0.75) +
  scale_colour_manual(values = cols, name = NULL) + scale_size_area(max_size = 7, name = "Patients") +
  scale_x_continuous(labels = function(x) ld(format(x))) + scale_y_continuous(labels = function(x) ld(format(x))) +
  labs(title = "B  ICU-acquired BSI", subtitle = fmt_r(res["icu_BSI", ]),
       x = "Blood cultures per 100 patient-days", y = "BSI per 1000 patient-days") + th
p <- (pA | pB) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
f <- file.path(PROJ, "figures", "supplementary", "FigureS13_sampling_intensity")
W <- 7.2; H <- 3.9
cairo_pdf(paste0(f, ".pdf"), width = W, height = H, family = "sans"); print(p); dev.off()
ragg::agg_tiff(paste0(f, ".tiff"), width = W * 25.4, height = H * 25.4, units = "mm", res = 600, compression = "lzw"); print(p); dev.off()
ragg::agg_png(paste0(f, ".png"), width = W * 25.4, height = H * 25.4, units = "mm", res = 300, background = "white"); print(p); dev.off()
cat("Figure S13 written\n")
