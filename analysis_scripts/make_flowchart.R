# ============================================================
# make_flowchart.R - Figure : flow chart STROBE (pleine largeur 190 mm, h 125 mm)
# Chiffres du flux : rapports preparation.md et analyses verrouillees.
# Layout calcule en mm pour fonte 8.5 (boites) / 8 (side) : ~3.8 mm par ligne.
# Chaine verticale : B1 (14.4mm) + fleche (8) + B2 (22) + fleche (8) + B3 (18.2)
# + fleche (8) + B4 (14.4) = 93 mm ; marges haut/bas ~9.5 mm chacune.
# Sorties : figures/main/fig_flowchart_strobe.{pdf,tiff,png}
# ============================================================

PROJ <- getwd()  # racine du package (4_data_and_scripts/)
suppressPackageStartupMessages({ library(grid); library(ragg) })

FIG_DIR <- file.path(PROJ, "figures", "main")

draw_flowchart <- function() {
  grid.newpage()
  pushViewport(viewport(x = 0.5, y = 0.5, width = 0.98, height = 0.97))

  box <- function(x, y, w, h, label, size = 8.5, lh = 1.15, align = "center") {
    grid.rect(x = x, y = y, width = w, height = h,
              gp = gpar(fill = "white", col = "black", lwd = 0.9))
    grid.text(label, x = if (align == "left") x - w/2 + 0.012 else x, y = y,
              just = c(align, "center"),
              gp = gpar(fontsize = size, lineheight = lh, fontfamily = "sans"))
  }
  varrow <- function(x, y0, y1) {
    grid.lines(x = unit(x, "npc"), y = unit(c(y0, y1), "npc"),
               arrow = arrow(length = unit(2.4, "mm"), type = "closed"),
               gp = gpar(fill = "black", lwd = 0.9))
  }
  elbow <- function(x0, ytop, xmid, ybot) {
    grid.lines(x = unit(c(x0, xmid), "npc"), y = unit(c(ytop, ytop), "npc"), gp = gpar(lwd = 0.9))
    grid.lines(x = unit(xmid, "npc"), y = unit(c(ytop, ybot), "npc"),
               arrow = arrow(length = unit(2.4, "mm"), type = "closed"),
               gp = gpar(fill = "black", lwd = 0.9))
  }

  # ----- geometrie (npc, hauteur 125 mm) -----
  cx <- 0.28; bw <- 0.50      # chaine principale : 0.03 - 0.53
  sx <- 0.76; sw <- 0.44      # side boxes       : 0.54 - 0.98

  B1y <- 0.8572; B1h <- 0.1309  # 3 lignes
  box(cx, B1y, bw, B1h,
      "Patients admitted to the 40 participating ICUs\nin 7 African countries (November 2023 \u2013 April 2024)\nn = 3045")

  S1y <- 0.70; S1h <- 0.2609  # 7 lignes
  box(sx, S1y, sw, S1h,
      paste0("Excluded from time-dependent analyses (n = 114)\n",
             "\u2013 missing adjustment covariates (n = 97)\n",
             "\u2013 time-dependent exclusion (n = 17):\n",
             "    no recorded onset date (3);\n",
             "    onset after ICU discharge (2);\n",
             "    infection on the day of discharge or death (9);\n",
             "    infection onset after day 28 (3)"),
      size = 8, align = "left")
  elbow(cx + bw/2, B1y, sx, S1y + S1h/2)

  B2y <- 0.619; B2h <- 0.2   # 5 lignes
  box(cx, B2y, bw, B2h,
      paste0("Included in time-dependent analyses\n",
             "(cause-specific Cox models and g-computation)\n",
             "n = 2931; ICU-acquired infection by day 28: n = 553\n",
             "died 911 \u2022 discharged alive 1842 \u2022\n",
             "still hospitalised 178"))
  varrow(cx, B1y - B1h/2, B2y + B2h/2)

  S2y <- 0.415; S2h <- 0.13   # 3 lignes
  box(sx, S2y, sw, S2h,
      paste0("Excluded from resistance analysis (n = 66)\n",
             "infected patients without an interpretable\n",
             "resistance profile"),
      size = 8, align = "left")
  elbow(cx + bw/2, B2y - B2h/2, sx, S2y + S2h/2)

  B3y <- 0.3636; B3h <- 0.1655   # 4 lignes
  box(cx, B3y, bw, B3h,
      paste0("Resistance analysis: first episode\n",
             "with a defined profile (n = 487)\n",
             "S 131 \u2022 MDR 60 \u2022 XDR-PDR 280\n",
             "non-classable 16"))
  varrow(cx, B2y - B2h/2, B3y + B3h/2)

  # ----- branche descriptive (depuis B1 : sortie a gauche, descente externe, coude, fleche
  #       descendante entrant dans B4 par le haut — design "down-over-down") -----
  B4y <- 0.1427; B4h <- 0.1309  # 3 lignes
  y_branch <- B1y - B1h/2
  entry_x <- 0.12
  grid.lines(x = unit(c(cx - bw/2, 0.02), "npc"), y = unit(c(y_branch, y_branch), "npc"),
             gp = gpar(lwd = 0.9))
  grid.lines(x = unit(0.02, "npc"), y = unit(c(y_branch, B4y + B4h/2 + 0.025), "npc"),
             gp = gpar(lwd = 0.9))
  grid.lines(x = unit(c(0.02, entry_x), "npc"),
             y = unit(c(B4y + B4h/2 + 0.025, B4y + B4h/2 + 0.025), "npc"), gp = gpar(lwd = 0.9))
  varrow(entry_x, B4y + B4h/2 + 0.025, B4y + B4h/2)

  box(0.5, B4y, 0.97, B4h,
      paste0("Descriptive incidence analysis: all enrolled patients (n = 3045; 32,570 ICU patient-days)\n",
             "VAP: 521 episodes in 468 patients \u2022 BSI: 308 episodes in 210 patients\n",
             "both VAP and BSI: 88 patients"))
}

# ---------- exports ----------
cairo_pdf(file.path(FIG_DIR, "fig_flowchart_strobe.pdf"),
          width = 190/25.4, height = 110/25.4, family = "sans"); draw_flowchart(); dev.off()
ragg::agg_tiff(file.path(FIG_DIR, "fig_flowchart_strobe.tiff"),
               width = 190, height = 110, units = "mm", res = 600, compression = "lzw"); draw_flowchart(); dev.off()
ragg::agg_png(file.path(FIG_DIR, "fig_flowchart_strobe.png"),
              width = 190, height = 110, units = "mm", res = 300, background = "white"); draw_flowchart(); dev.off()
cat("flow chart STROBE ecrit : figures/main/fig_flowchart_strobe.{pdf,tiff,png}\n")
