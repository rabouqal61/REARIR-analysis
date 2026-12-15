# run_reproduction.R - reproduction des analyses depuis le dataset de-identifie du package
# Usage : Rscript run_reproduction.R   (executer depuis la racine 4_data_and_scripts/)
# Reproduit : descriptifs, densites/DUR, Cox, g-computation (bootstrap 500 par defaut ;
# 5000 pour le verrouillage), resistance, sensibilites. Hors volet microbiologique
# (especes/resistances par antibiotique : source CRF, tableaux 6-7 deja fournis) et
# hors fusion BSI de l'etape 4 (fichier MDR/XDR original : cf. README_data.txt).
# Ordre numerique 03 -> 08 ; 08 combine les resultats de 06 (gcomp_results.csv),
# donc 06 est execute avant 08.
source("analysis_scripts/00_setup.R")
source("analysis_scripts/03_descriptive.R")
source("analysis_scripts/04_densities.R")
source("analysis_scripts/05_cox.R")
source("analysis_scripts/06_gcomp.R")   # bootstrap 500 par defaut ; 5000 pour le verrouillage
source("analysis_scripts/07_resistance.R")
source("analysis_scripts/08_sensitivity.R")
