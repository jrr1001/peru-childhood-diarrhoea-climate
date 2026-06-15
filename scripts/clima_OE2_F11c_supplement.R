suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F11c_supplement.R — genera tablas del suplemento (Tabla 1, S1, S2) en Markdown desde los CSV
## verificados, para evitar transcripcion manual. Escribe SAGGI_clima_supplement_tables.md. NO muta datos.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table) })
CLIMA<-here::here()
FIG<-file.path(CLIMA,"figures"); MAN<-file.path(CLIMA,"manuscript")
OUT<-file.path(MAN,"SAGGI_clima_supplement_tables.md")
dt2md<-function(dt){ dt<-as.data.table(lapply(dt, as.character))
  hdr<-paste0("| ",paste(names(dt),collapse=" | ")," |")
  sep<-paste0("| ",paste(rep("---",ncol(dt)),collapse=" | ")," |")
  rows<-vapply(seq_len(nrow(dt)), function(i) paste0("| ",paste(unlist(dt[i]),collapse=" | ")," |"), character(1))
  c(hdr,sep,rows) }
L<-c("# Appendix — Supplementary tables",
     "*Climate variability, structural determinants, and childhood diarrhoea in Peru, 2009–2024.*","")

## ---- Table 1 ----
t1<-fread(file.path(FIG,"table1_population.csv"))
setnames(t1, c("group","n_prov","children","cases","prevalence","improved_water","improved_sanitation",
  "wealth_quintile","maternal_higher_educ","rural","health_insurance","dpt3_polio3","altitude_m"),
  c("Group","Provinces","Children","Cases","Prevalence (%)","Improved water (%)","Improved sanitation (%)",
    "Wealth quintile (mean)","Maternal higher educ. (%)","Rural (%)","Health insurance (%)","DPT3/Polio3 (%)","Altitude (m)"))
L<-c(L,"## Table 1. Study population characteristics, by natural region (under-five children, 2009–2024)",
     dt2md(t1),"", "*Ecological province-year covariates, population-weighted. Wealth = mean DHS V190 quintile.*","")

## ---- S1: prevalence by region and zone x year (wide) ----
pr3<-fread(file.path(FIG,"prev_by_region_year.csv"))
w3<-dcast(pr3, year~region, value.var="prev")
L<-c(L,"## Table S1a. Diarrhoea prevalence (%) by natural region and year", dt2md(w3),"")
pr6<-fread(file.path(FIG,"prev_by_zone_year.csv"))
w6<-dcast(pr6, year~zone_en, value.var="prev")
setcolorder(w6, c("year","Coast","Yunga","Quechua","Suni-Puna","High jungle","Low jungle"))
L<-c(L,"## Table S1b. Diarrhoea prevalence (%) by Pulgar Vidal ecological zone and year", dt2md(w6),"")

## ---- S2: effect modification full ----
em<-fread(file.path(FIG,"fig3_em_forest.csv"))
em2<-em[,.(Modifier=modifier,
  `Unadjusted β`=round(beta_unadj,3), `Unadj. 95% CrI`=sprintf("%.3f to %.3f",lo_unadj,hi_unadj), `Unadj. P`=round(P2_unadj,3),
  `Region-adjusted β`=round(beta_adj,3), `Adj. 95% CrI`=sprintf("%.3f to %.3f",lo_adj,hi_adj), `Adj. P`=round(P2_adj,3))]
L<-c(L,"## Table S2. Effect modification of the wet-tail effect (interaction coefficients, log-odds), unadjusted and region-adjusted",
     dt2md(em2),"", "*Negative = the factor blunts the wet-tail effect. P values false-discovery-rate-corrected across secondary modifiers. Wealth = harmonised V190 quintile.*","")

writeLines(L, paste0(OUT,".tmp"), useBytes=TRUE); if(file.exists(OUT))file.copy(OUT,paste0(OUT,".bak"),T); file.rename(paste0(OUT,".tmp"),OUT)
cat("[written]", OUT, "(", length(L), "lines )\n")
cat("==== END F11c ====\n")
