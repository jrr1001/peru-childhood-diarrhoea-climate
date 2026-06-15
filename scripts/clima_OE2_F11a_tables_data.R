suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F11a_tables_data.R — datos para Tabla 1 (poblacion por region) + prevalencia por region(3)/zona(6) x anio.
## Reusa fig6_zones.csv (clasificacion zona6 + altitud por provincia, ya derivada de HV040) -> NO re-lee pooled_e4.
## Salidas CSV en figures/. NO muta datos. Escritura atomica.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow) })
CLIMA<-here::here()
DATA<-file.path(CLIMA,"data"); FIG<-file.path(CLIMA,"figures")
wcsv<-function(dt,f){ p<-file.path(FIG,f); tmp<-paste0(p,".tmp"); fwrite(dt,tmp); if(file.exists(p))file.copy(p,paste0(p,".bak"),T); file.rename(tmp,p); cat("[saved]",f,"\n") }

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
z  <- fread(file.path(FIG,"fig6_zones.csv"))   # prov, region, altitude, zona6, prev(prov), N
z[, prov := sprintf("%04d", as.integer(prov))]                 # restaurar cero inicial (fread lo dropea)
D0[, prov := sprintf("%04d", as.integer(prov))]                # asegurar mismo formato 4-digit
D0 <- merge(D0, z[,.(prov, zona6, altitude)], by="prov", all.x=TRUE)
has <- function(v) v %in% names(D0)
cat("cols presentes: san=", has("san_mej_prop_prelim")," educ_sup=",has("educ_sup")," rural=",has("rural_prop"),"\n")

## ---------- TABLA 1: caracteristicas por region + overall (ponderado por N_ninos) ----------
wm <- function(x,w) 100*weighted.mean(x, w, na.rm=TRUE)
mk <- function(d, lab) data.table(group=lab, n_prov=uniqueN(d$prov), children=sum(d$N_ninos), cases=sum(d$n_casos),
   prevalence=round(100*sum(d$n_casos)/sum(d$N_ninos),2),
   improved_water=round(wm(d$agua_mej_prop_prelim,d$N_ninos),1),
   improved_sanitation=if(has("san_mej_prop_prelim")) round(wm(d$san_mej_prop_prelim,d$N_ninos),1) else NA_real_,
   wealth_quintile=round(weighted.mean(d$nse_quint,d$N_ninos,na.rm=TRUE),2),
   maternal_higher_educ=round(wm(d$educ_sup,d$N_ninos),1),
   rural=round(wm(d$rural_prop,d$N_ninos),1),
   health_insurance=round(wm(d$v481_aseg,d$N_ninos),1),
   dpt3_polio3=round(wm(d$dpt3_prop,d$N_ninos),1),
   altitude_m=round(weighted.mean(d$altitude,d$N_ninos,na.rm=TRUE),0))
tab1 <- rbindlist(c(lapply(split(D0, factor(D0$region,levels=c("Costa","Sierra","Selva"))),
                           function(d) mk(d, unique(d$region))), list(mk(D0,"Overall"))))
wcsv(tab1, "table1_population.csv")

## ---------- Prevalencia por 3 REGIONES x anio ----------
pr3 <- D0[, .(prev=round(100*sum(n_casos)/sum(N_ninos),2), children=sum(N_ninos)), by=.(region, year)][order(region,year)]
wcsv(pr3, "prev_by_region_year.csv")

## ---------- Prevalencia por 6 ZONAS x anio (+ etiquetas en ingles) ----------
zlab <- c("1_Coast"="Coast","2_Yunga"="Yunga","3_Quechua"="Quechua","4_Suni_Puna"="Suni-Puna",
          "5_High_jungle"="High jungle","6_Low_jungle"="Low jungle")
D0[, zone_en := zlab[zona6]]
pr6 <- D0[!is.na(zone_en), .(prev=round(100*sum(n_casos)/sum(N_ninos),2), children=sum(N_ninos)), by=.(zone_en, year)][order(zone_en,year)]
wcsv(pr6, "prev_by_zone_year.csv")
## resumen por zona (para anotacion)
zsum <- D0[!is.na(zone_en), .(n_prov=uniqueN(prov), children=sum(N_ninos), prev_overall=round(100*sum(n_casos)/sum(N_ninos),2),
   alt_median=round(median(altitude,na.rm=TRUE),0)), by=zone_en][order(-prev_overall)]
wcsv(zsum, "zone_summary.csv")
cat("\nTabla 1:\n"); print(tab1)
cat("\nResumen por zona:\n"); print(zsum)
cat("\n==== END F11a ====\n")
