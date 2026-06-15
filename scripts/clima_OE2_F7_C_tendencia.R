suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7_C_tendencia.R — Analisis C: tendencia de extremos de lluvia 2009-2024 (descriptivo).
## Tendencia regional/provincial de rx1day, r20mm, dias>p95 (Mann-Kendall via tau de Kendall) + contexto ENSO.
## Pregunta honesta: ¿hay tendencia SECULAR o es variabilidad ENSO (eventos 2017/2023)? READ-ONLY.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow) })
BASE <- here::here("_external_raw")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data"); SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7_C_tendencia.md")
buf<-character(0); say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","")}
mk<-function(x,y){ ct<-suppressWarnings(cor.test(x,y,method="kendall")); c(tau=unname(ct$estimate), p=ct$p.value, slope=unname(coef(lm(y~x))[2])) }

idx <- as.data.table(read_parquet(file.path(DATA,"chirps_indices_prov_mes_2007_2024.parquet")))
reg <- unique(as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))[,.(provcod=prov,region)])
enso<- as.data.table(read_parquet(file.path(DATA,"enso_mensual_1950_2024.parquet")))
say("# Analisis C — Tendencia de extremos de lluvia 2009-2024 (descriptivo)")

## anual por provincia
ann <- idx[yr>=2009, .(rx1day=max(rx1day), r20mm=sum(r20mm), ndp95=sum(nd_p95w), prcptot=sum(prcptot)), by=.(provcod, yr)]
ann <- merge(ann, reg, by="provcod")
## ENSO anual (max ICEN del anio = intensidad del evento)
ens_a <- enso[year>=2009, .(icen_max=max(icen,na.rm=TRUE), icen_mean=mean(icen,na.rm=TRUE)), by=year]

## --- regional ---
say("## Tendencia REGIONAL (media provincial anual; Mann-Kendall)")
ra <- ann[, .(rx1day=mean(rx1day), r20mm=mean(r20mm), ndp95=mean(ndp95)), by=.(region, yr)]
out<-list()
for(rg in unique(ra$region)) for(v in c("rx1day","r20mm","ndp95")){
  s<-ra[region==rg][order(yr)]; m<-mk(s$yr, s[[v]])
  out[[length(out)+1]]<-data.table(region=rg, indice=v, tau=round(m["tau"],2), p=round(m["p"],3), slope_x_anio=round(m["slope"],3),
    sig=ifelse(m["p"]<0.05, ifelse(m["slope"]>0,"sube","baja"),"no"))
}
sayp(rbindlist(out))

## --- provincial: % con tendencia significativa ---
say("## Provincial: % de provincias con tendencia significativa (p<0.05) en r20mm")
ps<-ann[, { m<-mk(yr, r20mm); .(tau=m["tau"], p=m["p"], slope=m["slope"]) }, by=provcod]
ps<-merge(ps, reg, by="provcod")
say(sprintf("  sube sig: %d ; baja sig: %d ; sin tendencia: %d (de %d prov)",
    ps[p<0.05 & slope>0,.N], ps[p<0.05 & slope<0,.N], ps[p>=0.05,.N], nrow(ps)))
say("  por region (% que sube sig):")
sayp(ps[, .(pct_sube=round(100*mean(p<0.05 & slope>0),0), n=.N), by=region][order(-pct_sube)])

## --- ENSO vs extremos: ¿la variabilidad la explica ENSO? ---
say("## ¿Tendencia secular o variabilidad ENSO? (correlacion extremos costeros ~ ICEN anual)")
cn <- ann[region=="Costa", .(r20mm=mean(r20mm), rx1day=mean(rx1day)), by=yr]
cn <- merge(cn, ens_a, by.x="yr", by.y="year")
say(sprintf("Costa: cor(r20mm, ICEN_max anual)=%.2f ; cor(rx1day, ICEN_max)=%.2f", cor(cn$r20mm,cn$icen_max), cor(cn$rx1day,cn$icen_max)))
say("Anios costeros mas extremos (r20mm medio) vs su ICEN_max:")
sayp(cn[order(-r20mm)][1:6, .(yr, r20mm=round(r20mm,1), rx1day=round(rx1day,0), icen_max=round(icen_max,2))])
## tendencia costa EXCLUYENDO años El Nino fuerte (icen_max>1) -> ¿queda tendencia?
neutral_yrs <- ens_a[icen_max<=1, year]
cs<-ann[region=="Costa" & yr %in% neutral_yrs, .(r20mm=mean(r20mm)), by=yr][order(yr)]
if(nrow(cs)>=5){ mn<-mk(cs$yr, cs$r20mm)
  say(sprintf("Costa SIN años El Nino fuerte (icen_max>1): tau=%.2f p=%.3f slope=%.3f -> %s",
      mn["tau"], mn["p"], mn["slope"], ifelse(mn["p"]<0.05,"tendencia secular","SIN tendencia secular (la señal era ENSO)"))) }

say(""); say("## Lectura honesta")
say("Si los extremos costeros correlacionan fuerte con ICEN y la tendencia desaparece al quitar años El Nino -> NO hay tendencia secular robusta; los extremos los gobiernan eventos ENSO discretos (apoya el enfoque de analogos observados + proyeccion condicional, no una tendencia lineal).")
writeLines(buf, paste0(REP,".tmp"),useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(paste0(REP,".tmp"),REP)
say(""); say("==== FIN Analisis C ====")
cat("\n[REPORTE]", REP, "\n")
