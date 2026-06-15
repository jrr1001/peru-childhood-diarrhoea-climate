suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7_D0_suficiencia.R — suficiencia de datos por region (3) y zona (8, Pulgar Vidal via altitud) x anio.
## Decide que estratificacion aguanta para tendencias temporales. READ-ONLY.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data"); SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7_D0_suficiencia.md")
buf<-character(0); say<-function(...){s<-paste(c(...),collapse="");cat(s,"\n");buf[[length(buf)+1]]<<-s}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","")}
num<-function(x) suppressWarnings(as.numeric(as.character(x)))

P <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
pr<- unique(P[,.(prov, region)])
## altitud provincial (HV040 media simple, version corregida)
hog<-readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%2009:2024]
pcol<-intersect(c("UBIGEO_PROV","H_PROV"),names(hog))[1]
alt<-hog[!is.na(get(pcol)) & !is.na(num(HV040)), .(altitude=mean(num(HV040))), by=.(prov=as.character(get(pcol)))]
rm(hog); gc()
pr<-merge(pr, alt, by="prov", all.x=TRUE)
say("# Suficiencia de datos por region (3) y zona Pulgar Vidal (8 via altitud) x anio")
say(sprintf("altitud no-NA: %.0f%% de provincias", 100*mean(!is.na(pr$altitude))))

## clasificacion 8 zonas (altitud + 3-region para lado andino)
pr[, zona8 := fcase(
  region=="Costa" & altitude<500,                         "1_Costa_Chala",
  altitude>=500 & altitude<2300 & region!="Selva",        "2_Yunga",
  region=="Sierra" & altitude>=2300 & altitude<3500,      "3_Quechua",
  region=="Sierra" & altitude>=3500 & altitude<4000,      "4_Suni",
  region=="Sierra" & altitude>=4000,                      "5_Puna_Janca",
  region=="Selva" & altitude>=400,                        "6_SelvaAlta_RupaRupa",
  region=="Selva" & altitude<400,                         "7_SelvaBaja_Omagua",
  default="8_otro")]
say("Provincias por zona (8) [reparto]:"); sayp(pr[, .N, by=zona8][order(zona8)])

## merge clasificacion al panel
P<-merge(P, pr[,.(prov, altitude, zona8)], by="prov", all.x=TRUE)

## conteos por (estrato x anio)
agg<-function(byv, nm){
  a<-P[, .(n_prov=uniqueN(prov), ninos=sum(N_ninos), casos=sum(n_casos)), by=c(byv,"year")]
  say(sprintf("\n## Suficiencia por %s x anio", nm))
  say(sprintf("  ninos por (%s,anio): min=%d mediana=%d ; casos: min=%d mediana=%d",
      nm, min(a$ninos), as.integer(median(a$ninos)), min(a$casos), as.integer(median(a$casos))))
  ## tabla niños por estrato-anio (compacta: por estrato, min y mediana sobre anios)
  s<-a[, .(ninos_min_anio=min(ninos), ninos_med_anio=as.integer(median(ninos)), casos_min_anio=min(casos), anios_con_datos=uniqueN(year)), by=byv]
  sayp(s[order(get(byv))])
  invisible(a)
}
agg("region","REGION (3)")
agg("zona8","ZONA (8 Pulgar Vidal)")

say("\n## Veredicto de suficiencia (regla practica salud publica: prevalencia anual estable requiere ~>=200-300 ninos/celda)")
a3<-P[, .(ninos=sum(N_ninos)), by=.(region,year)]; a8<-P[, .(ninos=sum(N_ninos)), by=.(zona8,year)]
say(sprintf("  3-region: celdas (region-anio) con <200 ninos = %d de %d", a3[ninos<200,.N], nrow(a3)))
say(sprintf("  8-zona:   celdas (zona-anio) con <200 ninos   = %d de %d ; con <50 = %d", a8[ninos<200,.N], nrow(a8), a8[ninos<50,.N]))
say("  -> 3-region robusto anual ; 8-zona viable solo si pocas celdas son ralas (ver arriba); zonas ralas se colapsan o se modelan con borrowing (no como medias crudas anuales).")
writeLines(buf, paste0(REP,".tmp"),useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(paste0(REP,".tmp"),REP)
say(""); say("==== FIN suficiencia ====")
cat("\n[REPORTE]", REP, "\n")
