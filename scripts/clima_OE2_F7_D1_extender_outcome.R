suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7_D1_extender_outcome.R — extender serie de diarrea a 2005-2024 (para ITS rotavirus).
## Nacional (geografia-libre, robusto) + 3-region (via geo D-extendida). H11==2 ; denom = <5 con H11 medido ; peso V005.
## GATE de auditoria: 2009-2024 debe reproducir invariante (prev ~12.17%). READ-ONLY sobre pooled_e4.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data"); SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7_D1_extender_outcome.md"); OUT<-file.path(DATA,"diarrea_serie_2005_2024.parquet")
buf<-character(0); say<-function(...){s<-paste(c(...),collapse="");cat(s,"\n");buf[[length(buf)+1]]<<-s}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","")}
YMIN<-2005L; YMAX<-2024L
norm6<-function(x) ifelse(is.na(x),NA_character_, ifelse(nchar(x)==5L,paste0("0",x),x))

nm5 <- readRDS(file.path(POOL,"nino_menor5_pool_2004_2024.rds")); setDT(nm5); nm5<-nm5[survey_year%in%YMIN:YMAX]
nm5[, ent_year:=floor((V008-1L)/12L)+1900L][, ent_month:=((V008-1L)%%12L)+1L][, qtr:=(ent_month-1L)%/%3L+1L]
nm5<-nm5[ent_year%in%YMIN:YMAX & !is.na(H11)]
nm5[, w:=V005/1e6]
say("# D1 — Serie de diarrea 2005-2024 (extension para ITS rotavirus)")
say(sprintf("nm5 con H11 medido, ent_year 2005-2024: %d ninos", nrow(nm5)))

## --- NACIONAL anual + trimestral (geografia-libre) ---
nat_a <- nm5[, .(N=.N, casos=sum(H11==2), prev_cruda=round(100*mean(H11==2),2),
                 prev_pond=round(100*weighted.mean(H11==2,w),2)), by=ent_year][order(ent_year)]
nat_q <- nm5[, .(N=.N, casos=sum(H11==2), prev_pond=round(100*weighted.mean(H11==2,w),2)), by=.(ent_year,qtr)][order(ent_year,qtr)]
say(""); say("## Nacional ANUAL (prevalencia % cruda y ponderada)")
sayp(nat_a)

## --- 3-REGION via geo D-extendida (prov desde hogar UBIGEO_PROV) ---
hog<-readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%YMIN:YMAX]
hgeo<-hog[, .(HHID, survey_year, H_PROV=if("UBIGEO_PROV"%in%names(.SD))UBIGEO_PROV else NA_character_)]; rm(hog); gc()
nm5[, prov:=NA_character_]
if("UBIGEO"%in%names(nm5)) nm5[survey_year>=2018L & !is.na(UBIGEO) & nchar(UBIGEO)%in%c(5L,6L), prov:=substr(norm6(UBIGEO),1L,4L)]
nm5[, rid:=.I]; mg<-merge(nm5[is.na(prov),.(rid,survey_year,hh=HHID_efectivo)], hgeo, by.x=c("hh","survey_year"), by.y=c("HHID","survey_year"), all.x=TRUE, sort=FALSE)
setkey(mg,rid); nm5[is.na(prov), prov:=mg[.(nm5[is.na(prov),rid])]$H_PROV]
say(sprintf("\ncobertura prov (para region): %.1f%% de ninos", 100*mean(!is.na(nm5$prov))))
reg<-unique(as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))[,.(prov,region)])
nm5<-merge(nm5, reg, by="prov", all.x=TRUE)
reg_a<-nm5[!is.na(region), .(N=.N, prev_pond=round(100*weighted.mean(H11==2,w),2)), by=.(region,ent_year)][order(region,ent_year)]

## ===== GATE de auditoria =====
say(""); say("## Auditoria — ¿2009-2024 reproduce el invariante (prev ~12.17%)?")
inv<-nm5[ent_year%in%2009:2024, .(N=.N, casos=sum(H11==2), prev=round(100*mean(H11==2),3))]
say(sprintf("  2009-2024 nacional: N=%d casos=%d prev_cruda=%.3f%% (esp ~12.17 ; panel usa 265,896/32,363)", inv$N, inv$casos, inv$prev))
say(sprintf("  2005-2008 nacional: N=%d prev_cruda=%.2f%% (esp MAYOR, pre-desarrollo)",
    nm5[ent_year%in%2005:2008,.N], nm5[ent_year%in%2005:2008, round(100*mean(H11==2),2)]))
gate<- abs(inv$prev-12.17)<1.0 && nm5[ent_year%in%2005:2008, mean(H11==2)] > nm5[ent_year%in%2020:2024, mean(H11==2)]
say(sprintf("  caida monotona aprox: prev 2005-08 (%.2f%%) > 2020-24 (%.2f%%) -> %s",
    nm5[ent_year%in%2005:2008,100*mean(H11==2)], nm5[ent_year%in%2020:2024,100*mean(H11==2)], ifelse(gate,"COHERENTE","REVISAR")))
say(sprintf("\nGATE: %s", ifelse(gate,"PASA","REVISAR")))

if(gate){
  serie<-list(nacional_anual=nat_a, nacional_trim=nat_q, region_anual=reg_a)
  ## guardar el trimestral nacional (para ITS) + region anual
  out<-rbindlist(list(
    nat_q[, .(nivel="nacional", region=NA_character_, year=ent_year, qtr=qtr, N=N, prev_pond=prev_pond)],
    reg_a[, .(nivel="region", region=region, year=ent_year, qtr=NA_integer_, N=N, prev_pond=prev_pond)]), use.names=TRUE)
  tmp<-paste0(OUT,".tmp"); write_parquet(out,tmp); file.rename(tmp,OUT)
  say(sprintf("ESCRITO: %s (%d filas)", basename(OUT), nrow(out)))
} else say("GATE no paso — no se escribe.")
writeLines(buf, paste0(REP,".tmp"),useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(paste0(REP,".tmp"),REP)
say(""); say("==== FIN D1 extension ====")
cat("\n[REPORTE]", REP, "\n")
