suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c0_stage1_metrics.R — F6c-0 Stage 1: construir metricas de exposicion + validar SPI + guardar.
## M1 anomalia | M2 percentil | M3 estandarizada 1-mes (SPI-1/STI-1) | M4 sequia 3-mes (SPI-3/STI-3).
## Construye en grilla COMPLETA 2007-2024 (lags bien definidos), valida SPI/STI, mergea a panel, guarda parquet.
## Sin INLA (rapido). NO toca pooled_e4. Escritura atomica de un parquet nuevo.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F6c0_stage1_reporte.md")
OUTPQ<- file.path(DATA,"panel_f6c0_metrics.parquet")

buf<-character(0); say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");cat("\n");buf<<-c(buf,"```",tx,"```","")}

P    <- as.data.table(read_parquet(file.path(DATA,"panel_analitico_mes_2009_2024.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds"))
clim <- as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_analitico_2007_2024.parquet")))
setnames(clim,"provcod","prov"); setorder(clim, prov, year, month)

say("# F6c-0 Stage 1 — metricas de exposicion + validacion SPI/STI")
say(sprintf("grilla completa: %d filas (196 prov x %d meses 2007-2024)", nrow(clim), uniqueN(clim[,.(year,month)])))

## ---- SPI helper: estandarizacion gamma con ajuste de ceros (Thom) ----
spi_fun <- function(x){
  n<-length(x); out<-rep(NA_real_,n); ok<-is.finite(x); xv<-x[ok]
  if(length(xv)<5) return(out)
  p0<-mean(xv==0); pos<-xv[xv>0]
  if(length(pos)<3) return(out)
  m<-mean(pos); v<-stats::var(pos); if(!is.finite(v)||v<=0) return(out)
  sh<-m^2/v; rt<-m/v
  G<-pgamma(xv, shape=sh, rate=rt); H<-p0+(1-p0)*G; H[xv==0]<-p0/2
  H<-pmin(pmax(H,1e-6),1-1e-6); out[ok]<-qnorm(H); out
}

## ---- M1 anomalia ----
clim[, t_anom := t2m_C_bc - mean(t2m_C_bc), by=.(prov,month)]
clim[, p_anom := precip_mm_bc - mean(precip_mm_bc), by=.(prov,month)]
## ---- M2 percentil intra-prov ----
clim[, t_pctl := frank(t2m_C_bc, ties.method="average")/.N, by=prov]
clim[, p_pctl := frank(precip_mm_bc, ties.method="average")/.N, by=prov]
## ---- M3 estandarizada 1-mes ----
clim[, STI1 := as.numeric(scale(t2m_C_bc)), by=.(prov,month)]
clim[, SPI1 := spi_fun(precip_mm_bc), by=.(prov,month)]
## ---- M4 acumulada 3-mes (sequia sostenida) ----
clim[, p3 := frollsum(precip_mm_bc, 3, align="right"), by=prov]
clim[, t3 := frollmean(t2m_C_bc, 3, align="right"), by=prov]
clim[, STI3 := as.numeric(scale(t3)), by=.(prov,month)]
clim[, SPI3 := spi_fun(p3), by=.(prov,month)]

## ---- VALIDACION SPI/STI ----
say(""); say("## Validacion (esperado media~0, sd~1 por provincia; normal aprox)")
v1<-clim[is.finite(SPI1),.(mean=mean(SPI1),sd=sd(SPI1)),by=prov]
v3<-clim[is.finite(SPI3),.(mean=mean(SPI3),sd=sd(SPI3)),by=prov]
say(sprintf("SPI-1: media intra-prov %.3f ; sd %.3f ; prov |media|>0.1: %d/196 ; NA global %.1f%% ; |SPI1|>3.5 %.2f%%",
    mean(v1$mean), mean(v1$sd), v1[abs(mean)>0.1,.N], 100*mean(!is.finite(clim$SPI1)), 100*mean(abs(clim$SPI1)>3.5,na.rm=T)))
say(sprintf("SPI-3: media intra-prov %.3f ; sd %.3f ; prov |media|>0.1: %d/196 ; NA global %.1f%% ; |SPI3|>3.5 %.2f%%",
    mean(v3$mean), mean(v3$sd), v3[abs(mean)>0.1,.N], 100*mean(!is.finite(clim$SPI3)), 100*mean(abs(clim$SPI3)>3.5,na.rm=T)))
## normalidad (KS sobre muestra) y rango
ssp<-clim[is.finite(SPI1),SPI1]; ks<-suppressWarnings(ks.test(ssp,"pnorm")$statistic)
say(sprintf("SPI-1 normalidad KS vs N(0,1): D=%.3f (cerca de 0 = bien) ; rango [%.2f,%.2f]", ks, min(ssp), max(ssp)))
say(sprintf("STI-1 chequeo: media %.3f sd %.3f", mean(clim$STI1,na.rm=T), mean(clim[is.finite(STI1),sd(STI1),by=prov]$V1)))

## ---- lags 0-3 para metricas DLNM ----
dlnm_vars <- c("t_anom","p_anom","t_pctl","p_pctl","STI1","SPI1")
for(v in dlnm_vars) for(L in 0:3) clim[, (paste0(v,"_L",L)) := shift(get(v), L), by=prov]

## ---- merge a panel + ids + z-covariables ----
keepcols <- c("prov","year","month",
  unlist(lapply(dlnm_vars, function(v) paste0(v,"_L",0:3))), "STI3","SPI3")
P2 <- merge(P, clim[, ..keepcols], by=c("prov","year","month"), all.x=TRUE)
P2[, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*12L+month][, month_id:=month]
zc<-c("icen","nse_score","educ_sup","rural_prop","dpt3_prop","agua_mej_prop_prelim","v481_aseg")
for(v in zc) P2[,(paste0("z_",v)):=as.numeric(scale(get(v)))]

## NA en columnas de metrica (INLA exige covariables completas) -> reportar por metrica
na_by <- function(vt,vp){ cols<-c(paste0(vt,"_L",0:3),paste0(vp,"_L",0:3)); 100*mean(!complete.cases(P2[,..cols])) }
say(""); say("## Filas incompletas por metrica (INLA requiere covariable sin NA):")
say(sprintf("  M1 anomalia : %.2f%% ; M2 percentil : %.2f%% ; M3 SPI1/STI1 : %.2f%% ; M4 SPI3/STI3 : %.2f%%",
    na_by("t_anom","p_anom"), na_by("t_pctl","p_pctl"), na_by("STI1","SPI1"),
    100*mean(!complete.cases(P2[,.(STI3,SPI3)]))))

## ---- guardar ----
tmp<-paste0(OUTPQ,".tmp"); write_parquet(P2,tmp); chk<-as.data.table(read_parquet(tmp)); stopifnot(nrow(chk)==nrow(P2))
if(file.exists(OUTPQ)) file.copy(OUTPQ,paste0(OUTPQ,".bak"),overwrite=TRUE); file.rename(tmp,OUTPQ)
say(""); say(sprintf("GUARDADO: %s (%d x %d)", basename(OUTPQ), nrow(P2), ncol(P2)))

tmpr<-paste0(REP,".tmp"); writeLines(buf,tmpr,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmpr,REP)
cat(sprintf("\n[REPORTE] %s\n[PARQUET] %s\n", REP, OUTPQ))
cat("==== FIN F6c-0 Stage 1 ====\n")
