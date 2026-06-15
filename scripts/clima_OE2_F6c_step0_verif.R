suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c_step0_verif.R — F6c STEP 0 (READ-ONLY): verificacion empirica previa a EM/carga/ENSO.
## Verifica: (#3a) regla de region aplicada vs SAP-primaria + flips ; (#3b) altitud ausente ;
##           (#4) distribucion ICEN ENFEN + eventos El Nino costero ; (audit) diagnosticos F6a/F6b + MMT del DLNM.
## NO muta datos. Lee pooled_e4 read-only (readRDS). Unica escritura = reporte .md (atomico).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
EXT  <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_analytic/external_data")
REP  <- file.path(SCR,"F6c_step0_verificacion.md")
YMIN<-2009L; YMAX<-2024L

buf <- character(0)
say  <- function(...){ s<-paste0(...); cat(s,"\n"); buf[[length(buf)+1]] <<- s }
sayp <- function(x){ tx<-capture.output(print(x)); cat(tx,sep="\n"); cat("\n"); buf<<-c(buf,"```",tx,"```","") }
norm6<- function(x) ifelse(is.na(x),NA_character_, ifelse(nchar(x)==5L,paste0("0",x),x))

say("# F6c Step 0 — verificacion empirica (read-only)")
say("Insumo: panel_analitico_mes_2009_2024.parquet + geometria mapsPERU + pooled_e4 (read-only) + f6a/f6b rds.")
say("")

## ===================== 1) ESQUEMA + INVARIANTES DEL PANEL =====================
say("## 1. Esquema e invariantes del panel analitico")
P <- as.data.table(read_parquet(file.path(DATA,"panel_analitico_mes_2009_2024.parquet")))
say(sprintf("dim: %d filas x %d columnas ; provincias=%d ; anios %d-%d",
            nrow(P), ncol(P), uniqueN(P$prov), min(P$year), max(P$year)))
say(sprintf("INVARIANTES: denom=%d (esperado 265,896) ; casos=%d (32,363) ; prev=%.2f%% (12.17)",
            sum(P$N_ninos), sum(P$n_casos), 100*sum(P$n_casos)/sum(P$N_ninos)))
schema <- data.table(col=names(P),
                     clase=sapply(P, function(x) class(x)[1]),
                     na_pct=round(100*sapply(P, function(x) mean(is.na(x))),1))
say(""); say("Columnas (clase, %NA):"); sayp(schema)

## ===================== #3a REGLA DE REGION =====================
say("## 2. (#3a) Regla de region natural aplicada vs SAP-primaria")
e<-new.env(); load(file.path(EXT,"mapsPERU_map_DIST.rda"),envir=e)
g0<-as.data.table(sf::st_drop_geometry(sf::st_as_sf(e[["map_DIST"]])))
g0[, dist6 := norm6(as.character(COD_DISTRITO))]
g0[, provcod := substr(dist6,1,4)]
say(sprintf("geometria: %d distritos ; %d provincias ; categorias REGION_NATURAL:", nrow(g0), uniqueN(g0$provcod)))
sayp(g0[, .N, by=REGION_NATURAL][order(-N)])
rn <- g0[, .(n_reg=uniqueN(REGION_NATURAL)), by=provcod]
multi <- rn[n_reg>1, provcod]
say(sprintf("provincias multi-region (>1 REGION_NATURAL entre distritos): %d de %d", length(multi), nrow(rn)))

## Regla A (la APLICADA en el build): dominante por CONTEO DE DISTRITOS
ruleA <- g0[, .N, by=.(provcod,REGION_NATURAL)][order(provcod,-N)][, .SD[1], by=provcod][, .(provcod, regA=REGION_NATURAL)]
## concordancia con la columna 'region' del panel
preg <- unique(P[, .(provcod=prov, region_panel=region)])
chkA <- merge(preg, ruleA, by="provcod", all.x=TRUE)
say(sprintf("Concordancia region_panel == regla-conteo-distritos: %d/%d (%.1f%%) -> %s",
            sum(chkA$region_panel==chkA$regA), nrow(chkA), 100*mean(chkA$region_panel==chkA$regA),
            ifelse(all(chkA$region_panel==chkA$regA),"CONFIRMA regla aplicada = conteo de distritos (= SAP SENSIBILIDAD)","REVISAR")))
say("Distribucion region_panel (provincias por region):")
sayp(preg[, .N, by=region_panel][order(-N)])

## Regla B (SAP PRIMARIA): dominante por SHARE de poblacion <5 (proxy: ninos <5 del panel por distrito)
say(""); say("### Regla B (SAP-primaria) = dominante por share de <5 por distrito — calculo desde nm5 (read-only)")
ruleB <- NULL
tryCatch({
  hog <- readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%YMIN:YMAX]
  hog_geo <- hog[, .(HHID, survey_year, H_UB=if("UBIGEO"%in%names(.SD))UBIGEO else NA_character_)]; rm(hog); gc()
  nm5 <- readRDS(file.path(POOL,"nino_menor5_pool_2004_2024.rds")); setDT(nm5); nm5<-nm5[survey_year%in%YMIN:YMAX]
  nm5[, ent_year:=floor((V008-1L)/12L)+1900L]; nm5<-nm5[ent_year%in%YMIN:YMAX]
  nm5[, dist6:=NA_character_]
  if("UBIGEO"%in%names(nm5)) nm5[survey_year>=2018L & !is.na(UBIGEO) & nchar(UBIGEO)%in%c(5L,6L), dist6:=norm6(UBIGEO)]
  nm5[, rid:=.I]; mg<-merge(nm5[is.na(dist6),.(rid,survey_year,hh=HHID_efectivo)], hog_geo,
                            by.x=c("hh","survey_year"), by.y=c("HHID","survey_year"), all.x=TRUE, sort=FALSE)
  setkey(mg,rid); nm5[is.na(dist6), dist6:=norm6(mg[.(nm5[is.na(dist6),rid])]$H_UB)]
  nm5[, w:=V005/1e6]
  res_dist <- 100*mean(!is.na(nm5$dist6))
  d <- nm5[!is.na(dist6) & !is.na(H11)]
  d <- merge(d, unique(g0[,.(dist6,REGION_NATURAL)]), by="dist6", all.x=TRUE)
  res_reg <- 100*mean(!is.na(d$REGION_NATURAL))
  say(sprintf("cobertura: distrito resuelto %.1f%% de ninos ; REGION_NATURAL emparejada %.1f%%", res_dist, res_reg))
  share <- d[!is.na(REGION_NATURAL), .(wsum=sum(w), n=.N), by=.(provcod=substr(dist6,1,4), region=REGION_NATURAL)]
  ruleB <- share[order(provcod,-wsum)][, .SD[1], by=provcod][, .(provcod, regB=region)]
  rm(nm5, d, mg, hog_geo); gc()
}, error=function(ex) say(sprintf("[AVISO] regla B no calculable: %s", conditionMessage(ex))))

if(!is.null(ruleB)){
  cmp <- merge(merge(ruleA, ruleB, by="provcod", all=TRUE), preg, by="provcod", all=TRUE)
  cmp[, flip := regA != regB]
  nflip <- sum(cmp$flip, na.rm=TRUE)
  nflip_multi <- sum(cmp$flip & cmp$provcod %in% multi, na.rm=TRUE)
  say(sprintf("FLIPS regla-conteo (A, aplicada) vs regla-share-<5 (B, SAP-primaria): %d provincias (%d de ellas multi-region)",
              nflip, nflip_multi))
  if(nflip>0){ say("Provincias que cambian de region segun la regla:")
    sayp(cmp[flip==TRUE, .(provcod, region_panel, regla_distcount=regA, regla_share5=regB)][order(provcod)]) }
} else say("[PENDIENTE] regla B no disponible — decidir region sobre evidencia parcial.")

## ===================== #3b ALTITUD =====================
say("## 3. (#3b) Altitud — disponibilidad")
alt_cols_panel <- grep("alt|elev|msnm", names(P), ignore.case=TRUE, value=TRUE)
say(sprintf("columnas de altitud en panel: %s", ifelse(length(alt_cols_panel),paste(alt_cols_panel,collapse=", "),"NINGUNA")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds"))
sf_cols <- names(sf::st_drop_geometry(prov_sf))
alt_cols_sf <- grep("alt|elev|msnm", sf_cols, ignore.case=TRUE, value=TRUE)
say(sprintf("columnas en prov_196.rds: %s", paste(sf_cols, collapse=", ")))
say(sprintf("columnas de altitud en geometria: %s", ifelse(length(alt_cols_sf),paste(alt_cols_sf,collapse=", "),"NINGUNA")))
say("-> si NINGUNA: altitud ausente; proxy disponible = region natural (Costa/Sierra/Selva). Derivacion futura = DEM zonal / HV040 cluster.")

## ===================== #4 ICEN ENFEN =====================
say("## 4. (#4) Distribucion ICEN (ENFEN) + eventos El Nino costero")
icen_m <- unique(P[, .(year, month, icen, oni, mei)])[order(year,month)]
say(sprintf("meses unicos 2009-2024: %d ; ICEN rango [%.2f, %.2f] ; NA=%d",
            nrow(icen_m), min(icen_m$icen,na.rm=TRUE), max(icen_m$icen,na.rm=TRUE), sum(is.na(icen_m$icen))))
enfen_cat <- function(x) cut(x, breaks=c(-Inf,-1.4,-1.2,-1.0,0.4,1.0,1.7,3.0,Inf),
  labels=c("Frio Fuerte","Frio Moderado","Frio Debil","Neutro","Calido Debil","Calido Moderado","Calido Fuerte","Calido Extraordinario"),
  right=FALSE)
icen_m[, cat_enfen := enfen_cat(icen)]
say("meses por categoria ENFEN (convencion [lo,hi); fronteras medida-cero):")
sayp(icen_m[, .N, by=cat_enfen][order(cat_enfen)])
say("agrupacion practica (3 niveles) para modificador:")
icen_m[, cat3 := fifelse(icen>=0.4,"Calido (El Nino costero)", fifelse(icen<=-1.0,"Frio (La Nina costera)","Neutro"))]
sayp(icen_m[, .N, by=cat3][order(-N)])
## eventos = corridas >=3 meses consecutivos en calido (>=0.4) / frio (<=-1.0)
run_events <- function(flag, lab){
  r<-rle(flag); ends<-cumsum(r$lengths); starts<-ends-r$lengths+1
  idx<-which(r$values & r$lengths>=3)
  if(!length(idx)){ say(sprintf("  %s: 0 eventos (>=3 meses)",lab)); return(invisible()) }
  for(i in idx){ s<-starts[i]; en<-ends[i]
    say(sprintf("  %s: %d-%02d a %d-%02d (%d meses, ICEN pico %.2f)", lab,
                icen_m$year[s], icen_m$month[s], icen_m$year[en], icen_m$month[en],
                r$lengths[i], max(icen_m$icen[s:en]))) }
}
say("Eventos (>=3 meses consecutivos):")
run_events(icen_m$icen>=0.4, "El Nino costero")
run_events(icen_m$icen<=-1.0,"La Nina costera")
say("-> decision categorico vs continuo segun nº de meses/eventos por categoria (arriba).")

## ===================== AUDIT F6a / F6b =====================
say("## 5. Auditoria diagnostica F6a (baseline) y F6b (DLNM)")
suppressPackageStartupMessages({ library(INLA); library(dlnm) })

say("### F6a baseline (f6a_inla_baseline.rds)")
tryCatch({
  m6a <- readRDS(file.path(DATA,"f6a_inla_baseline.rds"))
  say(sprintf("DIC=%.1f ; WAIC=%.1f ; mean.CPO=%.4f ; fallos.cpo=%d",
              m6a$dic$dic, m6a$waic$waic, mean(m6a$cpo$cpo,na.rm=TRUE), sum(m6a$cpo$failure>0,na.rm=TRUE)))
  hp<-as.data.table(m6a$summary.hyperpar, keep.rownames="par")
  phi<-hp[grepl("Phi",par)]
  if(nrow(phi)) say(sprintf("Phi espacial (BYM2): mean=%.3f [%.3f, %.3f]", phi$mean[1], phi$`0.025quant`[1], phi$`0.975quant`[1]))
  say("Efectos fijos (log-odds; z=por 1 SD):")
  sayp(as.data.table(m6a$summary.fixed, keep.rownames="var")[, .(var, mean=round(mean,3), q025=round(`0.025quant`,3), q975=round(`0.975quant`,3))])
}, error=function(ex) say(sprintf("[AVISO] F6a no auditable: %s", conditionMessage(ex))))

say(""); say("### F6b DLNM (f6b_dlnm.rds)")
tryCatch({
  f6b <- readRDS(file.path(DATA,"f6b_dlnm.rds"))
  m<-f6b$model
  say(sprintf("DIC=%.1f ; WAIC=%.1f ; CPO computado=%s",
              m$dic$dic, m$waic$waic, ifelse(is.null(m$cpo),"NO (no se pidio cpo=TRUE en F6b)","si")))
  hp<-as.data.table(m$summary.hyperpar, keep.rownames="par"); phi<-hp[grepl("Phi",par)]
  if(nrow(phi)) say(sprintf("Phi espacial (BYM2): mean=%.3f [%.3f, %.3f]", phi$mean[1], phi$`0.025quant`[1], phi$`0.975quant`[1]))
  say("Confusores (z, log-odds):")
  fe<-as.data.table(m$summary.fixed, keep.rownames="var")
  sayp(fe[grepl("^z_",var), .(var, mean=round(mean,3), q025=round(`0.025quant`,3), q975=round(`0.975quant`,3))])
  ## crosspred: MMT / minimo riesgo + significancia
  cp_audit <- function(cp, at, lab){
    if(is.null(cp)){ say(sprintf("%s: crosspred NULL", lab)); return(invisible()) }
    rr<-cp$allRRfit; lo<-cp$allRRlow; hi<-cp$allRRhigh
    imin<-which.min(rr); imax<-which.max(rr)
    sig<-which(lo>1 | hi<1)
    say(sprintf("%s: ref(cen)=anom 0 ; MMT/min-riesgo en anom=%.2f (RR=%.3f) ; max RR=%.3f en anom=%.2f",
                lab, at[imin], rr[imin], rr[imax], at[imax]))
    say(sprintf("   RR en extremos: anom=%.2f RR=%.3f [%.3f,%.3f] ; anom=%.2f RR=%.3f [%.3f,%.3f]",
                at[1], rr[1], lo[1], hi[1], at[length(at)], rr[length(at)], lo[length(at)], hi[length(at)]))
    say(sprintf("   nº de puntos con IC que excluye 1 (señal): %d de %d", length(sig), length(at)))
  }
  cp_audit(f6b$cp_t, f6b$at_t, "TEMP (anom degC)")
  cp_audit(f6b$cp_p, f6b$at_p, "PRECIP (anom mm/mes)")
  say("-> NOTA: F6b no guardo CPO/PIT. Para diagnostico completo (PIT/CPO) habria que re-ajustar con cpo=TRUE (paso de F6c, NO en este Step0).")
}, error=function(ex) say(sprintf("[AVISO] F6b no auditable: %s", conditionMessage(ex))))

## ===================== ESCRITURA ATOMICA DEL REPORTE =====================
say(""); say("==== FIN F6c Step 0 ====")
tmp <- paste0(REP,".tmp"); writeLines(buf, tmp, useBytes=TRUE)
if(file.exists(REP)) file.copy(REP, paste0(REP,".bak"), overwrite=TRUE)
file.rename(tmp, REP)
cat(sprintf("\n[REPORTE escrito] %s\n", REP))
