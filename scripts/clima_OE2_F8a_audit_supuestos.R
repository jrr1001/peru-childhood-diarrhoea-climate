suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F8a_audit_supuestos.R — FASE 1 (1a): auditoria de SUPUESTOS de los modelos primarios
## TAL COMO PUBLICADOS (zterms con z_nse_score original). Modelos: carga lag0/lag2 (desde .rds),
## EM Bloque A headline (wash_water ajustado por region) y ENSO Bloque C C1 (refiteados con cpo/dic/waic).
## Diagnosticos: convergencia, sobredispersion, PIT/CPO, Moran espacial residual, ACF temporal residual.
## Refit NO mueve estimados (INLA determinista; cpo/dic/waic se anaden) -> se verifica reproduccion vs reportes.
## NO muta datos. NO toca pooled_e4. Escritura atomica del reporte.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
source(file.path(SCR,"clima_OE2_F8_diaglib.R"))
REP  <- file.path(SCR,"F8a_audit_supuestos.md")
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

say("# F8a — Auditoria de supuestos (modelos primarios, TAL COMO PUBLICADOS)")
say("Criterios: dispersion 0.75-1.25=PASS; Moran p>0.05=PASS; PIT-KS D<0.05=PASS; Ljung-Box p>0.05=PASS.")

## ---- datos + geometria ----
D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
listw <- graph2listw(g)
stopifnot(all(c("prov_id","time_id","month_id","n_casos","N_ninos") %in% names(D0)))

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zterms<-c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
CC <- list(dic=TRUE,waic=TRUE,cpo=TRUE,config=TRUE)

rows <- list()

## ============ MODELO 1-2: CARGA (desde .rds) ============
say(""); say("## Carga atribuible (modelos serializados f6c_M2_lag{0,2})")
for(L in c(0,2)){
  obj <- readRDS(file.path(DATA,sprintf("f6c_M2_lag%d_model.rds",L))); m <- obj$model
  ## sanidad de reproduccion: total esperado vs observado
  fv <- m$summary.fitted.values$mean[1:nrow(D0)]; exp_tot <- sum(D0$N_ninos*fv); obs_tot <- sum(D0$n_casos)
  say(sprintf("- lag%d: DIC=%.1f ; esperado_total=%.0f vs observado=%.0f (dif %.2f%%)",
      L, m$dic$dic, exp_tot, obs_tot, 100*(exp_tot-obs_tot)/obs_tot))
  rows[[paste0("carga_lag",L)]] <- inla_assumption_diag(m, D0, sprintf("carga_lag%d",L), listw, say=say)
}

## ============ MODELO 3: EM Bloque A headline (wash_water ajustado por region) ============
say(""); say("## EM Bloque A — headline: interaccion wet80 x agua (z_wash_water) AJUSTADA por region")
pm <- D0[, .(wash_water=mean(agua_mej_prop_prelim)), by=prov]
pm[, z_wash_water := (wash_water-mean(wash_water,na.rm=TRUE))/sd(wash_water,na.rm=TRUE)]
D0 <- merge(D0, pm[,.(prov,z_wash_water)], by="prov", all.x=TRUE)
D0[, plin:=p_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)][, tlin:=t_pctl_L0]
D0[, wsierra:=wet80*(region=="Sierra")][, wselva:=wet80*(region=="Selva")][, wmint:=wet80*z_wash_water]
cat("ajustando EM headline...\n"); t0<-Sys.time()
mEM <- inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin","wsierra","wselva","wmint",zterms,ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=D0, control.compute=CC,
   control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))
say(sprintf("EM ajustado (%.1f min). Reproduccion (target: wmint=-0.385, wet80=1.513, wsierra=-1.516, wselva=-1.453):", as.numeric(difftime(Sys.time(),t0,units="mins"))))
sayp(as.data.table(mEM$summary.fixed,keep.rownames="term")[term%in%c("wmint","wet80","wsierra","wselva"),
   .(term,mean=round(mean,3),q025=round(`0.025quant`,3),q975=round(`0.975quant`,3))])
rows[["EM_headline"]] <- inla_assumption_diag(mEM, D0, "EM_headline_wash", listw, say=say)

## ============ MODELO 4: ENSO Bloque C — C1 (precip y temp x ICEN continuo) ============
say(""); say("## ENSO Bloque C — C1: wet80/warm80 x z_icen (mutuamente ajustados)")
D0[, warm80:=pmax(t_pctl_L0-0.80,0)][, w_icen:=wet80*z_icen][, wm_icen:=warm80*z_icen]
cat("ajustando ENSO C1...\n"); t0<-Sys.time()
mEN <- inla(as.formula(paste("n_casos ~", paste(c("plin","tlin","wet80","warm80","w_icen","wm_icen",zterms,ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=D0, control.compute=CC,
   control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))
say(sprintf("ENSO C1 ajustado (%.1f min). Reproduccion (target: wet80=0.618, w_icen=0.454, warm80=0.697, wm_icen=-0.410):", as.numeric(difftime(Sys.time(),t0,units="mins"))))
sayp(as.data.table(mEN$summary.fixed,keep.rownames="term")[term%in%c("wet80","w_icen","warm80","wm_icen"),
   .(term,mean=round(mean,3),q025=round(`0.025quant`,3),q975=round(`0.975quant`,3))])
rows[["ENSO_C1"]] <- inla_assumption_diag(mEN, D0, "ENSO_C1", listw, say=say)

## ============ TABLA RESUMEN + VEREDICTO ============
say(""); say("## RESUMEN DE SUPUESTOS (todos los modelos)")
TT <- rbindlist(rows, fill=TRUE)
sayp(TT[, .(modelo, dispersion, v_disp, nrPIT_ksD, rPIT_ksD, dsr_sd, v_pit, moran_I, moran_p, v_moran, acf1, ljungbox_p, DW, v_temporal, v_conv)])
flags <- TT[v_disp=="FLAG"|v_moran=="FLAG"|v_pit=="FLAG"|v_conv=="FLAG", modelo]
watch <- TT[v_disp=="WATCH"|v_moran=="WATCH"|v_pit=="WATCH"|v_temporal=="WATCH", modelo]
say(sprintf("FLAGS (violacion): %s", if(length(flags)) paste(unique(flags),collapse=", ") else "NINGUNO"))
say(sprintf("WATCH (atencion) : %s", if(length(watch)) paste(unique(watch),collapse=", ") else "NINGUNO"))
say(""); say("==== FIN F8a ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
