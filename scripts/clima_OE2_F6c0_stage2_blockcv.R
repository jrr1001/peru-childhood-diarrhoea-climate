suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c0_stage2_blockcv.R — F6c-0 Stage 2: comparacion de metricas por block-CV temporal (max rigor).
## Specs: null | M1 anomalia | M2 percentil | M3 SPI1/STI1 (DLNM) | M4 SPI3/STI3 (contemporaneo).
## Para cada spec: (a) ajuste full-data (DIC/WAIC/logCPO/PIT + curva expo-respuesta precip);
##                 (b) block-CV por anio (2009-2024 = 16 folds): log-predictive-score fuera de muestra.
## Decision pre-registrada: una metrica reemplaza a M1 solo si mejora logCV fuera de muestra Y habilidad
##   incremental vs null Y curva coherente con senal creible. Si ninguna supera a M1 -> M1 se mantiene.
## Escritura incremental del reporte. NO toca pooled_e4.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(splines); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F6c0_stage2_reporte.md")

buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds"))
g <- inla.read.graph(file.path(SCR,"prov_196.graph"))

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
base_terms <- c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg",
  "f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
  "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
  "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")

## ---- construir matrices de diseno por spec (una vez; no dependen del outcome) ----
build_dlnm <- function(d, vt, vp, tag){
  Qt<-as.matrix(d[, paste0(vt,"_L",0:3), with=FALSE]); Qp<-as.matrix(d[, paste0(vp,"_L",0:3), with=FALSE])
  cbt<-crossbasis(Qt, lag=3, argvar=list(fun="ns",df=3), arglag=list(fun="ns",df=2))
  cbp<-crossbasis(Qp, lag=3, argvar=list(fun="ns",df=3), arglag=list(fun="ns",df=2))
  nct<-ncol(cbt); ncp<-ncol(cbp)
  Dt<-as.data.table(matrix(as.numeric(cbt),ncol=nct)); setnames(Dt,paste0(tag,"_t",1:nct))
  Dp<-as.data.table(matrix(as.numeric(cbp),ncol=ncp)); setnames(Dp,paste0(tag,"_p",1:ncp))
  list(cols=cbind(Dt,Dp), terms=c(paste0(tag,"_t",1:nct),paste0(tag,"_p",1:ncp)),
       cbp=cbp, ncp=ncp, ppref=paste0(tag,"_p"), at=round(seq(quantile(Qp[,1],.01),quantile(Qp[,1],.99),length=41),3))
}
build_contemp <- function(d, vt, vp, tag){
  st<-ns(d[[vt]],df=3); sp<-ns(d[[vp]],df=3)
  Dt<-as.data.table(unclass(st)); setnames(Dt,paste0(tag,"_t",1:ncol(st)))
  Dp<-as.data.table(unclass(sp)); setnames(Dp,paste0(tag,"_p",1:ncol(sp)))
  list(cols=cbind(Dt,Dp), terms=c(names(Dt),names(Dp)),
       sp=sp, sppref=paste0(tag,"_p"), spvar=d[[vp]], at=round(seq(quantile(d[[vp]],.01,na.rm=T),quantile(d[[vp]],.99,na.rm=T),length=41),2))
}

SPECS <- list(
  null = list(type="null", terms=character(0)),
  M1   = build_dlnm(D0,"t_anom","p_anom","M1"),
  M2   = build_dlnm(D0,"t_pctl","p_pctl","M2"),
  M3   = build_dlnm(D0,"STI1","SPI1","M3"),
  M4   = build_contemp(D0,"STI3","SPI3","M4")
)
## data table con TODAS las columnas de diseno
DESIGN <- copy(D0)
for(nm in names(SPECS)) if(!is.null(SPECS[[nm]]$cols)) DESIGN <- cbind(DESIGN, SPECS[[nm]]$cols)

say("# F6c-0 Stage 2 — comparacion de metricas (full-data + block-CV temporal)")
say(sprintf("filas %d ; specs: %s", nrow(DESIGN), paste(names(SPECS),collapse=", ")))
say("Convencion: logCPO/logCV mayores = mejor (menos negativos). habilidad incremental = logCV(spec) - logCV(null).")

fit_inla <- function(terms, data){
  rhs<-paste(c(terms, base_terms), collapse=" + ")
  form<-as.formula(paste("n_casos ~", rhs))
  inla(form, family="binomial", Ntrials=N_ninos, data=data,
       control.compute=list(dic=TRUE,waic=TRUE,cpo=TRUE,config=TRUE),
       control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))
}

## ================= (a) AJUSTES FULL-DATA =================
say(""); say("## (a) Ajustes full-data")
full<-list()
for(nm in names(SPECS)){
  t0<-Sys.time()
  m<-tryCatch(fit_inla(SPECS[[nm]]$terms, DESIGN), error=function(e){say(sprintf("  [%s] ERR: %s",nm,conditionMessage(e)));NULL})
  if(is.null(m)){ full[[nm]]<-NULL; next }
  ls<-mean(log(m$cpo$cpo),na.rm=TRUE)
  ks<-suppressWarnings(ks.test(m$cpo$pit[is.finite(m$cpo$pit)],"punif")$statistic)
  say(sprintf("  [%-4s] DIC=%.1f WAIC=%.1f logCPO=%.5f fallosCPO=%d PIT-KS=%.3f (%.1f min)",
      nm, m$dic$dic, m$waic$waic, ls, sum(m$cpo$failure>0,na.rm=T), ks, as.numeric(difftime(Sys.time(),t0,units="mins"))))
  full[[nm]]<-list(dic=m$dic$dic, waic=m$waic$waic, logcpo=ls, ks=ks)
  ## curva expo-respuesta precip
  sp<-SPECS[[nm]]
  if(nm %in% c("M1","M2","M3")){
    S<-inla.posterior.sample(400,m,selection=setNames(as.list(rep(1,sp$ncp)),paste0(sp$ppref,1:sp$ncp)),verbose=FALSE)
    Mx<-sapply(S,function(s)s$latent[,1]); cf<-rowMeans(Mx); vc<-cov(t(Mx))
    cp<-crosspred(sp$cbp, coef=cf, vcov=vc, model.link="log", at=sp$at, cen=0)
    sig<-sum(cp$allRRlow>1 | cp$allRRhigh<1); imin<-which.min(cp$allRRfit)
    say(sprintf("       precip expo-resp: MMT anom/idx=%.2f RR=%.3f ; extremos RR[%.3f,%.3f] ; ptos sig=%d/41",
        sp$at[imin], cp$allRRfit[imin], cp$allRRfit[1], cp$allRRfit[length(sp$at)], sig))
  } else if(nm=="M4"){
    nb<-ncol(sp$sp); S<-inla.posterior.sample(400,m,selection=setNames(as.list(rep(1,nb)),paste0(sp$sppref,1:nb)),verbose=FALSE)
    Mx<-sapply(S,function(s)s$latent[,1]); cf<-rowMeans(Mx); vc<-cov(t(Mx))
    B<-predict(sp$sp, sp$at); B0<-matrix(predict(sp$sp,0),nrow=1)[rep(1,length(sp$at)),,drop=FALSE]
    Bc<-B-B0; eta<-as.numeric(Bc%*%cf); se<-sqrt(diag(Bc%*%vc%*%t(Bc)))
    rr<-exp(eta); lo<-exp(eta-1.96*se); hi<-exp(eta+1.96*se); sig<-sum(lo>1|hi<1); imin<-which.min(rr)
    say(sprintf("       SPI3 expo-resp: min-riesgo SPI3=%.2f RR=%.3f ; extremos RR[%.3f,%.3f] ; ptos sig=%d/41",
        sp$at[imin], rr[imin], rr[1], rr[length(sp$at)], sig))
  }
}

## ================= (b) BLOCK-CV TEMPORAL POR ANIO =================
say(""); say("## (b) Block-CV temporal por anio (2009-2024)")
years<-2009:2024
## log predictive score por celda held-out: densidad predictiva plug-in en la prob posterior media (robusto, numerico)
## (score relativo entre specs bajo el mismo criterio; las celdas held-out tienen n_casos=NA -> fitted = prediccion)
lps_holdout <- function(m, idx, y, N){
  if(is.null(m$summary.fitted.values)) return(rep(NA_real_, length(idx)))
  phat <- m$summary.fitted.values$mean[idx]
  phat <- pmin(pmax(as.numeric(phat), 1e-8), 1-1e-8)
  dbinom(as.integer(y), size=as.integer(N), prob=phat, log=TRUE)
}
cvtab<-data.table(spec=names(SPECS), logCV=NA_real_, cells=NA_integer_, folds_ok=NA_integer_)
cv_store<-setNames(vector("list",length(SPECS)), names(SPECS))
for(nm in names(SPECS)) cv_store[[nm]]<-numeric(0)
for(y in years){
  ho <- which(DESIGN$year==y); if(!length(ho)) next
  yy<-DESIGN$n_casos[ho]; NN<-DESIGN$N_ninos[ho]
  Dcv<-copy(DESIGN); Dcv[ho, n_casos:=NA_integer_]
  for(nm in names(SPECS)){
    m<-tryCatch(fit_inla(SPECS[[nm]]$terms, Dcv), error=function(e)NULL)
    if(is.null(m)){ say(sprintf("   fold %d [%s] fallo", y, nm)); next }
    lp<-lps_holdout(m, ho, yy, NN)
    cv_store[[nm]]<-c(cv_store[[nm]], lp[is.finite(lp)])
  }
  say(sprintf("   fold %d listo (%d celdas held-out)", y, length(ho)))
}
for(nm in names(SPECS)){
  v<-cv_store[[nm]]; cvtab[spec==nm, `:=`(logCV=mean(v), cells=length(v))]
}
cvtab[, incremental := round(logCV - cvtab[spec=="null",logCV], 5)]
say(""); say("### Resultado block-CV (log-score predictivo fuera de muestra, por celda):")
sayp(cvtab[order(-logCV)])

## ================= DECISION =================
say("## Veredicto (regla pre-registrada)")
m1<-cvtab[spec=="M1",logCV]; nullcv<-cvtab[spec=="null",logCV]
winners<-cvtab[spec!="null" & spec!="M1" & logCV>m1 & logCV>nullcv]
say(sprintf("logCV M1(anomalia)=%.5f ; null=%.5f ; M1 incremental vs null=%.5f", m1, nullcv, m1-nullcv))
if(nrow(winners)==0){
  say("NINGUNA metrica supera a M1 en log-score fuera de muestra -> **se mantiene M1 (anomalia) como primaria**.")
  say("La carga atribuible se calculara sobre M1. Reportar el resultado modesto/nulo con honestidad.")
} else {
  say(sprintf("Candidatas que superan a M1: %s -> revisar coherencia de curva (arriba) antes de declarar primaria.", paste(winners$spec,collapse=", ")))
}
say(""); say("==== FIN F6c-0 Stage 2 ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
