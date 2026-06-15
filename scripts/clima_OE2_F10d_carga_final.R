suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F10d_carga_final.R — recomputa la carga atribuible (modelo canonico z_nse_quint) desde UN UNICO
## muestreo posterior por lag, para que nacional + por-region + por-ENSO sean ADITIVAMENTE CONSISTENTES
## (elimina el ruido Monte Carlo entre tablas). Carga f8b_carga_lag{0,2}_nsequint.rds. NO re-ajusta INLA.
## Reporte en ingles (cifras finales para Results). Semilla fija. Escritura atomica.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F10d_carga_final.md"); NSAMP<-1000L
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
TOT <- sum(D0$n_casos); n<-nrow(D0); Nv<-D0$N_ninos
D0[, enso := fifelse(icen>=0.4,"El Nino", fifelse(icen<=-1.0,"La Nina","Neutral"))]
say("# F10d — Carga atribuible FINAL (z_nse_quint), nacional + region + ENSO desde un unico muestreo")
say(sprintf("casos=%d ; celdas=%d ; %d draws ; referencia=mediana p0.50 ; consistencia aditiva garantizada", TOT, n, NSAMP))

cb_design <- function(maxlag){
  cp<-paste0("p_pctl_L",0:maxlag); ct<-paste0("t_pctl_L",0:maxlag)
  Qp<-as.matrix(D0[,..cp]); Qt<-as.matrix(D0[,..ct])
  Qp2<-rbind(Qp, matrix(0.5,1,maxlag+1)); Qt2<-rbind(Qt, matrix(0.5,1,maxlag+1))
  if(maxlag==0){ cb_p<-crossbasis(Qp2[,1],lag=0,argvar=list(fun="ns",df=3)); cb_t<-crossbasis(Qt2[,1],lag=0,argvar=list(fun="ns",df=3)) }
  else { cb_p<-crossbasis(Qp2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2))
         cb_t<-crossbasis(Qt2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2)) }
  CBP<-as.matrix(cb_p); CBT<-as.matrix(cb_t)
  list(CBP_ref=CBP[n+1,], CBT_ref=CBT[n+1,], CBPd=CBP[1:n,,drop=FALSE], CBTd=CBT[1:n,,drop=FALSE], ncp=ncol(CBP), nct=ncol(CBT))
}
af_ci <- function(an_rows){ tot<-colSums(an_rows); c(AF=100*mean(tot)/TOT, lo=100*unname(quantile(tot,.025))/TOT, hi=100*unname(quantile(tot,.975))/TOT, AN=mean(tot)) }

for(L in c(0,2)){
  set.seed(2026L + L)                       # reproducible y MISMOS draws para todas las tablas del lag
  obj<-readRDS(file.path(DATA,sprintf("f8b_carga_lag%d_nsequint.rds",L))); m<-obj$model
  cbd<-cb_design(L); stopifnot(max(abs(cbd$CBP_ref-obj$CBP_ref))<1e-9)
  sel<-c(list(Predictor=1:n), setNames(as.list(rep(1,cbd$ncp)),paste0("cbp",1:cbd$ncp)), setNames(as.list(rep(1,cbd$nct)),paste0("cbt",1:cbd$nct)))
  S<-inla.posterior.sample(NSAMP, m, selection=sel, verbose=FALSE); nmn<-rownames(S[[1]]$latent)
  ip<-grep("^Predictor",nmn); icp<-match(paste0("cbp",1:cbd$ncp,":1"),nmn); ict<-match(paste0("cbt",1:cbd$nct,":1"),nmn)
  LP<-sapply(S,function(s)s$latent[ip,1]); CP<-sapply(S,function(s)s$latent[icp,1]); CT<-sapply(S,function(s)s$latent[ict,1])
  if(is.null(dim(CP))) CP<-matrix(CP,nrow=cbd$ncp); if(is.null(dim(CT))) CT<-matrix(CT,nrow=cbd$nct)
  bP<-(cbd$CBPd-matrix(cbd$CBP_ref,n,cbd$ncp,byrow=TRUE))%*%CP
  bT<-(cbd$CBTd-matrix(cbd$CBT_ref,n,cbd$nct,byrow=TRUE))%*%CT
  p<-plogis(LP); AN_p<-Nv*(p-plogis(LP-bP)); AN_t<-Nv*(p-plogis(LP-bT)); AN_j<-Nv*(p-plogis(LP-bP-bT))
  say(""); say(sprintf("## Lag-%d (DIC=%.1f)", L, m$dic$dic))
  np<-af_ci(AN_p); nt<-af_ci(AN_t); nj<-af_ci(AN_j)
  say(sprintf("  NATIONAL precip   AF = %.2f%% [%.2f, %.2f] (AN=%.0f)", np["AF"],np["lo"],np["hi"],np["AN"]))
  say(sprintf("  NATIONAL temp     AF = %.2f%% [%.2f, %.2f] (AN=%.0f)", nt["AF"],nt["lo"],nt["hi"],nt["AN"]))
  say(sprintf("  NATIONAL combined AF = %.2f%% [%.2f, %.2f] (AN=%.0f)", nj["AF"],nj["lo"],nj["hi"],nj["AN"]))
  ## por region (precip) — consistente con el nacional (mismos draws)
  rr<-rbindlist(lapply(split(1:n,D0$region), function(ii){ a<-af_ci(AN_p[ii,,drop=FALSE]); cs<-sum(D0$n_casos[ii])
     data.table(AN=round(a["AN"]), AF_pct=round(100*a["AN"]/cs,2)) }), idcol="region")
  say("  precip por region (AF% relativa a casos de la region):"); sayp(rr[order(-AN)])
  ## por ENSO (precip)
  ee<-rbindlist(lapply(split(1:n,D0$enso), function(ii){ a<-af_ci(AN_p[ii,,drop=FALSE]); cs<-sum(D0$n_casos[ii])
     data.table(AN=round(a["AN"]), AF_pct=round(100*a["AN"]/cs,2), casos=cs) }), idcol="enso")
  say("  precip por ENSO:"); sayp(ee[order(-AF_pct)])
  ## verificacion de consistencia aditiva
  say(sprintf("  [check aditivo] suma AN region = %.0f vs nacional AN = %.0f (deben ser iguales)", sum(rr$AN), round(np["AN"])))
}
say(""); say("==== END F10d ===="); flush_rep()
cat("\n[REPORT]", REP, "\n")
