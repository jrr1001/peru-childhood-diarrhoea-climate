suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F8b_ci.R — patch: recomputa IC de la carga atribuible corregida (z_nse_quint).
## Motivo: bug de nombres en af() de F8b daba [NA,NA] en los IC (los puntos AF eran correctos).
## Reconstruye la cross-basis (deterministica desde D0) + carga el modelo INLA ya guardado (f8b_*_nsequint.rds)
## + recomputa atribucion con IC bien etiquetados. NO re-ajusta INLA. NO muta datos. Escritura atomica.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F8b_ci_carga.md"); NSAMP<-400L
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
TOT_CASOS <- sum(D0$n_casos)
say("# F8b-CI — IC de carga atribuible corregida (z_nse_quint), recomputados")
say(sprintf("casos=%d ; celdas=%d ; %d draws ; referencia=mediana p0.50", TOT_CASOS, nrow(D0), NSAMP))
pub <- list("0"=c(precip="2.23",conj="4.28"), "2"=c(precip="3.03",conj="7.58"))

cb_design <- function(maxlag){
  cp<-paste0("p_pctl_L",0:maxlag); ct<-paste0("t_pctl_L",0:maxlag)
  Qp<-as.matrix(D0[,..cp]); Qt<-as.matrix(D0[,..ct]); n<-nrow(D0)
  Qp2<-rbind(Qp, matrix(0.5,1,maxlag+1)); Qt2<-rbind(Qt, matrix(0.5,1,maxlag+1))
  if(maxlag==0){ cb_p<-crossbasis(Qp2[,1],lag=0,argvar=list(fun="ns",df=3)); cb_t<-crossbasis(Qt2[,1],lag=0,argvar=list(fun="ns",df=3)) }
  else { cb_p<-crossbasis(Qp2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2))
         cb_t<-crossbasis(Qt2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2)) }
  CBP<-as.matrix(cb_p); CBT<-as.matrix(cb_t)
  list(CBP_ref=CBP[n+1,], CBT_ref=CBT[n+1,], CBPd=CBP[1:n,,drop=FALSE], CBTd=CBT[1:n,,drop=FALSE], ncp=ncol(CBP), nct=ncol(CBT))
}
af<-function(tot) sprintf("%.2f%% [%.2f, %.2f] (AN=%.0f casos)", 100*mean(tot)/TOT_CASOS,
                          100*unname(quantile(tot,.025))/TOT_CASOS, 100*unname(quantile(tot,.975))/TOT_CASOS, mean(tot))

for(L in c(0,2)){
  obj<-readRDS(file.path(DATA,sprintf("f8b_carga_lag%d_nsequint.rds",L))); m<-obj$model
  cbd<-cb_design(L); n<-nrow(D0); Nv<-D0$N_ninos
  ## sanidad: la cross-basis reconstruida debe coincidir con la guardada (ref)
  dref<-max(abs(cbd$CBP_ref-obj$CBP_ref))
  say(sprintf("## lag%d (DIC=%.1f) ; check |CBP_ref reconstruida - guardada| = %.2e (debe ~0)", L, m$dic$dic, dref))
  sel<-c(list(Predictor=1:n), setNames(as.list(rep(1,cbd$ncp)),paste0("cbp",1:cbd$ncp)),
                              setNames(as.list(rep(1,cbd$nct)),paste0("cbt",1:cbd$nct)))
  S<-inla.posterior.sample(NSAMP, m, selection=sel, verbose=FALSE)
  nmn<-rownames(S[[1]]$latent)
  ipred<-grep("^Predictor",nmn); icbp<-match(paste0("cbp",1:cbd$ncp,":1"),nmn); icbt<-match(paste0("cbt",1:cbd$nct,":1"),nmn)
  LP<-sapply(S,function(s)s$latent[ipred,1]); CP<-sapply(S,function(s)s$latent[icbp,1]); CT<-sapply(S,function(s)s$latent[icbt,1])
  if(is.null(dim(CP))) CP<-matrix(CP,nrow=cbd$ncp); if(is.null(dim(CT))) CT<-matrix(CT,nrow=cbd$nct)
  bP<-(cbd$CBPd-matrix(cbd$CBP_ref,n,cbd$ncp,byrow=TRUE))%*%CP
  bT<-(cbd$CBTd-matrix(cbd$CBT_ref,n,cbd$nct,byrow=TRUE))%*%CT
  p<-plogis(LP); AN_p<-Nv*(p-plogis(LP-bP)); AN_t<-Nv*(p-plogis(LP-bT)); AN_j<-Nv*(p-plogis(LP-bP-bT))
  say(sprintf("  AF precip   : %s   (publicado z_nse_score: %s%%)", af(colSums(AN_p)), pub[[as.character(L)]]["precip"]))
  say(sprintf("  AF temp     : %s", af(colSums(AN_t))))
  say(sprintf("  AF conjunto : %s   (publicado z_nse_score: %s%%)", af(colSums(AN_j)), pub[[as.character(L)]]["conj"]))
}
say(""); say("==== FIN F8b-CI ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
