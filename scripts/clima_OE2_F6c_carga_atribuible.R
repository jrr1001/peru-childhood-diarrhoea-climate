suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c_carga_atribuible.R — F6c carga atribuible (M2 percentil precip, referencia mediana p0.50).
## Metodo EXACTO para binomial: contrafactual = poner el percentil de precip de cada celda en 0.50 (mediana),
##   AN_i = N_i*(p_i - p_i^ref). IC creible por muestreo posterior INLA (linpred + coef del mismo draw).
## Atribucion: precip (primario), temp (secundario), conjunto. Por region + estado El Nino costero. Lag-0 y Lag-2.
## NO muta datos. Guarda modelos lag0/lag2 + reporte. Escritura atomica.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F6c_carga_atribuible.md")
NSAMP<- 400L
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}
qci<-function(v) c(mean=mean(v), lo=unname(quantile(v,.025)), hi=unname(quantile(v,.975)))

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
TOT_CASOS <- sum(D0$n_casos)
say("# F6c — Carga atribuible (M2 percentil precip; referencia = mediana p0.50)")
say(sprintf("casos observados totales=%d ; celdas=%d ; metodo = contrafactual binomial exacto + IC posterior (%d draws)", TOT_CASOS, nrow(D0), NSAMP))
say("AN = casos atribuibles (exceso vs celda con precip en su mediana). AF = AN/casos. Positivo = exceso atribuible.")

## clasificacion ENSO (El Nino costero / Neutro / La Nina costera) + region (en D0)
D0[, enso := fifelse(icen>=0.4,"ElNino_costero", fifelse(icen<=-1.0,"LaNina_costera","Neutro"))]

zterms<-c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")

## ---- construir modelo M2 con fila de REFERENCIA (p=0.50) anexada para diseno consistente ----
build_fit <- function(maxlag){
  cp<-paste0("p_pctl_L",0:maxlag); ct<-paste0("t_pctl_L",0:maxlag)
  Qp<-as.matrix(D0[,..cp]); Qt<-as.matrix(D0[,..ct]); n<-nrow(D0)
  Qp2<-rbind(Qp, matrix(0.5,1,maxlag+1)); Qt2<-rbind(Qt, matrix(0.5,1,maxlag+1))
  if(maxlag==0){ cb_p<-crossbasis(Qp2[,1],lag=0,argvar=list(fun="ns",df=3)); cb_t<-crossbasis(Qt2[,1],lag=0,argvar=list(fun="ns",df=3)) }
  else { cb_p<-crossbasis(Qp2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2))
         cb_t<-crossbasis(Qt2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2)) }
  CBP<-as.matrix(cb_p); CBT<-as.matrix(cb_t)
  CBP_ref<-CBP[n+1,]; CBT_ref<-CBT[n+1,]; CBPd<-CBP[1:n,,drop=FALSE]; CBTd<-CBT[1:n,,drop=FALSE]
  ncp<-ncol(CBPd); nct<-ncol(CBTd)
  DD<-copy(D0)
  for(k in 1:ncp) DD[, (paste0("cbp",k)):=CBPd[,k]]
  for(k in 1:nct) DD[, (paste0("cbt",k)):=CBTd[,k]]
  rhs<-paste(c(paste0("cbt",1:nct),paste0("cbp",1:ncp),zterms,ranef),collapse=" + ")
  m<-inla(as.formula(paste("n_casos ~",rhs)),family="binomial",Ntrials=N_ninos,data=DD,
          control.compute=list(dic=TRUE,waic=TRUE,config=TRUE),control.predictor=list(link=1,compute=TRUE),
          control.inla=list(strategy="adaptive"))
  list(m=m, DD=DD, CBPd=CBPd, CBP_ref=CBP_ref, CBTd=CBTd, CBT_ref=CBT_ref, ncp=ncp, nct=nct)
}

## ---- carga atribuible con IC posterior ----
attrib <- function(fit, lab){
  m<-fit$m; n<-nrow(fit$DD); Nv<-fit$DD$N_ninos
  sel<-c(list(Predictor=1:n), setNames(as.list(rep(1,fit$ncp)),paste0("cbp",1:fit$ncp)),
                              setNames(as.list(rep(1,fit$nct)),paste0("cbt",1:fit$nct)))
  S<-inla.posterior.sample(NSAMP, m, selection=sel, verbose=FALSE)
  nmn<-rownames(S[[1]]$latent)
  ipred<-grep("^Predictor",nmn); icbp<-match(paste0("cbp",1:fit$ncp,":1"),nmn); icbt<-match(paste0("cbt",1:fit$nct,":1"),nmn)
  LP<-sapply(S,function(s)s$latent[ipred,1]); CP<-sapply(S,function(s)s$latent[icbp,1]); CT<-sapply(S,function(s)s$latent[icbt,1])
  if(is.null(dim(CP))) CP<-matrix(CP,nrow=fit$ncp); if(is.null(dim(CT))) CT<-matrix(CT,nrow=fit$nct)
  bP<-(fit$CBPd - matrix(fit$CBP_ref,n,fit$ncp,byrow=TRUE)) %*% CP   # n x NSAMP (efecto precip vs ref)
  bT<-(fit$CBTd - matrix(fit$CBT_ref,n,fit$nct,byrow=TRUE)) %*% CT
  p   <- plogis(LP)
  AN_p <- Nv*(p - plogis(LP - bP)); AN_t <- Nv*(p - plogis(LP - bT)); AN_j <- Nv*(p - plogis(LP - bP - bT))
  ## agregaciones (totales y por subgrupo) sobre cada draw
  grp_sum<-function(AN, fac){ idx<-split(1:n, fac); sapply(idx, function(ii) colSums(AN[ii,,drop=FALSE])) } # NSAMP x nivel? -> returns matrix (NSAMP x levels) via sapply
  report_block <- function(AN, tag){
    tot<-colSums(AN); af<-100*tot/TOT_CASOS
    say(sprintf("### %s — %s", lab, tag))
    say(sprintf("  AN total = %.0f [%.0f, %.0f] casos ; AF = %.2f%% [%.2f, %.2f]",
        mean(tot),quantile(tot,.025),quantile(tot,.975), mean(af),quantile(af,.025),quantile(af,.975)))
    ## por region
    rl<-split(1:n, fit$DD$region); rr<-rbindlist(lapply(names(rl), function(r){ tt<-colSums(AN[rl[[r]],,drop=FALSE])
       cs<-sum(fit$DD$n_casos[rl[[r]]]); data.table(region=r, AN=round(mean(tt)), AN_lo=round(quantile(tt,.025)), AN_hi=round(quantile(tt,.975)),
       AF_pct=round(100*mean(tt)/cs,2)) }))
    sayp(rr[order(-AN)])
    ## por ENSO
    el<-split(1:n, fit$DD$enso); ee<-rbindlist(lapply(names(el), function(r){ tt<-colSums(AN[el[[r]],,drop=FALSE])
       cs<-sum(fit$DD$n_casos[el[[r]]]); data.table(enso=r, AN=round(mean(tt)), AF_pct=round(100*mean(tt)/cs,2), casos=cs) }))
    sayp(ee[order(-AF_pct)])
  }
  report_block(AN_p, "PRECIPITACION (primario)")
  report_block(AN_t, "TEMPERATURA (secundario; caveat colinealidad)")
  report_block(AN_j, "CONJUNTO temp+precip")
}

for(L in c(0,2)){
  say(""); say(sprintf("## Lag-%d %s", L, if(L==0)"(HEADLINE — máximo robusto)" else "(co-primario; robusto en ERA5, caveat PISCO)"))
  cat(sprintf("ajustando lag%d...\n",L)); t0<-Sys.time()
  fit<-build_fit(L)
  saveRDS(list(model=fit$m, CBP_ref=fit$CBP_ref, CBT_ref=fit$CBT_ref, ncp=fit$ncp, nct=fit$nct), file.path(DATA,sprintf("f6c_M2_lag%d_model.rds",L)))
  say(sprintf("modelo lag%d: DIC=%.1f (%.1f min) ; guardado", L, fit$m$dic$dic, as.numeric(difftime(Sys.time(),t0,units="mins"))))
  attrib(fit, sprintf("Lag-%d",L))
}
say(""); say("==== FIN carga atribuible ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
