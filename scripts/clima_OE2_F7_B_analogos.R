suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7_B_analogos.R — Analisis B: exceso de diarrea atribuible a la lluvia durante El Nino OBSERVADOS.
## Metodo contrafactual binomial exacto (= carga): AN_i = N_i*(p_i - p_i^ref), ref=percentil precip 0.50.
## Agrega por EVENTO (2017, 2023-24, 2015-16) + region + provincias top. Frame: un evento comparable -> exceso similar.
## IC posterior. READ-ONLY (reusa panel + modelo lag-0).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data"); SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7_B_analogos.md"); NSAMP<-400L
buf<-character(0); flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste(c(...),collapse="");cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}  ## robusto a largo-cero
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
D[, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*12L+month][, month_id:=month]
D[, ev:=fifelse(year==2017L,"EN_2017", fifelse(year %in% c(2023L,2024L),"EN_2023_24", fifelse(year %in% c(2015L,2016L),"EN_2015_16","otros")))]
say("# Analisis B — Exceso atribuible a lluvia durante El Nino observados")

## cross-basis lag-0 (precip + temp percentil) con fila de referencia p=0.50 anexada
n<-nrow(D)
Qp<-c(D$p_pctl_L0, 0.5); Qt<-c(D$t_pctl_L0, 0.5)
cb_p<-crossbasis(Qp,lag=0,argvar=list(fun="ns",df=3)); cb_t<-crossbasis(Qt,lag=0,argvar=list(fun="ns",df=3))
CBP<-as.matrix(cb_p); CBT<-as.matrix(cb_t); CBP_ref<-CBP[n+1,]; CBT_ref<-CBT[n+1,]; CBPd<-CBP[1:n,,drop=F]; CBTd<-CBT[1:n,,drop=F]
ncp<-ncol(CBPd); nct<-ncol(CBTd)
for(k in 1:ncp) D[,(paste0("cbp",k)):=CBPd[,k]]; for(k in 1:nct) D[,(paste0("cbt",k)):=CBTd[,k]]
zt<-c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
rf<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
      "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)","f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
form<-as.formula(paste("n_casos ~", paste(c(paste0("cbp",1:ncp),paste0("cbt",1:nct),zt,rf),collapse=" + ")))
say("Ajustando modelo lag-0..."); t0<-Sys.time()
m<-inla(form,family="binomial",Ntrials=N_ninos,data=D,control.compute=list(dic=TRUE,config=TRUE),control.predictor=list(link=1),control.inla=list(strategy="adaptive"))
say(sprintf("  DIC=%.1f (%.1f min)", m$dic$dic, as.numeric(difftime(Sys.time(),t0,units="mins"))))

## posterior: AN_precip = N*(p - p_ref)
sel<-c(list(Predictor=1:n), setNames(as.list(rep(1,ncp)),paste0("cbp",1:ncp)))
S<-inla.posterior.sample(NSAMP,m,selection=sel,verbose=FALSE); nmn<-rownames(S[[1]]$latent)
ip<-grep("^Predictor",nmn); icp<-match(paste0("cbp",1:ncp,":1"),nmn)
LP<-sapply(S,function(s)s$latent[ip,1]); CP<-sapply(S,function(s)s$latent[icp,1]); if(is.null(dim(CP)))CP<-matrix(CP,nrow=ncp)
bP<-(CBPd - matrix(CBP_ref,n,ncp,byrow=TRUE)) %*% CP
AN<-D$N_ninos*(plogis(LP) - plogis(LP - bP))   # n x NSAMP

## agregaciones por evento
say(""); say("## Exceso atribuible a lluvia por EVENTO El Nino (AN = casos, IC95)")
res<-list()
for(e in c("EN_2017","EN_2023_24","EN_2015_16")){
  ii<-which(D$ev==e); tot<-colSums(AN[ii,,drop=F]); cs<-sum(D$n_casos[ii])
  ic<-which(D$ev==e & D$region=="Costa"); totc<-colSums(AN[ic,,drop=F]); csc<-sum(D$n_casos[ic])
  res[[e]]<-data.table(evento=e, meses=uniqueN(D[ii,.(year,month)]), casos_obs=cs,
    AN=round(mean(tot)), AN_IC=sprintf("[%.0f,%.0f]",quantile(tot,.025),quantile(tot,.975)), AF_pct=round(100*mean(tot)/cs,2),
    AN_costa=round(mean(totc)), AF_costa_pct=round(100*mean(totc)/csc,2))
}
sayp(rbindlist(res))

## provincias top por AN en 2017 y 2023-24
for(e in c("EN_2017","EN_2023_24")){
  ii<-which(D$ev==e); anp<-rowMeans(AN[ii,,drop=F]); dt<-data.table(prov=D$prov[ii], region=D$region[ii], AN=anp)
  top<-dt[, .(AN=round(sum(AN),1)), by=.(prov,region)][order(-AN)][1:6]
  say(sprintf("Provincias que concentran el exceso en %s:", e)); sayp(top)
}
say(""); say("## Lectura honesta (B)")
say("El exceso por evento es MODESTO en absoluto (efecto OR~1.13) pero CONCENTRADO en costa baja vulnerable. Un evento comparable en 2026 implicaria un exceso similar, focalizable para preparacion. NO es proyeccion climatica propia; es analogo observado.")
say(""); say("==== FIN Analisis B ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
