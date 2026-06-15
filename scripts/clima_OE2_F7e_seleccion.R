suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7e_seleccion.R — test de seleccion: ¿algun indice diario CHIRPS supera robustamente al nulo?
## Cada spec = null(confusores+estructura) + UN indice (aisla su aporte). Block-CV 16 folds, log-score held-out por celda,
## diferencia pareada vs null con SE CLUSTER-ROBUSTO (prov y anio). z>=2 => robusto. READ-ONLY.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(splines); library(INLA) })
BASE <- here::here("_external_raw")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data"); SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7e_seleccion.md")
buf<-character(0); flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
idx <- as.data.table(read_parquet(file.path(DATA,"chirps_indices_prov_mes_2007_2024.parquet")))
D <- merge(D, idx[, .(prov=provcod, year=yr, month=mo, rx1day, r20mm, r95ptot, cdd)], by=c("prov","year","month"), all.x=TRUE)
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
D[, rowid:=.I][, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*12L+month][, month_id:=month]
say("# F7e — Seleccion: ¿indice diario CHIRPS supera al nulo? (block-CV pareado, SE cluster)")
say(sprintf("merge indices: NA rx1day=%d r20mm=%d r95ptot=%d cdd=%d (deben 0)", sum(is.na(D$rx1day)),sum(is.na(D$r20mm)),sum(is.na(D$r95ptot)),sum(is.na(D$cdd))))

## basis con guardia (ns df3; si rank-deficiente -> lineal estandarizado)
mk <- function(x, tag){
  x<-as.numeric(x); b<-tryCatch(ns(x,df=3),error=function(e)NULL)
  if(!is.null(b) && qr(b)$rank==ncol(b)){ B<-as.data.table(unclass(b)); form<-"ns3" }
  else { xs<-(x-mean(x))/sd(x); B<-data.table(xs); form<-"lineal" }
  setnames(B, paste0(tag,seq_len(ncol(B)))); list(cols=B, terms=names(B), form=form)
}
SP <- list(null=list(terms=character(0),form="-"),
           M2_pctmes = mk(D$p_pctl_L0,"m2_"),
           rx1day    = mk(D$rx1day,"rx_"),
           r20mm     = mk(D$r20mm,"r20_"),
           r95ptot   = mk(D$r95ptot,"r95_"),
           cdd       = mk(D$cdd,"cdd_"))
DES<-copy(D); for(nm in names(SP)) if(length(SP[[nm]]$terms)) DES<-cbind(DES, SP[[nm]]$cols)
say("Forma de basis por indice:"); for(nm in names(SP)) if(nm!="null") say(sprintf("  %s -> %s (%d cols)", nm, SP[[nm]]$form, length(SP[[nm]]$terms)))

zt<-c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
rf<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
      "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)","f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
fitsp<-function(terms,dat){ inla(as.formula(paste("n_casos ~",paste(c(terms,zt,rf),collapse=" + "))),
   family="binomial",Ntrials=N_ninos,data=dat,control.compute=list(config=FALSE),
   control.predictor=list(link=1,compute=TRUE),control.inla=list(strategy="adaptive")) }

## block-CV
say(""); say("## Block-CV por anio (log-score held-out por celda)")
LS<-data.table(rowid=DES$rowid, prov=DES$prov, year=DES$year)
for(nm in names(SP)) LS[, (paste0("ls_",nm)):=NA_real_]
for(y in 2009:2024){
  ho<-which(DES$year==y); yy<-DES$n_casos[ho]; NN<-DES$N_ninos[ho]
  Dcv<-copy(DES); Dcv[ho, n_casos:=NA_integer_]
  for(nm in names(SP)){
    m<-tryCatch(fitsp(SP[[nm]]$terms,Dcv),error=function(e){say(sprintf("  fold %d %s ERR",y,nm));NULL}); if(is.null(m)) next
    ph<-pmin(pmax(m$summary.fitted.values$mean[ho],1e-8),1-1e-8)
    LS[rowid %in% DES$rowid[ho], (paste0("ls_",nm)):=dbinom(as.integer(yy),as.integer(NN),ph,log=TRUE)]
  }
  say(sprintf("  fold %d ok",y))
}

## diferencias pareadas vs null + SE cluster
clse<-function(d,cl){ n<-length(d); md<-mean(d); ag<-tapply(d-md,cl,sum); sqrt(sum(ag^2))/n }
say(""); say("## RESULTADO — aporte predictivo de cada indice vs null (z>=2 = robusto)")
res<-list()
for(nm in setdiff(names(SP),"null")){
  ok<-is.finite(LS[[paste0("ls_",nm)]]-LS$ls_null); d<-(LS[[paste0("ls_",nm)]]-LS$ls_null)[ok]
  sep<-clse(d,LS$prov[ok]); sey<-clse(d,LS$year[ok])
  byy<-LS[ok & is.finite(get(paste0("ls_",nm))) & is.finite(ls_null), .(dd=mean(get(paste0("ls_",nm))-ls_null)),by=year]
  res[[nm]]<-data.table(indice=nm, forma=SP[[nm]]$form, media_x_celda=round(mean(d),5), total=round(mean(d)*length(d),1),
    z_prov=round(mean(d)/sep,2), z_anio=round(mean(d)/sey,2), folds_pos=sprintf("%d/%d",byy[dd>0,.N],byy[,.N]))
}
RES<-rbindlist(res)[order(-z_anio)]
sayp(RES)
say("")
win<-RES[z_anio>=2 | z_prov>=2]
if(nrow(win)){ say(sprintf("ROBUSTOS (z>=2): %s -> candidato a exposicion primaria; caracterizar + re-correr aguas abajo.", paste(win$indice,collapse=", "))) } else { say("NINGUN indice (diario ni mensual) supera robustamente al nulo (z<2) -> se confirma: clima predictivamente menor. Mantener percentil mensual + diarios como sensibilidad concordante.") }
say(""); say("==== FIN F7e seleccion ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
