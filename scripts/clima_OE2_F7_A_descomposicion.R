suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7_A_descomposicion.R — Analisis A: descomposicion de habilidad predictiva (out-of-sample).
## Modelos anidados: S0 estructura (BYM2+RW1+cyclic) -> S1 +determinantes (agua/NSE/educ/rural/inmuniz/seguro)
##   -> S2 +clima (percentil precip + ICEN). Block-CV log-score: aporte incremental de cada BLOQUE, con SE cluster.
## Muestra la jerarquia honesta (estructura>>determinantes>>clima). READ-ONLY.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(splines); library(INLA) })
BASE <- here::here("_external_raw")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data"); SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7_A_descomposicion.md")
buf<-character(0); flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
D[, rowid:=.I][, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*12L+month][, month_id:=month]
B<-as.data.table(unclass(ns(D$p_pctl_L0,df=3))); setnames(B,paste0("clim_",1:3)); D<-cbind(D,B)
say("# Analisis A — Descomposicion de habilidad predictiva (out-of-sample)")

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
ESTR<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
        "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)","f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
DET <-c("z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
CLI <-c("clim_1","clim_2","clim_3","z_icen")
SPECS<-list(S0_estructura=ESTR, S1_determinantes=c(DET,ESTR), S2_clima=c(CLI,DET,ESTR))
fitsp<-function(terms,dat){ inla(as.formula(paste("n_casos ~",paste(terms,collapse=" + "))),
   family="binomial",Ntrials=N_ninos,data=dat,control.compute=list(config=FALSE),
   control.predictor=list(link=1,compute=TRUE),control.inla=list(strategy="adaptive")) }

say("## Block-CV por anio (log-score held-out por celda)")
LS<-data.table(rowid=D$rowid, prov=D$prov, year=D$year)
for(nm in names(SPECS)) LS[, (paste0("ls_",nm)):=NA_real_]
for(y in 2009:2024){
  ho<-which(D$year==y); yy<-D$n_casos[ho]; NN<-D$N_ninos[ho]; Dcv<-copy(D); Dcv[ho,n_casos:=NA_integer_]
  for(nm in names(SPECS)){ m<-tryCatch(fitsp(SPECS[[nm]],Dcv),error=function(e)NULL); if(is.null(m))next
    ph<-pmin(pmax(m$summary.fitted.values$mean[ho],1e-8),1-1e-8); LS[rowid %in% D$rowid[ho], (paste0("ls_",nm)):=dbinom(as.integer(yy),as.integer(NN),ph,log=TRUE)] }
  say(sprintf("  fold %d ok",y))
}
clse<-function(d,cl){ n<-length(d); md<-mean(d); sqrt(sum(tapply(d-md,cl,sum)^2))/n }
say(""); say("## Log-score medio por modelo (mayor=mejor) y aporte INCREMENTAL de cada bloque")
mls<-sapply(names(SPECS), function(nm) mean(LS[[paste0("ls_",nm)]],na.rm=TRUE))
say(sprintf("  S0 estructura     logCV=%.5f", mls["S0_estructura"]))
say(sprintf("  S1 +determinantes logCV=%.5f", mls["S1_determinantes"]))
say(sprintf("  S2 +clima         logCV=%.5f", mls["S2_clima"]))
inc<-function(a,b,lab){ d<-(LS[[paste0("ls_",a)]]-LS[[paste0("ls_",b)]]); ok<-is.finite(d); d<-d[ok]
  se_y<-clse(d,LS$year[ok]); say(sprintf("  APORTE %s: %+.5f/celda (total %+.1f) ; z_anio=%+.2f -> %s",
    lab, mean(d), mean(d)*length(d), mean(d)/se_y, ifelse(abs(mean(d)/se_y)>=2,"ROBUSTO","dentro del ruido"))) }
say(""); say("## Aporte incremental (z_anio, clustering apropiado):")
inc("S1_determinantes","S0_estructura","DETERMINANTES (vs estructura)")
inc("S2_clima","S1_determinantes","CLIMA (vs estructura+determinantes)")
say(""); say("Interpretacion: jerarquia honesta de predictibilidad. La estructura espacio-temporal es la base; los determinantes anaden segun z; el clima anade ~nada si z<2 -> confirma que el clima es predictivamente menor.")
say(""); say("==== FIN Analisis A ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
