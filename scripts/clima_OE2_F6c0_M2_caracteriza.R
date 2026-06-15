suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c0_M2_caracteriza.R — caracterizacion empirica de la exposicion-respuesta de M2 (percentil precip).
## Re-ajusta M2 full-data (guarda modelo), extrae: forma (monotonia), min-riesgo+incertidumbre, respuesta por
## rezago, banda de significancia, mapeo percentil->mm. VERIFICA invariancia al sesgo (rango raw vs corregido).
## NO muta datos; guarda modelo M2 + reporte (artefactos nuevos).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F6c0_M2_caracterizacion.md"); MOD<-file.path(DATA,"f6c0_M2_model.rds")
buf<-character(0); say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","")}

D <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))

## ---- cross-basis M2 (t_pctl, p_pctl lags 0-3) ----
Qt<-as.matrix(D[,paste0("t_pctl_L",0:3),with=FALSE]); Qp<-as.matrix(D[,paste0("p_pctl_L",0:3),with=FALSE])
cb_t<-crossbasis(Qt,lag=3,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2))
cb_p<-crossbasis(Qp,lag=3,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2))
nct<-ncol(cb_t); ncp<-ncol(cb_p)
Dt<-as.data.table(matrix(as.numeric(cb_t),ncol=nct)); setnames(Dt,paste0("cbt",1:nct))
Dp<-as.data.table(matrix(as.numeric(cb_p),ncol=ncp)); setnames(Dp,paste0("cbp",1:ncp))
DD<-cbind(D,Dt,Dp)
DD[,prov_id:=match(prov,prov_sf$provcod)][,time_id:=(year-2009L)*12L+month][,month_id:=month]
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
rhs<-paste(c(paste0("cbt",1:nct),paste0("cbp",1:ncp),
  "z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg",
  "f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
  "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
  "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)"),collapse=" + ")
say("# F6c-0 — caracterizacion empirica de M2 (percentil de precipitacion)")
say("Ajustando M2 full-data..."); t0<-Sys.time()
m<-inla(as.formula(paste("n_casos ~",rhs)), family="binomial", Ntrials=N_ninos, data=DD,
        control.compute=list(dic=TRUE,waic=TRUE,cpo=TRUE,config=TRUE),
        control.predictor=list(link=1), control.inla=list(strategy="adaptive"))
say(sprintf("  DIC=%.1f WAIC=%.1f (%.1f min)", m$dic$dic, m$waic$waic, as.numeric(difftime(Sys.time(),t0,units="mins"))))
saveRDS(list(model=m, cb_p=cb_p, cb_t=cb_t, ncp=ncp, nct=nct), MOD)

## ---- muestras posteriores de los coef de precip ----
at<-round(seq(0.02,0.98,0.02),2)
S<-inla.posterior.sample(600,m,selection=setNames(as.list(rep(1,ncp)),paste0("cbp",1:ncp)),verbose=FALSE)
Mx<-sapply(S,function(s)s$latent[,1]); cf<-rowMeans(Mx); vc<-cov(t(Mx))

## ---- (1) forma de la curva (centrada en mediana 0.50) ----
cp<-crosspred(cb_p, coef=cf, vcov=vc, model.link="log", at=at, cen=0.50)
say(""); say("## (1) Curva exposicion-respuesta precip (OR vs percentil 0.50 = mediana provincial)")
dec<-c(.1,.25,.5,.75,.9,.95)
tab<-data.table(percentil=dec,
  OR=round(approx(at,cp$allRRfit,dec)$y,3),
  IC_low=round(approx(at,cp$allRRlow,dec)$y,3),
  IC_high=round(approx(at,cp$allRRhigh,dec)$y,3))
sayp(tab)
## monotonia
sp_rho<-cor(at,cp$allRRfit,method="spearman")
dminim<-sum(diff(sign(diff(cp$allRRfit)))>0)   # nº de minimos locales interiores
say(sprintf("Monotonia: Spearman(percentil,OR)=%.3f ; minimos locales interiores=%d (0 => monotona)", sp_rho, dminim))
## banda significativa
sig<-which(cp$allRRlow>1 | cp$allRRhigh<1)
say(sprintf("Puntos con IC que excluye 1: %d/%d%s", length(sig), length(at),
    if(length(sig)) sprintf(" (percentiles %.2f a %.2f)", min(at[sig]), max(at[sig])) else ""))

## ---- (2) minimo-riesgo + incertidumbre (por muestreo posterior) ----
argmins<-apply(Mx,2,function(cj){ tryCatch({ cpj<-crosspred(cb_p,coef=cj,vcov=vc,model.link="log",at=at,cen=0.50); at[which.min(cpj$allfit)] }, error=function(e) NA_real_) })
argmins<-argmins[is.finite(argmins)]
say(""); say("## (2) Percentil de MINIMO RIESGO (con incertidumbre posterior)")
say(sprintf("  min-riesgo puntual=%.2f ; posterior mediana=%.2f ; IC95=[%.2f, %.2f] ; %% draws en extremo (<=0.10)=%.0f%%",
    at[which.min(cp$allRRfit)], median(argmins), quantile(argmins,.025), quantile(argmins,.975), 100*mean(argmins<=0.10)))

## ---- (3) respuesta por rezago (percentil 0.90 vs 0.50) ----
i90<-which.min(abs(at-0.90))
say(""); say("## (3) Respuesta por rezago: OR en percentil 0.90 (vs 0.50) por mes de rezago")
lagtab<-data.table(rezago_mes=0:3,
  OR=round(cp$matRRfit[i90,],3), IC_low=round(cp$matRRlow[i90,],3), IC_high=round(cp$matRRhigh[i90,],3))
sayp(lagtab)

## ---- (4) temp (esperado nulo) ----
St<-inla.posterior.sample(400,m,selection=setNames(as.list(rep(1,nct)),paste0("cbt",1:nct)),verbose=FALSE)
Mt<-sapply(St,function(s)s$latent[,1]); cpt<-crosspred(cb_t,coef=rowMeans(Mt),vcov=cov(t(Mt)),model.link="log",at=at,cen=0.50)
say(""); say(sprintf("## (4) Temp (percentil): puntos sig=%d/41 ; OR rango [%.3f,%.3f] (esperado nulo)",
    sum(cpt$allRRlow>1|cpt$allRRhigh<1), min(cpt$allRRfit), max(cpt$allRRfit)))

## ---- (5) VERIFICACION invariancia al sesgo: rango percentil raw vs corregido ----
say(""); say("## (5) VERIFICACION de mi afirmacion 'percentil invariante al sesgo' (raw vs corregido)")
cl<-as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_analitico_2007_2024.parquet")))
cl[, p_pctl_bc := frank(precip_mm_bc,ties.method="average")/.N, by=provcod]
cl[, p_pctl_raw:= frank(precip_mm_raw,ties.method="average")/.N, by=provcod]
cl[, t_pctl_bc := frank(t2m_C_bc,ties.method="average")/.N, by=provcod]
cl[, t_pctl_raw:= frank(t2m_C_raw,ties.method="average")/.N, by=provcod]
sp_p<-cl[, .(rho=cor(p_pctl_bc,p_pctl_raw,method="spearman")), by=provcod]
sp_t<-cl[, .(rho=cor(t_pctl_bc,t_pctl_raw,method="spearman")), by=provcod]
say(sprintf("PRECIP percentil bc vs raw: Spearman global=%.4f ; por-prov mediana=%.4f (min %.4f) ; %% celdas |dif|<0.01=%.1f%% ; dif max=%.3f",
    cl[,cor(p_pctl_bc,p_pctl_raw,method="spearman")], median(sp_p$rho), min(sp_p$rho),
    100*mean(abs(cl$p_pctl_bc-cl$p_pctl_raw)<0.01), max(abs(cl$p_pctl_bc-cl$p_pctl_raw))))
say(sprintf("TEMP   percentil bc vs raw: Spearman global=%.4f ; por-prov mediana=%.4f (min %.4f) ; dif max=%.3f",
    cl[,cor(t_pctl_bc,t_pctl_raw,method="spearman")], median(sp_t$rho), min(sp_t$rho), max(abs(cl$t_pctl_bc-cl$t_pctl_raw))))
say("-> Spearman=1 y dif=0 => invariante; <1 => la correccion por mes-calendario altera rangos cruzando meses (mi claim seria parcial).")

## ---- (6) percentil -> mm (interpretabilidad) ----
say(""); say("## (6) Mapeo percentil -> precipitacion (mediana entre provincias, mm/mes)")
cl[, p_pctl := p_pctl_bc]
mp<-sapply(dec, function(q) cl[abs(p_pctl-q)<0.02, median(precip_mm_bc,na.rm=TRUE)])
sayp(data.table(percentil=dec, precip_mm_mediana=round(mp,1)))

tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP)
cat(sprintf("\n[MODELO] %s\n[REPORTE] %s\n==== FIN caracterizacion M2 ====\n", MOD, REP))
