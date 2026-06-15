suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6b_dlnm.R — Fase 6b: DLNM espacio-temporal INLA.
## Cross-basis no lineal de anomalías de temp y precip con rezagos 0-3 meses (intra-provincia),
## + ENSO + confusores + BYM2(prov) + RW1(tiempo) + RW1 cíclico(mes). Curva exposición-respuesta acumulada.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
P <- as.data.table(read_parquet(file.path(DATA,"panel_analitico_mes_2009_2024.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds"))
g <- inla.read.graph(file.path(SCR,"prov_196.graph"))

## ---- anomalías + rezagos sobre la grilla COMPLETA (incluye buffer 2007-2008) ----
clim <- as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_analitico_2007_2024.parquet")))
setorder(clim, provcod, year, month)
clim[, t_anom := t2m_C_bc - mean(t2m_C_bc), by=.(provcod, month)]
clim[, p_anom := precip_mm_bc - mean(precip_mm_bc), by=.(provcod, month)]
for(L in 0:3){ clim[, (paste0("tL",L)) := shift(t_anom, L), by=provcod]
               clim[, (paste0("pL",L)) := shift(p_anom, L), by=provcod] }
P2 <- merge(P, clim[, c("provcod","year","month",paste0("tL",0:3),paste0("pL",0:3)), with=FALSE],
            by.x=c("prov","year","month"), by.y=c("provcod","year","month"), all.x=TRUE)
Q_t <- as.matrix(P2[, paste0("tL",0:3), with=FALSE]); Q_p <- as.matrix(P2[, paste0("pL",0:3), with=FALSE])
cat(sprintf("Q_t NA: %d ; Q_p NA: %d (deben 0)\n", sum(is.na(Q_t)), sum(is.na(Q_p))))

## ---- cross-basis (exposición ns 3df ; rezago ns 2df) ----
cb_t <- crossbasis(Q_t, lag=3, argvar=list(fun="ns",df=3), arglag=list(fun="ns",df=2))
cb_p <- crossbasis(Q_p, lag=3, argvar=list(fun="ns",df=3), arglag=list(fun="ns",df=2))
nct<-ncol(cb_t); ncp<-ncol(cb_p)
Dt<-as.data.frame(matrix(as.numeric(cb_t),ncol=nct)); names(Dt)<-paste0("cbt",1:nct)
Dp<-as.data.frame(matrix(as.numeric(cb_p),ncol=ncp)); names(Dp)<-paste0("cbp",1:ncp)
D <- cbind(P2, Dt, Dp)
D[, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*12L+month][, month_id:=month]
for(v in c("icen","nse_score","educ_sup","rural_prop","dpt3_prop","agua_mej_prop_prelim","v481_aseg"))
  D[, (paste0("z_",v)):=as.numeric(scale(get(v)))]

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
rhs <- paste(c(paste0("cbt",1:nct), paste0("cbp",1:ncp),
   "z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg",
   "f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
   "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
   "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)"), collapse=" + ")
form <- as.formula(paste("n_casos ~", rhs))

cat("Ajustando DLNM INLA...\n"); t0<-Sys.time()
m <- inla(form, family="binomial", Ntrials=N_ninos, data=D,
          control.compute=list(dic=TRUE,waic=TRUE,config=TRUE),
          control.predictor=list(link=1), control.inla=list(strategy="adaptive"))
cat(sprintf("tiempo: %.1f min ; DIC=%.1f WAIC=%.1f (baseline DIC=46647/WAIC=46707)\n",
    as.numeric(difftime(Sys.time(),t0,units="mins")), m$dic$dic, m$waic$waic))

## ---- exposición-respuesta acumulada vía muestras posteriores ----
extract_cp <- function(cb, pref, nc, at, lab){
  S <- inla.posterior.sample(500, m, selection=setNames(as.list(rep(1,nc)), paste0(pref,1:nc)), verbose=FALSE)
  M <- sapply(S, function(s) s$latent[,1]); cf<-rowMeans(M); vc<-cov(t(M))
  cp <- crosspred(cb, coef=cf, vcov=vc, model.link="log", at=at, cen=0)
  cat(sprintf("\n## Exposición-respuesta acumulada (OR vs anomalía 0) — %s\n", lab))
  qs <- quantile(at, c(.05,.25,.75,.95))
  for(q in qs){ i<-which.min(abs(at-q))
    cat(sprintf("  anomalía %+5.1f : OR=%.3f [%.3f, %.3f]\n", at[i], cp$allRRfit[i], cp$allRRlow[i], cp$allRRhigh[i])) }
  cp
}
at_t <- round(seq(quantile(Q_t[,1],.01,na.rm=T), quantile(Q_t[,1],.99,na.rm=T), length=41),2)
at_p <- round(seq(quantile(Q_p[,1],.01,na.rm=T), quantile(Q_p[,1],.99,na.rm=T), length=41),1)
cp_t <- tryCatch(extract_cp(cb_t,"cbt",nct,at_t,"TEMPERATURA (anom °C)"), error=function(e){cat("cp_t ERR:",conditionMessage(e),"\n");NULL})
cp_p <- tryCatch(extract_cp(cb_p,"cbp",ncp,at_p,"PRECIPITACIÓN (anom mm/mes)"), error=function(e){cat("cp_p ERR:",conditionMessage(e),"\n");NULL})

saveRDS(list(model=m, cp_t=cp_t, cp_p=cp_p, at_t=at_t, at_p=at_p), file.path(DATA,"f6b_dlnm.rds"))
cat(sprintf("\nDIC mejora vs baseline: %.1f (positivo = el DLNM ajusta mejor)\n", 46647.2 - m$dic$dic))
cat("Guardado: f6b_dlnm.rds\n==== FIN F6b DLNM ====\n")
