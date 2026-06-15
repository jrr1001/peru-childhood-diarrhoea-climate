suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c0_M2_robustez_sesgo.R — robustez de M2 (percentil precip) a la correccion de sesgo + ventana de rezago.
## Re-ajusta M2 sobre 3 fuentes (corregido bc / ERA5 crudo / PISCO-puro 2009-2019) x 2 rezagos (max-lag 0 y 2).
## Pregunta: ¿la señal de cola humeda (OR p0.90/p0.95 vs p0.50) persiste sin/con otra correccion? (percentil NO es bias-invariante).
## NO muta datos. Reporte nuevo. Referencia = mediana p0.50 (confirmada).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F6c0_M2_robustez_sesgo.md")
buf<-character(0); say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","")}

P0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
base <- P0[, .(prov,year,month,n_casos,N_ninos,prov_id,time_id,month_id,
               z_icen,z_nse_score,z_educ_sup,z_rural_prop,z_dpt3_prop,z_agua_mej_prop_prelim,z_v481_aseg)]
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))

ana   <- as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_analitico_2007_2024.parquet")))
pisco <- as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_pisco_2009_2019.parquet")))

## construir percentil intra-prov + lags 0-3 desde una grilla y fuente
make_pctl <- function(grid, tcol, pcol){
  grid<-copy(grid); setorder(grid, provcod, year, month)
  grid[, tpc := frank(get(tcol),ties.method="average")/.N, by=provcod]
  grid[, ppc := frank(get(pcol),ties.method="average")/.N, by=provcod]
  for(L in 0:3){ grid[, (paste0("tpL",L)):=shift(tpc,L), by=provcod]; grid[, (paste0("ppL",L)):=shift(ppc,L), by=provcod] }
  grid[, c("provcod","year","month",paste0("tpL",0:3),paste0("ppL",0:3)), with=FALSE]
}
src_data <- list(
  bc    = merge(base, make_pctl(ana,   "t2m_C_bc",  "precip_mm_bc"),  by.x=c("prov","year","month"), by.y=c("provcod","year","month")),
  raw   = merge(base, make_pctl(ana,   "t2m_C_raw", "precip_mm_raw"), by.x=c("prov","year","month"), by.y=c("provcod","year","month")),
  pisco = merge(base, make_pctl(pisco, "tmean",     "precip_mm"),     by.x=c("prov","year","month"), by.y=c("provcod","year","month"))
)

zterms<-c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")

fit_extract <- function(D, maxlag, src){
  tc<-paste0("tpL",0:maxlag); pcc<-paste0("ppL",0:maxlag)
  Dx<-D[complete.cases(D[,c(tc,pcc),with=FALSE])]
  if(maxlag==0){ cbt<-crossbasis(Dx$tpL0,lag=0,argvar=list(fun="ns",df=3)); cbp<-crossbasis(Dx$ppL0,lag=0,argvar=list(fun="ns",df=3)) }
  else { cbt<-crossbasis(as.matrix(Dx[,..tc]),lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2))
         cbp<-crossbasis(as.matrix(Dx[,..pcc]),lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2)) }
  nct<-ncol(cbt);ncp<-ncol(cbp)
  Dt<-as.data.table(matrix(as.numeric(cbt),ncol=nct));setnames(Dt,paste0("cbt",1:nct))
  Dp<-as.data.table(matrix(as.numeric(cbp),ncol=ncp));setnames(Dp,paste0("cbp",1:ncp))
  DD<-cbind(Dx,Dt,Dp)
  rhs<-paste(c(paste0("cbt",1:nct),paste0("cbp",1:ncp),zterms,ranef),collapse=" + ")
  m<-tryCatch(inla(as.formula(paste("n_casos ~",rhs)),family="binomial",Ntrials=N_ninos,data=DD,
       control.compute=list(dic=TRUE,waic=TRUE,config=TRUE),control.predictor=list(link=1),control.inla=list(strategy="adaptive")),
       error=function(e){say(sprintf("   [%s lag%d] ERR: %s",src,maxlag,conditionMessage(e)));NULL})
  if(is.null(m)) return(NULL)
  S<-inla.posterior.sample(400,m,selection=setNames(as.list(rep(1,ncp)),paste0("cbp",1:ncp)),verbose=FALSE)
  Mx<-sapply(S,function(s)s$latent[,1]);cf<-rowMeans(Mx);vc<-cov(t(Mx))
  at<-round(seq(0.02,0.98,0.02),2)
  cp<-crosspred(cbp,coef=cf,vcov=vc,model.link="log",at=at,cen=0.50)
  sig<-which(cp$allRRlow>1|cp$allRRhigh<1); i90<-which.min(abs(at-.9));i95<-which.min(abs(at-.95))
  data.table(source=src,maxlag=maxlag,n=nrow(DD),dic=round(m$dic$dic,1),
    OR90=round(cp$allRRfit[i90],3),IC90=sprintf("[%.3f,%.3f]",cp$allRRlow[i90],cp$allRRhigh[i90]),
    OR95=round(cp$allRRfit[i95],3),IC95=sprintf("[%.3f,%.3f]",cp$allRRlow[i95],cp$allRRhigh[i95]),
    nsig=length(sig),sig_rango=if(length(sig))sprintf("%.2f-%.2f",min(at[sig]),max(at[sig]))else "-")
}

say("# F6c-0 — robustez de M2 a la correccion de sesgo + ventana de rezago")
say("Pregunta: ¿la señal de cola humeda (OR p0.90/p0.95 vs mediana) persiste con ERA5 crudo y PISCO-puro? (percentil NO es bias-invariante: Spearman bc-raw 0.975 precip / 0.90 temp)")
say("")
res<-list()
for(src in names(src_data)) for(L in c(0,2)){
  cat(sprintf("ajustando %s lag%d...\n",src,L)); r<-fit_extract(src_data[[src]],L,src)
  if(!is.null(r)) res[[length(res)+1]]<-r
}
R<-rbindlist(res)
say("## Resultado: OR de cola humeda por fuente x rezago (referencia = mediana p0.50)")
sayp(R)
say("")
say("INTERPRETACION (auto):")
bc90<-R[source=="bc"&maxlag==2,OR90]
say(sprintf("- Corregido (primario) lag2: OR p0.90=%.3f. La señal PERSISTE si raw y pisco muestran OR>1 con IC excluyendo 1 en p0.90/p0.95.", bc90))
say("- Si raw/pisco anulan la señal -> dependeria de la correccion (artefacto); si persiste -> M2 robusto al sesgo.")
tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP)
cat(sprintf("\n[REPORTE] %s\n==== FIN robustez M2 ====\n", REP))
