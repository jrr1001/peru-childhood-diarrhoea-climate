suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7_D3_core.R — D-core: series anuales + descomposicion de la tendencia (2009-2024) + supuestos.
## Descriptivo: nacional + 3-region + 6-zona (Pulgar Vidal via altitud). Descomposicion: estructura->+desarrollo->+clima.
## VALIDACION SUPUESTOS: PIT (calibracion), sobredispersion (CPO), autocorr espacial (Moran residual), temporal (ACF).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(splines); library(INLA) })
BASE <- here::here("_external_raw"); POOL<-file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data"); SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7_D3_core.md")
buf<-character(0); flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste(c(...),collapse="");cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}
num<-function(x) suppressWarnings(as.numeric(as.character(x)))

P <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
## altitud provincial (HV040) -> 6 zonas
hog<-readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%2009:2024]
pcol<-intersect(c("UBIGEO_PROV","H_PROV"),names(hog))[1]
alt<-hog[!is.na(get(pcol))&!is.na(num(HV040)), .(altitude=mean(num(HV040))), by=.(prov=as.character(get(pcol)))]; rm(hog); gc()
P<-merge(P, alt, by="prov", all.x=TRUE)
P[, zona6 := fcase(
  region=="Costa" & altitude<500, "1_Costa",
  altitude>=500 & altitude<2300 & region!="Selva", "2_Yunga",
  region=="Sierra" & altitude>=2300 & altitude<3500, "3_Quechua",
  region=="Sierra" & altitude>=3500, "4_Suni_Puna",
  region=="Selva" & altitude>=400, "5_SelvaAlta",
  region=="Selva" & altitude<400, "6_SelvaBaja",
  default="2_Yunga")]   # bordes (Costa>=2300 / Sierra<2300) -> Yunga
say("# D-core — Series anuales + descomposicion de la tendencia + supuestos")

## ===== 1) SERIES ANUALES =====
say("## 1) Series anuales (co-evolucion)")
nat<-P[, .(prev=round(100*sum(n_casos)/sum(N_ninos),2), temp=round(mean(t2m_C_bc),1), precip=round(mean(precip_mm_bc),0),
           agua=round(100*mean(agua_mej_prop_prelim),0), dpt3=round(100*mean(dpt3_prop),0),
           seguro=round(100*mean(v481_aseg),0), nse_q=round(mean(nse_quint),2), icen=round(max(icen),2)), by=year][order(year)]
say("Nacional por anio (diarrea% / temp / precip / agua% / DPT3% / seguro% / NSE-quintil / ICEN-max):")
sayp(nat)
say("3-region: prevalencia% por anio:")
sayp(dcast(P[, .(prev=round(100*sum(n_casos)/sum(N_ninos),1)), by=.(region,year)], year~region, value.var="prev"))
say("6-zona ecologica: prevalencia% por anio:")
sayp(dcast(P[, .(prev=round(100*sum(n_casos)/sum(N_ninos),1)), by=.(zona6,year)], year~zona6, value.var="prev"))

## ===== 2) DESCOMPOSICION DE LA TENDENCIA =====
say(""); say("## 2) Descomposicion: cuanto de la caida de diarrea explica el desarrollo vs el clima")
yb<-ns(P$year, df=3); P[, c("yr1","yr2","yr3"):=as.data.table(yb)]
P[, z_nse_q:=as.numeric(scale(nse_quint))]
cbp<-as.data.table(unclass(ns(P$p_pctl_L0,df=3))); setnames(cbp,c("cl1","cl2","cl3")); P<-cbind(P,cbp)
P[, prov_id:=match(prov,prov_sf$provcod)][, month_id:=month]
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
RF<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
      "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
DEV<-c("z_agua_mej_prop_prelim","z_dpt3_prop","z_v481_aseg","z_nse_q"); CLI<-c("cl1","cl2","cl3","z_icen")
fitm<-function(extra, cpo=FALSE) inla(as.formula(paste("n_casos ~ yr1+yr2+yr3 +", paste(c(extra,RF),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=P, control.compute=list(dic=TRUE,cpo=cpo,config=TRUE),
   control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))
## trend RR(year vs 2009) desde los coef de ns(year)
ypred<-predict(yb, newx=2009:2024);
trend_rr<-function(m){ cf<-m$summary.fixed[c("yr1","yr2","yr3"),"mean"]; tr<-as.numeric(ypred%*%cf); round(exp(tr-tr[1]),3) }
M0<-fitm(character(0)); M1<-fitm(DEV); M2<-fitm(c(DEV,CLI), cpo=TRUE)
tt<-data.table(year=2009:2024, M0_estructura=trend_rr(M0), M1_mas_desarrollo=trend_rr(M1), M2_mas_clima=trend_rr(M2))
say("Tendencia de diarrea RR(año vs 2009), neta de cada bloque (1=nivel 2009):")
sayp(tt)
d0<-1-tt[year==2024,M0_estructura]; d1<-1-tt[year==2024,M1_mas_desarrollo]; d2<-1-tt[year==2024,M2_mas_clima]
say(sprintf("Caida 2009->2024 neta de estructura (M0)=%.1f%% ; neta de +desarrollo (M1)=%.1f%% ; neta de +clima (M2)=%.1f%%", 100*d0,100*d1,100*d2))
say(sprintf("-> Si M1 aplana la caida (d1<<d0): el DESARROLLO explica %.0f%% de la tendencia. Clima (M2 vs M1) cambia %.1f pp -> %s",
    100*(d0-d1)/d0, 100*(d1-d2), ifelse(abs(d1-d2)<0.02,"clima NO explica la tendencia","revisar")))
sayp(M2$summary.fixed[DEV, c("mean","0.025quant","0.975quant")])

## ===== 3) VALIDACION DE SUPUESTOS =====
say(""); say("## 3) Validacion de supuestos (modelo M2)")
## PIT calibracion + CPO
pit<-M2$cpo$pit; ks<-suppressWarnings(ks.test(pit[is.finite(pit)],"punif")$statistic)
say(sprintf("  PIT (calibracion): KS vs uniforme=%.3f (cerca 0=bien calibrado) ; fallos CPO=%d ; mean log-CPO=%.4f", ks, sum(M2$cpo$failure>0,na.rm=T), mean(log(M2$cpo$cpo),na.rm=T)))
## sobredispersion: var(Pearson resid) ~ 1
fit_p<-M2$summary.fitted.values$mean; obs<-P$n_casos/P$N_ninos
pear<-(P$n_casos - P$N_ninos*fit_p)/sqrt(P$N_ninos*fit_p*(1-fit_p)); disp<-mean(pear^2,na.rm=T)
say(sprintf("  Sobredispersion: media de Pearson^2=%.2f (≈1 ok ; >>1 sobredispersion no captada)", disp))
## autocorrelacion ESPACIAL residual (Moran) -> debe ~0 tras BYM2
resid_prov<-P[, .(r=mean(n_casos - N_ninos*fit_p[.I])), by=prov]  # nota: usa indice global
rp<-P[, .(r=mean(n_casos/N_ninos - fit_p[.I])), by=prov]
rp<-rp[match(prov_sf$provcod, rp$prov)]
nb<-poly2nb(prov_sf, queen=TRUE); lw<-nb2listw(nb, style="W", zero.policy=TRUE)
mor<-tryCatch(moran.test(rp$r, lw, zero.policy=TRUE), error=function(e)NULL)
if(!is.null(mor)) say(sprintf("  Autocorr ESPACIAL residual (Moran I)=%.3f (p=%.3f) -> %s (≈0 = BYM2 capturo la estructura espacial)",
    mor$estimate[1], mor$p.value, ifelse(mor$p.value>0.05 || abs(mor$estimate[1])<0.1,"OK","residual espacial — revisar")))
## autocorrelacion TEMPORAL residual (serie nacional mensual)
rt<-P[, .(r=sum(n_casos)-sum(N_ninos*fit_p[.I])), by=.(year,month)][order(year,month)]
act<-acf(rt$r, plot=FALSE)$acf[2]
say(sprintf("  Autocorr TEMPORAL residual (ACF lag1 serie mensual)=%.3f (≈0 = estacionalidad/tendencia capturadas)", act))

say(""); say("==== FIN D-core ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
