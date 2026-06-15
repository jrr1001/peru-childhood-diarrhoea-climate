suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F10a_figdata.R — FASE 3 Paso 2 (data prep): computa los datos de las 6 figuras con modelos
## CANONICOS (z_nse_quint) y los guarda como CSV en figures/. El render TIFF (600dpi) se hace aparte.
## F1 curva exposicion-respuesta (carga lag0) ; F2 AF por provincia ; F3 forest EM (5 mods, no-aj/aj) ;
## F4 ENSO (AF por estado + pendiente wet80 por estado) ; F5 serie temporal anual ; F6 6 zonas ecologicas.
## Lee pooled_e4 SOLO-LECTURA (HV040 para altitud). NO muta datos. Escritura atomica de CSVs.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
FIG  <- file.path(CLIMA,"figures"); dir.create(FIG, showWarnings=FALSE, recursive=TRUE)
num<-function(x) suppressWarnings(as.numeric(as.character(x)))
NSAMP<-600L
wcsv<-function(dt,f){ p<-file.path(FIG,f); tmp<-paste0(p,".tmp"); fwrite(dt,tmp); if(file.exists(p))file.copy(p,paste0(p,".bak"),T); file.rename(tmp,p); cat("[saved]",f,"\n") }

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
TOT_CASOS <- sum(D0$n_casos)
cat(sprintf("panel %d filas ; casos %d\n", nrow(D0), TOT_CASOS))

## canonical covariates / exposure
D0[, z_nse_quint:=as.numeric(scale(nse_quint))]
D0[, plin:=p_pctl_L0][, tlin:=t_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)][, warm80:=pmax(t_pctl_L0-0.80,0)]
D0[, wsierra:=wet80*(region=="Sierra")][, wselva:=wet80*(region=="Selva")]
D0[, enso3 := fifelse(icen>=0.4,"El Nino", fifelse(icen<=-1.0,"La Nina","Neutral"))]
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zterms<-c("z_icen","z_nse_quint","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
CC <- list(dic=TRUE,config=TRUE)
## TODO modelo EM/ENSO incluye la base de exposicion plin+wet80+tlin (wet80 = pendiente principal cola-humeda)
fitm <- function(extra,dat=D0) inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin",extra,zterms,ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=dat, control.compute=CC, control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))

## ================= F1 (exposure-response) + F2 (province AF) + F4a (AF by ENSO): carga lag0 =================
cat("F1/F2/F4a: carga lag0 posterior...\n")
obj0 <- readRDS(file.path(DATA,"f8b_carga_lag0_nsequint.rds")); m0<-obj0$model; ncp<-obj0$ncp; nct<-obj0$nct
n<-nrow(D0); Nv<-D0$N_ninos
grid <- seq(0.02,0.98,0.02)
Qp2 <- c(D0$p_pctl_L0, 0.50, grid); Qt2 <- c(D0$t_pctl_L0, 0.50, rep(0.50,length(grid)))
cbp <- as.matrix(crossbasis(Qp2,lag=0,argvar=list(fun="ns",df=3)))
cbt <- as.matrix(crossbasis(Qt2,lag=0,argvar=list(fun="ns",df=3)))
ref_p<-cbp[n+1,]; G_p<-cbp[(n+2):(n+1+length(grid)),,drop=FALSE]; CBPd<-cbp[1:n,,drop=FALSE]
stopifnot(max(abs(ref_p-obj0$CBP_ref))<1e-9)   # sanidad: ref reconstruida == guardada
sel<-c(list(Predictor=1:n), setNames(as.list(rep(1,ncp)),paste0("cbp",1:ncp)), setNames(as.list(rep(1,nct)),paste0("cbt",1:nct)))
S<-inla.posterior.sample(NSAMP, m0, selection=sel, verbose=FALSE); nmn<-rownames(S[[1]]$latent)
ipred<-grep("^Predictor",nmn); icbp<-match(paste0("cbp",1:ncp,":1"),nmn)
LP<-sapply(S,function(s)s$latent[ipred,1]); CP<-sapply(S,function(s)s$latent[icbp,1]); if(is.null(dim(CP))) CP<-matrix(CP,nrow=ncp)
## F1: RR(grid) vs ref(0.50)
logRR <- (G_p - matrix(ref_p,length(grid),ncp,byrow=TRUE)) %*% CP    # grid x NSAMP
RR <- exp(logRR)
fig1<-data.table(pctl=grid, RR=rowMeans(RR), lo=apply(RR,1,quantile,.025), hi=apply(RR,1,quantile,.975))
wcsv(fig1,"fig1_exposure_response.csv")
## F2: AF por provincia (precip)
bP <- (CBPd - matrix(ref_p,n,ncp,byrow=TRUE)) %*% CP
AN_p <- Nv*(plogis(LP) - plogis(LP - bP))     # n x NSAMP
prov_idx <- split(1:n, D0$prov)
f2 <- rbindlist(lapply(names(prov_idx), function(pr){ ii<-prov_idx[[pr]]; tt<-colSums(AN_p[ii,,drop=FALSE]); cs<-sum(D0$n_casos[ii])
   data.table(prov=pr, cases=cs, AN=mean(tt), AF_pct=100*mean(tt)/cs, AF_lo=100*quantile(tt,.025)/cs, AF_hi=100*quantile(tt,.975)/cs) }))
wcsv(f2,"fig2_province_af.csv")
## F4a: AF por estado ENSO
ens_idx<-split(1:n, D0$enso3)
f4a<-rbindlist(lapply(names(ens_idx), function(e){ ii<-ens_idx[[e]]; tt<-colSums(AN_p[ii,,drop=FALSE]); cs<-sum(D0$n_casos[ii])
   data.table(enso=e, cases=cs, AN=mean(tt), AF_pct=100*mean(tt)/cs, AF_lo=100*quantile(tt,.025)/cs, AF_hi=100*quantile(tt,.975)/cs) }))
wcsv(f4a,"fig4a_af_by_enso.csv")

## ================= F3 (EM forest, 5 modifiers, unadjusted + region-adjusted) =================
cat("F3: EM forest...\n")
hog<-readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%2009:2024]
pcol<-intersect(c("UBIGEO_PROV","H_PROV"),names(hog))[1]
alt<-hog[!is.na(get(pcol))&!is.na(num(HV040)), .(altitude=mean(num(HV040))), by=.(prov=as.character(get(pcol)))]; rm(hog); gc()
pm<-D0[, .(wash_water=mean(agua_mej_prop_prelim), wash_san=mean(san_mej_prop_prelim), nse=mean(nse_quint), rural=mean(rural_prop)), by=prov]
pm<-merge(pm, alt, by="prov", all.x=TRUE)
zc<-function(x){x<-as.numeric(x);(x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE)}
for(v in c("wash_water","wash_san","nse","rural","altitude")) pm[,(paste0("z_",v)):=zc(get(v))]
D0<-merge(D0, pm[,c("prov",paste0("z_",c("wash_water","wash_san","nse","rural","altitude"))),with=FALSE], by="prov", all.x=TRUE)
getb<-function(m){ fe<-m$summary.fixed["wmint",]; pn<-inla.pmarginal(0,m$marginals.fixed[["wmint"]])
   c(b=fe$mean,lo=fe$`0.025quant`,hi=fe$`0.975quant`,p2=2*min(pn,1-pn)) }
mods<-c("wash_water","wash_san","nse","rural","altitude")
labmap<-c(wash_water="Improved water",wash_san="Improved sanitation",nse="Wealth (V190)",rural="Rural",altitude="Altitude")
f3<-rbindlist(lapply(mods, function(md){ D0[, wmint:=wet80*get(paste0("z_",md))]
   cat(sprintf("  EM %s...\n",md)); mu<-fitm("wmint"); ma<-fitm(c("wsierra","wselva","wmint"))
   bu<-getb(mu); ba<-getb(ma)
   data.table(modifier=labmap[md], key_var=md,
     beta_unadj=bu["b"], lo_unadj=bu["lo"], hi_unadj=bu["hi"], P2_unadj=bu["p2"],
     beta_adj=ba["b"], lo_adj=ba["lo"], hi_adj=ba["hi"], P2_adj=ba["p2"]) }))
wcsv(f3,"fig3_em_forest.csv")

## ================= F4b (wet80 absolute slope by ENSO state, C3) =================
cat("F4b: wet80 slope by ENSO state...\n")
D0[, w_calido:=wet80*(enso3=="El Nino")][, w_frio:=wet80*(enso3=="La Nina")]
mc3<-fitm(c("warm80","w_calido","w_frio"))
Sc<-inla.posterior.sample(NSAMP, mc3, selection=list(wet80=1,w_calido=1,w_frio=1), verbose=FALSE)
Mx<-sapply(Sc,function(s)s$latent[,1]); base<-Mx[1,]; cal<-base+Mx[2,]; fri<-base+Mx[3,]
f4b<-data.table(state=c("Neutral","El Nino","La Nina"),
   slope=c(mean(base),mean(cal),mean(fri)),
   lo=c(quantile(base,.025),quantile(cal,.025),quantile(fri,.025)),
   hi=c(quantile(base,.975),quantile(cal,.975),quantile(fri,.975)))
wcsv(f4b,"fig4b_wet80_slope_by_enso.csv")

## ================= F5 (annual temporal series) =================
cat("F5: annual series...\n")
f5 <- D0[, .(prev=100*sum(n_casos)/sum(N_ninos),
             temp=weighted.mean(t2m_C_bc, N_ninos, na.rm=TRUE),
             water=100*weighted.mean(agua_mej_prop_prelim, N_ninos, na.rm=TRUE),
             insurance=100*weighted.mean(v481_aseg, N_ninos, na.rm=TRUE),
             dpt3=100*weighted.mean(dpt3_prop, N_ninos, na.rm=TRUE)), by=year][order(year)]
wcsv(f5,"fig5_annual_series.csv")

## ================= F6 (6 ecological zones, Pulgar Vidal via altitude — D3 definition) =================
cat("F6: ecological zones...\n")
pz <- unique(D0[,.(prov,region)]); pz<-merge(pz, alt, by="prov", all.x=TRUE)
pz[, zona6 := fcase(
  region=="Costa" & altitude<500, "1_Coast",
  altitude>=500 & altitude<2300 & region!="Selva", "2_Yunga",
  region=="Sierra" & altitude>=2300 & altitude<3500, "3_Quechua",
  region=="Sierra" & altitude>=3500, "4_Suni_Puna",
  region=="Selva" & altitude>=400, "5_High_jungle",
  region=="Selva" & altitude<400, "6_Low_jungle",
  default="2_Yunga")]
## prevalencia por zona (para anotacion de figura)
zprev<-D0[, .(prev=100*sum(n_casos)/sum(N_ninos), N=sum(N_ninos)), by=.(prov)]
pz<-merge(pz, zprev, by="prov", all.x=TRUE)
wcsv(pz,"fig6_zones.csv")
zsum<-pz[, .(n_prov=.N, alt_med=round(median(altitude),0)), by=zona6][order(zona6)]
fwrite(zsum, file.path(FIG,"fig6_zones_summary.csv"))

cat("\n==== END F10a figure data prep ====\n")
cat("[OUT]", FIG, "\n")
