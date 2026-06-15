suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F8b_fix_nse.R — FASE 1 (1b): FIX del indice de riqueza (NSE).
## Problema (verificado en Paso 0): nse_score = media ponderada de V191 (factor score), NO comparable
##   entre rondas ENDES (2009-17 en unidades crudas ~1e5, 2013 ~ -2.7e5/rango +-1.7M, 2018-24 estandarizado ~+-1).
##   z_nse_score (pooled) queda dominado por heterogeneidad de escala -> covariable corrupto en los zterms de
##   carga/EM/ENSO. Solucion robusta: usar nse_quint = media ponderada de V190 (quintil 1-5), comparable por
##   construccion y completo (100%). Sensibilidad: nse_score z-estandarizado DENTRO de cada anio.
## Accion: re-correr carga lag0/lag2 + EM headline + ENSO C1 con z_nse_quint; comparar headlines vs publicados;
##   re-auditar supuestos (deben seguir PASS); correr sensibilidad. NO muta datos. Lee pooled_e4 SOLO-LECTURA
##   (HV040 para el modificador altitud del EM, igual que el original). Escritura atomica del reporte + modelos nuevos.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(dlnm); library(INLA) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
source(file.path(SCR,"clima_OE2_F8_diaglib.R"))
REP  <- file.path(SCR,"F8b_fix_nse.md")
NSAMP<- 400L
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}
num<-function(x) suppressWarnings(as.numeric(as.character(x)))
qci<-function(v) c(mean=mean(v), lo=unname(quantile(v,.025)), hi=unname(quantile(v,.975)))

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
listw <- graph2listw(g)
TOT_CASOS <- sum(D0$n_casos)
say("# F8b — Fix NSE (V191 factor corrupto -> V190 quintil) + re-corrida y re-auditoria")

## ===== 0) construir NSE corregido + verificar =====
say(""); say("## 0 — Construccion y verificacion de NSE corregido")
say(sprintf("NA: nse_score=%d  nse_quint=%d (de %d filas)", sum(is.na(D0$nse_score)), sum(is.na(D0$nse_quint)), nrow(D0)))
D0[, z_nse_quint := as.numeric(scale(nse_quint))]                              # PRIMARIO (V190 quintil, pooled-z)
D0[, z_nse_score_wyr := as.numeric(scale(nse_score)), by=year]                 # SENSIBILIDAD (V191 z intra-anio)
D0[is.na(z_nse_score_wyr), z_nse_score_wyr := 0]                               # imputar pocos NA a la media
say(sprintf("z_nse_quint: media=%.3f sd=%.3f rango[%.2f,%.2f] NA=%d",
    mean(D0$z_nse_quint), sd(D0$z_nse_quint), min(D0$z_nse_quint), max(D0$z_nse_quint), sum(is.na(D0$z_nse_quint))))
## correlacion entre el quintil corregido y el score viejo (esperado: positiva pero imperfecta)
say(sprintf("cor(nse_quint, nse_score) pooled = %.3f (Spearman %.3f) ; cor(z_nse_quint, z_nse_score original) = %.3f",
    cor(D0$nse_quint, D0$nse_score, use="complete.obs"),
    cor(D0$nse_quint, D0$nse_score, use="complete.obs", method="spearman"),
    cor(D0$z_nse_quint, D0$z_nse_score, use="complete.obs")))

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
CC <- list(dic=TRUE,waic=TRUE,cpo=TRUE,config=TRUE)
zterms_with <- function(nse_term) c("z_icen", nse_term, "z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")

## ===== 1) CARGA atribuible con NSE corregido (z_nse_quint) =====
build_fit <- function(maxlag, nse_term, dat){
  cp<-paste0("p_pctl_L",0:maxlag); ct<-paste0("t_pctl_L",0:maxlag)
  Qp<-as.matrix(dat[,..cp]); Qt<-as.matrix(dat[,..ct]); n<-nrow(dat)
  Qp2<-rbind(Qp, matrix(0.5,1,maxlag+1)); Qt2<-rbind(Qt, matrix(0.5,1,maxlag+1))
  if(maxlag==0){ cb_p<-crossbasis(Qp2[,1],lag=0,argvar=list(fun="ns",df=3)); cb_t<-crossbasis(Qt2[,1],lag=0,argvar=list(fun="ns",df=3)) }
  else { cb_p<-crossbasis(Qp2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2))
         cb_t<-crossbasis(Qt2,lag=maxlag,argvar=list(fun="ns",df=3),arglag=list(fun="ns",df=2)) }
  CBP<-as.matrix(cb_p); CBT<-as.matrix(cb_t)
  CBP_ref<-CBP[n+1,]; CBT_ref<-CBT[n+1,]; CBPd<-CBP[1:n,,drop=FALSE]; CBTd<-CBT[1:n,,drop=FALSE]
  ncp<-ncol(CBPd); nct<-ncol(CBTd); DD<-copy(dat)
  for(k in 1:ncp) DD[, (paste0("cbp",k)):=CBPd[,k]]
  for(k in 1:nct) DD[, (paste0("cbt",k)):=CBTd[,k]]
  rhs<-paste(c(paste0("cbt",1:nct),paste0("cbp",1:ncp),zterms_with(nse_term),ranef),collapse=" + ")
  m<-inla(as.formula(paste("n_casos ~",rhs)),family="binomial",Ntrials=N_ninos,data=DD,
          control.compute=CC,control.predictor=list(link=1,compute=TRUE),control.inla=list(strategy="adaptive"))
  list(m=m, DD=DD, CBPd=CBPd, CBP_ref=CBP_ref, CBTd=CBTd, CBT_ref=CBT_ref, ncp=ncp, nct=nct)
}
attrib_tot <- function(fit){    # devuelve totales AF precip/temp/conjunto + splits region/enso (lista)
  m<-fit$m; n<-nrow(fit$DD); Nv<-fit$DD$N_ninos
  sel<-c(list(Predictor=1:n), setNames(as.list(rep(1,fit$ncp)),paste0("cbp",1:fit$ncp)),
                              setNames(as.list(rep(1,fit$nct)),paste0("cbt",1:fit$nct)))
  S<-inla.posterior.sample(NSAMP, m, selection=sel, verbose=FALSE)
  nmn<-rownames(S[[1]]$latent)
  ipred<-grep("^Predictor",nmn); icbp<-match(paste0("cbp",1:fit$ncp,":1"),nmn); icbt<-match(paste0("cbt",1:fit$nct,":1"),nmn)
  LP<-sapply(S,function(s)s$latent[ipred,1]); CP<-sapply(S,function(s)s$latent[icbp,1]); CT<-sapply(S,function(s)s$latent[icbt,1])
  if(is.null(dim(CP))) CP<-matrix(CP,nrow=fit$ncp); if(is.null(dim(CT))) CT<-matrix(CT,nrow=fit$nct)
  bP<-(fit$CBPd - matrix(fit$CBP_ref,n,fit$ncp,byrow=TRUE)) %*% CP
  bT<-(fit$CBTd - matrix(fit$CBT_ref,n,fit$nct,byrow=TRUE)) %*% CT
  p<-plogis(LP); AN_p<-Nv*(p-plogis(LP-bP)); AN_t<-Nv*(p-plogis(LP-bT)); AN_j<-Nv*(p-plogis(LP-bP-bT))
  af<-function(AN){ tot<-colSums(AN); c(AF=100*mean(tot)/TOT_CASOS, lo=100*quantile(tot,.025)/TOT_CASOS, hi=100*quantile(tot,.975)/TOT_CASOS, AN=mean(tot)) }
  list(precip=af(AN_p), temp=af(AN_t), conj=af(AN_j), AN_p=AN_p, DD=fit$DD)
}

say(""); say("## 1 — Carga atribuible con z_nse_quint (vs publicado con z_nse_score)")
pub <- list(l0=c(precip=2.23, conj=4.28), l2=c(precip=3.03, conj=7.58))
carga_cmp <- list()
for(L in c(0,2)){
  cat(sprintf("carga lag%d (z_nse_quint)...\n",L)); t0<-Sys.time()
  fit<-build_fit(L, "z_nse_quint", D0)
  saveRDS(list(model=fit$m, CBP_ref=fit$CBP_ref, CBT_ref=fit$CBT_ref, ncp=fit$ncp, nct=fit$nct),
          file.path(DATA,sprintf("f8b_carga_lag%d_nsequint.rds",L)))
  at<-attrib_tot(fit)
  say(sprintf("### lag%d (DIC=%.1f, %.1f min, n=%d)", L, fit$m$dic$dic, as.numeric(difftime(Sys.time(),t0,units="mins")), nrow(fit$DD)))
  say(sprintf("  AF precip   : %.2f%% [%.2f,%.2f] (publicado %.2f%%)  Delta=%.2f pp", at$precip["AF"],at$precip["lo"],at$precip["hi"], pub[[paste0("l",L)]]["precip"], at$precip["AF"]-pub[[paste0("l",L)]]["precip"]))
  say(sprintf("  AF conjunto : %.2f%% [%.2f,%.2f] (publicado %.2f%%)  Delta=%.2f pp", at$conj["AF"],at$conj["lo"],at$conj["hi"], pub[[paste0("l",L)]]["conj"], at$conj["AF"]-pub[[paste0("l",L)]]["conj"]))
  ## split por region/ENSO (precip)
  DD<-at$DD; DD[, enso := fifelse(icen>=0.4,"ElNino_costero", fifelse(icen<=-1.0,"LaNina_costera","Neutro"))]
  rl<-split(1:nrow(DD), DD$region); rr<-rbindlist(lapply(names(rl), function(r){ tt<-colSums(at$AN_p[rl[[r]],,drop=FALSE]); cs<-sum(DD$n_casos[rl[[r]]]); data.table(region=r, AN=round(mean(tt)), AF_pct=round(100*mean(tt)/cs,2)) }))
  say("  precip por region (corregido):"); sayp(rr[order(-AN)])
  el<-split(1:nrow(DD), DD$enso); ee<-rbindlist(lapply(names(el), function(r){ tt<-colSums(at$AN_p[el[[r]],,drop=FALSE]); cs<-sum(DD$n_casos[el[[r]]]); data.table(enso=r, AN=round(mean(tt)), AF_pct=round(100*mean(tt)/cs,2)) }))
  say("  precip por ENSO (corregido):"); sayp(ee[order(-AF_pct)])
  if(L==0) carga_cmp$diag <- inla_assumption_diag(fit$m, fit$DD, "carga_lag0_nsequint", listw, say=say)
}

## ===== 2) EM Bloque A con NSE corregido (wash_water + nse + altitud, ajustados por region) =====
say(""); say("## 2 — EM Bloque A con NSE corregido (modificadores ajustados por region)")
## modificadores provinciales
hog<-readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%2009:2024]
pcol<-intersect(c("UBIGEO_PROV","H_PROV"),names(hog))[1]
alt<-hog[!is.na(get(pcol)) & !is.na(num(HV040)), .(altitude=mean(num(HV040))), by=.(prov=as.character(get(pcol)))]
rm(hog); gc()
pm<-D0[, .(wash_water=mean(agua_mej_prop_prelim), nse_q=mean(nse_quint), rural=mean(rural_prop)), by=prov]
pm<-merge(pm, alt, by="prov", all.x=TRUE)
zc<-function(x){ x<-as.numeric(x); (x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE) }
for(v in c("wash_water","nse_q","rural","altitude")) pm[, (paste0("z_",v)):=zc(get(v))]
D0<-merge(D0, pm[,c("prov",paste0("z_",c("wash_water","nse_q","rural","altitude"))),with=FALSE], by="prov", all.x=TRUE)
D0[, wet80:=pmax(p_pctl_L0-0.80,0)][, plin:=p_pctl_L0][, tlin:=t_pctl_L0]
D0[, wsierra:=wet80*(region=="Sierra")][, wselva:=wet80*(region=="Selva")]
emfit<-function(modz){ D0[, wmint:=wet80*get(modz)]
  inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin","wsierra","wselva","wmint",zterms_with("z_nse_quint"),ranef),collapse=" + "))),
    family="binomial", Ntrials=N_ninos, data=D0, control.compute=CC, control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive")) }
getb<-function(m,t){ fe<-m$summary.fixed[t,]; pn<-inla.pmarginal(0,m$marginals.fixed[[t]]); c(mean=fe$mean,lo=fe$`0.025quant`,hi=fe$`0.975quant`,p2=2*min(pn,1-pn)) }
em_pub<-list(wash_water=c(b=-0.385,p2=0.026), altitude=c(b=-1.167,p2=0.003), nse=c(b=0.015,p2=0.937))
em_rows<-list(); mEM_primary<-NULL
for(md in c("wash_water","altitude","nse_q")){
  cat(sprintf("EM %s (NSE corregido)...\n",md)); m<-emfit(paste0("z_",md)); if(md=="wash_water") mEM_primary<-m
  b<-getb(m,"wmint"); key<-ifelse(md=="nse_q","nse",md)
  em_rows[[md]]<-data.table(modificador=md, beta_corr=round(b["mean"],3), IC=sprintf("[%.3f,%.3f]",b["lo"],b["hi"]),
     P2_corr=round(b["p2"],4), beta_pub=em_pub[[key]]["b"], P2_pub=em_pub[[key]]["p2"], Delta_beta=round(b["mean"]-em_pub[[key]]["b"],3))
}
sayp(rbindlist(em_rows))
say("EM headline (wash_water) supuestos con NSE corregido:")
em_diag <- inla_assumption_diag(mEM_primary, D0, "EM_wash_nsequint", listw, say=say)

## ===== 3) ENSO Bloque C — C1 con NSE corregido =====
say(""); say("## 3 — ENSO Bloque C C1 con NSE corregido")
D0[, warm80:=pmax(t_pctl_L0-0.80,0)][, w_icen:=wet80*z_icen][, wm_icen:=warm80*z_icen]
cat("ENSO C1 (NSE corregido)...\n")
mEN<-inla(as.formula(paste("n_casos ~", paste(c("plin","tlin","wet80","warm80","w_icen","wm_icen",zterms_with("z_nse_quint"),ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=D0, control.compute=CC, control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))
en_pub<-c(wet80=0.618, warm80=0.697, w_icen=0.454, wm_icen=-0.410)
en_rows<-rbindlist(lapply(c("wet80","warm80","w_icen","wm_icen"), function(t){ fe<-mEN$summary.fixed[t,]
   data.table(term=t, beta_corr=round(fe$mean,3), IC=sprintf("[%.3f,%.3f]",fe$`0.025quant`,fe$`0.975quant`), beta_pub=en_pub[t], Delta=round(fe$mean-en_pub[t],3)) }))
sayp(en_rows)
en_diag <- inla_assumption_diag(mEN, D0, "ENSO_C1_nsequint", listw, say=say)

## ===== 4) SENSIBILIDAD: V191 z intra-anio (z_nse_score_wyr) — carga lag0 + EM wash_water =====
say(""); say("## 4 — Sensibilidad: NSE = V191 z-intra-anio (z_nse_score_wyr)")
cat("carga lag0 (sensibilidad)...\n"); fit_s<-build_fit(0, "z_nse_score_wyr", D0); at_s<-attrib_tot(fit_s)
say(sprintf("  carga lag0 AF precip = %.2f%% [%.2f,%.2f] ; conjunto = %.2f%% [%.2f,%.2f]",
    at_s$precip["AF"],at_s$precip["lo"],at_s$precip["hi"], at_s$conj["AF"],at_s$conj["lo"],at_s$conj["hi"]))
cat("EM wash_water (sensibilidad)...\n")
D0[, wmint:=wet80*z_wash_water]
mEM_s<-inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin","wsierra","wselva","wmint",zterms_with("z_nse_score_wyr"),ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=D0, control.compute=list(config=TRUE), control.predictor=list(link=1), control.inla=list(strategy="adaptive"))
bs<-getb(mEM_s,"wmint"); say(sprintf("  EM wash_water wmint = %.3f [%.3f,%.3f] P2=%.4f", bs["mean"],bs["lo"],bs["hi"],bs["p2"]))

## ===== 5) RESUMEN + VEREDICTO =====
say(""); say("## 5 — Resumen supuestos (modelos corregidos) + veredicto de movimiento")
sayp(rbindlist(list(carga_cmp$diag, em_diag, en_diag), fill=TRUE)[, .(modelo,dispersion,v_disp,rPIT_ksD,v_pit,moran_p,v_moran,ljungbox_p,v_temporal,v_conv)])
say("")
say("Interpretacion de movimiento de headlines: ver tablas seccion 1-3 (columnas Delta).")
say(""); say("==== FIN F8b ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
