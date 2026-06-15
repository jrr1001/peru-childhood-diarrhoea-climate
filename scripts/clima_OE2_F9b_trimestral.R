suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F9b_trimestral.R — FASE 3: sensibilidad de GRANO TRIMESTRAL (SAP seccion 8, item #7).
## Reconstruye un panel provincia-TRIMESTRE desde el panel canonico mensual y re-deriva la exposicion a
## grano trimestral (precip trimestral = suma de meses; temp = media; percentil intra-provincia), luego corre
## los 3 headlines (wet80 / wmint=agua / wm_icen) con NSE canonico z_nse_quint y auto-auditoria de supuestos.
## Compara SIGNO y SIGNIFICANCIA vs el grano mensual (las magnitudes no son directamente comparables: unidades
## de percentil distintas). NO muta datos. Reporte en INGLES (addendum del suplemento). Escritura atomica.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
source(file.path(SCR,"clima_OE2_F8_diaglib.R"))
REP  <- file.path(SCR,"F9b_quarterly_sensitivity.md")
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

M <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph")); listw<-graph2listw(g)
say("# F9b — Quarterly-grain sensitivity (SAP section 8, item 7)")
say("Headlines re-fit at province-quarter grain; compared on SIGN and SIGNIFICANCE vs the monthly primary.")

## ---- build province-quarter panel ----
M[, quarter := (month-1L)%/%3L + 1L]
zc<-function(x){ x<-as.numeric(x); (x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE) }   # z-score robusto a NA (bug #3)
raw_cov <- c("icen","nse_quint","educ_sup","rural_prop","dpt3_prop","agua_mej_prop_prelim","v481_aseg")
Q <- M[, c(list(n_casos=sum(n_casos), N_ninos=sum(N_ninos), nmonths=.N,
                precip_q=sum(precip_mm_bc, na.rm=TRUE), temp_q=mean(t2m_C_bc, na.rm=TRUE), region=region[1]),
           setNames(lapply(raw_cov, function(v) mean(get(v), na.rm=TRUE)), raw_cov)),
        by=.(prov, year, quarter)]
say(sprintf("quarterly cells: %d ; provinces: %d ; invariants check: casos=%d (32363) denom=%d (265896)",
    nrow(Q), uniqueN(Q$prov), sum(Q$n_casos), sum(Q$N_ninos)))
## quarterly exposure (within-province percentile) + ids + z-covariates
Q[, p_pctl_q := frank(precip_q, ties.method="average")/.N, by=prov]
Q[, t_pctl_q := frank(temp_q,   ties.method="average")/.N, by=prov]
Q[, plin:=p_pctl_q][, tlin:=t_pctl_q][, wet80:=pmax(p_pctl_q-0.80,0)][, warm80:=pmax(t_pctl_q-0.80,0)]
Q[, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*4L+quarter][, season_id:=quarter]
Q[, z_nse_quint:=zc(nse_quint)]
for(v in c("icen","educ_sup","rural_prop","dpt3_prop","agua_mej_prop_prelim","v481_aseg")) Q[,(paste0("z_",v)):=zc(get(v))]
Q[, wsierra:=wet80*(region=="Sierra")][, wselva:=wet80*(region=="Selva")]
Q[, w_icen:=wet80*z_icen][, wm_icen:=warm80*z_icen]
## province-level water modifier
pm<-Q[, .(ww=mean(agua_mej_prop_prelim, na.rm=TRUE)), by=prov]; pm[, z_ww:=zc(ww)]
cat(sprintf("[check] z_ww NA=%d de %d provincias ; z_agua zterms NA=%d filas\n", sum(is.na(pm$z_ww)), nrow(pm), sum(is.na(Q$z_agua_mej_prop_prelim))))
Q<-merge(Q, pm[,.(prov,z_ww)], by="prov", all.x=TRUE); Q[, wmint:=wet80*z_ww]

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zterms<-c("z_icen","z_nse_quint","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
## seasonal cyclic over 4 quarters
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(season_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
CC<-list(dic=TRUE,cpo=TRUE,config=TRUE)
fitm<-function(extra) inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin",extra,zterms,ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=Q, control.compute=CC, control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))
gb<-function(m,t){ fe<-m$summary.fixed[t,]; pn<-inla.pmarginal(0,m$marginals.fixed[[t]]); data.table(term=t, beta=round(fe$mean,3), lo=round(fe$`0.025quant`,3), hi=round(fe$`0.975quant`,3), P2=round(2*min(pn,1-pn),4)) }

say(""); say("## Headlines at quarterly grain")
cat("base...\n"); mb<-fitm(character(0))
cat("EM...\n");   me<-fitm(c("wsierra","wselva","wmint"))
cat("ENSO...\n"); mn<-fitm(c("warm80","w_icen","wm_icen"))
res<-rbind(cbind(model="base", gb(mb,"wet80")), cbind(model="EM", gb(me,"wmint")), cbind(model="ENSO", gb(mn,"wm_icen")))
res[, monthly_sign:=c("+ (sig)","- (sig)","- (sig)")]
res[, quarterly_sign:=fifelse(beta>0,"+","-")]; res[, sig:=fifelse(P2<0.05,"sig","ns")]
sayp(res)
say(""); say("## Base-model assumptions (quarterly)")
d<-inla_assumption_diag(mb, Q, "quarterly_base", listw, say=say)

say(""); say("## Verdict")
say(sprintf("- wet-tail (wet80): %s, %s", res[model=='base',quarterly_sign], res[model=='base',sig]))
say(sprintf("- equity (wmint, water protects): %s, %s", res[model=='EM',quarterly_sign], res[model=='EM',sig]))
say(sprintf("- ENSO (wm_icen, La Nina suppresses): %s, %s", res[model=='ENSO',quarterly_sign], res[model=='ENSO',sig]))
say("Note: percentile units differ between monthly and quarterly grain, so coefficient MAGNITUDES are not directly")
say("comparable; sign and significance are the robustness criteria.")
say(""); say("==== END F9b quarterly sensitivity ===="); flush_rep()
cat("\n[REPORT]", REP, "\n")
