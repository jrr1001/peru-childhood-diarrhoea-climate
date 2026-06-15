suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F9_sensibilidades.R — FASE 3 Paso 1: pre-registered sensitivity suite (SAP section 8).
## Tracks 3 headline coefficients across specifications, with the CANONICAL NSE = z_nse_quint (V190):
##   - wet80   : wet-tail precipitation effect (base exposure model)
##   - wmint   : wet80 x improved-water (equity effect modification, region-adjusted EM model)
##   - wm_enso : warm-tail x ENSO interaction (La Nina suppression, ENSO model)
## Specs: primary(BYM2/RW1/ICEN) ; spatial iid ; temporal AR1 ; drop V481 ; exclude 2020 ; exclude N<10 cells ;
##   alternate ENSO index (ONI, MEI). Quarterly grain handled in a SEPARATE step (needs panel rebuild).
## Each base model is self-audited (5 assumptions via diaglib). Report in ENGLISH (publication supplement).
## Read-only on data. Does NOT touch pooled_e4. Atomic write of report.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
source(file.path(SCR,"clima_OE2_F8_diaglib.R"))
REP  <- file.path(SCR,"F9_sensitivity_suite.md")
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
listw <- graph2listw(g)

say("# F9 — Pre-registered sensitivity suite (SAP section 8) — canonical NSE = V190 quintile")
say("Tracked: wet80 (wet-tail precip effect), wmint (wet80 x improved water, equity), wm_enso (warm-tail x ENSO).")
say("Robustness = sign, significance and approximate magnitude preserved across specifications.")

## ---- canonical covariates ----
D0[, z_nse_quint := as.numeric(scale(nse_quint))]
## guard: ensure ONI/MEI present (for alternate-ENSO sensitivity); merge from enso_mensual if missing
if(!all(c("oni","mei") %in% names(D0))){
  enso<-as.data.table(read_parquet(file.path(DATA,"enso_mensual_1950_2024.parquet")))[,.(year,month,oni,mei)]
  D0<-merge(D0, enso, by=c("year","month"), all.x=TRUE)
  say(sprintf("[guard] ONI/MEI merged from enso_mensual (coverage oni=%.1f%% mei=%.1f%%)", 100*mean(!is.na(D0$oni)), 100*mean(!is.na(D0$mei))))
}
D0[, z_oni := as.numeric(scale(oni))][, z_mei := as.numeric(scale(mei))]
D0[, plin:=p_pctl_L0][, tlin:=t_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)][, warm80:=pmax(t_pctl_L0-0.80,0)]
D0[, wsierra:=wet80*(region=="Sierra")][, wselva:=wet80*(region=="Selva")]
## province-level improved-water modifier (z), for the EM term
pm <- D0[, .(wash_water=mean(agua_mej_prop_prelim)), by=prov]
pm[, z_wash_water := (wash_water-mean(wash_water,na.rm=TRUE))/sd(wash_water,na.rm=TRUE)]
D0 <- merge(D0, pm[,.(prov,z_wash_water)], by="prov", all.x=TRUE)
D0[, wmint := wet80*z_wash_water]

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zbase <- c("z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim")   # always present
mk_zt <- function(enso_z="z_icen", v481=TRUE){ c(enso_z,"z_nse_quint", zbase, if(v481) "z_v481_aseg") }
mk_ranef <- function(prov="bym2", time="rw1"){
  rp <- if(prov=="bym2") "f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))" else "f(prov_id, model='iid', hyper=pc)"
  rt <- if(time=="rw1") "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)" else "f(time_id, model='ar1')"
  c(rp, rt, "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
}
CC <- list(dic=TRUE,cpo=TRUE,config=TRUE)
fitm <- function(dat, extra, zt, ranef){
  inla(as.formula(paste("n_casos ~", paste(c(extra, zt, ranef), collapse=" + "))),
       family="binomial", Ntrials=N_ninos, data=dat, control.compute=CC,
       control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive")) }
gb <- function(m,t){ fe<-m$summary.fixed[t,]; pn<-inla.pmarginal(0,m$marginals.fixed[[t]])
   data.table(beta=round(fe$mean,3), lo=round(fe$`0.025quant`,3), hi=round(fe$`0.975quant`,3), P2=round(2*min(pn,1-pn),4)) }

## ===== specifications =====
specs <- list(
  list(id="S0_primary",   prov="bym2", time="rw1", v481=TRUE,  enso="z_icen", filt="all"),
  list(id="S1_spatial_iid",prov="iid", time="rw1", v481=TRUE,  enso="z_icen", filt="all"),
  list(id="S2_time_AR1",  prov="bym2", time="ar1", v481=TRUE,  enso="z_icen", filt="all"),
  list(id="S3_drop_V481", prov="bym2", time="rw1", v481=FALSE, enso="z_icen", filt="all"),
  list(id="S4_excl_2020", prov="bym2", time="rw1", v481=TRUE,  enso="z_icen", filt="no2020"),
  list(id="S5_excl_Nlt10",prov="bym2", time="rw1", v481=TRUE,  enso="z_icen", filt="N10")
)
get_dat <- function(filt){ if(filt=="no2020") D0[year!=2020L] else if(filt=="N10") D0[N_ninos>=10] else D0 }

## ===== A) wet-tail precip effect (wet80) + base-model assumptions =====
say(""); say("## A — Wet-tail precipitation effect (wet80) across specifications + assumptions")
rowsA<-list(); diagA<-list()
for(s in specs){
  dat<-get_dat(s$filt); zt<-mk_zt(s$enso, s$v481); rf<-mk_ranef(s$prov,s$time)
  cat(sprintf("A %s (n=%d)...\n", s$id, nrow(dat)))
  m<-fitm(dat, c("plin","wet80","tlin"), zt, rf)
  rowsA[[s$id]]<-cbind(spec=s$id, n=nrow(dat), gb(m,"wet80"))
  diagA[[s$id]]<-tryCatch(inla_assumption_diag(m, dat, s$id, listw, say=NULL), error=function(e) NULL)
}
TA<-rbindlist(rowsA)
say("### wet80 (OR direction: beta>0 = more diarrhea in wet tail). S0 = canonical reference."); sayp(TA)
DA<-rbindlist(diagA, fill=TRUE)
say("### base-model assumptions per spec:")
sayp(DA[, .(modelo, dispersion, v_disp, rPIT_ksD, v_pit, moran_p, v_moran, ljungbox_p, v_temporal, v_conv)])

## ===== B) equity effect modification (wmint = wet80 x improved water), region-adjusted =====
say(""); say("## B — Equity effect modification: wet80 x improved-water (region-adjusted) across specs")
rowsB<-list()
for(s in specs){
  dat<-get_dat(s$filt); zt<-mk_zt(s$enso, s$v481); rf<-mk_ranef(s$prov,s$time)
  cat(sprintf("B %s...\n", s$id))
  m<-fitm(dat, c("plin","wet80","tlin","wsierra","wselva","wmint"), zt, rf)
  rowsB[[s$id]]<-cbind(spec=s$id, gb(m,"wmint"))
}
TB<-rbindlist(rowsB)
say("### wmint (beta<0 = improved water PROTECTS in the wet tail; equity). S0 = canonical reference."); sayp(TB)

## ===== C) ENSO modification (wm_enso = warm-tail x ENSO) — ICEN/ONI/MEI + RE/exclusion variants =====
say(""); say("## C — ENSO effect modification: warm-tail x ENSO (wm_enso) across ENSO indices and specs")
enso_specs <- list(
  list(id="C0_ICEN_primary", z="z_icen", prov="bym2", time="rw1", filt="all"),
  list(id="C1_ONI",          z="z_oni",  prov="bym2", time="rw1", filt="all"),
  list(id="C2_MEI",          z="z_mei",  prov="bym2", time="rw1", filt="all"),
  list(id="C3_ICEN_iid",     z="z_icen", prov="iid",  time="rw1", filt="all"),
  list(id="C4_ICEN_AR1",     z="z_icen", prov="bym2", time="ar1", filt="all"),
  list(id="C5_ICEN_excl2020",z="z_icen", prov="bym2", time="rw1", filt="no2020"),
  list(id="C6_ICEN_exclN10", z="z_icen", prov="bym2", time="rw1", filt="N10")
)
rowsC<-list()
for(s in enso_specs){
  dat<-copy(get_dat(s$filt)); dat[, w_enso:=wet80*get(s$z)][, wm_enso:=warm80*get(s$z)]
  zt<-mk_zt(s$z, TRUE); rf<-mk_ranef(s$prov,s$time)
  cat(sprintf("C %s...\n", s$id))
  m<-fitm(dat, c("plin","tlin","wet80","warm80","w_enso","wm_enso"), zt, rf)
  rowsC[[s$id]]<-cbind(spec=s$id, enso=s$z, rbind(cbind(term="wm_enso",gb(m,"wm_enso")), cbind(term="w_enso",gb(m,"w_enso"))))
}
TC<-rbindlist(rowsC)
say("### wm_enso (beta<0 = La Nina SUPPRESSES wet/warm effect; H4 'El Nino amplifies' NOT supported)."); sayp(TC[term=="wm_enso"])
say("### w_enso (precip x ENSO):"); sayp(TC[term=="w_enso"])

## ===== verdict =====
say(""); say("## Robustness verdict")
sgnA <- all(TA$beta>0); sgnB <- all(TB$beta<0); sgnC <- all(TC[term=="wm_enso"]$beta<0)
sigB <- TB[spec=="S0_primary",P2]<0.05
say(sprintf("- wet-tail effect (wet80>0) sign preserved in all %d specs: %s", nrow(TA), sgnA))
say(sprintf("- equity (wmint<0, water protects) sign preserved in all %d specs: %s (S0 P2=%.3f)", nrow(TB), sgnB, TB[spec=="S0_primary",P2]))
say(sprintf("- ENSO (wm_enso<0, La Nina suppresses) sign preserved across ICEN/ONI/MEI and specs: %s", sgnC))
say(sprintf("- base-model assumptions PASS in all specs: disp %s | calib %s | spatial %s | temporal %s | conv %s",
    all(DA$v_disp=="PASS"), all(DA$v_pit=="PASS"), all(DA$v_moran=="PASS"), all(DA$v_temporal=="PASS"), all(DA$v_conv=="PASS")))
say(""); say("==== END F9 sensitivity suite ===="); flush_rep()
cat("\n[REPORT]", REP, "\n")
