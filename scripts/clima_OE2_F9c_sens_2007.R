suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F9c_sens_2007.R — SENSIBILIDAD: extender ventana primaria a 2007-2024 (maxima extension
## climaticamente factible; ERA5-Land/CHIRPS empiezan 2007). Construye un panel prov-mes 2007-2024
## SELF-CONTAINED (replicando OE1/F5; NO toca artefactos canonicos), corre los 3 headlines (wet80/wmint/wm_icen)
## con NSE canonico z_nse_quint, y compara SIGNO/SIGNIFICANCIA/magnitud vs el primario 2009-2024.
## Read-only sobre pooled_e4. na.rm en TODAS las agregaciones. Reporte INGLES. Escritura atomica de su panel.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(INLA) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
source(file.path(SCR,"clima_OE2_F8_diaglib.R"))
REP  <- file.path(SCR,"F9c_window_2007_2024.md"); OUTP<-file.path(DATA,"f9c_panel_2007_2024.parquet")
YMIN<-2007L; YMAX<-2024L
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}
as_code<-function(x) suppressWarnings(as.integer(as.character(x)))
norm6<-function(x) ifelse(is.na(x),NA_character_,ifelse(nchar(x)==5L,paste0("0",x),x))

say("# F9c — Primary-window sensitivity: 2007-2024 (maximal climate-feasible extension)")
say("Headlines (wet80, wmint=water, wm_icen=ENSO) re-fit on 2007-2024 with canonical NSE (V190); compared to 2009-2024.")

## ---------- geo D-extendida ----------
hog <- readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%YMIN:YMAX]
hog_geo <- hog[, .(HHID, survey_year, H_PROV=if("UBIGEO_PROV"%in%names(.SD))UBIGEO_PROV else NA_character_,
                   H_UB=if("UBIGEO"%in%names(.SD))UBIGEO else NA_character_)]
## ---------- outcome desde nm5 ----------
nm5 <- readRDS(file.path(POOL,"nino_menor5_pool_2004_2024.rds")); setDT(nm5); nm5<-nm5[survey_year%in%YMIN:YMAX]
nm5[, ent_year:=floor((V008-1L)/12L)+1900L][, ent_month:=((V008-1L)%%12L)+1L]; nm5<-nm5[ent_year%in%YMIN:YMAX]
nm5[, prov:=NA_character_]
if("UBIGEO"%in%names(nm5)) nm5[survey_year>=2018L & !is.na(UBIGEO) & nchar(UBIGEO)%in%c(5L,6L), prov:=substr(norm6(UBIGEO),1L,4L)]
nm5[, rid:=.I]; mg<-merge(nm5[,.(rid,survey_year,hh=HHID_efectivo)],hog_geo,by.x=c("hh","survey_year"),by.y=c("HHID","survey_year"),all.x=TRUE,sort=FALSE); setorder(mg,rid)
nm5[, H_PROV:=mg$H_PROV][, H_UB:=mg$H_UB][, rid:=NULL]
nm5[is.na(prov)&!is.na(H_PROV), prov:=H_PROV]; nm5[is.na(prov)&!is.na(H_UB)&nchar(H_UB)%in%c(5L,6L), prov:=substr(norm6(H_UB),1L,4L)]
nm5[, w:=V005/1e6]
say(sprintf("nm5 2007-2024 con prov: %.1f%% ; ninos=%d", 100*mean(!is.na(nm5$prov)), nrow(nm5)))
g <- nm5[!is.na(prov)&!is.na(H11)]
OUTC <- g[, .(N_ninos=.N, n_casos=sum(H11==2)), by=.(prov, year=ent_year, month=ent_month)]

## ---------- covariables prov-año (nm5, ponderadas V005, na.rm) ----------
nm5[, dpt3:=fifelse(is.na(H7),NA_integer_,as.integer(as_code(H7)%in%1:3))][, polio3:=fifelse(is.na(H8),NA_integer_,as.integer(as_code(H8)%in%1:3))]
nm5[, e_sup:=fifelse(is.na(V106),NA_integer_,as.integer(as_code(V106)==3))][, rural:=fifelse(is.na(V025),NA_integer_,as.integer(as_code(V025)==2))]
covy <- nm5[!is.na(prov), .(nse_quint=weighted.mean(as.numeric(V190),w,na.rm=TRUE),
   educ_sup=weighted.mean(e_sup,w,na.rm=TRUE), rural_prop=weighted.mean(rural,w,na.rm=TRUE),
   dpt3_prop=weighted.mean(dpt3,w,na.rm=TRUE)), by=.(prov, ent_year)]
## ---------- WASH prov-año (hogar JMP prelim) + recuperado 2020 ----------
agua_impr<-c(11L,12L,13L,21L,41L,51L,61L,71L); agua_unim<-c(22L,42L,43L,96L)
san_impr<-c(11L,12L,21L,22L); san_unim<-c(23L,24L,31L,32L,96L)
hog[, hw:=HV005/1e6]
hog[, agua_mej:=fifelse(as_code(HV201)%in%agua_impr,1L,fifelse(as_code(HV201)%in%agua_unim,0L,NA_integer_))]
hog[, san_mej :=fifelse(as_code(HV205)%in%san_impr,1L,fifelse(as_code(HV205)%in%san_unim,0L,NA_integer_))]
washy <- hog[!is.na(UBIGEO_PROV), .(agua_mej_prop_prelim=weighted.mean(agua_mej,hw,na.rm=TRUE),
   san_mej_prop_prelim=weighted.mean(san_mej,hw,na.rm=TRUE)), by=.(prov=UBIGEO_PROV, ent_year=survey_year)]
w20 <- as.data.table(read_parquet(file.path(DATA,"wash_2020_recuperado_prov.parquet")))
washy <- merge(washy, w20[,.(prov,ent_year,agua_r=agua_mej_prop_recup,san_r=san_mej_prop_recup)], by=c("prov","ent_year"), all.x=TRUE)
washy[ent_year==2020L & !is.na(agua_r), `:=`(agua_mej_prop_prelim=agua_r, san_mej_prop_prelim=san_r)][, c("agua_r","san_r"):=NULL]
covy <- merge(covy, washy, by=c("prov","ent_year"), all.x=TRUE)
## ---------- V481 (mujer via CASEID) ----------
nm5_v <- nm5[!is.na(prov), .(CASEID, survey_year, prov, ent_year, w)]
muj <- readRDS(file.path(POOL,"mujer_pool_2004_2024.rds")); setDT(muj); muj<-muj[survey_year%in%YMIN:YMAX]
mv <- merge(nm5_v, muj[,.(CASEID,survey_year,aseg=as_code(V481))], by=c("CASEID","survey_year"), all.x=TRUE)
V481y <- mv[!is.na(aseg), .(v481_aseg=weighted.mean(aseg==1,w,na.rm=TRUE)), by=.(prov,ent_year)]
covy <- merge(covy, V481y, by=c("prov","ent_year"), all.x=TRUE)
## ---------- altitud (HV040 media prov) ----------
alt <- hog[!is.na(UBIGEO_PROV)&!is.na(as_code(HV040)), .(altitude=mean(as_code(HV040),na.rm=TRUE)), by=.(prov=UBIGEO_PROV)]
rm(nm5, hog, muj, mv, hog_geo, g); gc()

## ---------- clima 2007-2024 + percentiles intra-prov (igual que F6c0 stage1, grilla 2007-2024) ----------
cli <- as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_analitico_2007_2024.parquet"))); setnames(cli,"provcod","prov")
cli <- cli[year%in%YMIN:YMAX]
cli[, p_pctl_L0 := frank(precip_mm_bc, ties.method="average")/.N, by=prov]
cli[, t_pctl_L0 := frank(t2m_C_bc,    ties.method="average")/.N, by=prov]
enso <- as.data.table(read_parquet(file.path(DATA,"enso_mensual_1950_2024.parquet")))[,.(year,month,icen,oni)]
reg  <- unique(as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))[,.(prov,region)])

## ---------- MERGE panel ----------
P <- merge(OUTC, cli[,.(prov,year,month,p_pctl_L0,t_pctl_L0)], by=c("prov","year","month"), all.x=TRUE)
P <- merge(P, enso, by=c("year","month"), all.x=TRUE)
P <- merge(P, covy, by.x=c("prov","year"), by.y=c("prov","ent_year"), all.x=TRUE)
P <- merge(P, alt, by="prov", all.x=TRUE)
P <- merge(P, reg, by="prov", all.x=TRUE)
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g4 <- inla.read.graph(file.path(SCR,"prov_196.graph")); listw<-graph2listw(g4)
P <- P[!is.na(prov) & prov %in% prov_sf$provcod & !is.na(p_pctl_L0) & !is.na(region)]
say(sprintf("panel 2007-2024: %d celdas ; ninos=%d casos=%d ; 2007-08 celdas=%d (ninos=%d)",
    nrow(P), sum(P$N_ninos), sum(P$n_casos), P[year<2009,.N], P[year<2009,sum(N_ninos)]))
say(sprintf("[invariant] 2009-2024 subset: ninos=%d casos=%d (debe ~265896/32363 -> build fiel)",
    P[year>=2009,sum(N_ninos)], P[year>=2009,sum(n_casos)]))

## ---------- ids, z-covariables, exposicion ----------
zc<-function(x){x<-as.numeric(x);(x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE)}
P[, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2007L)*12L+month][, month_id:=month]
P[, plin:=p_pctl_L0][, tlin:=t_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)][, warm80:=pmax(t_pctl_L0-0.80,0)]
P[, wsierra:=wet80*(region=="Sierra")][, wselva:=wet80*(region=="Selva")]
P[, z_nse_quint:=zc(nse_quint)][, z_icen:=zc(icen)][, z_educ_sup:=zc(educ_sup)][, z_rural_prop:=zc(rural_prop)]
P[, z_dpt3_prop:=zc(dpt3_prop)][, z_agua_mej_prop_prelim:=zc(agua_mej_prop_prelim)][, z_v481_aseg:=zc(v481_aseg)]
P[, w_icen:=wet80*z_icen][, wm_icen:=warm80*z_icen]
pm<-P[, .(ww=mean(agua_mej_prop_prelim,na.rm=TRUE)), by=prov]; pm[, z_ww:=zc(ww)]
P<-merge(P, pm[,.(prov,z_ww)], by="prov", all.x=TRUE); P[, wmint:=wet80*z_ww]
## imputar pocos NA de zterms a 0 (media) para que INLA use todas las celdas
for(zz in c("z_nse_quint","z_icen","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg","wmint","w_icen","wm_icen"))
  P[is.na(get(zz)), (zz):=0]
say(sprintf("[check] NA por columna clave: nse_quint=%d agua=%d v481=%d altitude=%d", sum(is.na(P$nse_quint)),sum(is.na(P$agua_mej_prop_prelim)),sum(is.na(P$v481_aseg)),sum(is.na(P$altitude))))
tmp<-paste0(OUTP,".tmp"); write_parquet(P,tmp); if(file.exists(OUTP))file.copy(OUTP,paste0(OUTP,".bak"),T); file.rename(tmp,OUTP)

## ---------- modelos ----------
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zterms<-c("z_icen","z_nse_quint","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
ranef<-c("f(prov_id, model='bym2', graph=g4, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
CC<-list(dic=TRUE,cpo=TRUE,config=TRUE)
fitm<-function(extra) inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin",extra,zterms,ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=P, control.compute=CC, control.predictor=list(link=1,compute=TRUE), control.inla=list(strategy="adaptive"))
gb<-function(m,t){fe<-m$summary.fixed[t,];pn<-inla.pmarginal(0,m$marginals.fixed[[t]]);data.table(term=t,beta=round(fe$mean,3),lo=round(fe$`0.025quant`,3),hi=round(fe$`0.975quant`,3),P2=round(2*min(pn,1-pn),4))}
say(""); say("## Headlines on 2007-2024 vs 2009-2024 primary")
cat("base...\n"); mb<-fitm(character(0)); cat("EM...\n"); me<-fitm(c("wsierra","wselva","wmint")); cat("ENSO...\n"); mn<-fitm(c("warm80","w_icen","wm_icen"))
res<-rbind(cbind(model="base(wet80)",gb(mb,"wet80")), cbind(model="EM(wmint=water)",gb(me,"wmint")), cbind(model="ENSO(wm_icen)",gb(mn,"wm_icen")))
res[, primary_2009_24:=c("0.625 [0.237,1.011] sig","-0.388 [-0.727,-0.049] sig","-0.413 [-0.669,-0.157] sig")]
sayp(res)
say(""); say("## Base-model assumptions (2007-2024)")
d<-inla_assumption_diag(mb, P, "window_2007_2024_base", listw, say=say)
say(""); say("## Verdict")
say(sprintf("- wet-tail wet80: beta=%.3f, %s (2009-24: +0.625 sig)", res[model=='base(wet80)',beta], ifelse(res[model=='base(wet80)',P2]<0.05,"SIG","ns")))
say(sprintf("- equity wmint: beta=%.3f, %s (2009-24: -0.388 sig)", res[model=='EM(wmint=water)',beta], ifelse(res[model=='EM(wmint=water)',P2]<0.05,"SIG","ns")))
say(sprintf("- ENSO wm_icen: beta=%.3f, %s (2009-24: -0.413 sig)", res[model=='ENSO(wm_icen)',beta], ifelse(res[model=='ENSO(wm_icen)',P2]<0.05,"SIG","ns")))
say("The 2007-2008 cells are sparse and outside the PISCO bias-calibration overlap; this window is a robustness check, not the primary.")
say(""); say("==== END F9c ===="); flush_rep()
cat("\n[REPORT]", REP, "\n[PANEL]", OUTP, "\n")
