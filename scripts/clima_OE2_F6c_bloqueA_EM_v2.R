suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c_bloqueA_EM_v2.R — Bloque A CORREGIDO + desconfusion region.
## FIX altitud: media simple de HV040 (la ponderada por HV005 dio NaN 92%). Gate de verificacion.
## Fase 1: re-corre interacciones (5 mods + region + estratificado) -> verifica reproduccion + altitud valida.
## Fase 2: desconfunde SES de region (interaccion SES ajustada por wet80:region, FDR).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(INLA) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F6c_bloqueA_EM_v2.md")
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}
num<-function(x) suppressWarnings(as.numeric(as.character(x)))

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
say("# F6c Bloque A v2 — EM corregido (altitud fix) + desconfusion region")

## ===== FASE 0: ALTITUD (media simple) + VERIFICACION =====
hog<-readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%2009:2024]
pcol<-intersect(c("UBIGEO_PROV","H_PROV"),names(hog))[1]
alt<-hog[!is.na(get(pcol)) & !is.na(num(HV040)), .(altitude=mean(num(HV040))), by=.(prov=as.character(get(pcol)))]
rm(hog); gc()
regmap<-unique(D0[,.(prov,region)])
altchk<-merge(alt, regmap, by="prov")
cov_alt<-100*mean(D0[,unique(prov)] %in% alt$prov)
say(sprintf("## FASE 0 — Altitud (HV040 media simple)\ncobertura: %.0f%% de las 196 prov ; rango [%.0f,%.0f] m", cov_alt, min(alt$altitude),max(alt$altitude)))
sani<-altchk[, .(alt_mediana=round(median(altitude),0), n=.N), by=region][order(alt_mediana)]
say("Sanidad (esperado Costa<Selva<Sierra):"); sayp(sani)
ALT_OK <- cov_alt>=95 && sani[region=="Costa",alt_mediana] < sani[region=="Sierra",alt_mediana]
say(sprintf("GATE ALTITUD: %s", ifelse(ALT_OK,"PASA (valida)","FALLA -> no usar altitud")))

## ===== modificadores provinciales (promedio temporal) =====
pm<-D0[, .(wash_water=mean(agua_mej_prop_prelim), wash_san=mean(san_mej_prop_prelim),
           nse=mean(nse_score), rural=mean(rural_prop)), by=prov]
pm<-merge(pm, alt, by="prov", all.x=TRUE)
zc<-function(x){ x<-as.numeric(x); (x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE) }
for(v in c("wash_water","wash_san","nse","rural","altitude")) pm[, (paste0("z_",v)):=zc(get(v))]
D0<-merge(D0, pm[, c("prov",paste0("z_",c("wash_water","wash_san","nse","rural","altitude"))), with=FALSE], by="prov", all.x=TRUE)

## exposicion
D0[, plin := p_pctl_L0][, wet80 := pmax(p_pctl_L0-0.80,0)][, tlin := t_pctl_L0]
D0[, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*12L+month][, month_id:=month]
D0[, wsierra := wet80*(region=="Sierra")][, wselva := wet80*(region=="Selva")]
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zterms<-c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
basefit<-function(extra){ inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin",extra,zterms,ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=D0, control.compute=list(config=TRUE),
   control.predictor=list(link=1), control.inla=list(strategy="adaptive")) }
getbeta<-function(m,term){ fe<-m$summary.fixed[term,]; pneg<-inla.pmarginal(0,m$marginals.fixed[[term]])
   list(mean=fe$mean,lo=fe$`0.025quant`,hi=fe$`0.975quant`,pneg=pneg,p2=2*min(pneg,1-pneg)) }

mods<-c("wash_water","wash_san","nse","rural","altitude")
primario<-"wash_water"

## ===== FASE 1: interacciones NO ajustadas (verificacion + altitud valida) =====
say(""); say("## FASE 1 — Interacciones wet80 x modificador (NO ajustadas; verificacion)")
r1<-list()
for(nm in mods){
  if(nm=="altitude" && !ALT_OK){ say("  [altitude] omitida (gate fallo)"); next }
  D0[, wmint:=wet80*get(paste0("z_",nm))]
  cat(sprintf("F1 %s...\n",nm)); m<-tryCatch(basefit("wmint"),error=function(e){say(sprintf("  [%s] ERR %s",nm,conditionMessage(e)));NULL})
  if(is.null(m)) next
  b<-getbeta(m,"wmint"); r1[[nm]]<-data.table(modificador=nm, primario=(nm==primario), beta=round(b$mean,3),
    IC=sprintf("[%.3f,%.3f]",b$lo,b$hi), P_menor0=round(b$pneg,3), P2=round(b$p2,4))
  say(sprintf("  [%s] beta=%.3f [%.3f,%.3f] P(<0)=%.3f", nm,b$mean,b$lo,b$hi,b$pneg))
}
R1<-rbindlist(r1); sec1<-R1[primario==FALSE]; sec1[, P_FDR:=round(p.adjust(P2,method="BH"),4)]
say("### Interacciones no ajustadas (FDR-BH en secundarios):"); sayp(R1); sayp(sec1[,.(modificador,beta,P2,P_FDR)])

## region categorica
say(""); say("### Region: pendiente cola humeda por region (Costa=ref)")
mr<-tryCatch(basefit(c("wsierra","wselva")),error=function(e)NULL)
if(!is.null(mr)) sayp(as.data.table(mr$summary.fixed,keep.rownames="term")[term%in%c("wet80","wsierra","wselva"),
   .(term,mean=round(mean,3),q025=round(`0.025quant`,3),q975=round(`0.975quant`,3))])

## ===== FASE 2: SES AJUSTADO POR REGION (desconfusion) =====
say(""); say("## FASE 2 — Interaccion SES AJUSTADA por region (wet80:region + wet80:z_SES juntos)")
say("Si la interaccion SES se ANULA al ajustar por region -> era confusion por costa; si persiste -> modificacion SES genuina.")
r2<-list()
for(nm in mods){
  if(nm=="altitude" && !ALT_OK) next
  D0[, wmint:=wet80*get(paste0("z_",nm))]
  cat(sprintf("F2 %s...\n",nm)); m<-tryCatch(basefit(c("wsierra","wselva","wmint")),error=function(e){say(sprintf("  [%s] ERR %s",nm,conditionMessage(e)));NULL})
  if(is.null(m)) next
  b<-getbeta(m,"wmint"); r2[[nm]]<-data.table(modificador=nm, primario=(nm==primario), beta_ajust=round(b$mean,3),
    IC=sprintf("[%.3f,%.3f]",b$lo,b$hi), P_menor0=round(b$pneg,3), P2=round(b$p2,4))
  say(sprintf("  [%s] beta_ajust=%.3f [%.3f,%.3f] P(<0)=%.3f", nm,b$mean,b$lo,b$hi,b$pneg))
}
R2<-rbindlist(r2); sec2<-R2[primario==FALSE]; sec2[, P_FDR:=round(p.adjust(P2,method="BH"),4)]
say("### Interacciones SES AJUSTADAS por region (FDR-BH secundarios):"); sayp(R2); sayp(sec2[,.(modificador,beta_ajust,P2,P_FDR)])

## ===== comparacion no-ajustado vs ajustado =====
say(""); say("## Comparacion: interaccion SES NO ajustada vs AJUSTADA por region")
cmp<-merge(R1[,.(modificador,beta_noaj=beta,P2_noaj=P2)], R2[,.(modificador,beta_aj=beta_ajust,P2_aj=P2)], by="modificador")
sayp(cmp)
say(""); say("==== FIN Bloque A v2 ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
