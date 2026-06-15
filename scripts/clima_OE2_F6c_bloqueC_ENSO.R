suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c_bloqueC_ENSO.R — Bloque C: ENSO (ICEN) como MODIFICADOR del efecto de cola humeda/calida (M2 lag-0).
## C1 primario: wet80:z_icen + warm80:z_icen (precip y temp x ENSO, mutuamente ajustados, continuo).
## C3: categorico 3-niveles (Frio/Neutro/Calido) para figura. C4: especificidad costera (triple + estratificado).
## Motivacion: efecto es costero/bajo (Bloque A) y El Nino costero lleva lluvia extrema a costa norte. NO muta datos.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F6c_bloqueC_ENSO.md")
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds")); g <- inla.read.graph(file.path(SCR,"prov_196.graph"))
say("# F6c Bloque C — ENSO (ICEN) como modificador (cola humeda/calida, M2 lag-0)")

## exposicion + ENSO
D0[, plin:=p_pctl_L0][, tlin:=t_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)][, warm80:=pmax(t_pctl_L0-0.80,0)]
D0[, prov_id:=match(prov,prov_sf$provcod)][, time_id:=(year-2009L)*12L+month][, month_id:=month]
D0[, enso:=fifelse(icen>=0.4,"Calido", fifelse(icen<=-1.0,"Frio","Neutro"))]
D0[, costa:=as.integer(region=="Costa")]
## interacciones precomputadas
D0[, w_icen:=wet80*z_icen][, wm_icen:=warm80*z_icen]
D0[, w_calido:=wet80*(enso=="Calido")][, w_frio:=wet80*(enso=="Frio")]   # Neutro = ref
D0[, w_costa:=wet80*costa][, w_costa_icen:=wet80*costa*z_icen]

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zterms<-c("z_icen","z_nse_score","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
ranef<-c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
         "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
         "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
fitd<-function(extra, dat=D0){ inla(as.formula(paste("n_casos ~", paste(c("plin","tlin","wet80","warm80",extra,zterms,ranef),collapse=" + "))),
   family="binomial", Ntrials=N_ninos, data=dat, control.compute=list(config=TRUE),
   control.predictor=list(link=1), control.inla=list(strategy="adaptive")) }
gb<-function(m,t){ fe<-m$summary.fixed[t,]; pn<-inla.pmarginal(0,m$marginals.fixed[[t]])
   say(sprintf("   %-14s beta=%.3f [%.3f,%.3f] P(>0)=%.3f", t, fe$mean, fe$`0.025quant`, fe$`0.975quant`, 1-pn)) ; invisible(fe) }

## ===== C1 — precip x ENSO + temp x ENSO (continuo, primario) =====
say(""); say("## C1 — Modificacion por ICEN continuo (precip y temp, mutuamente ajustados)")
say("H4: w_icen>0 (El Nino costero amplifica efecto de lluvia) ; temp: wm_icen>0")
cat("C1...\n"); m1<-tryCatch(fitd(c("w_icen","wm_icen")),error=function(e){say(paste("C1 ERR",conditionMessage(e)));NULL})
if(!is.null(m1)){ gb(m1,"wet80"); gb(m1,"w_icen"); gb(m1,"warm80"); gb(m1,"wm_icen") }

## ===== C3 — categorico 3-niveles (figura) =====
say(""); say("## C3 — wet80 por estado ENSO (Neutro=ref) [figura]")
cat("C3...\n"); m3<-tryCatch(fitd(c("w_calido","w_frio")),error=function(e){say(paste("C3 ERR",conditionMessage(e)));NULL})
if(!is.null(m3)){
  say("wet80 = pendiente en Neutro ; w_calido/w_frio = diferencia vs Neutro:")
  sayp(as.data.table(m3$summary.fixed,keep.rownames="term")[term%in%c("wet80","w_calido","w_frio"),
     .(term,mean=round(mean,3),q025=round(`0.025quant`,3),q975=round(`0.975quant`,3))])
  ## pendientes absolutas por estado (Neutro, Calido=Neutro+w_calido, Frio=Neutro+w_frio) via muestreo
  S<-inla.posterior.sample(500,m3,selection=list(wet80=1,w_calido=1,w_frio=1),verbose=FALSE)
  Mx<-sapply(S,function(s)s$latent[,1]); base<-Mx[1,]; cal<-base+Mx[2,]; fri<-base+Mx[3,]
  pend<-function(v) sprintf("%.3f [%.3f,%.3f]", mean(v),quantile(v,.025),quantile(v,.975))
  say(sprintf("Pendiente wet80 ABSOLUTA: Neutro=%s ; Calido(ElNino)=%s ; Frio(LaNina)=%s", pend(base),pend(cal),pend(fri)))
}

## ===== C4 — especificidad costera =====
say(""); say("## C4 — ¿La amplificacion ENSO es especifica de la Costa?")
cat("C4 triple...\n"); m4<-tryCatch(fitd(c("w_costa","w_icen","w_costa_icen")),error=function(e){say(paste("C4 ERR",conditionMessage(e)));NULL})
if(!is.null(m4)){
  say("Triple wet80xCostaxICEN (w_costa_icen = ENSO-modif diferencial en Costa):")
  gb(m4,"w_icen"); gb(m4,"w_costa"); gb(m4,"w_costa_icen")
}
say("Estratificado Costa vs no-Costa (w_icen por estrato):")
for(cc in c(1,0)){ lab<-ifelse(cc==1,"Costa","no-Costa"); Ds<-D0[costa==cc]
  cat(sprintf("C4 %s...\n",lab)); ms<-tryCatch(fitd("w_icen", dat=Ds),error=function(e){say(paste(lab,"ERR",conditionMessage(e)));NULL})
  if(!is.null(ms)){ fe<-ms$summary.fixed["w_icen",]; fw<-ms$summary.fixed["wet80",]
    say(sprintf("   [%-8s n=%d] wet80=%.3f [%.3f,%.3f] ; w_icen=%.3f [%.3f,%.3f]", lab, nrow(Ds),
        fw$mean,fw$`0.025quant`,fw$`0.975quant`, fe$mean,fe$`0.025quant`,fe$`0.975quant`)) }
}
say(""); say("==== FIN Bloque C ===="); flush_rep()
cat("\n[REPORTE]", REP, "\n")
