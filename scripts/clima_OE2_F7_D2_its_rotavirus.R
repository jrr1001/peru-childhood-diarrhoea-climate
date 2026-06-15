suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F7_D2_its_rotavirus.R — ITS (regresion segmentada) del quiebre rotavirus (intro 2009), serie 2005-2024.
## Quasibinomial (sobredispersion) + estacionalidad + control COVID-2020. VALIDACION DE SUPUESTOS:
##   dispersion, autocorrelacion residual (ACF lag1 + Durbin-Watson), robustez AR(1) via gls. Sensibilidad al ano de quiebre.
## NOTA: efecto rotavirus en <5 es GRADUAL (cohorte) -> se evalua nivel Y cambio de pendiente. READ-ONLY.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
SCR<-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/scripts")
REP  <- file.path(SCR,"F7_D2_its_rotavirus.md")
buf<-character(0); say<-function(...){s<-paste(c(...),collapse="");cat(s,"\n");buf[[length(buf)+1]]<<-s}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","")}

## --- reconstruir serie trimestral nacional con N y casos ---
nm5 <- readRDS(file.path(POOL,"nino_menor5_pool_2004_2024.rds")); setDT(nm5); nm5<-nm5[survey_year%in%2005:2024]
nm5[, ent_year:=floor((V008-1L)/12L)+1900L][, ent_q:=((((V008-1L)%%12L))%/%3L)+1L]
nm5<-nm5[ent_year%in%2005:2024 & !is.na(H11)]
S <- nm5[, .(N=.N, casos=sum(H11==2)), by=.(year=ent_year, q=ent_q)][order(year,q)]
S[, prev:=100*casos/N][, t:=(year-2005)*4 + q]   # indice trimestre 1..80 (t=indice real, robusto a huecos)
say("# D2 — ITS quiebre rotavirus (serie trimestral nacional 2005-2024)")
n0<-nrow(S); say(sprintf("trimestres crudos: %d ; N/trim min=%d (ralos en 2005-08)", n0, min(S$N)))
## CORRECCION (audit): quitar trimestres ralos (N<200) que distorsionan diagnosticos (outlier N=1)
S <- S[N>=200]
say(sprintf("filtrado N>=200: %d trimestres ; pre-2010=%d, post=%d ; N/trim min=%d med=%d",
    nrow(S), S[year<2010,.N], S[year>=2010,.N], min(S$N), as.integer(median(S$N))))

## --- terminos ITS: quiebre 2009/2010/2011 (sensibilidad) ; estacionalidad ; COVID ---
S[, `:=`(sin1=sin(2*pi*q/4), cos1=cos(2*pi*q/4), covid=as.integer(year==2020))]
fit_its <- function(brkyear){
  tb<-(brkyear-2005)*4 + 1
  d<-copy(S); d[, post:=as.integer(t>=tb)][, tpost:=pmax(t-tb+1,0)]
  m<-glm(cbind(casos, N-casos) ~ t + post + tpost + sin1 + cos1 + covid, family=quasibinomial, data=d)
  list(m=m, d=d, tb=tb)
}
say(""); say("## Modelo principal: quiebre 2010 (post-introduccion rotavirus 2009)")
f<-fit_its(2010); m<-f$m; co<-summary(m)$coefficients
sayp(round(co,4))
disp<-summary(m)$dispersion
say(sprintf("Dispersion (quasibinomial): %.2f (>>1 = sobredispersion ; justifica quasibinomial)", disp))
## efectos: cambio de nivel y de pendiente (OR)
ci<-suppressMessages(confint.default(m))
say(sprintf("Cambio de NIVEL en el quiebre: OR=%.3f [%.3f,%.3f] (post)", exp(co["post","Estimate"]), exp(ci["post",1]), exp(ci["post",2])))
say(sprintf("Pendiente PRE (por trim): OR=%.4f ; cambio de pendiente POST: OR=%.4f [%.4f,%.4f]",
    exp(co["t","Estimate"]), exp(co["tpost","Estimate"]), exp(ci["tpost",1]), exp(ci["tpost",2])))
say(sprintf("Pendiente POST total: OR=%.4f por trim", exp(co["t","Estimate"]+co["tpost","Estimate"])))

## ===== VALIDACION DE SUPUESTOS =====
say(""); say("## VALIDACION DE SUPUESTOS (ITS)")
res<-residuals(m, type="deviance")
ac<-acf(res, plot=FALSE); ac1<-ac$acf[2]
dw<-sum(diff(res)^2)/sum(res^2)
say(sprintf("  1) Autocorrelacion residual: ACF lag1=%.3f ; Durbin-Watson=%.2f (≈2 ok ; <1.5 autocorr positiva)", ac1, dw))
say(sprintf("  2) Sobredispersion: dispersion=%.2f -> %s (quasibinomial apropiado)", disp, ifelse(disp>1.5,"presente","leve")))
say(sprintf("  3) Outlier COVID-2020: controlado (coef covid OR=%.3f) ; sin el, sesgaria la tendencia", exp(co["covid","Estimate"])))
## robustez AR(1) via gls si autocorrelacion
if(requireNamespace("nlme",quietly=TRUE) && (abs(ac1)>0.2 || dw<1.5)){
  d<-f$d; d[, logitp:=log((casos+0.5)/(N-casos+0.5))]
  g<-tryCatch(nlme::gls(logitp ~ t + post + tpost + sin1 + cos1 + covid, data=d, correlation=nlme::corAR1(form=~t)), error=function(e)NULL)
  if(!is.null(g)){ gc2<-summary(g)$tTable
    say(sprintf("  4) ROBUSTEZ AR(1) (gls): cambio nivel post=%.4f (p=%.3f) ; cambio pendiente tpost=%.4f (p=%.3f) -> %s",
        gc2["post","Value"], gc2["post","p-value"], gc2["tpost","Value"], gc2["tpost","p-value"],
        ifelse(gc2["tpost","p-value"]<0.05,"cambio de pendiente robusto a AR(1)","no robusto/no significativo"))) }
} else say("  4) AR(1): no requerido (autocorrelacion baja) o nlme no disponible")

## ===== SENSIBILIDAD al ano de quiebre =====
say(""); say("## Sensibilidad: ano de quiebre 2009 / 2010 / 2011")
for(by in c(2009,2010,2011)){ ff<-fit_its(by); cc<-summary(ff$m)$coefficients
  say(sprintf("  quiebre %d: nivel post OR=%.3f (p=%.3f) ; cambio pendiente OR=%.4f (p=%.3f)",
      by, exp(cc["post","Estimate"]), cc["post","Pr(>|t|)"], exp(cc["tpost","Estimate"]), cc["tpost","Pr(>|t|)"])) }

say(""); say("## Lectura honesta")
say("La diarrea baja gradualmente desde 2005 (efecto rotavirus en <5 es por cohorte, no escalon). La ITS distingue nivel vs pendiente; si el cambio de pendiente post-2009 es modesto/no robusto a AR(1), el descenso lo co-explican rotavirus+WASH sin separacion limpia. Reportar con honestidad + supuestos validados.")
writeLines(buf, paste0(REP,".tmp"),useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(paste0(REP,".tmp"),REP)
say(""); say("==== FIN D2 ITS ====")
cat("\n[REPORTE]", REP, "\n")
