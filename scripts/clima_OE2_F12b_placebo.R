suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F12b_placebo.R — Temporal placebo / negative-control exposure for the wet-tail effect.
## Negative control: permute the precipitation percentile ACROSS YEARS within each province x calendar-month
## (preserves the seasonal climatology and the marginal distribution, breaks the year-specific anomaly->outcome link).
## Refit the PRIMARY wet-tail model on each placebo; build the permutation null of the wet80 slope.
## A real, non-spurious wet-tail effect => placebo slopes ~ 0 and the REAL slope lies in the upper tail.
## Same fast INLA config (EB) for REAL and placebo (apples-to-apples). NO toca pooled_e4. Escritura atomica.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(INLA) })
set.seed(20260614)
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F12b_placebo.md"); NULLF <- file.path(DATA,"f12b_placebo_null.rds")
B <- 200L
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
g  <- inla.read.graph(file.path(SCR,"prov_196.graph"))

say("# F12b — Temporal placebo (negative-control exposure) for the wet-tail effect")
say(sprintf("Permute precip percentile across years within province x calendar-month; B=%d; fast EB config.", B))

## covariates / exposures (mirror F9)
D0[, z_nse_quint := as.numeric(scale(nse_quint))]
D0[, tlin:=t_pctl_L0]
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zt <- c("z_icen","z_nse_quint","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
rf <- c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
        "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
        "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
FAST <- list(strategy="gaussian", int.strategy="eb")  # fast: point estimate of the fixed effect is what we need

fit_wet80 <- function(dat){
  m <- inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin", zt, rf), collapse=" + "))),
            family="binomial", Ntrials=N_ninos, data=dat,
            control.compute=list(dic=FALSE,cpo=FALSE,config=FALSE),
            control.predictor=list(compute=FALSE), control.inla=FAST)
  m$summary.fixed["wet80","mean"]
}

## ---- REAL fit (same fast config) ----
DR <- copy(D0)[, plin:=p_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)]
t0<-Sys.time(); real <- fit_wet80(DR); dt1<-as.numeric(difftime(Sys.time(),t0,units="secs"))
say(sprintf("REAL wet80 slope (fast EB) = %.4f  [%.1fs/fit; canonical full-config F9 S0 ~ 0.62]", real, dt1))

## ---- placebo loop ----
say(sprintf("Running %d placebo permutations (~%.0f min est.)...", B, B*dt1/60))
nullv <- numeric(0)
for(b in seq_len(B)){
  DP <- copy(D0)
  DP[, p_perm := p_pctl_L0[sample(.N)], by=.(prov, month)]   # permute across years within prov x calendar-month
  DP[, plin:=p_perm][, wet80:=pmax(p_perm-0.80,0)]
  s <- tryCatch(fit_wet80(DP), error=function(e) NA_real_)
  nullv <- c(nullv, s)
  if(b %% 25L == 0L){ saveRDS(list(real=real, null=nullv, B=B, seed=20260614), NULLF)
    cat(sprintf("  %d/%d done (null mean so far %.4f)\n", b, B, mean(nullv,na.rm=TRUE))) }
}
saveRDS(list(real=real, null=nullv, B=B, seed=20260614), NULLF)

## ---- summary ----
nv <- nullv[is.finite(nullv)]; Bok<-length(nv)
p_one <- (1 + sum(nv >= real)) / (Bok + 1)             # one-sided: H1 wet80>0
say(""); say("## Placebo null vs real")
say(sprintf("- placebo slopes: n=%d | mean=%.4f | sd=%.4f | range [%.4f, %.4f]", Bok, mean(nv), sd(nv), min(nv), max(nv)))
say(sprintf("- REAL slope=%.4f | quantile of real within null=%.3f | one-sided permutation p=%.4f", real, mean(nv<real), p_one))
say(sprintf("- 95th percentile of placebo null=%.4f (real %s exceeds it)", quantile(nv,0.95), ifelse(real>quantile(nv,0.95),"DOES","does NOT")))
verdict <- (abs(mean(nv)) < 0.10) && (real > quantile(nv,0.95))
say(sprintf("- VERDICT: placebo centred near zero AND real outside null upper tail: %s -> wet-tail signal not a seasonal/structural artefact", verdict))
say(""); say(sprintf("Null vector saved: %s", NULLF))
say("==== END F12b ===="); flush_rep()
cat("\n[REPORT]", REP, "\n")
