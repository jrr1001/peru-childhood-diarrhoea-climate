suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F12c_placebo_diag.R — Diagnostic for the non-zero placebo null found in F12b.
## F12b (permute precip pct WITHIN province x calendar-month -> breaks YEAR only) gave null mean ~0.256 (not 0).
## Two diagnostic permutation schemes (B each) to localise the residual:
##   - "global"      : permute precip pct across ALL province-months -> breaks season + year + province.
##   - "within_prov" : permute precip pct WITHIN province across all month-years -> breaks season + year, keeps province.
## Logic: if global ~ 0  => no hinge/spec artefact; the F12b 0.256 is GENUINE residual structure.
##        if within_prov ~ 0 too but F12b 0.256 > 0 => the residual is SEASONAL (the only thing F12b preserved).
##        if global >> 0 => hinge/spec artefact; the linear-hinge placebo is uninformative.
## Same primary model + fast EB config as F12b. NO toca pooled_e4. Escritura atomica.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(INLA) })
set.seed(20260614)
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F12c_placebo_diag.md"); OUTF <- file.path(DATA,"f12c_diag_null.rds")
B <- 100L
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
g  <- inla.read.graph(file.path(SCR,"prov_196.graph"))
say("# F12c — Diagnostic for F12b non-zero placebo null (mean ~0.256)")
say(sprintf("Schemes: global + within_prov; B=%d each; same primary model + fast EB config.", B))

D0[, z_nse_quint := as.numeric(scale(nse_quint))][, tlin:=t_pctl_L0]
pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zt <- c("z_icen","z_nse_quint","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
rf <- c("f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
        "f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
        "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")
FAST <- list(strategy="gaussian", int.strategy="eb")
fit_wet80 <- function(dat){
  m <- inla(as.formula(paste("n_casos ~", paste(c("plin","wet80","tlin", zt, rf), collapse=" + "))),
            family="binomial", Ntrials=N_ninos, data=dat,
            control.compute=list(dic=FALSE,cpo=FALSE,config=FALSE),
            control.predictor=list(compute=FALSE), control.inla=FAST)
  m$summary.fixed["wet80","mean"] }

DR <- copy(D0)[, plin:=p_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)]
real <- fit_wet80(DR); say(sprintf("REAL wet80 slope = %.4f", real))

run_scheme <- function(scheme){
  v <- numeric(0)
  for(b in seq_len(B)){
    DP <- copy(D0)
    if(scheme=="global") DP[, p_perm := sample(p_pctl_L0)]
    else                 DP[, p_perm := p_pctl_L0[sample(.N)], by=.(prov)]   # within_prov
    DP[, plin:=p_perm][, wet80:=pmax(p_perm-0.80,0)]
    s <- tryCatch(fit_wet80(DP), error=function(e) NA_real_); v <- c(v, s)
    if(b %% 25L==0L) cat(sprintf("  [%s] %d/%d (mean %.4f)\n", scheme, b, B, mean(v,na.rm=TRUE)))
  }
  v[is.finite(v)]
}
say(""); say("Running global..."); ng <- run_scheme("global")
say("Running within_prov..."); nw <- run_scheme("within_prov")
saveRDS(list(real=real, global=ng, within_prov=nw, within_month_F12b=0.2558, B=B), OUTF)

say(""); say("## Diagnostic results")
say(sprintf("- REAL slope                         = %.4f", real))
say(sprintf("- GLOBAL null      : mean=%.4f sd=%.4f 95pct=%.4f (n=%d)", mean(ng), sd(ng), quantile(ng,0.95), length(ng)))
say(sprintf("- WITHIN_PROV null : mean=%.4f sd=%.4f 95pct=%.4f (n=%d)", mean(nw), sd(nw), quantile(nw,0.95), length(nw)))
say(sprintf("- WITHIN_MONTH null (F12b)           : mean=0.2558 (keeps province + season)"))
art <- abs(mean(ng)) > 0.10
say(""); say("## Interpretation")
if(!art){
  say(sprintf("- GLOBAL null ~ 0 (mean=%.3f) => NO hinge/spec artefact: with full permutation the wet80 slope is null.", mean(ng)))
  say(sprintf("- Therefore the F12b within-month null (0.256) reflects GENUINE residual structure preserved by that scheme."))
  say(sprintf("- within_prov null mean=%.3f locates it: if ~0, the 0.256 is SEASONAL; if ~0.256, it is province-level.", mean(nw)))
  say(sprintf("- Real (%.3f) vs GLOBAL null: permutation p = %.4f (one-sided).", real, (1+sum(ng>=real))/(length(ng)+1)))
} else {
  say(sprintf("- GLOBAL null is NOT ~0 (mean=%.3f) => the linear-hinge placebo carries a spec artefact; not a clean negative control.", mean(ng)))
}
say(""); say(sprintf("Saved: %s", OUTF)); say("==== END F12c ===="); flush_rep()
cat("\n[REPORT]", REP, "\n")
