suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F12a_spatial_priors.R — Alternative spatial-prior robustness for the OE2 headlines.
## Re-fits the primary wet-tail model, the equity EM model (wmint) and the ENSO model (wm_enso/w_enso)
## under 4 spatial priors: BYM2 (reference) | besag (ICAR) | besagproper (proper CAR) | Leroux (rgeneric).
## Complements F9 (BYM2-vs-iid). Tracks headline coefficient stability + DIC + convergence.
## Mirrors F9 model spec EXACTLY (same covariates/exposures/RW1/cyclic). Read-only on data.
## NO toca pooled_e4. Escritura atomica del reporte. Reporte en INGLES (supplement-ready).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(Matrix); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
REP  <- file.path(SCR,"F12a_spatial_priors.md")
buf<-character(0)
flush_rep<-function(){ tmp<-paste0(REP,".tmp"); writeLines(buf,tmp,useBytes=TRUE); if(file.exists(REP))file.copy(REP,paste0(REP,".bak"),T); file.rename(tmp,REP) }
say<-function(...){s<-paste0(...);cat(s,"\n");buf[[length(buf)+1]]<<-s; flush_rep()}
sayp<-function(x){tx<-capture.output(print(x));cat(tx,sep="\n");buf<<-c(buf,"```",tx,"```","");flush_rep()}

D0 <- as.data.table(read_parquet(file.path(DATA,"panel_f6c0_metrics.parquet")))
g  <- inla.read.graph(file.path(SCR,"prov_196.graph"))

say("# F12a — Alternative spatial-prior robustness (Leroux/besag/besagproper vs BYM2)")
say("Headlines: wet80 (wet-tail precip), wmint (wet80 x improved water, equity), wm_enso/w_enso (ENSO).")
say("Question: are the headline fixed effects stable when the spatial random-effect prior changes?")

## ---- covariates / exposures (mirror F9 exactly) ----
D0[, z_nse_quint := as.numeric(scale(nse_quint))]
if(!all(c("oni","mei") %in% names(D0))){
  enso<-as.data.table(read_parquet(file.path(DATA,"enso_mensual_1950_2024.parquet")))[,.(year,month,oni,mei)]
  D0<-merge(D0, enso, by=c("year","month"), all.x=TRUE)
}
D0[, plin:=p_pctl_L0][, tlin:=t_pctl_L0][, wet80:=pmax(p_pctl_L0-0.80,0)][, warm80:=pmax(t_pctl_L0-0.80,0)]
D0[, wsierra:=wet80*(region=="Sierra")][, wselva:=wet80*(region=="Selva")]
pm <- D0[, .(wash_water=mean(agua_mej_prop_prelim)), by=prov]
pm[, z_wash_water := (wash_water-mean(wash_water,na.rm=TRUE))/sd(wash_water,na.rm=TRUE)]
D0 <- merge(D0, pm[,.(prov,z_wash_water)], by="prov", all.x=TRUE)
D0[, wmint := wet80*z_wash_water]
D0[, w_enso:=wet80*z_icen][, wm_enso:=warm80*z_icen]

pc<-list(prec=list(prior="pc.prec",param=c(1,0.01)))
zt <- c("z_icen","z_nse_quint","z_educ_sup","z_rural_prop","z_dpt3_prop","z_agua_mej_prop_prelim","z_v481_aseg")
CC <- list(dic=TRUE, waic=TRUE, cpo=FALSE, config=FALSE)
rt <- c("f(time_id, model='rw1', hyper=pc, scale.model=TRUE)",
        "f(month_id, model='rw1', cyclic=TRUE, hyper=pc, scale.model=TRUE)")

## ---- adjacency W (from graph) for Leroux rgeneric ----
n <- g$n
ii <- rep(seq_len(n), times=g$nnbs); jj <- unlist(g$nbs)
W <- sparseMatrix(i=ii, j=jj, x=1, dims=c(n,n)); W <- as(forceSymmetric(W),"dgCMatrix"); W@x <- rep(1,length(W@x))
say(sprintf("Adjacency W from graph: n=%d nodes, %d edges, symmetric=%s", n, sum(W)/2, isSymmetric(W)))

## ---- Leroux CAR via rgeneric: Q = prec * ( lambda*(D-W) + (1-lambda)*I ) ----
'inla.rgeneric.leroux' <- function(cmd=c("graph","Q","mu","initial","log.norm.const","log.prior","quit"), theta=NULL){
  interpret.theta <- function() list(prec=exp(theta[1L]), lambda=1/(1+exp(-theta[2L])))
  Imat <- Matrix::Diagonal(nrow(W), x=1)
  Rmat <- Matrix::Diagonal(nrow(W), x=Matrix::rowSums(W)) - W
  graph <- function() Imat + W
  Q <- function(){ p<-interpret.theta(); p$prec*(p$lambda*Rmat + (1-p$lambda)*Imat) }
  mu <- function() numeric(0)
  log.norm.const <- function() numeric(0)
  log.prior <- function(){ p<-interpret.theta()
     dgamma(p$prec, shape=1, rate=5e-5, log=TRUE) + theta[1L] + log(p$lambda) + log(1-p$lambda) }
  initial <- function() c(0,0)
  quit <- function() invisible()
  if(is.null(theta)) theta <- initial()
  do.call(match.arg(cmd), args=list())
}
leroux.def <- inla.rgeneric.define(inla.rgeneric.leroux, W=W)

sp_term <- function(prior) switch(prior,
  bym2 = "f(prov_id, model='bym2', graph=g, scale.model=TRUE, constr=TRUE, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01)), phi=list(prior='pc',param=c(0.5,0.5))))",
  besag= "f(prov_id, model='besag', graph=g, scale.model=TRUE, constr=TRUE, hyper=pc)",
  besagproper = "f(prov_id, model='besagproper', graph=g, hyper=list(prec=list(prior='pc.prec',param=c(1,0.01))))",
  leroux = "f(prov_id, model=leroux.def)")

fitm <- function(extra, prior){
  rf <- c(sp_term(prior), rt)
  inla(as.formula(paste("n_casos ~", paste(c(extra, zt, rf), collapse=" + "))),
       family="binomial", Ntrials=N_ninos, data=D0, control.compute=CC,
       control.predictor=list(link=1,compute=FALSE), control.inla=list(strategy="adaptive")) }
gb <- function(m,t){ if(is.null(m)) return(data.table(beta=NA_real_,lo=NA_real_,hi=NA_real_,P2=NA_real_,RR_p90=NA_real_,dic=NA_real_,conv=NA_integer_))
  fe<-m$summary.fixed[t,]; pn<-inla.pmarginal(0,m$marginals.fixed[[t]])
  data.table(beta=round(fe$mean,3), lo=round(fe$`0.025quant`,3), hi=round(fe$`0.975quant`,3),
             P2=round(2*min(pn,1-pn),4), RR_p90=round(exp(fe$mean*0.10),3),
             dic=round(m$dic$dic,1), conv=m$mode$mode.status) }

priors <- c("bym2","besag","besagproper","leroux")
fit_block <- function(extra, term){
  rbindlist(lapply(priors, function(pr){
    cat(sprintf("  %s [%s]...\n", term, pr))
    m <- tryCatch(fitm(extra, pr), error=function(e){ cat("   ERROR:",conditionMessage(e),"\n"); NULL })
    cbind(prior=pr, term=term, gb(m, term)) }))
}

say(""); say("## A — Primary wet-tail effect (wet80) across spatial priors")
TA <- fit_block(c("plin","wet80","tlin"), "wet80")
say("wet80: beta>0 = more diarrhoea in the wet tail; RR_p90 = exp(beta*0.10). BYM2 = reference (= F9 S0)."); sayp(TA)

say(""); say("## B — Equity effect modification (wmint = wet80 x improved water, region-adjusted)")
TB <- fit_block(c("plin","wet80","tlin","wsierra","wselva","wmint"), "wmint")
say("wmint: beta<0 = improved water blunts the wet-tail effect (equity)."); sayp(TB)

say(""); say("## C — ENSO modification (warm-tail x ICEN = wm_enso; precip x ICEN = w_enso)")
TC1 <- fit_block(c("plin","tlin","wet80","warm80","w_enso","wm_enso"), "wm_enso")
say("wm_enso: beta<0 = La Nina suppresses the warm/wet effect."); sayp(TC1)
## w_enso comes from the SAME fits as wm_enso; refit once per prior and pull both is wasteful,
## so re-extract w_enso from a dedicated block (same model) for clarity:
TC2 <- fit_block(c("plin","tlin","wet80","warm80","w_enso","wm_enso"), "w_enso")
say("w_enso (precip x ICEN): index-dependent (F9: sig only under ICEN)."); sayp(TC2)

## ---- verdict ----
say(""); say("## Verdict — spatial-prior robustness")
ref <- function(T) T[prior=="bym2", beta]
chk_sign <- function(T, pos=TRUE){ b<-T[!is.na(beta),beta]; if(pos) all(b>0) else all(b<0) }
say(sprintf("- wet80 (>0) sign stable across all priors: %s | BYM2 beta=%.3f, range [%.3f, %.3f]",
    chk_sign(TA,TRUE), ref(TA), min(TA$beta,na.rm=TRUE), max(TA$beta,na.rm=TRUE)))
say(sprintf("- wmint (<0, water protects) sign stable across all priors: %s | BYM2 beta=%.3f, range [%.3f, %.3f]",
    chk_sign(TB,FALSE), ref(TB), min(TB$beta,na.rm=TRUE), max(TB$beta,na.rm=TRUE)))
say(sprintf("- wm_enso (<0, La Nina suppresses) sign stable across all priors: %s | BYM2 beta=%.3f, range [%.3f, %.3f]",
    chk_sign(TC1,FALSE), ref(TC1), min(TC1$beta,na.rm=TRUE), max(TC1$beta,na.rm=TRUE)))
say(sprintf("- Leroux fit succeeded: %s | all models converged (mode.status==0): %s",
    !any(is.na(TA[prior=='leroux',beta])), all(c(TA$conv,TB$conv,TC1$conv)==0, na.rm=TRUE)))
say(""); say("==== END F12a ===="); flush_rep()
cat("\n[REPORT]", REP, "\n")
