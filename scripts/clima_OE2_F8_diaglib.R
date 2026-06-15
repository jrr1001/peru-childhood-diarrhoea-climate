suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F8_diaglib.R — biblioteca de diagnosticos de supuestos para modelos INLA binomiales.
## Cargada via source() por F8a (auditoria) y F8b (fix NSE). NO ejecuta modelos. NO muta datos.
## Funciones:
##   graph2listw(g)                      -> listw spdep desde un grafo INLA (nodos = prov_id 1..n).
##   inla_assumption_diag(m,dat,lab,listw,say) -> data.table de diagnosticos + impresion.
## dat requiere: n_casos, N_ninos, prov_id (alineado al grafo), time_id.
suppressPackageStartupMessages({ library(data.table); library(spdep) })

graph2listw <- function(g){
  nb <- vector("list", g$n)
  for(i in seq_len(g$n)){ nn <- as.integer(g$nbs[[i]]); nb[[i]] <- if(length(nn)>0) sort(nn) else 0L }
  class(nb) <- "nb"; attr(nb,"region.id") <- as.character(seq_len(g$n)); attr(nb,"sym") <- TRUE
  nb2listw(nb, style="W", zero.policy=TRUE)
}

## diagnostico de supuestos para un ajuste INLA binomial (Ntrials=N_ninos).
inla_assumption_diag <- function(m, dat, lab, listw, say=NULL){
  emit <- if(is.null(say)) function(...) cat(paste0(...,"\n")) else say
  n  <- nrow(dat)
  fv <- m$summary.fitted.values$mean
  if(length(fv) < n) stop(sprintf("[%s] fitted (%d) < filas (%d)", lab, length(fv), n))
  p  <- fv[1:n]
  y  <- as.numeric(dat$n_casos); N <- as.numeric(dat$N_ninos)
  mu <- N*p; vr <- mu*(1-p)
  pr <- (y - mu)/sqrt(vr); pr[!is.finite(pr)] <- NA_real_
  n_bad <- sum(is.na(pr))
  ## --- sobredispersion ---
  peff <- if(!is.null(m$dic)) m$dic$p.eff else NA_real_
  nfin <- sum(is.finite(pr))
  disp <- sum(pr^2, na.rm=TRUE)/(nfin - peff)
  ## --- calibracion (A): PIT no-aleatorizado de INLA (referencia; SESGADO para datos discretos) ---
  cpo_ok <- !is.null(m$cpo) && !is.null(m$cpo$cpo) && length(m$cpo$cpo)>=n && sum(is.finite(m$cpo$cpo))>0
  pit_ks<-NA_real_; lcpo<-NA_real_; ncpofail<-NA_integer_
  if(cpo_ok){
    pit <- m$cpo$pit[1:n]; cpo <- m$cpo$cpo[1:n]; fail <- m$cpo$failure[1:n]
    ncpofail <- sum(fail>0, na.rm=TRUE)
    pv <- pit[is.finite(pit)]
    pit_ks <- as.numeric(suppressWarnings(ks.test(pv,"punif")$statistic))
    cv <- cpo[is.finite(cpo) & cpo>0]; lcpo <- -mean(log(cv))
  }
  ## --- calibracion (B): PIT ALEATORIZADO (Czado-Gneiting-Held 2009), correcto para discretos ---
  ## predictiva plug-in Binomial(N_i, p_hat_i): u_i ~ Unif(F(y-1), F(y)) -> ~U(0,1) si calibrado.
  set.seed(sum(utf8ToInt(lab)))                              # reproducible por modelo
  ok <- is.finite(p) & is.finite(y) & is.finite(N) & N>0
  Fy  <- pbinom(y[ok],     N[ok], p[ok]); Fy1 <- pbinom(y[ok]-1, N[ok], p[ok])
  u   <- Fy1 + runif(sum(ok))*(Fy - Fy1)
  rpit_ks <- as.numeric(suppressWarnings(ks.test(u,"punif")$statistic))
  pit_lo  <- mean(u<0.05); pit_hi <- mean(u>0.95)            # esperado ~0.05 c/u si calibrado
  dsr     <- qnorm(pmin(pmax(u,1e-6),1-1e-6))                # residuos cuantil Dunn-Smyth ~N(0,1)
  dsr_m   <- mean(dsr); dsr_sd <- sd(dsr)
  ## --- autocorrelacion ESPACIAL residual (Moran sobre media de residuos por provincia) ---
  rp <- tapply(pr, dat$prov_id, mean, na.rm=TRUE)
  rvec <- rep(NA_real_, length(listw$neighbours)); rvec[as.integer(names(rp))] <- as.numeric(rp)
  mc <- tryCatch(moran.mc(rvec, listw, nsim=999, zero.policy=TRUE, na.action=na.omit), error=function(e) NULL)
  moranI <- if(is.null(mc)) NA_real_ else as.numeric(mc$statistic)
  moranP <- if(is.null(mc)) NA_real_ else mc$p.value
  ## --- autocorrelacion TEMPORAL residual (serie mensual de media de residuos) ---
  rt <- tapply(pr, dat$time_id, mean, na.rm=TRUE); rt <- as.numeric(rt[order(as.integer(names(rt)))])
  rt <- rt[is.finite(rt)]
  ac1 <- as.numeric(acf(rt, plot=FALSE, lag.max=1)$acf[2])
  lb  <- suppressWarnings(Box.test(rt, lag=12, type="Ljung-Box"))
  dw  <- sum(diff(rt)^2)/sum((rt-mean(rt))^2)
  ## --- veredictos ---
  v_disp <- if(is.na(disp)) "NA" else if(disp>=0.75 & disp<=1.25) "PASS" else if(disp<=1.5) "WATCH" else "FLAG"
  v_mor  <- if(is.na(moranP)) "NA" else if(moranP>0.05) "PASS" else if(abs(moranI)<0.10) "WATCH" else "FLAG"
  ## calibracion: el veredicto se basa en el PIT ALEATORIZADO (correcto para discretos), no en el de INLA
  v_pit  <- if(is.na(rpit_ks)) "NA" else if(rpit_ks<0.03) "PASS" else if(rpit_ks<0.06) "WATCH" else "FLAG"
  v_tmp  <- if(lb$p.value>0.05) "PASS" else if(abs(ac1)<0.5) "WATCH" else "FLAG"
  ms     <- if(is.null(m$mode$mode.status)) NA_integer_ else as.integer(m$mode$mode.status)
  v_conv <- if((is.na(ms)||ms==0) & (is.na(ncpofail)||ncpofail==0)) "PASS" else "FLAG"
  out <- data.table(modelo=lab, n=n, p_eff=round(peff,1), dispersion=round(disp,3), v_disp=v_disp,
                    nrPIT_ksD=round(pit_ks,3), rPIT_ksD=round(rpit_ks,3), pit_lo=round(pit_lo,3), pit_hi=round(pit_hi,3),
                    dsr_m=round(dsr_m,3), dsr_sd=round(dsr_sd,3), lcpo=round(lcpo,4), v_pit=v_pit,
                    moran_I=round(moranI,4), moran_p=round(moranP,3), v_moran=v_mor,
                    acf1=round(ac1,3), ljungbox_p=round(lb$p.value,3), DW=round(dw,3), v_temporal=v_tmp,
                    cpo_fail=ncpofail, mode_status=ms, v_conv=v_conv, resid_bad=n_bad)
  emit(sprintf("### %s", lab))
  emit(sprintf("  convergencia : mode.status=%s ; CPO fallos=%s -> %s", ifelse(is.na(ms),"NA",ms), ncpofail, v_conv))
  emit(sprintf("  sobredisp.   : %.3f (p.eff=%.1f, n=%d) -> %s", disp, peff, n, v_disp))
  emit(sprintf("  PIT no-aleat.: D=%.3f (INLA; SESGADO para discretos, solo referencia) ; LCPO=%.4f", pit_ks, lcpo))
  emit(sprintf("  PIT ALEATOR. : D=%.3f ; cola<.05=%.3f cola>.95=%.3f (esp ~0.05) ; Dunn-Smyth N(%.2f,%.2f) -> %s", rpit_ks, pit_lo, pit_hi, dsr_m, dsr_sd, v_pit))
  emit(sprintf("  Moran resid  : I=%.4f p=%.3f -> %s (esp I~0 tras BYM2)", moranI, moranP, v_mor))
  emit(sprintf("  ACF temporal : lag1=%.3f ; Ljung-Box(12) p=%.3f ; DW=%.3f -> %s", ac1, lb$p.value, dw, v_tmp))
  if(n_bad>0) emit(sprintf("  [aviso] residuos no-finitos: %d", n_bad))
  out
}
