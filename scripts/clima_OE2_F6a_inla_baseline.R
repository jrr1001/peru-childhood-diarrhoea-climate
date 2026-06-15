suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6a_inla_baseline.R — Fase 6a: grafo BYM2 + modelo INLA BASE (smoke test).
## Binomial n_casos/N_ninos ~ clima lineal (anomalías) + ENSO + confusores
##   + BYM2(provincia) + RW1(tiempo) + RW1 cíclico(mes estacional). Confirma convergencia.
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(sf); library(spdep); library(INLA) })
BASE <- here::here("_external_raw")
CLIMA<- here::here(); DATA<-file.path(CLIMA,"data"); SCR<-file.path(CLIMA,"scripts")
P <- as.data.table(read_parquet(file.path(DATA,"panel_analitico_mes_2009_2024.parquet")))
prov_sf <- readRDS(file.path(DATA,"prov_196.rds"))

## ---- grafo de adyacencia (BYM2) ----
cat("Construyendo adyacencia provincial...\n")
nb <- poly2nb(prov_sf, queen=TRUE)
cc <- n.comp.nb(nb)
cat(sprintf("provincias: %d ; vecinos: mediana %d ; sin vecinos: %d ; componentes conexas: %d\n",
            length(nb), as.integer(median(card(nb))), sum(card(nb)==0), cc$nc))
gfile <- file.path(SCR,"prov_196.graph"); nb2INLA(gfile, nb); g <- inla.read.graph(gfile)

## ---- preparar datos ----
P[, prov_id := match(prov, prov_sf$provcod)]
P[, time_id := (year-2009L)*12L + month]
P[, month_id := month]
stopifnot(all(!is.na(P$prov_id)), all(P$n_casos<=P$N_ninos))
## estandarizar covariables continuas (ayuda a INLA)
zc <- c("t_anom","p_anom","icen","nse_score","educ_sup","rural_prop","dpt3_prop","agua_mej_prop_prelim","v481_aseg")
for(v in zc) P[, (paste0("z_",v)) := as.numeric(scale(get(v)))]

pc_prec <- list(prec=list(prior="pc.prec", param=c(1,0.01)))
form <- n_casos ~ z_t_anom + z_p_anom + z_icen + z_nse_score + z_educ_sup + z_rural_prop +
        z_dpt3_prop + z_agua_mej_prop_prelim + z_v481_aseg +
        f(prov_id, model="bym2", graph=g, scale.model=TRUE, constr=TRUE,
          hyper=list(prec=list(prior="pc.prec",param=c(1,0.01)), phi=list(prior="pc",param=c(0.5,0.5)))) +
        f(time_id, model="rw1", hyper=pc_prec, scale.model=TRUE) +
        f(month_id, model="rw1", cyclic=TRUE, hyper=pc_prec, scale.model=TRUE)

cat("Ajustando INLA (base)...\n"); t0<-Sys.time()
m <- tryCatch(inla(form, family="binomial", Ntrials=N_ninos, data=P,
             control.compute=list(dic=TRUE, waic=TRUE, cpo=TRUE),
             control.predictor=list(link=1), control.inla=list(strategy="adaptive"),
             verbose=FALSE), error=function(e){ cat("INLA ERROR:", conditionMessage(e), "\n"); NULL })
cat(sprintf("tiempo INLA: %.1f min\n", as.numeric(difftime(Sys.time(),t0,units="mins"))))

if(!is.null(m)){
  cat("\n## Efectos fijos (log-odds; z = por 1 SD):\n")
  fe <- as.data.table(m$summary.fixed, keep.rownames="var")[, .(var, mean=round(mean,3), sd=round(sd,3),
        q025=round(`0.025quant`,3), q975=round(`0.975quant`,3))]
  print(fe)
  cat(sprintf("\nDIC=%.1f  WAIC=%.1f  mean.CPO=%.4f  fallos.cpo=%d\n",
      m$dic$dic, m$waic$waic, mean(m$cpo$cpo,na.rm=TRUE), sum(m$cpo$failure>0,na.rm=TRUE)))
  cat("\n## Hiperparámetros (precisiones -> varianzas):\n")
  hp <- as.data.table(m$summary.hyperpar, keep.rownames="par")[, .(par, mean=round(mean,3), q025=round(`0.025quant`,3), q975=round(`0.975quant`,3))]
  print(hp)
  ## VPC espacial aproximado
  cat(sprintf("\nConvergencia: %s ; mode status: %s\n",
      ifelse(m$mode$mode.status==0 || is.null(m$mode$mode.status),"OK","REVISAR"), as.character(m$mode$mode.status)))
  saveRDS(m, file.path(DATA,"f6a_inla_baseline.rds"))
  cat("Guardado: f6a_inla_baseline.rds\n")
} else cat("INLA no ajustó — revisar.\n")
cat("\n==== FIN F6a baseline ====\n")
