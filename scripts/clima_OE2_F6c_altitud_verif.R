suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F6c_altitud_verif.R — READ-ONLY: ¿ENDES trae altitud (HV040 u otra)?
## Verifica presencia/cobertura por año, si es a nivel cluster, y agregabilidad a provincia (sanity vs region natural).
## NO muta. Solo lee pooled_e4 (readRDS) + panel (parquet).
options(stringsAsFactors=FALSE, encoding="UTF-8", width=200, warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow) })
BASE <- here::here("_external_raw")
POOL <- file.path(BASE,"OUTPUT/Base_General_ENDES/pooled_e4")
DATA <- file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_clima/data")
YMIN<-2009L; YMAX<-2024L
PAT <- "HV040|ALTIT|ALTUR|MSNM|ELEV|^SALT|_ALT|ALT_|^ALT$"
num <- function(x) suppressWarnings(as.numeric(as.character(x)))

chk <- function(nm, d){
  hits <- grep(PAT, names(d), ignore.case=TRUE, value=TRUE)
  cat(sprintf("[%s] (%d cols) candidatos altitud: %s\n", nm, ncol(d), ifelse(length(hits),paste(hits,collapse=", "),"NINGUNO")))
  hits
}

cat("==== Verificacion ALTITUD en pooled_e4 (read-only) ====\n")
hog <- readRDS(file.path(POOL,"hogar_pool_2004_2024.rds")); setDT(hog); hog<-hog[survey_year%in%YMIN:YMAX]
h_hits <- chk("hogar", hog)
nm5 <- readRDS(file.path(POOL,"nino_menor5_pool_2004_2024.rds")); setDT(nm5); nm5<-nm5[survey_year%in%YMIN:YMAX]
n_hits <- chk("nm5", nm5)
muj <- readRDS(file.path(POOL,"mujer_pool_2004_2024.rds")); setDT(muj); muj<-muj[survey_year%in%YMIN:YMAX]
m_hits <- chk("mujer", muj)

## elegir la fuente: hogar primero (HV040 vive en household)
src <- NULL; col <- NULL
if(length(h_hits)){ src<-hog; srcn<-"hogar"; col<-h_hits[1] } else if(length(n_hits)){ src<-nm5; srcn<-"nm5"; col<-n_hits[1] }

if(is.null(col)){
  cat("\n-> ENDES (pooled) NO expone columna de altitud en estos 3 modulos.\n")
  cat("   Siguiente paso si se requiere: revisar crudos RECH0/RECH23 (HV040 nativo DHS) o paquete R externo.\n")
} else {
  cat(sprintf("\n## Fuente elegida: %s$%s\n", srcn, col))
  x <- num(src[[col]])
  cat(sprintf("no-NA global: %.1f%% ; rango [%.0f, %.0f] m ; mediana %.0f m\n",
      100*mean(!is.na(x)), min(x,na.rm=T), max(x,na.rm=T), median(x,na.rm=T)))
  cat("cobertura por anio:\n")
  print(src[, .(cov_pct=round(100*mean(!is.na(num(get(col)))),1), n=.N), by=survey_year][order(survey_year)])
  ## ¿nivel cluster? (constante dentro de HV001 por año)
  cl <- intersect(c("HV001","V001","CLUSTER","conglomerado"), names(src))
  if(length(cl)){
    sdw <- src[!is.na(num(get(col))), .(sdw=sd(num(get(col)))), by=c(cl[1],"survey_year")]
    cat(sprintf("variacion intra-cluster (sd media): %.2f m -> %s\n",
        mean(sdw$sdw,na.rm=T), ifelse(mean(sdw$sdw,na.rm=T)<1,"CONSTANTE intra-cluster (altitud de cluster GPS)","varia")))
  }
  ## agregar a provincia + sanity vs region natural
  prov_col <- intersect(c("UBIGEO_PROV","H_PROV","prov"), names(src))
  if(length(prov_col)){
    src[, provx := get(prov_col[1])]
    pa <- src[!is.na(provx) & !is.na(num(get(col))), .(alt_prov=mean(num(get(col)))), by=provx]
    P <- as.data.table(read_parquet(file.path(DATA,"panel_analitico_mes_2009_2024.parquet")))
    reg <- unique(P[, .(provx=prov, region)])
    pa <- merge(pa, reg, by="provx")
    cat(sprintf("\nprovincias con altitud agregada: %d de %d (panel)\n", nrow(pa), uniqueN(P$prov)))
    cat("SANITY altitud mediana por region natural (esperado Costa<Selva<Sierra):\n")
    print(pa[, .(alt_mediana=round(median(alt_prov),0), alt_p25=round(quantile(alt_prov,.25),0),
                 alt_p75=round(quantile(alt_prov,.75),0), n_prov=.N), by=region][order(alt_mediana)])
  }
}
cat("\n==== FIN verificacion altitud ====\n")
