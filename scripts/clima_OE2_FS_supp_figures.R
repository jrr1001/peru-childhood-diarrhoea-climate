suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_FS_supp_figures.R — Figuras suplementarias S1-S3, Lancet-clean (sin titulo embebido). TIFF 600dpi + PNG.
## FS1: pendientes wet-tail por estado ENSO (log-odds) <- fig4b csv (companion log-odds de Fig4 RR).
## FS2: seleccion de encoding, incremento OOS vs nulo (z, year-clustered) <- valores VERIFICADOS de F7e (z_anio).
## FS3: validacion de sesgo ERA5-crudo vs PISCO (overlap 2009-2019) <- parquets crudos. NO cambia resultados.
options(stringsAsFactors=FALSE, encoding="UTF-8", warn=1)
suppressPackageStartupMessages({ library(data.table); library(arrow); library(ggplot2); library(patchwork) })
BASE<-here::here("_external_raw")
CLIMA<-here::here(); FIG<-file.path(CLIMA,"figures"); DATA<-file.path(CLIMA,"data")
th<-theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(), plot.title=element_text(size=12,face="bold"),
  axis.title=element_text(size=10), axis.text=element_text(size=9), legend.position="none")

## ===== FS1 — ENSO categorical wet-tail slopes (log-odds) =====
f4<-fread(file.path(FIG,"fig4b_wet80_slope_by_enso.csv"))
f4[,state:=factor(state,levels=c("La Nina","Neutral","El Nino"),labels=c("La Niña","Neutral","El Niño"))]
pS1<-ggplot(f4,aes(state,slope))+
  geom_hline(yintercept=0,linetype="dashed",color="grey55")+
  geom_errorbar(aes(ymin=lo,ymax=hi),width=0.15,linewidth=0.7,color="#1f618d")+
  geom_point(size=3.2,color="#1f618d")+
  geom_text(aes(label=sprintf("%.2f",slope)),vjust=-0.9,hjust=-0.25,size=3,color="#1f618d")+
  labs(x="ENSO state (coastal ICEN index)", y="Wet-tail slope (log-odds)")+th
ggsave(file.path(FIG,"FigS1_enso_slopes_logodds.tiff"),pS1,width=6.2,height=4.4,dpi=600,compression="lzw",device="tiff",bg="white")
ggsave(file.path(FIG,"FigS1_enso_slopes_logodds.png"),pS1,width=6.2,height=4.4,dpi=150,bg="white")
cat("[figS1] enso slopes\n")

## ===== FS2 — exposure-encoding selection, OOS increment vs null (z, year-clustered) =====
## valores verificados de F7e_seleccion.md (columna z_anio, clustering apropiado)
s2<-data.table(enc=c("Monthly precip\npercentile (M2)","Very-wet-day\nfraction R95p","Days ≥20 mm","Max 1-day\nrainfall","Consecutive\ndry days"),
               z=c(1.43,0.52,0.48,-0.14,-0.39))
s2[,enc:=factor(enc,levels=enc)]
pS2<-ggplot(s2,aes(enc,z,fill=z>0))+
  geom_hline(yintercept=0,color="grey55")+
  geom_hline(yintercept=2,linetype="dashed",color="#c0392b")+
  geom_col(width=0.6,show.legend=FALSE)+
  geom_text(aes(label=sprintf("%.2f",z)),vjust=ifelse(s2$z>=0,-0.5,1.3),size=3)+
  annotate("text",x=4.6,y=2.08,label="robustness threshold (z=2)",size=2.7,color="#c0392b",hjust=1)+
  scale_fill_manual(values=c("TRUE"="#5dade2","FALSE"="#aeb6bf"))+
  scale_y_continuous(limits=c(-0.8,2.3),breaks=seq(0,2,0.5))+
  labs(x=NULL, y="Out-of-sample increment vs null (z, year-clustered)")+th+
  theme(axis.text.x=element_text(size=8))
ggsave(file.path(FIG,"FigS2_encoding_selection.tiff"),pS2,width=7.0,height=4.6,dpi=600,compression="lzw",device="tiff",bg="white")
ggsave(file.path(FIG,"FigS2_encoding_selection.png"),pS2,width=7.0,height=4.6,dpi=150,bg="white")
cat("[figS2] encoding selection\n")

## ===== FS3 — bias validation: raw ERA5 vs PISCO (2009-2019 overlap) =====
e<-as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_era5_2009_2024.parquet"),mmap=FALSE))[year<=2019]
p<-as.data.table(read_parquet(file.path(DATA,"clima_prov_mes_pisco_2009_2019.parquet"),mmap=FALSE))
m<-merge(e[,.(provcod,year,month,era5_t=t2m_C,era5_p=precip_mm_mes)],
         p[,.(provcod,year,month,pisco_t=tmean,pisco_p=precip_mm)], by=c("provcod","year","month"))
cat(sprintf("FS3 overlap rows merged: %d ; temp r=%.3f ; precip r=%.3f\n", nrow(m),
            cor(m$era5_t,m$pisco_t,use="complete.obs"), cor(m$era5_p,m$pisco_p,use="complete.obs")))
tlim<-range(c(m$pisco_t,m$era5_t),na.rm=TRUE); plim<-range(c(m$pisco_p,m$era5_p),na.rm=TRUE)
pA<-ggplot(m,aes(pisco_t,era5_t))+geom_abline(slope=1,intercept=0,linetype="dashed",color="#c0392b")+
  geom_point(alpha=0.04,size=0.3,color="#1f618d")+coord_equal(xlim=tlim,ylim=tlim)+
  labs(title="A", x="PISCO mean temperature (°C)", y="ERA5-Land temperature (°C)")+th
pB<-ggplot(m,aes(pisco_p,era5_p))+geom_abline(slope=1,intercept=0,linetype="dashed",color="#c0392b")+
  geom_point(alpha=0.04,size=0.3,color="#1f618d")+coord_equal(xlim=plim,ylim=plim)+
  labs(title="B", x="PISCO monthly precipitation (mm)", y="ERA5-Land precipitation (mm)")+th
figS3<-pA+pB+plot_layout(ncol=2)
ggsave(file.path(FIG,"FigS3_bias_era5_pisco.tiff"),figS3,width=10.5,height=5.2,dpi=600,compression="lzw",device="tiff",bg="white")
ggsave(file.path(FIG,"FigS3_bias_era5_pisco.png"),figS3,width=10.5,height=5.2,dpi=150,bg="white")
cat("[figS3] bias validation\n==== END FS supp figures ====\n")
