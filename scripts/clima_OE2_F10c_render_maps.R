suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F10c_render_maps.R — Figura 2 (AF por provincia) — Q1 v2 (ronda 5, 2026-06-12).
## Cambios (feedback autor): (1) OCEANO PACIFICO azul + etiqueta "PACIFIC OCEAN" (estandar manuscrito v6):
##   tierra sudamericana DISUELTA gris (grey88, costa fina grey72) + MASCARA Peru gris SIN borde => relleno
##   anti-sliver del desajuste costa world<->INEI (tecnica fig_maps_polished.R); choropleth encima; contorno
##   nacional grey20. SIN nombres de paises vecinos (decision clima). (2) LANCET-CLEAN: SIN titulo/subtitulo/
##   caption embebidos (van en la leyenda del manuscrito). (3) Leyenda con rangos limpios (guion, sin corchetes
##   de cut()). (4) Brujula fancy_orienteering + escala con tamanos armonizados con F6.
## Geometria mapsPERU disuelta 196 prov (terra+fillHoles), UTM18S. TIFF 600dpi + PNG. NO cambia datos/resultados.
options(stringsAsFactors=FALSE, encoding="UTF-8", warn=1)
suppressPackageStartupMessages({ library(data.table); library(sf); library(terra); library(spData); library(ggplot2); library(ggspatial); library(classInt) })
sf_use_s2(FALSE)
BASE<-here::here("_external_raw")
SA  <-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_analytic")
CLIMA<-here::here(); FIG<-file.path(CLIMA,"figures"); UTM<-32718

## ---- geometria 196 prov (limpia) ----
e<-new.env(); load(file.path(SA,"external_data","mapsPERU_map_DIST.rda"),envir=e)
dist<-st_make_valid(st_as_sf(get("map_DIST",e))); v<-vect(dist); v$cp<-substr(v$COD_DISTRITO,1,4)
prov_sf<-st_make_valid(st_transform(st_as_sf(terra::fillHoles(terra::aggregate(v,by="cp"))), UTM)); names(prov_sf)[names(prov_sf)=="cp"]<-"cod"
peru_out<-st_make_valid(st_union(prov_sf))

## ---- Sudamerica: base de tierra disuelta (anti-sliver costero) ----
w<-st_make_valid(st_as_sf(spData::world))
sa<-st_transform(st_make_valid(w[!is.na(w$continent) & w$continent=="South America", c("name_long")]), UTM)
sa_land<-st_make_valid(st_union(sa))

## ---- ventana (mas espacio al oeste para la etiqueta del oceano) ----
bb<-st_bbox(prov_sf); MX<-150000
xl<-c(bb[["xmin"]]-MX*1.45, bb[["xmax"]]+MX*0.35); yl<-c(bb[["ymin"]]-MX*0.9, bb[["ymax"]]+MX*0.7)
viewp<-st_as_sfc(st_bbox(c(xmin=xl[1],ymin=yl[1],xmax=xl[2],ymax=yl[2]),crs=UTM))
oc<-st_cast(st_make_valid(st_difference(viewp, sa_land)),"POLYGON")
ocean<-st_sf(lab="PACIFIC\nOCEAN", geometry=st_sfc(st_point_on_surface(oc[which.max(st_area(oc))]),crs=UTM))

## ---- capas base tierra/oceano + etiqueta (compartidas) ----
base_land<-list(
  geom_sf(data=sa_land, fill="grey88", color="grey72", linewidth=0.3),  # masa de tierra uniforme + costa fina
  geom_sf(data=peru_out, fill="grey88", color=NA))                       # enmascara area de Peru (anti-sliver)
ocean_lab<-geom_sf_text(data=ocean, aes(label=lab), size=4.2, color="#3a6ea5", fontface="italic", lineheight=0.9)

base_theme<-theme_bw(base_size=10)+theme(panel.background=element_rect(fill="#eaf2f8"),
  panel.grid=element_line(color=alpha("grey60",0.25),linewidth=0.2),
  panel.border=element_rect(color="grey55",fill=NA,linewidth=0.5),
  legend.position="right",
  legend.key.size=unit(0.5,"cm"), legend.text=element_text(size=8), legend.title=element_text(size=8.5),
  axis.text=element_text(size=7))

## ===== F2 — AF por provincia, CLASIFICADO por cuantiles =====
f2<-fread(file.path(FIG,"fig2_province_af.csv")); f2[,cod:=sprintf("%04d",as.integer(prov))]
mp2<-merge(prov_sf,f2,by="cod",all.x=TRUE)
br<-classIntervals(mp2$AF_pct, n=5, style="quantile")$brks
br<-unique(round(br,2)); mp2$AFc<-cut(mp2$AF_pct, breaks=br, include.lowest=TRUE, dig.lab=3)
labs_raw<-levels(mp2$AFc)                                                 # niveles internos (corchetes de cut)
labs<-paste0(formatC(br[-length(br)],format="f",digits=2), "–", formatC(br[-1],format="f",digits=2))  # rangos limpios con guion
cols<-c("#fee6ce","#fdae6b","#f16913","#d94801","#7f2704")[seq_along(labs_raw)]
cat(sprintf("F2 AF [%.2f,%.2f] ; clases: %s\n", min(f2$AF_pct),max(f2$AF_pct), paste(labs,collapse=" ")))
pF2<-ggplot()+ base_land +
  geom_sf(data=mp2,aes(fill=AFc),color="grey55",linewidth=0.08)+
  geom_sf(data=peru_out,fill=NA,color="grey20",linewidth=0.5)+
  ocean_lab+
  scale_fill_manual(values=setNames(cols,labs_raw), labels=labs, name="Attributable\nfraction (%)", na.value="grey85", drop=FALSE)+
  annotation_scale(location="bl",width_hint=0.25,height=unit(0.15,"cm"),text_cex=0.6,line_width=0.5)+
  annotation_north_arrow(location="tl",height=unit(0.9,"cm"),width=unit(0.78,"cm"),
                         pad_x=unit(0.2,"cm"),pad_y=unit(0.2,"cm"),style=north_arrow_fancy_orienteering())+
  coord_sf(xlim=xl,ylim=yl,datum=st_crs(4326),expand=FALSE)+
  labs(x=NULL,y=NULL)+base_theme
ggsave(file.path(FIG,"F2_province_attributable_fraction.tiff"),pF2,width=7.0,height=7.4,dpi=600,compression="lzw",device="tiff",bg="white")
ggsave(file.path(FIG,"F2_province_attributable_fraction.png"),pF2,width=7.0,height=7.4,dpi=160,bg="white")
cat("[map] F2 redesigned (ocean + label, Lancet-clean, clean legend)\n==== END F10c ====\n")
