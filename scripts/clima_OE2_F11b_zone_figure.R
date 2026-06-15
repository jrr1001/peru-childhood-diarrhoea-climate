suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F11b_zone_figure.R — Figura 6 (2 paneles) — Q1 v2 (ronda 5, 2026-06-12).
## A = mapa de zonas (zonas DISUELTAS en bloques) con OCEANO PACIFICO azul + etiqueta "PACIFIC OCEAN" + tierra SA
##   disuelta gris + mascara Peru anti-sliver (tecnica v6 fig_maps_polished.R); brujula fancy_orienteering. SIN
##   nombres de vecinos. B = trayectorias 2009-2024: Amazonia (high/low jungle) RESALTADA (linea gruesa + banda IC
##   Wilson); las otras 4 zonas finas. LANCET-CLEAN: titulos = solo tags A/B; fuentes armonizadas entre paneles;
##   sin caption embebido (va en la leyenda del manuscrito). Leyenda compartida abajo. TIFF 600dpi + PNG.
## NO cambia datos/resultados (solo cartografia/estetica).
options(stringsAsFactors=FALSE, encoding="UTF-8", warn=1)
suppressPackageStartupMessages({ library(data.table); library(sf); library(terra); library(spData); library(ggplot2); library(ggspatial); library(patchwork) })
sf_use_s2(FALSE)
BASE<-here::here("_external_raw")
SA  <-file.path(BASE,"OUTPUT/Base_General_ENDES/SAGGI_analytic")
CLIMA<-here::here(); FIG<-file.path(CLIMA,"figures"); UTM<-32718
zlab<-c("Coast","Yunga","Quechua","Suni-Puna","High jungle","Low jungle")
zcol<-setNames(c("#F6C141","#E8702A","#9C6114","#7B5BA6","#4DAF4A","#11592E"),zlab)

## ---- geometria limpia ----
e<-new.env(); load(file.path(SA,"external_data","mapsPERU_map_DIST.rda"),envir=e)
dist<-st_make_valid(st_as_sf(get("map_DIST",e))); v<-vect(dist); v$cp<-substr(v$COD_DISTRITO,1,4)
prov_sf<-st_make_valid(st_transform(st_as_sf(terra::fillHoles(terra::aggregate(v,by="cp"))), UTM)); names(prov_sf)[names(prov_sf)=="cp"]<-"cod"
peru_out<-st_make_valid(st_union(prov_sf))

## ---- Sudamerica: base de tierra disuelta (anti-sliver costero) ----
w<-st_make_valid(st_as_sf(spData::world))
saw<-st_transform(st_make_valid(w[!is.na(w$continent) & w$continent=="South America", c("name_long")]), UTM)
sa_land<-st_make_valid(st_union(saw))

## ---- ventana (mas espacio al oeste para la etiqueta del oceano) ----
bb<-st_bbox(prov_sf); MX<-150000
xl<-c(bb[["xmin"]]-MX*1.45,bb[["xmax"]]+MX*0.35); yl<-c(bb[["ymin"]]-MX*0.9,bb[["ymax"]]+MX*0.7)
viewp<-st_as_sfc(st_bbox(c(xmin=xl[1],ymin=yl[1],xmax=xl[2],ymax=yl[2]),crs=UTM))
oc<-st_cast(st_make_valid(st_difference(viewp, sa_land)),"POLYGON")
ocean<-st_sf(lab="PACIFIC\nOCEAN", geometry=st_sfc(st_point_on_surface(oc[which.max(st_area(oc))]),crs=UTM))
base_land<-list(
  geom_sf(data=sa_land, fill="grey88", color="grey72", linewidth=0.3),
  geom_sf(data=peru_out, fill="grey88", color=NA))

## ---- panel A: mapa de zonas (limpio, oceano + label) ----
f6<-fread(file.path(FIG,"fig6_zones.csv")); f6[,cod:=sprintf("%04d",as.integer(prov))]
zmap<-c("1_Coast"="Coast","2_Yunga"="Yunga","3_Quechua"="Quechua","4_Suni_Puna"="Suni-Puna","5_High_jungle"="High jungle","6_Low_jungle"="Low jungle")
f6[, zone:=factor(zmap[zona6], levels=zlab)]
mp6<-merge(prov_sf, f6[,.(cod,zone)], by="cod", all.x=TRUE)
## disolver a BLOQUES de zona (sin lineas internas de provincia)
zlevs<-levels(f6$zone)
zone_diss<-do.call(rbind, lapply(zlevs, function(zz){ idx<-which(mp6$zone==zz); if(!length(idx)) return(NULL)
   st_sf(zone=factor(zz,levels=zlevs), geometry=st_sfc(st_union(st_geometry(mp6[idx,])), crs=st_crs(mp6))) }))
zone_diss<-st_make_valid(zone_diss)
pA<-ggplot()+ base_land +
  geom_sf(data=zone_diss, aes(fill=zone), color="grey45", linewidth=0.18)+
  geom_sf(data=peru_out, fill=NA, color="grey20", linewidth=0.5)+
  geom_sf_text(data=ocean, aes(label=lab), size=2.9, color="#3a6ea5", fontface="italic", lineheight=0.9)+
  scale_fill_manual(values=zcol, name="Ecological zone", na.value="grey85", drop=FALSE)+
  annotation_scale(location="bl",width_hint=0.25,height=unit(0.14,"cm"),text_cex=0.55,line_width=0.5)+
  annotation_north_arrow(location="tl",height=unit(0.8,"cm"),width=unit(0.7,"cm"),pad_x=unit(0.15,"cm"),pad_y=unit(0.15,"cm"),style=north_arrow_fancy_orienteering())+
  coord_sf(xlim=xl,ylim=yl,datum=st_crs(4326),expand=FALSE)+
  labs(title="A", x=NULL,y=NULL)+
  theme_bw(base_size=10)+theme(panel.background=element_rect(fill="#eaf2f8"),
    panel.grid=element_line(color=alpha("grey60",0.25),linewidth=0.2), panel.border=element_rect(color="grey55",fill=NA,linewidth=0.5),
    plot.title=element_text(size=12,face="bold"), axis.text=element_text(size=7))

## ---- panel B: trayectorias con IC Wilson; Amazonia resaltada ----
pr6<-fread(file.path(FIG,"prev_by_zone_year.csv")); pr6[, zone:=factor(zone_en, levels=zlab)]
zc<-1.96; pr6[, `:=`(p=prev/100, nn=children)]
pr6[, `:=`(ci_lo=100*(p+zc^2/(2*nn)-zc*sqrt(p*(1-p)/nn+zc^2/(4*nn^2)))/(1+zc^2/nn),
           ci_hi=100*(p+zc^2/(2*nn)+zc*sqrt(p*(1-p)/nn+zc^2/(4*nn^2)))/(1+zc^2/nn))]
am<-pr6[zone %in% c("High jungle","Low jungle")]; ot<-pr6[!zone %in% c("High jungle","Low jungle")]
pB<-ggplot()+
  geom_ribbon(data=am, aes(year,ymin=ci_lo,ymax=ci_hi,fill=zone), alpha=0.16)+
  geom_line(data=ot, aes(year,prev,color=zone), linewidth=0.7, alpha=0.9)+
  geom_line(data=am, aes(year,prev,color=zone), linewidth=1.4)+
  geom_point(data=am, aes(year,prev,color=zone), size=1.4)+
  scale_color_manual(values=zcol, name="Ecological zone", drop=FALSE)+
  scale_fill_manual(values=zcol, guide="none")+
  scale_x_continuous(breaks=seq(2009,2024,3))+ scale_y_continuous(limits=c(0,30),breaks=seq(0,30,5))+
  labs(title="B", x=NULL, y="Diarrhoea prevalence (%)")+
  theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(), plot.title=element_text(size=12,face="bold"), axis.text=element_text(size=8))

## ---- combinar: mapa MAS GRANDE + leyenda compartida abajo ----
fig6 <- (pA + pB + plot_layout(widths=c(1.18, 1.0))) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.title=element_text(size=9), legend.text=element_text(size=8), legend.key.size=unit(0.45,"cm"))
ggsave(file.path(FIG,"F6_ecological_zones.tiff"), fig6, width=11.5, height=7.0, dpi=600, compression="lzw", device="tiff", bg="white")
ggsave(file.path(FIG,"F6_ecological_zones.png"),  fig6, width=11.5, height=7.0, dpi=150, bg="white")
cat("[fig] F6 redesigned (ocean + label, Lancet-clean A/B, harmonized fonts)\n==== END F11b ====\n")
