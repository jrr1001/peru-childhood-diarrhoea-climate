suppressPackageStartupMessages({ if (!requireNamespace("here", quietly=TRUE)) install.packages("here", repos="https://cloud.r-project.org"); library(here) })
## clima_OE2_F10b_render_plots.R — FASE 3 Paso 2 (render): figuras NO-mapa F1/F3/F4/F5 en INGLES Q1.
## Lee los CSV de figures/ (de F10a). Guarda TIFF 600dpi (LZW) + PNG preview 150dpi. NO recalcula nada.
options(stringsAsFactors=FALSE, encoding="UTF-8", warn=1)
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
CLIMA<-here::here()
FIG<-file.path(CLIMA,"figures")
savefig<-function(p,name,w,h){
  ggsave(file.path(FIG,paste0(name,".tiff")),p,width=w,height=h,dpi=600,compression="lzw",device="tiff",bg="white")
  ggsave(file.path(FIG,paste0(name,".png")),p,width=w,height=h,dpi=150,bg="white"); cat("[fig]",name,"\n") }
th<-theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold",size=12), plot.subtitle=element_text(size=9,color="grey30"),
  axis.title=element_text(size=10), legend.position="top", legend.title=element_blank(),
  legend.text=element_text(size=9), plot.caption=element_text(size=7,color="grey45",hjust=0))

## ===== F1 — exposure-response =====
f1<-fread(file.path(FIG,"fig1_exposure_response.csv")); f1[,pct:=pctl*100]
p90<-f1[which.min(abs(pctl-0.90))]
pF1<-ggplot(f1,aes(pct,RR))+
  geom_hline(yintercept=1,linetype="dashed",color="grey55")+
  geom_vline(xintercept=80,linetype="dotted",color="#c0392b",linewidth=0.5)+
  geom_ribbon(aes(ymin=lo,ymax=hi),fill="#c0392b",alpha=0.15)+
  geom_line(color="#922b21",linewidth=0.9)+
  annotate("segment",x=90,xend=90,y=0.95,yend=p90$RR,color="#922b21",linetype="dotted",linewidth=0.3)+
  annotate("point",x=90,y=p90$RR,color="#922b21",size=1.9)+
  annotate("text",x=88,y=p90$hi+0.018,label=sprintf("rate ratio at 90th percentile\n= %.2f (%.2f–%.2f)",p90$RR,p90$lo,p90$hi),size=2.8,hjust=1,lineheight=0.9,color="#922b21")+
  annotate("text",x=78.5,y=1.205,label="wet-tail threshold\n(80th percentile)",size=2.7,hjust=1,lineheight=0.9,color="#c0392b")+
  scale_x_continuous(breaks=seq(0,100,20))+
  labs(x="Monthly precipitation percentile (within province)", y="Rate ratio (vs. median)")+th  # Lancet-clean: title/subtitle/caption -> figure legend
savefig(pF1,"F1_exposure_response",6.8,4.8)

## ===== F3 — effect-modification forest =====
f3<-fread(file.path(FIG,"fig3_em_forest.csv"))
L<-rbind(f3[,.(modifier,adj="Unadjusted",beta=beta_unadj,lo=lo_unadj,hi=hi_unadj,P2=P2_unadj)],
         f3[,.(modifier,adj="Region-adjusted",beta=beta_adj,lo=lo_adj,hi=hi_adj,P2=P2_adj)])
ord<-c("Altitude","Improved water","Improved sanitation","Wealth (V190)","Rural")
L[,modifier:=factor(modifier,levels=rev(ord))]; L[,adj:=factor(adj,levels=c("Unadjusted","Region-adjusted"))]
L[,sig:=ifelse(P2<0.05,"*","")]
pF3<-ggplot(L,aes(beta,modifier,color=adj))+
  geom_vline(xintercept=0,linetype="dashed",color="grey55")+
  geom_errorbarh(aes(xmin=lo,xmax=hi),height=0.22,position=position_dodge(width=0.55),linewidth=0.6)+
  geom_point(position=position_dodge(width=0.55),size=2.4)+
  geom_text(aes(x=hi,label=sig),position=position_dodge(width=0.55),hjust=-0.4,size=4.2,show.legend=FALSE)+
  scale_color_manual(values=c("Unadjusted"="#7f8c8d","Region-adjusted"="#1f618d"))+
  labs(x="Effect-modification coefficient (wet-tail × modifier, log-odds scale)", y=NULL)+th  # Lancet-clean: title/subtitle/caption -> figure legend
savefig(pF3,"F3_effect_modification_forest",7.4,4.6)

## ===== F4 — ENSO modification, expressed as RATE RATIO at the 90th percentile by state =====
## RR(p90) = exp(slope * 0.10), since wet80 = max(pctl-0.80,0) = 0.10 at the 90th percentile.
f4<-fread(file.path(FIG,"fig4b_wet80_slope_by_enso.csv"))
f4[, `:=`(RR=exp(slope*0.10), RRlo=exp(lo*0.10), RRhi=exp(hi*0.10))]
f4[,state:=factor(state,levels=c("La Nina","Neutral","El Nino"),labels=c("La Niña","Neutral","El Niño"))]
pF4<-ggplot(f4,aes(state,RR))+
  geom_hline(yintercept=1,linetype="dashed",color="grey55")+
  geom_errorbar(aes(ymin=RRlo,ymax=RRhi),width=0.15,linewidth=0.7,color="#1f618d")+
  geom_point(size=3.2,color="#1f618d")+
  geom_text(aes(label=sprintf("%.2f",RR)),vjust=-0.9,hjust=-0.25,size=3,color="#1f618d")+
  scale_y_continuous(breaks=seq(0.85,1.20,0.05))+
  labs(x="ENSO state (coastal ICEN index)", y="Rate ratio at the 90th percentile")+th  # Lancet-clean: title/subtitle/caption -> figure legend
savefig(pF4,"F4_enso_modification",6.2,4.6)

## ===== F5 — temporal divergence =====
f5<-fread(file.path(FIG,"fig5_annual_series.csv"))
## temp on secondary axis: map 18-21C -> 0-100 (left % scale)
t2l<-function(t)(t-18)/3*100; l2t<-function(y)y/100*3+18
long<-rbind(
  f5[,.(year,val=prev,series="Diarrhoea prevalence (%)")],
  f5[,.(year,val=water,series="Improved water (%)")],
  f5[,.(year,val=insurance,series="Health insurance (%)")],
  f5[,.(year,val=t2l(temp),series="Temperature (°C, right axis)")])
cols<-c("Diarrhoea prevalence (%)"="#922b21","Improved water (%)"="#1f618d",
        "Health insurance (%)"="#138d75","Temperature (°C, right axis)"="#e67e22")
pF5<-ggplot(long,aes(year,val,color=series))+
  geom_line(aes(linetype=series),linewidth=0.9)+geom_point(size=1.3)+
  annotate("text",x=2020,y=t2l(18.05),label="COVID-19",size=2.7,color="grey45")+
  scale_color_manual(values=cols)+
  scale_linetype_manual(values=c("Diarrhoea prevalence (%)"="solid","Improved water (%)"="solid",
        "Health insurance (%)"="solid","Temperature (°C, right axis)"="22"))+
  scale_y_continuous(name="Percent (%)", limits=c(0,100), sec.axis=sec_axis(~l2t(.),name="Temperature (°C)"))+
  scale_x_continuous(breaks=seq(2009,2024,3))+
  labs(x=NULL)+  # Lancet-clean: title/subtitle/caption -> figure legend
  th+theme(legend.position="top",axis.title.y.right=element_text(color="#e67e22"))
savefig(pF5,"F5_temporal_divergence",7.0,4.8)

cat("\n==== END F10b render ====\n")
