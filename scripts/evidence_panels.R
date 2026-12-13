panel_pair <- function(left,right,tag,title,widths=c(1,1)) {
  top <- gridExtra::arrangeGrob(grobs=list(to_grob(left),to_grob(right)),nrow=1,widths=widths)
  gridExtra::arrangeGrob(text_header(paste(tag," ",title),8.7),top,ncol=1,heights=unit.c(unit(4.3,"mm"),unit(1,"null")))
}

depth_balance <- function() {
  z <- readx("balance")
  keep <- z[stage=="After",patient]
  z <- z[patient%in%keep]
  z[,stage:=factor(stage,levels=c("Before","After"))]
  stopifnot(length(keep)==21,nrow(z)==42)
  ggplot(z,aes(stage,abs(SMD_log_UMI),group=patient))+
    geom_line(colour=P$grey,linewidth=.49,alpha=.62) +
    outlined(size=1.43)+
    labs(x=NULL,y="Absolute SMD",subtitle="21 patients · 4,241 matched cell pairs",
      caption="After matching: median patient mean\n8,612 detected · 8,601 undetected UMI")+
    theme(plot.caption=element_text(hjust=0,size=7.4))
}

matched_controls <- function() {
  cycle <- readp("4b")[pathway%in%c("HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT")]
  cycle[,label:=fifelse(pathway=="HALLMARK_E2F_TARGETS","E2F targets","G2M checkpoint")]
  genes <- readx("matched_DE")[gene%in%c("COL1A1","COL3A1","FN1","POSTN","SPARC")]
  stopifnot(nrow(cycle)==2,nrow(genes)==5)
  strip <- function(d,val,group,x) {
    ggplot(d,aes(.data[[val]],.data[[group]]))+
      geom_vline(xintercept=0,linetype=2,colour=P$grey,linewidth=.49)+
      geom_segment(aes(xend=0,yend=.data[[group]]),colour=P$grey,linewidth=.49)+
      outlined(size=1.9)+
      labs(x=x,y=NULL)+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
  }
  a <- strip(cycle,"NES","label","NES")+labs(title="Cell-cycle sets",subtitle="Both adjusted P = 1.000")
  b <- strip(genes,"logFC","gene","log2 fold change")+labs(title="Representative matrix genes",subtitle="Mixed effects · FDR > 0.05")
  panel_pair(a,b,"d","Cell-cycle and matrix comparisons",c(.83,1))
}

continuous_ifn <- function() {
  z <- readx("continuous_patient_correlations")
  summ <- readx("continuous_summary")
  stopifnot(nrow(z)==50,nrow(summ)==2)
  z[,program:=shortpath(pathway)]
  summ[,program:=shortpath(pathway)]
  ggplot(z,aes(partial_r,program,fill=program))+
    geom_vline(xintercept=0,linetype=2,linewidth=.49,colour=P$grey)+
    ggbeeswarm::geom_quasirandom(groupOnX=FALSE,width=.19,size=1.55,shape=21,colour="white",stroke=.12)+
    geom_segment(data=summ,aes(x=CI_low,xend=CI_high,y=program,yend=program),inherit.aes=FALSE,linewidth=.55,colour=ink)+
    geom_point(data=summ,aes(x=median_r,y=program,fill=program),inherit.aes=FALSE,shape=23,colour="white",stroke=.12,size=2.75)+
    scale_fill_manual(values=P$pathway,guide="none")+
    labs(x="Within-patient partial ρ",y=NULL,subtitle="All 25 patients · continuous expression")
}

patient_coupling_grid <- function() {
  z <- readp("4e")[population%in%c("LUAD_all","LUAD_Myo")&readout=="MHC_I6"&model%in%c("technical_IFN6","full_background")]
  z[,compartment:=factor(population,levels=c("LUAD_Myo","LUAD_all"),labels=c("Myo","CAF"))]
  z[,model_label:=factor(model,levels=c("technical_IFN6","full_background"),labels=c("Technical + IFN6","Full adjustment"))]
  stopifnot(nrow(z)==100,uniqueN(z$patient)==25,all(z[,.N,by=patient]$N==4))
  lim <- c(-.2,.5)
  stopifnot(all(z$r>=lim[1]&z$r<=lim[2]))
  z[,row:=as.integer(compartment)+ifelse(model=="full_background",.075,-.075)]
  p <- ggplot(z,aes(r,row,shape=model_label,fill=model_label))+
    geom_vline(xintercept=0,linetype=2,colour=P$grey,linewidth=.49)+
    geom_hline(yintercept=1.5,colour="white",linewidth=.44)+
    geom_line(aes(group=compartment),linewidth=.49,colour=P$grey)+
    geom_point(colour="white",size=1.80,stroke=.12)+
    facet_wrap(~patient,ncol=5)+
    scale_x_continuous(limits=lim,expand=expansion(add=0))+
    scale_y_continuous(limits=c(.61,2.39),expand=expansion(add=0))+
    scale_shape_manual(values=c(21,23))+
    scale_fill_manual(values=c(blue,red))+
    labs(x=NULL,y=NULL,shape=NULL,fill=NULL,
      subtitle="Upper track: whole CAF   •   Lower track: Myo",
      caption="Full adjustment: 25/25 whole CAF and 23/25 Myo coefficients positive.")+
    axisless + theme(strip.text=element_text(size=6.8,face="bold",margin=margin(.2,2,.2,2)),
      strip.background=element_rect(fill="#E9ECF2",colour=NA),
      panel.background=element_rect(fill="#F5F6F9",colour=NA),panel.spacing=unit(1.25,"mm"),
      legend.box.spacing=unit(.5,"mm"),legend.margin=margin(0),plot.caption=element_text(size=7.3,hjust=0))
  plot <- to_grob(chart(p,"g","Patient-specific coupling in postoperative lung cancer"))
  x <- unit(.5,"npc")+unit((c(-.2,0,.25,.5)-mean(lim))/diff(lim)*32,"mm")
  rule <- grobTree(
    segmentsGrob(x[1],unit(8.2,"mm"),x[4],unit(8.2,"mm"),gp=gpar(col=ink,lwd=1.05)),
    segmentsGrob(x,unit(8.2,"mm"),x,unit(7.25,"mm"),gp=gpar(col=ink,lwd=.95)),
    textGrob(c("−0.20","0","0.25","0.50"),x=x,y=unit(5.2,"mm"),gp=gpar(col=ink,fontfamily="Arial",fontsize=7.2)),
    textGrob("Shared scale · within-patient partial ρ",y=unit(1.9,"mm"),gp=gpar(col=ink,fontfamily="Arial",fontsize=7.5)))
  gridExtra::arrangeGrob(plot,rule,ncol=1,heights=unit.c(unit(1,"null"),unit(9.7,"mm")))
}

cosmx_lineages <- function() {
  z <- readx("lineage_measurements")
  labels <- c("Endothelial cells"="Endothelium","Fibroblasts"="Fibroblasts","Macrophages"="Macrophages",
             "Mast cells"="Mast","Monocytes"="Monocytes","Plasma cells"="Plasma","Smooth muscle cells"="Smooth muscle",
             "T cells"="T cells","Tumor cells"="Tumour","Unknown"="Unknown")
  stopifnot(all(z$lineage%in%names(P$label_spatial)))
  hpal=setNames(ifelse(names(P$label_spatial)=="Fibroblasts",navy,slate),names(P$label_spatial))
  z[,lab:=labels[lineage]]
  ggplot(z,aes(positive_fraction,reorder(lab,positive_fraction)))+
    geom_segment(aes(x=0,xend=positive_fraction,yend=reorder(lab,positive_fraction),colour=lineage),linewidth=.70)+
    geom_point(aes(fill=lineage),shape=21,colour="white",stroke=.12,size=2.2)+
    scale_fill_manual(values=hpal,guide="none")+scale_colour_manual(values=hpal,guide="none")+
    scale_x_continuous(breaks=c(0,.1,.2,.3),labels=scales::label_percent(accuracy=1),expand=expansion(mult=c(.02,.07)))+
    theme(axis.ticks.y=element_blank(),axis.text.y=element_text(size=7.15))+
    labs(x="Cells with ≥1 count",y=NULL)
}

cosmx_field_coverage <- function() {
  fov <- readx("FOV_tumor_distance")
  z <- readx("FOV_identity_measurements")[QC==20&definition%in%c("author_CAF","strict_remote")]
  z <- merge(CJ(fov=sort(fov$fov),definition=c("author_CAF","strict_remote")),z,by=c("fov","definition"),all.x=TRUE)
  z[,label:=fifelse(definition=="author_CAF","Author-labelled","Strict, remote")]
  ggplot(z[!is.na(cells)],aes(fov,cells,shape=label,fill=label))+
    geom_point(colour="white",stroke=.12,size=1.85)+
    scale_shape_manual(values=c(21,24))+
    scale_fill_manual(values=unname(P$identity[c("author_CAF","strict_remote")]))+
    labs(x="Field of view",y="Fibroblasts retained",shape=NULL,fill=NULL,
      caption="Blank: no eligible cells for that rule.")+
    theme(plot.caption=element_text(size=7.2,hjust=0))
}

cosmx_distance <- function() {
  z <- readx("FOV_tumor_distance")[eligible==TRUE]
  stopifnot(nrow(z)==19,all(!is.na(z$rho_IFN5_library_area)))
  ggplot(z,aes(rho_IFN5_library_area,reorder(factor(fov),rho_IFN5_library_area)))+
    geom_vline(xintercept=0,linetype=2,linewidth=.49,colour=P$muted)+
    geom_segment(aes(x=0,xend=rho_IFN5_library_area,yend=reorder(factor(fov),rho_IFN5_library_area)),linewidth=.49,colour=P$grey)+
    outlined(size=1.55)+
    labs(x="Adjusted distance correlation",y="Field ID",subtitle="19 evaluable fields · mixed directions")+
    theme(axis.ticks.y=element_blank(),axis.text.y=element_text(size=6.6,margin=margin(r=2)))
}

lung_ifn_context <- function() {
  z <- readx("all_fixed_patient_values")
  s <- readx("cross_compartment_factor_coherence")
  stopifnot(nrow(z)==25,uniqueN(z$patient)==25)
  ggplot(z,aes(U,Myo_IFN6))+
    outlined()+
    labs(x="T-cell / myeloid IFN background rank",y="Myo IFN6",
      subtitle=sprintf("25 patients · Spearman ρ = %.3f",s[x=="U"&y=="Myo_IFN6"]$rho),
      caption=sprintf("T-cell vs myeloid IFN6, ρ = %.3f",s[x=="T_IFN6"&y=="Myeloid_IFN6"]$rho))+
    theme(plot.caption=element_text(size=7.2,hjust=0))
}

lung_lineage_check <- function() {
  s <- readx("paired_Myo_Endo_clinical_contrasts")[gene=="ISG15"]
  stopifnot(nrow(s)==1,s$n==22)
  z <- data.table(lab=c("Lung Myo","Lung endothelium","Myo − endothelium"),
    r=c(s$Myo_partial_rho,s$Endo_partial_rho,s$Myo_minus_Endo))
  z[,lab:=factor(lab,levels=rev(lab))]
  ggplot(z,aes(r,lab))+
    geom_vline(xintercept=0,linewidth=.49,linetype=2,colour=P$grey)+
    geom_segment(data=s,aes(x=CI_low,xend=CI_high,y="Myo − endothelium",yend="Myo − endothelium"),inherit.aes=FALSE,linewidth=.55,colour=ink)+
    geom_point(aes(fill=lab),size=2.1,shape=21,colour=P$outline,stroke=.20)+
    scale_fill_manual(values=c("Lung Myo"=P$families[["Myo"]],"Lung endothelium"=P$paper_lineages[["Endo"]],
                               "Myo − endothelium"="white"),guide="none")+
    scale_x_continuous(limits=c(-1,.55),breaks=c(-1,-.5,0,.5))+
    labs(x="Partial ρ or paired difference",y=NULL,subtitle="22 shared patients",
      caption="Interval: paired difference only.")+
    theme(plot.caption=element_text(size=7.2,hjust=0),axis.ticks.y=element_blank(),axis.line.y=element_blank())
}
