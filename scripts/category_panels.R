myo_ifn_display <- function() {
  b <- readp("3b")
  c <- readp("3c")
  shared <- merge(b[,.(patient,IFN)],c[,.(patient,IFN)],by="patient")
  stopifnot(nrow(b)==25,nrow(c)==25,nrow(shared)==25,identical(shared$IFN.x,shared$IFN.y))
  edges <- c(-Inf,quantile(b$IFN,c(1/3,2/3),names=FALSE),Inf)
  labels <- names(P$ifn_groups)
  for (table in list(b,c)) table[,IFN_group:=cut(IFN,breaks=edges,labels=labels)]
  list(expression=b,abundance=c)
}

ifn_marks <- function() {
  list(geom_point(aes(fill=IFN_group,shape=IFN_group),size=2.25,colour="white",stroke=.12),
       scale_fill_manual(values=P$ifn_groups),scale_shape_manual(values=c(Lower=21,Middle=22,Upper=24)),
       labs(fill="Myo IFN6 tertile",shape="Myo IFN6 tertile"))
}

compact_concept <- function() {
  p=drawframe()+
    card_node(.145,.5,.28,.93,"CAF family abundance","Relative CAF recovery",navy)+
    card_node(.50,.5,.28,.93,"Pooled ISG15","Mixture of RNA contributions",red)+
    card_node(.855,.5,.28,.93,"Within-family expression","RNA per measured family",navy)+
    line_at(.290,.353,.5,.5,slate,1,TRUE)+line_at(.710,.647,.5,.5,slate,1,TRUE)
  chart(p,"a","Two contributions to stromal ISG15")
}
programme_comparison <- function(z) {
  z[,lab:=shortpath(pathway)]
  z[,lab:=factor(lab,levels=lab[order(NES_same21_after)])]
  stopifnot(length(unique(z$lab))==6)
  ggplot(z,aes(y=lab))+
    geom_vline(xintercept=0,linetype=2,colour=P$grey,linewidth=.49)+
    geom_segment(aes(x=NES_same21_before,xend=NES_same21_after,yend=lab),
                 colour=P$muted,linewidth=.72)+
    geom_point(aes(x=NES_same21_before,shape="Before"),colour="white",fill=blue,size=2,stroke=.12)+
    geom_point(aes(x=NES_same21_after,shape="After"),colour="white",fill=red,size=2,stroke=.12)+
    scale_shape_manual(values=c(Before=21,After=23),breaks=c("Before","After"))+
    guides(shape=guide_legend(override.aes=list(fill=c(blue,red))))+
    labs(x="Normalized enrichment score",y=NULL,shape=NULL)+
    theme(axis.text.y=element_text(size=7.2))
}

cosmx_maps <- function() {
  full <- readp("5a")
  zoom <- readp("5b")
  ranges <- list(x=range(zoom$CenterX_local_px),y=range(zoom$CenterY_local_px))
  classes <- c("Fibroblasts","Tumor cells","Endothelial cells")
  colors <- c(P$label_spatial[classes], "Other cells"=bgdot)
  map <- function(z, small) {
    z[,class:=ifelse(Annotations%in%classes,Annotations,"Other cells")]
    z[,target:=Annotations=="Fibroblasts"&combined_strict==TRUE&ISG15_count>=1]
    xr <- range(z$CenterX_local_px)
    yr <- range(z$CenterY_local_px)
    len <- if(small) 100 else 500
    x0 <- xr[1]+.03*diff(xr)
    y0 <- yr[1]-.045*diff(yr)
    p <- ggplot(z,aes(CenterX_local_px,CenterY_local_px))+
      geom_point(data=z[class=="Other cells"],colour=colors[["Other cells"]],size=if(small) .94 else .84,alpha=.60,stroke=0)+
      geom_point(data=z[class!="Other cells"],aes(fill=class,shape=class),colour="white",stroke=.12,
                 size=if(small) 1.5 else 1.25,alpha=.92)+
      geom_point(data=z[target==TRUE],shape=1,colour=red,size=if(small) 3.05 else 2.55,stroke=.53)+
      scale_fill_manual(values=colors,breaks=classes,labels=c("Fibroblast","Tumour","Endothelium"))+
      scale_shape_manual(values=setNames(c(21,22,24),classes),breaks=classes,labels=c("Fibroblast","Tumour","Endothelium"))+
      annotate("segment",x=x0,xend=x0+len,y=y0,yend=y0,linewidth=.64,colour=ink)+
      annotate("text",x=x0+len/2,y=y0-.045*diff(yr),label=paste(len,"px"),size=2.55,family="Arial",colour=ink)+
      coord_fixed()+axisless+labs(fill=NULL,shape=NULL)+
      theme(legend.key.size=unit(2.8,"mm"),legend.text=element_text(size=7.2),
            plot.caption=element_text(size=7.3,hjust=0,colour=ink))
    if(small) {
      p+labs(title="Inset · boxed region",caption="Coral ring indicates an ISG15-positive strict fibroblast.")+
        theme(legend.position="none")
    } else {
      p+annotate("rect",xmin=ranges$x[1],xmax=ranges$x[2],ymin=ranges$y[1],ymax=ranges$y[2],
                 fill=NA,colour=ink,linetype=2,linewidth=.63)+
        labs(title="Full field · cell centroids",caption="Light grey: other annotated cells.")+
        guides(fill=guide_legend(override.aes=list(size=2.6,alpha=1)))
    }
  }
  panel_pair(map(full,FALSE),map(zoom,TRUE),"a","Lung CosMx · field 44",c(.59,.41))
}

cosmx_identity <- function() {
  z <- readp("5c")[QC==20]
  labels <- c(author_CAF="Author",RNA_supported="RNA support",RNA_restricted="RNA restricted",
              RNA_protein="RNA + protein",combined_strict="Strict",strict_remote="Strict remote")
  z[,rule:=factor(definition,levels=rev(names(labels)))]
  labels <- setNames(paste0(labels[z$definition]," · ",z$cells),z$definition)
  m <- melt(z,id.vars=c("rule","cells"),measure.vars=c("ISG15_ge1","ISG15_ge2"))
  m[,threshold:=factor(variable,levels=c("ISG15_ge1","ISG15_ge2"),labels=c("≥1 count","≥2 counts"))]
  ggplot(m,aes(value/cells,rule))+
    geom_segment(data=z,aes(x=ISG15_ge2/cells,xend=ISG15_ge1/cells,y=rule,yend=rule,colour=rule),
                 inherit.aes=FALSE,linewidth=1.1,alpha=.85)+
    geom_point(aes(fill=threshold,shape=threshold),size=2.05,colour="white",stroke=.12)+
    scale_y_discrete(labels=labels)+
    scale_colour_manual(values=P$identity,guide="none")+
    scale_fill_manual(values=c(red,blue))+scale_shape_manual(values=c(21,24))+
    scale_x_continuous(breaks=c(.1,.2),labels=scales::label_percent(accuracy=1))+
    labs(x="ISG15 detection",y=NULL,shape=NULL,fill=NULL)+
    theme(axis.text.y=element_text(size=7.05),legend.text=element_text(size=7.0),
          axis.ticks.y=element_blank(),legend.key.size=unit(2.35,"mm"))
}

cosmx_probes <- function() {
  z <- readp("5d")[definition%in%c("author_CAF","combined_strict","strict_remote")]
  labels <- c(author_CAF="Author",combined_strict="Strict",strict_remote="Strict remote")
  z[,rule:=factor(definition,levels=rev(names(labels)))]
  z[,marker:=ifelse(probe=="ISG15_count","ISG15","Negative probe")]
  ggplot(z,aes(count/cells,rule,shape=marker,fill=marker))+
    geom_point(position=position_jitter(width=0,height=.07,seed=2),size=2.22,stroke=.12,colour="white")+
    scale_fill_manual(values=c(ISG15=red,"Negative probe"=slate))+
    scale_shape_manual(values=c(ISG15=23,"Negative probe"=21))+
    scale_y_discrete(labels=labels)+
    labs(x="Mean counts per cell",y=NULL,shape=NULL,colour=NULL,fill=NULL)+
    theme(axis.text.y=element_text(size=7.1),legend.text=element_text(size=7.0),
          axis.ticks.y=element_blank(),legend.key.size=unit(2.4,"mm"))
}
