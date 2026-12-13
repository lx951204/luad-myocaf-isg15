marker_panel <- function(z, row, palette) {
  stopifnot(all(z[[row]] %in% names(palette)))
  # Lift the print contrast of the two palest marker rows, preserving RNA and detection scales.
  boost=row=="major_cell_type"
  if(boost)palette[c("Endo","B")]=c("#DD8A00","#379CDC")
  ggplot(z, aes(gene, .data[[row]])) +
    (if(boost)geom_point(data=z[z[[row]]%in%c("Endo","B"),],aes(size=fraction,fill=.data[[row]]),shape=21,stroke=0,colour="white",alpha=.19,show.legend=FALSE)) +
    geom_point(aes(fill=.data[[row]],alpha=mean,size=fraction),shape=21,colour="#CEDBE5",stroke=.12) +
    scale_size_area(max_size=3.35,breaks=c(.25,.75),labels=c("25%","75%")) +
    scale_fill_manual(values=palette,guide="none") +
    scale_alpha_continuous(limits=c(0,5),range=c(.15,1),breaks=c(1,3)) +
    labs(x=NULL,y=NULL,alpha="Mean log RNA",size="Detected") +
    theme(axis.text.x=element_text(angle=55,hjust=1,vjust=1),
          axis.ticks=element_blank(), legend.spacing.x=unit(.6,"mm"),
          legend.text=element_text(size=7.2),legend.title=element_text(size=7.2)) +
    guides(alpha=guide_legend(override.aes=list(fill=navy,size=2.5)),
           size=guide_legend(override.aes=list(alpha=1,fill=slate)))
}

patient_embedding <- function(source) {
  ids <- sort(unique(source$patient))
  stopifnot(length(ids)==25,nrow(source)==183003)
  groups <- data.table(patient=ids, window=rep(seq_len(5),each=5),colour_key=rep(seq_len(5),5))
  focus <- merge(source,groups,by="patient",sort=FALSE)
  # One distinct point key next to each patient ID. Same ordering across the five windows.
  focus[,window:=factor(window,levels=1:5)]
  gridkey <- copy(groups)
  gridkey[,window:=factor(window,levels=1:5)]
  key <- ggplot(gridkey,aes(1,6-colour_key))+
    geom_point(aes(colour=factor(colour_key)),x=.32,size=1.5,stroke=0)+
    geom_text(aes(label=patient),x=.44,hjust=0,size=2.36,family="Arial",colour=ink)+
    facet_wrap(~window,nrow=1)+scale_colour_manual(values=P$patient_window,guide="none")+
    coord_cartesian(xlim=c(0,1),ylim=c(.32,5.68),expand=FALSE)+
    theme_void(base_family="Arial")+theme(strip.text=element_blank(),panel.spacing=unit(1,"mm"),plot.margin=margin(1,4,1,4))
  map <- ggplot() + spoints(data=source,aes(x,y),colour=bgdot,size=.09,stroke=0,alpha=.62) +
    spoints(data=focus,aes(x,y,colour=factor(colour_key)),size=.13,stroke=0,alpha=.88) +
    facet_wrap(~window,nrow=1)+scale_colour_manual(values=P$patient_window,guide="none")+
    coord_equal()+axisless+labs(x=NULL,y=NULL)+theme(strip.text=element_blank(),
     panel.spacing=unit(1,"mm"),plot.margin=margin(0,4,2,4))
  gridExtra::arrangeGrob(text_header("c   Patient coverage on the same embedding",8),
    to_grob(key),to_grob(map),ncol=1,heights=unit.c(unit(4.5,"mm"),unit(17,"mm"),unit(1,"null")))
}

clinical_heatmap <- function() {
  z <- merge(readp("2c"),cl[,.(patient,idx,IFN)],by="patient")
  aux <- readx("all_fixed_patient_values")
  stopifnot(nrow(z)==25,setequal(z$patient,aux$patient),!anyDuplicated(aux$patient))
  z <- merge(z,aux[,.(patient,Myo_median_UMI)],by="patient")
  stopifnot(all(z$patient[order(z$idx)]==cl$patient))
  genes <- c("ISG15","STAT1","IRF1","IFIT1","IFIT3","MX1","OAS1")
  hm <- melt(z,id.vars="idx",measure.vars=genes)
  hm[,zs:=as.numeric(scale(value)),by=variable]
  hm[,track:=match(variable,genes)]
  limits <- max(abs(hm$zs))
  tracks <- copy(z)
  fields <- c("regression","IFN","Myo_median_UMI","cell_fraction","imaging_shrinkage")
  anns <- melt(tracks,id.vars="idx",measure.vars=fields)
  anns[,track:=8.5+match(variable,fields)-1L]
  anns[,swatch:=seqcol(value,high=unname(P$tracks[as.character(variable[1])])),by=variable]
  anns[is.na(value),swatch:=P$missing]
  ggplot(hm,aes(track,26-idx,fill=zs))+
    geom_tile(width=.96,height=.97) +
    geom_tile(data=anns,aes(track,26-idx),fill=anns$swatch,width=.96,height=.97,inherit.aes=FALSE) +
    geom_text(data=anns[is.na(value)],aes(track,26-idx),label="×",inherit.aes=FALSE,
      family="Arial",size=2.49,colour=ink) +
    scale_fill_gradient2(low=P$heat_low,mid=P$heat_mid,high=P$heat_high,limits=c(-limits,limits)) +
    scale_x_continuous(position="top",breaks=c(1:7,8.5:12.5),
      labels=c(genes,"Regression","CAF IFN6","Myo UMI","Myo fraction","Imaging"),expand=expansion(add=.52)) +
    scale_y_continuous(breaks=c(25,21,16,11,6,1),labels=c(1,5,10,15,20,25),expand=expansion(add=.48)) +
    labs(x=NULL,y="Patients in regression order",fill="Gene z",
      caption="Tracks: lighter to darker = low to high within track.\n× = imaging unavailable.") +
    theme(axis.text.x.top=element_text(angle=50,hjust=0,vjust=.25,size=7.2),
      axis.line=element_blank(),axis.ticks=element_blank(),plot.caption=element_text(size=7.2,hjust=0)) +
    guides(fill=guide_colourbar(display="rectangles",nbin=128,barwidth=unit(18,"mm"),barheight=unit(2,"mm")))
}

clinical_forest <- function() {
  s <- as.data.table(shared_forest(forestpath)$data)
  original <- readp("2d_forest_all_models")[!grepl("Rectal",label)]
  proj <- original[grepl("Myo",label)]
  image <- original[grepl("imaging",label,ignore.case=TRUE)]
  stopifnot(nrow(proj)==1,nrow(image)==1)
  n_image <- sum(!is.na(cl$imaging_shrinkage))
  stopifnot(n_image==20)
  s[, lab:=as.character(lab)]
  s[grepl("CNV-high",lab),lab:=paste0(lab," (n = ",n,")")]
  s <- rbindlist(list(s,
    data.table(n=c(nrow(cl),n_image),
      lab=c("Myo (original projection) · IFN6","All CAF · IFN6 + imaging (n = 20)"),
      estimate=c(proj$r,image$r),ci_low=c(proj$lo,image$lo),ci_high=c(proj$hi,image$hi),
      primary=factor(rep("other",2),levels=c("primary","other")))),fill=TRUE)
  s[, lab:=factor(lab,levels=rev(lab))]
  ggplot(s,aes(estimate,lab))+
    geom_vline(xintercept=0,linetype=2,colour=P$grey,linewidth=.49)+
    geom_segment(aes(x=ci_low,xend=ci_high,yend=lab),colour=ifelse(s$ci_high>=0,gray,navy),linewidth=.44)+
    geom_point(aes(shape=primary,fill=primary),colour=ifelse(s$ci_high>=0,slate,navy),size=2.1,stroke=.32)+
    geom_text(aes(x=.97,label=sprintf("%.3f  [%.3f, %.3f]",estimate,ci_low,ci_high)),hjust=1,size=2.43,colour=ink,family="Arial")+
    scale_shape_manual(values=c(primary=22,other=21),guide="none")+
    scale_fill_manual(values=c(primary=navy,other="white"),guide="none")+
    scale_x_continuous(limits=c(-1,1),breaks=c(-1,-.5,0,.5,1))+
    labs(x="Correlation with regression (95% patient-bootstrap interval)",y=NULL,
      subtitle="25 patients unless noted. The filled square identifies the primary test.")+
    theme(axis.ticks.y=element_blank(),axis.line.y=element_blank())
}
