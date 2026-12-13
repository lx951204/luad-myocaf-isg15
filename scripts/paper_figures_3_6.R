if(3%in%chosen){
 a=compact_concept()
 ifn=myo_ifn_display()
 b=chart(ggplot(ifn$expression,aes(ISG15,100*regression))+ifn_marks()+
   labs(x="Within-Myo ISG15",y="Regression (%)"),"b","Myo expression")
 c=chart(ggplot(ifn$abundance,aes(100*cell_fraction,100*regression))+ifn_marks()+
   labs(x="Myo fraction (%)",y="Regression (%)",subtitle="Abundance ρ = −0.419",
        caption="ISG15 adjusted for IFN6 + Myo fraction:\nall-CAF partial ρ = −0.524.")+
   theme(plot.caption=element_text(size=8,hjust=0),legend.position="none"),"c","Myo abundance")
 z=melt(readp("3e"),id.vars="original",variable.name="masked",value.name="n")
 d=chart(ggplot(z,aes(original,masked,fill=log1p(n)))+geom_tile(colour="white")+geom_text(aes(label=format(n,big.mark=",",trim=TRUE),colour=n>1000),size=2.8)+scale_fill_gradient(low="#F6FAFC",high=navy,guide="none")+scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+scale_x_discrete(labels=pretty_family)+scale_y_discrete(labels=pretty_family)+labs(x="Original label",y="Masked label",subtitle="99.22% of cell assignments retained")+theme(axis.text.x=element_text(angle=28,hjust=1)),"d","Feature-masked classification")
 z=readp("3d")[family!="Unknown"&n_cells>0]
 z[,response:=factor(ifelse(MPR_group=="non_MPR","Non-MPR","MPR"),levels=c("Non-MPR","MPR"))]
 e=chart(ggplot(z,aes(family,ISG15,group=patient))+geom_line(colour=P$grey,linewidth=.49,alpha=.55)+
   geom_point(aes(fill=family,shape=family),colour="white",stroke=.12,size=1.54)+
   scale_fill_manual(values=family_cols,guide="none")+scale_shape_manual(values=c(21,22,24),guide="none")+
   facet_wrap(~response)+labs(x=NULL,y="Family ISG15")+
   theme(axis.text.x=element_text(angle=35,hjust=1,size=7.1)),"e","CAF families within patients")
 z=readp("3h")[target=="ISG15"&reference=="pooled29"&component!="total"];z[,lab:=ifelse(component=="composition","Composition","Within state")]
 f=chart(ggplot(z,aes(RD_minus_pCR_mean_CP10k,lab))+geom_vline(xintercept=0,linetype=2,linewidth=.49)+geom_segment(aes(x=bootstrap_low,xend=bootstrap_high,yend=lab),linewidth=.6)+outlined()+labs(x="RD minus pCR (CP10k)",y=NULL,subtitle="Pretreatment TNBC · RNA-weighted"),"f","Expression decomposition")
 z=readp("3g")[response%in%c("RD","pCR")];z[,response:=factor(response,levels=c("RD","pCR"))]
 g=chart(ggplot(z,aes(patient,cell_fraction,fill=state))+geom_col(width=.96,colour="white",linewidth=.24)+facet_grid(~response,scales="free_x",space="free_x")+scale_fill_manual(values=tcols)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())+labs(x="Patients",y="Fibroblast state fraction",fill=NULL),"g","Fibroblast composition in pretreatment TNBC")
 page=figure_rows(list(list(a),list(b,c),list(d,e),list(f,g)),c(.46,1.1,1.10,.94),
   list(1,c(1,1),c(.40,.60),c(.43,.57)))
 save_pdf(page,dest,"Figure_3",210)
}
if(4%in%chosen){
 a=chart(depth_balance(),"a","Depth balance within patients")
 z=readx("matched_DE");z[,sig:=FDR<.05];z[,py:=-log10(pmax(FDR,1e-300))]
 z[,tone:=fifelse(!sig,"Other",fifelse(logFC>0,"Up","Down"))]
 # Label positions are presentation offsets only.
 marks=z[match(c("IFI6","IFIT1","UBE2L6","PSMB9","HLA-A"),gene)]
 stopifnot(!anyNA(marks$gene))
 b=chart(ggplot(z[order(sig)],aes(logFC,py))+
    geom_hline(yintercept=-log10(.05),colour=slate,linetype=2,linewidth=.23)+
    geom_point(aes(colour=tone),shape=16,stroke=0,size=.66,alpha=.72)+
    scale_colour_manual(values=c(Up=red,Down=sky,Other=P$negative),guide="none")+
    geom_point(data=marks,aes(fill=tone),shape=21,colour="white",stroke=.14,size=1.62)+
    scale_fill_manual(values=c(Up=red,Down=sky,Other=P$negative),guide="none")+
    ggrepel::geom_label_repel(data=marks,aes(label=gene),size=2.32,family="Arial",
      nudge_x=c(.07,2.35,-.75,-1.35,-1.95)-marks$logFC,
      nudge_y=c(8.17,7.36,6.93,5.49,4.25)-marks$py,
      min.segment.length=0,segment.colour=P$muted,segment.size=.24,colour=ink,
      seed=71,max.overlaps=Inf,max.iter=2500,max.time=Inf,box.padding=.23,point.padding=.11,
      fill="white",linewidth=0,label.padding=unit(.09,"lines"))+
    scale_y_continuous(expand=expansion(mult=c(.02,.14)))+
    labs(x="Paired log2 fold change",y="−log10(FDR)",subtitle="ISG15 detected vs undetected · 21 patients"),"b","Depth-matched Myo differential expression")
 c=chart(programme_comparison(readp("4c")),"c","Six programs before and after matching")
 d=matched_controls()
 e=chart(continuous_ifn(),"e","Continuous IFN sensitivity")
 z=readp("4e")[model=="full_background"&readout=="MHC_I6"];summary=readp("4d")[model=="full_background"&readout=="MHC_I6"];stopifnot(nrow(z)==76)
 tags=setNames(paste0(popnames[summary$population],"  (",summary$positive_patients,"/",summary$n_patients," positive)"),summary$population)
 z[,pop:=factor(population,levels=rev(names(popnames)))];summary[,pop:=factor(population,levels=rev(names(popnames)))]
 f=chart(ggplot(z,aes(r,pop,fill=population))+
   geom_vline(xintercept=0,linetype=2,colour=P$grey,linewidth=.49)+
   geom_point(position=position_jitter(height=.15,width=0,seed=21),size=1.45,shape=21,colour="white",stroke=.12)+
   geom_segment(data=summary,aes(x=CI_low,xend=CI_high,y=pop,yend=pop),inherit.aes=FALSE,linewidth=.61,colour=ink)+
   geom_point(data=summary,aes(x=median_r,y=pop,fill=population),inherit.aes=FALSE,shape=23,size=2.7,colour="white",stroke=.12)+
   scale_fill_manual(values=P$cohorts,guide="none")+
   scale_y_discrete(labels=tags)+labs(x="Within-patient partial ρ",y=NULL),"f","ISG15–MHC-I coupling")
 g=patient_coupling_grid()
 h=chart(mhc_component_tiles(c("presentation3","processing3","TAP1","PSMB9"),2.44)+
   labs(subtitle="Median patient-specific correlations · see Supplementary Fig. S7e"),"h","Presentation and processing components")
 page=figure_rows(list(list(a,b),list(c,d),list(e,f),list(g),list(h)),
   c(1.36,1.13,.85,2.06,.79),list(c(.40,.60),c(.43,.57),c(.47,.53),1,1))
 save_pdf(page,dest,"Figure_5",223)
}
if(5%in%chosen){
 a=cosmx_maps()
 b=chart(cosmx_lineages(),"b","Detection by lineage")
 c=chart(cosmx_identity(),"c","Identity restrictions")
 d=chart(cosmx_probes(),"d","Probe background")
 e=chart(cosmx_field_coverage(),"e","Field-level cell recovery")
 f=chart(cosmx_distance(),"f","Tumour-distance sensitivity")
 page=figure_rows(list(list(a),list(b,c,d),list(e,f)),c(1.43,.91,1.09),
   list(1,c(.32,.35,.33),c(.49,.51)))
 save_pdf(page,dest,"Figure_6",217)
}
if(6%in%chosen){
 a=chart(lung_ifn_context(),"a","Shared IFN background in lung")
 b=chart(lung_lineage_check(),"b","Lung Myo and endothelium")
 z=readp("5e");se=z[tumor_seed==TRUE];ca=z[supported_compartment=="CAF"]
 mesh=CJ(x_um=seq(min(z$x_um),max(z$x_um),length.out=150),y_um=seq(min(z$y_um),max(z$y_um),length.out=150))
 mesh[,dist:=RANN::nn2(as.matrix(se[,.(x_um,y_um)]),as.matrix(mesh),k=1)$nn.dists[,1]]
 mx=c(3500,5700);my=c(2250,4400)
 pdac=ggplot()+spoints(data=se,aes(x_um,y_um),colour=P$pdac_reference,size=.45,alpha=.80)+
   spoints(data=ca,aes(x_um,y_um,colour=log1p(1e4*ISG15/library)),size=.32,alpha=.82)+
   geom_contour(data=mesh,aes(x_um,y_um,z=dist,linetype=after_stat(factor(level))),breaks=c(100,200),colour=ink,linewidth=.49)+
   scale_colour_gradient(low=bgdot,high=red)+scale_linetype_manual(values=c("100"=1,"200"=2))+
   labs(x="x (µm)",y="y (µm)",colour="CAF ISG15",linetype="Distance (µm)")+
   guides(colour=guide_colourbar(display="rectangles",nbin=128,barwidth=unit(11,"mm"),barheight=unit(2,"mm")))+
   theme(legend.text=element_text(size=7.0),legend.title=element_text(size=7.0))
 scale_map=function(p,x,y,width) p+
   annotate("segment",x=x,xend=x+width,y=y,yend=y,linewidth=.70,colour=ink)+
   annotate("text",x=x+width/2,y=y+width*.23,label=paste(width,"µm"),size=2.56,colour=ink,family="Arial")
 full=scale_map(pdac,480,160,1000)+coord_equal()+annotate("rect",xmin=mx[1],xmax=mx[2],ymin=my[1],ymax=my[2],fill=NA,colour=ink,linewidth=.49)+
   scale_x_continuous(breaks=c(0,2500,5000,7500,10000))+scale_y_continuous(breaks=c(0,2000,4000,6000))+
   theme(legend.box="horizontal",legend.position="bottom")
 inset=scale_map(pdac,3600,2310,500)+coord_equal(xlim=mx,ylim=my,expand=FALSE)+
   axisless+theme(legend.position="none",plot.caption=element_text(hjust=0,size=7.15))+
   labs(x=NULL,y=NULL,title="Pt09 · boxed region",caption="Teal, tumour-like centroids    ·    Coral, higher CAF ISG15")
 c=panel_pair(full,inset,"c","Cross-organ location · treated PDAC",c(.61,.39))
 z=rbindlist(list(readp("5g"),readp("5h")));z[,reg:=ifelse(region=="near","Near","Far")]
 z[,reg:=factor(reg,levels=c("Far","Near"))]
 z[,gene:=factor(gene,levels=c("ISG15","CSF1"))]
 d=chart(ggplot(z,aes(reg,log1p(pooled_CP10k),group=sample))+
   geom_line(aes(linetype=sample),colour=P$muted,linewidth=.51,show.legend=FALSE)+
   geom_point(aes(shape=reg,fill=reg),colour="white",stroke=.12,size=1.85,show.legend=FALSE)+
   scale_shape_manual(values=c(Far=21,Near=24))+scale_fill_manual(values=c(Far=blue,Near=red))+
   scale_linetype_manual(values=P$pdac_line_types)+
   facet_wrap(~gene,ncol=2,scales="free_y")+labs(x=NULL,y="CAF expression, log1p(CP10k)",subtitle="PDAC · far ≥200 µm · near ≤100 µm"),"d","Cross-organ paired slopes")
 z=readp("5f")
 e=chart(ggplot(z,aes(bin,expression,group=patient,shape=patient,linetype=patient))+
   geom_line(aes(colour=patient),linewidth=.61)+geom_point(aes(fill=patient),colour="white",stroke=.12,size=2)+
   scale_shape_manual(values=setNames(c(21,22,23,24,25),names(P$pdac_patients)))+
   scale_colour_manual(values=P$pdac_patients)+scale_fill_manual(values=P$pdac_patients)+
   scale_linetype_manual(values=P$pdac_line_types)+
   scale_x_continuous(breaks=0:5,labels=c("0–50","50–100","100–150","150–200","200–300","≥300"))+
   labs(x="Centroid distance (µm)",y="Pooled ISG15",shape=NULL,linetype=NULL,colour=NULL,fill=NULL,subtitle="Treated PDAC · one line per patient")+
   theme(axis.text.x=element_text(angle=30,hjust=1)),"e","Cross-organ distance bands")
 page=figure_rows(list(list(a,b),list(c),list(d,e)),c(1.07,1.55,1.15))
 save_pdf(page,dest,"Figure_7",187)
}
