invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
source("paper_common.R",encoding="UTF-8");source("shared_forest.R",encoding="UTF-8")
dest=file.path(out,"Figures")
chosen=as.integer(strsplit(Sys.getenv("PAPER_FIGS","1,2,3,4,5,6"),",")[[1]])
cl=readp("2a");cl[,idx:=seq_len(.N)]
stopifnot(nrow(cl)==25,uniqueN(cl$patient)==25,!is.unsorted(cl$regression))
forestpath=file.path(out,"Source_Data","forest.csv")
clinicalpal=P$response
no_axes=theme_void(base_size=8,base_family="Arial")+theme(plot.margin=margin(4,5,4,5),plot.title=element_text(size=9,face="bold",colour=ink))
drawframe=function() ggplot()+coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand=FALSE)+no_axes
label_at=function(x,y,label,sz=3,...) annotate("text",x=x,y=y,label=label,family="Arial",size=sz,colour=ink,...)
line_at=function(x,x2,y,y2,col=ink,lt=1,arr=FALSE) {
  args=list(geom="segment",x=x,xend=x2,y=y,yend=y2,linewidth=.50,colour=col,linetype=lt)
  if(arr) args$arrow=arrow(length=unit(1.7,"mm"),type="closed")
  do.call(annotate,args)
}
chart=function(p,tag,title) ttl(p,tag,title)+theme(plot.title=element_text(size=8,face="bold",colour=ink),plot.title.position="plot")
proc=function(steps,sub,anchor,reverse_links=integer()){
  n=length(steps);xs=(seq_len(n)-.5)/n
  p=drawframe()
  for(i in seq_len(n)){
  p=p+label_at(xs[i],.78,steps[i],3.25,fontface="bold")+label_at(xs[i],.24,sub[i],2.72)
    if(i<n) {
      gap=if(n==3) .125 else .082
      ends=c(xs[i]+gap,xs[i+1]-gap)
      if(i%in%reverse_links) ends=rev(ends)
      p=p+line_at(ends[1],ends[2],if(n==3) .70 else .48,if(n==3) .70 else .48,P$single,1,TRUE)
    }
  }
  p+labs(caption=anchor)+theme(plot.caption=element_text(hjust=0,size=8,colour=ink))
}
umap=function(z,x,y,g,pal){
  z=copy(z); cx=range(z[[x]]);cy=range(z[[y]]);span=max(diff(cx),diff(cy))
  ggplot(z,aes(.data[[x]],.data[[y]],colour=.data[[g]]))+spoints(size=if(g=="lineage") .115 else .16,stroke=0,alpha=if(g=="lineage") .55 else .65)+
  scale_colour_manual(values=pal,labels=pretty_family)+coord_fixed(xlim=mean(cx)+c(-.5,.5)*span,ylim=mean(cy)+c(-.5,.5)*span)+axisless+
  guides(colour=guide_legend(override.aes=list(size=2,alpha=1),nrow=2,byrow=TRUE))+labs(colour=NULL)
}
seqcol=function(x,logtrans=FALSE,high=slate){
  if(logtrans)x=log10(x)
  vals=scales::rescale(x,to=c(.08,1)); v=ifelse(is.na(vals),0,vals)
  ifelse(is.na(vals),"#A6A6A6",grDevices::rgb(grDevices::colorRamp(c("#FFFFFF",high))(v),maxColorValue=255))
}
tracks=function(extra){
  x=copy(cl)
  r=data.table(idx=x$idx,name="Regression",col=seqcol(x$regression,high=green))
  m=data.table(idx=x$idx,name="MPR",col=unname(clinicalpal[ifelse(x$MPR_including_pCR==1,"MPR","Non-MPR")]))
  e=if(extra=="Recovery") data.table(idx=x$idx,name=extra,col=seqcol(x$n_cells,TRUE)) else data.table(idx=x$idx,name=extra,col=seqcol(x$imaging_shrinkage))
  rbind(r,m,e)
}
source("clinical_panels.R", encoding="UTF-8")
source("evidence_panels.R", encoding="UTF-8")
source("category_panels.R", encoding="UTF-8")
# Resolve Arial metrics on Cairo before assembling the plot tables.
metrics_device=tempfile(fileext=".pdf")
grDevices::cairo_pdf(metrics_device,width=170/25.4,height=223/25.4)
if(1%in%chosen){
 a=chart(proc(c("34 resections","33 LUAD","26 CAF-eligible","25 patients"),c("After treatment","Histology\nconfirmed","≥50 cleaned\nfibroblasts","Exact pathological\nregression"),"Other cohorts · rectal pathology · TNBC composition · lung detection · pancreatic location"),"a","Study population and comparison resources")
 b=chart(umap(readp("1b"),"x","y","lineage",lincols),"b","Recovered lineages")
 c=patient_embedding(readp("1b"))
 d=chart(marker_panel(readp("1c"),"major_cell_type",lincols)+
   theme(axis.text.x=element_text(angle=90,vjust=.5,hjust=1,size=6.8)),"d","Major-lineage markers")
 p=chart(umap(readp("1d"),"UMAP1","UMAP2","family",family_cols),"e","Projected CAF families")
 m=chart(marker_panel(readp("1e"),"family",family_cols)+scale_y_discrete(labels=pretty_family),"f","CAF-family markers")
 z=readp("1f")[order(ISG15)];u=ggplot(z,aes(UMAP1,UMAP2,colour=ISG15))+spoints(size=.18,stroke=0,alpha=.86)+coord_equal()+axisless+scale_colour_gradient(low="#E0E8EF",high=P$five[5])+labs(colour="ISG15")
 z=readp("3d")[family!="Unknown"&n_cells>0]
 v=ggplot(z,aes(family,ISG15))+geom_boxplot(aes(fill=family),alpha=.28,width=.47,outlier.shape=NA,linewidth=.49)+
   geom_point(aes(fill=family),shape=21,colour="white",stroke=.12,position=jittered,size=1.3)+
   scale_fill_manual(values=family_cols,guide="none")+labs(x=NULL,y="Patient-family ISG15")+theme(axis.text.x=element_text(angle=28,hjust=1))
 u=u+guides(colour=guide_colourbar(display="rectangles",nbin=128,barwidth=unit(9,"mm"),barheight=unit(2,"mm")))+theme(legend.title=element_text(size=7.2),legend.text=element_text(size=7))
 readout=panel_pair(u,v,"g","ISG15 within CAF families",c(.72,1))
 z=merge(readp("1h"),cl[,.(patient,idx)],by="patient")
 z[,family:=factor(family,levels=names(family_cols))]
 tr=tracks("Recovery");tr[,yy:=c(2.05,1.70,1.35)[match(name,c("Regression","MPR","Recovery"))]]
 e=ggplot(z,aes(idx,cell_fraction))+geom_col(aes(fill=family),width=.98)+scale_fill_manual(values=family_cols,labels=pretty_family)+
 geom_tile(data=tr,aes(idx,yy),fill=tr$col,width=.97,height=.28,inherit.aes=FALSE)+
 geom_point(data=tr[name=="MPR" & idx%in%cl[MPR_including_pCR==1,idx]],aes(idx,yy),
            colour="white",size=.98,inherit.aes=FALSE)+
 scale_x_continuous(breaks=c(1,5,10,15,20,25),limits=c(.45,25.55),expand=c(0,0))+
 scale_y_continuous(breaks=c(0,.5,1,1.35,1.70,2.05),labels=c("0","0.5","1","CAF recovery","MPR","Regression"))+
 labs(x="Patients ordered by regression",y=NULL,fill=NULL,caption="Regression 5–100%    ·    Teal with white dot = MPR    ·    Coral = non-MPR    ·    CAF recovery 52–9,613 (log scale)")+
 theme(plot.caption=element_text(size=7,hjust=0),legend.position="bottom")
 e=chart(e,"h","CAF composition and clinical measurements")
 page=figure_rows(list(list(a),list(b,c),list(d,p),list(m,readout),list(e)),
   c(.55,1.14,1.17,1.22,1.12),list(1,c(.34,.66),c(.66,.34),c(.46,.54),1))
 save_pdf(page,dest,"Figure_1",223)
}
if(2%in%chosen){
 z=copy(cl);z[,response:=factor(ifelse(MPR_including_pCR==1,"MPR","Non-MPR"),levels=c("MPR","Non-MPR"))]
 a=chart(ggplot(z,aes(ISG15,100*regression))+geom_point(aes(fill=response,shape=response),colour="white",size=2.3,stroke=.12)+scale_fill_manual(values=clinicalpal)+scale_shape_manual(values=c(24,21))+labs(x="CAF ISG15, log1p(CP10k)",y="Regression (%)",fill=NULL,shape=NULL,subtitle="25 patients · Spearman ρ = −0.736"),"a","Patient-level association")
 b=chart(clinical_heatmap(),"b","Patient molecular profiles")
 f=chart(clinical_forest(),"c","Clinical estimates across covariate models")
 loo=readp("2e")
 d=chart(ggplot(loo,aes(reorder(omitted,rho),rho))+
   geom_hline(aes(yintercept=full_sample_rho),linewidth=.49,linetype=2,colour=P$muted)+outlined(size=1.5)+
   coord_cartesian(ylim=c(-1,0))+labs(x="Omitted patient",y="Partial ρ")+
   theme(axis.text.x=element_blank(),axis.ticks.x=element_blank()),"d","Leave-one-out")
 image=readp("2f")[!is.na(imaging_shrinkage)]
 e=chart(ggplot(image,aes(reorder(patient,imaging_shrinkage),100*imaging_shrinkage,fill=ISG15))+
   geom_col(width=.86,colour="white",linewidth=.14)+scale_fill_gradient(low="#FFEAE6",high=P$heat_high,guide="none")+
   labs(x="Patients (n = 20)",y="Shrinkage (%)",caption="Darker = higher ISG15")+
   theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),plot.caption=element_text(size=7.2,hjust=0)),"e","Imaging shrinkage")
 j=chart(ggplot(readp("2g"),aes(exposure_rank_residual,outcome_rank_residual))+
   geom_hline(yintercept=0,linewidth=.49,colour=P$grey)+geom_vline(xintercept=0,linewidth=.49,colour=P$grey)+outlined(size=1.5)+
   labs(x="ISG15 rank residual",y="Regression rank residual"),"f","Joint rank residuals")
 z=readp("2h");ct=readp("2i_counts"); z[,grade:=factor(TRG,levels=ct$TRG)]
 h=ggplot(z,aes(grade,ISG15,fill=grade))+geom_boxplot(width=.48,alpha=.50,outlier.shape=NA,linewidth=.49)+
   ggbeeswarm::geom_quasirandom(aes(shape=grade),size=1.85,colour="white",width=.14,stroke=.12)+
   scale_fill_manual(values=P$trg,guide="none")+scale_shape_manual(values=P$trg_symbols,guide="none")+
   scale_x_discrete(labels=setNames(sprintf("%d (n=%d)",as.integer(ct$TRG),ct$n),as.character(ct$TRG)))+
   labs(x="Rectal TRG (larger = poorer regression)",y="CAF ISG15")
 z=readp("2d_forest_all_models")[grepl("Rectal",label)];z[,lab:=c("Unadjusted","IFN-adjusted")]
 q=ggplot(z,aes(r,lab))+geom_vline(xintercept=0,linetype=2,linewidth=.49)+geom_segment(aes(x=lo,xend=hi,yend=lab),linewidth=.5)+outlined()+scale_x_continuous(limits=c(-1,1))+labs(x="Correlation with rectal TRG",y=NULL)
 rectal=panel_pair(h,q,"g","Cross-organ pathology · rectal cancer",c(1,.85))
 page=figure_rows(list(list(a,b),list(f),list(d,e,j),list(rectal)),
   c(1.3,1.12,.82,.83),list(c(.36,.64),1,c(1,1,1),1))
 save_pdf(page,dest,"Figure_2",220)
}
source(file.path(out,"scripts","paper_figures_3_6.R"),encoding="UTF-8")
invisible(grDevices::dev.off())
unlink(metrics_device)
