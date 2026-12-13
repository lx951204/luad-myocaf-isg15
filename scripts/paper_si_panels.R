invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
arg=grep("^--file=",commandArgs(FALSE),value=TRUE)[1]
source(file.path(if(is.na(arg)) getwd() else dirname(sub("^--file=","",arg)),"paper_common.R"),encoding="UTF-8")
dest=file.path(out,"Supplementary_Figures")
dot=function(z,y){ggplot(z,aes(gene,.data[[y]],size=fraction,colour=mean))+geom_point()+scale_size_area(max_size=3.25,breaks=c(.25,.75),labels=c("25%","75%"))+scale_colour_gradient(low=pale,high=P$five[5])+labs(x=NULL,y=NULL,colour="Mean log RNA",size="Detected")+theme(axis.text.x=element_text(angle=44,hjust=1))}
s4a=ttl(ggplot(readp("1g"),aes(lineage,expression))+geom_boxplot(aes(fill=lineage),outlier.shape=NA,alpha=.42,width=.5)+geom_point(aes(fill=lineage),shape=21,colour="white",stroke=.12,position=jittered,size=1.2)+scale_fill_manual(values=replace(lincols,names(lincols)!="Fibro",slate),guide="none")+labs(x=NULL,y="Patient ISG15"),"a","Across recovered lineages")
save_pdf(s4a,dest,"S4",93)
z=readp("2b");z[,MPR_group:=ifelse(MPR_including_pCR==1,"MPR","Non-MPR")]
s5a=ttl(ggplot(z,aes(MPR_group,ISG15))+geom_boxplot(outlier.shape=NA,fill=mid,width=.45)+geom_point(aes(shape=MPR_group,fill=MPR_group),position=jittered,size=1.4,colour="white",stroke=.12)+scale_shape_manual(values=c(MPR=24,"Non-MPR"=21),guide="none")+scale_fill_manual(values=P$response,guide="none")+labs(x=NULL,y="CAF ISG15"),"a","MPR groups")
z=readp("2d_forest_all_models");z[,model:=factor(c("Lung Myo · IFN","Lung CAF · IFN","Lung CAF · IFN + imaging","Rectal CAF · raw","Rectal CAF · IFN"),levels=rev(c("Lung Myo · IFN","Lung CAF · IFN","Lung CAF · IFN + imaging","Rectal CAF · raw","Rectal CAF · IFN")))]
s5b=ttl(ggplot(z,aes(r,model))+geom_vline(xintercept=0,linetype=2,linewidth=.49)+geom_segment(aes(x=lo,xend=hi,yend=model),linewidth=.5)+outlined()+scale_x_continuous(limits=c(-1,1))+labs(x="Original endpoint direction (95% interval)",y=NULL),"b","Lung regression and rectal TRG")
save_pdf(s5a/s5b,dest,"S5",132)
z=readp("3f")
s6a=ttl(ggplot(z,aes(x,y,colour=cell_state))+spoints(size=.3)+scale_colour_manual(values=tcols)+coord_equal()+axisless+labs(colour=NULL),"a","Pretreatment TNBC fibroblasts")
s6a=s6a+guides(colour=guide_legend(nrow=2,byrow=TRUE,override.aes=list(size=1.4)))
s6b=ttl(ggplot(z,aes(x,y,colour=cell_state))+spoints(size=.35)+scale_colour_manual(values=tcols,guide="none")+coord_equal(xlim=c(-5,2.7),ylim=c(-16.6,-12.8))+axisless,"b","Dense region of the same embedding")
save_pdf(figure_rows(list(list(s6a,s6b)),1,list(c(.38,.62))),dest,"S6",106)
z=readp("4b")[order(padj)][1:8]
s7a=ttl(ggplot(z,aes(NES,reorder(shortpath(pathway),NES)))+geom_vline(xintercept=0,linetype=2)+geom_col(aes(fill=shortpath(pathway)%in%c("IFN-α response","IFN-γ response","Oxidative phosphorylation","EMT")),width=.6)+scale_fill_manual(values=c("TRUE"=navy,"FALSE"=gray),guide="none")+labs(x="Matched NES",y=NULL),"a","Depth-matched pathways")
z=readp("4f");z[,pop:=popnames[population]];z[,endpoint:=c(MHC_I6="MHC-I",conjugation3="ISG conjugation",USP18="USP18")[readout]]
s7b=ttl(ggplot(z,aes(endpoint,pop,fill=median_r))+geom_tile(colour="white")+geom_text(aes(label=sprintf("%.3f",median_r)),size=2.85)+scale_fill_gradient(low="white",high=pale,guide="none")+theme(axis.text.x=element_text(angle=25,hjust=1))+labs(x=NULL,y=NULL),"b","Molecular comparators")
z=readp("4h")[lineage=="CAF"&drop_gene=="none"];if(!nrow(z)) {z=readp("4h")[grepl("fibro|caf",lineage,ignore.case=TRUE)&drop_gene=="none"]};stopifnot(nrow(z)>0)
s7c=ttl(ggplot(z,aes(tissue,r))+geom_point(aes(fill=tissue),position=jittered,shape=21,size=1.05,colour="white",stroke=.12)+scale_fill_manual(values=P$reference_tissue,guide="none")+geom_hline(yintercept=0,linetype=2)+scale_x_discrete(labels=c(breast="Breast",colorectal="CRC",lung_reference="Lung",ovarian="Ovary"))+labs(x=NULL,y="Patient partial correlation"),"c","Reference tissues")
z=readp("4i");s7d=ttl(ggplot(z,aes(median,comparator))+geom_vline(xintercept=0,linetype=2)+geom_segment(aes(x=CI_low,xend=CI_high,yend=comparator),linewidth=.4)+outlined(size=1.3)+facet_wrap(~tissue,nrow=1,labeller=as_labeller(c(breast='Breast',colorectal='Colorectal',ovarian='Ovarian')))+labs(x="CAF minus matched lineage",y=NULL),"d","Matched-lineage differences")
s7e=ttl(mhc_component_tiles(c("presentation3","processing3","B2M","HLA-A","HLA-B","TAP1","PSMB8","PSMB9"),3),
        "e","Complete MHC-I component and gene readouts")
save_pdf(((s7a+s7b)/s7c/s7d/s7e)+patchwork::plot_layout(heights=c(1,1,1.22,.65)),dest,"S7",202)
